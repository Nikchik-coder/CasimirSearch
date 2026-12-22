"""Verify complete device evidence before extracting any public result."""

import csv
import json
from collections import Counter
from dataclasses import replace
from datetime import datetime

import numpy as np
from evolve import audit
from pec_trial import FINE, MEDIUM, SCREEN, key_for
from population import run_campaign
from progress import read_cache
from search_stage import finalists, load_history, reconstruct
from verify_stage import INDEPENDENT, RULES, TARGET, perturb, selected

from casimir_search.em.contacts import certificate, holdout
from casimir_search.em.mesh import read_stl
from casimir_search.em.ranking import scores


def load(root, stem):
    return json.loads((root / (stem + ".json")).read_text())


def require(condition, label):
    if not condition:
        raise ValueError(f"Evidence mismatch for {label}")


def replay(history, *, portable=False):
    """Regenerate every gene, label and device request from the persisted losses."""
    iterator = enumerate(history)

    def submit(stage, generation, proposals):
        losses = []
        for p in proposals:
            i, r = next(iterator)
            require(r["index"] == i, "trial index")
            require(
                (r["stage"], r["generation"], r["chart"], r["run"], r["label"])
                == (stage, generation, p.chart, p.run, p.label),
                "population order",
            )
            require(r["key"] == key_for(p.nets(), SCREEN), f"candidate {i}")
            if portable:
                r["genes"] = p.genes.tolist()
            else:
                require(r["genes"] == p.genes.tolist(), f"genes for {i}")
            losses.append(r["mean"])
        return losses

    run_campaign(submit)
    require(next(iterator, None) is None, "unused history")


def save_inputs(path, rows):
    """Keep the original FP64 coefficient bytes even across numerical platforms."""
    nets = np.stack([reconstruct(r) for r in rows])
    for i, (r, h) in enumerate(zip(rows, nets, strict=True)):
        require(r["index"] == i and key_for(h, SCREEN) == r["key"], f"screen input {i}")
    with path.open("xb") as stream:
        np.savez_compressed(stream, nets=nets)


def portable_trial(path, index):
    """Reconstruct any screened proposal from the score archive without a GPU."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not 0 <= index < len(rows):
        raise ValueError("Trial index outside history")
    for r in rows:
        for k in ("index", "generation", "run"):
            r[k] = int(r[k])
        r["mean"] = float(r["mean"])
    archive = path.with_name("screened.npz")
    if archive.is_file():
        with np.load(archive, allow_pickle=False) as data:
            nets = data["nets"]
        require(
            nets.shape == (len(rows), 2, 5, 5) and nets.dtype == np.float64,
            "screened nets",
        )
        require(
            rows[index]["index"] == index
            and rows[index]["key"] == key_for(nets[index], SCREEN),
            f"screen input {index}",
        )
        rows[index]["nets"] = nets[index].tolist()
    else:
        replay(rows, portable=True)
    return rows[index]


def timings(root, cache):
    phases = {}
    for name in ("validate", "search", "verify"):
        require((root / f"{name}.exit").read_text().strip() == "0", name)
        attempts = []
        for path in sorted(root.glob(f"{name}.*.manifest")):
            lines = path.read_text().splitlines()
            start, end = [
                datetime.strptime(lines[i], "%a %b %d %H:%M:%S UTC %Y") for i in (1, -1)
            ]
            peak = [0, 0]
            with path.with_suffix(".memory.csv").open() as stream:
                for _, card, mem, busy in csv.reader(stream):
                    i = int(card)
                    peak[i] = max(peak[i], int(mem))
            attempts.append(
                {
                    "revision": lines[0],
                    "seconds": int((end - start).total_seconds()),
                    "peak_MiB": peak,
                    "exit": int(path.with_suffix(".exit").read_text()),
                }
            )
        require(attempts and attempts[-1]["exit"] == 0, "manifest")
        phases[name] = attempts
    calibration = {
        name: load(root, name + "-calibration") for name in (*phases, "flux")
    }
    for errors in calibration.values():
        require(len(errors) == 2 and all(0 <= e < 2e-11 for e in errors), "calibration")
    devices = []
    for i in range(2):
        assigned = [r for r in cache if r["device"] == i]
        pool = max(r["pool"] for r in assigned)
        require(0 < pool <= 24 * 1024**3, "pool size")
        devices.append(
            {
                "device": i,
                "evaluations": len(assigned),
                "peak_pool_bytes": pool,
                "seconds": sum(r["seconds"] for r in assigned),
            }
        )
    wall = sum(a["seconds"] for attempts in phases.values() for a in attempts)
    require(sum(d["evaluations"] for d in devices) == len(cache), "device accounting")
    return {
        "phases": phases,
        "calibration": calibration,
        "devices": devices,
        "wall_seconds": wall,
        "allocated_gpu_hours": 2 * wall / 3600,
        "evaluation_gpu_hours": sum(r["seconds"] for r in cache) / 3600,
    }


def audit_records(root):
    cache = read_cache(root) + list(load(root, "flux").values())
    by_key = {r["key"]: r for r in cache}
    used = set()

    def check(row, key):
        record = by_key[key]
        for k, v in record.items():
            require(row[k] == v, (key, k))
        used.add(key)

    validation = load(root, "validation")
    gate = audit(validation)
    require(gate["pass"] and gate == load(root, "gate"), "holdout gate")
    for row, (chart, nets) in zip(validation, holdout(), strict=True):
        require(row["chart"] == chart and nets.tolist() == row["nets"], "holdout input")
        for tag, rule in (("screen", SCREEN), ("fine", FINE)):
            check(row[tag], key_for(nets, rule))
    history = load_history(root)
    replay(history)
    for r in history:
        check(r, r["key"])
    require(len(used) == 64 + len(history), "distinct holdout and search keys")
    refined = load(root, "refined")
    verified = load(root, "verified")
    for row, expected in zip(refined, finalists(history), strict=True):
        require(expected.items() <= row.items(), "refinement membership")
        for tag, rule in (("medium", MEDIUM), ("fine", FINE)):
            check(row[tag], key_for(reconstruct(row), rule))
    for i, (r, expected) in enumerate(zip(verified, selected(refined), strict=True)):
        require(expected.items() <= r.items(), "verification membership")
        nets = reconstruct(r)
        _, proof = certificate(r["chart"], nets)
        require(proof.items() <= r.items(), "continuous constraints")
        for tag, rule in RULES.items():
            check(r[tag], key_for(nets, rule))
        for tag, rule in INDEPENDENT.items():
            check(r[tag], "bdm1-" + key_for(nets, rule))
        if i < 5:
            for tag, sign in (("minus", -1), ("plus", 1)):
                h = perturb(r, sign)
                certificate(r["chart"], h)
                check(r[tag], key_for(h, replace(TARGET, maps=False)))
                require(
                    r[tag]["max_control_shift"] == abs(nets - h).max(), "shape change"
                )
        field = read_field(root, r)
        require(field.shape == (8000, 4, 4) and field.dtype == np.float64, "field")
        for k, v in scores(field, 0.3**3).items():
            np.testing.assert_allclose(v, r["target"][k], rtol=0, atol=2e-14)
    require(used == set(by_key), "unused cache records")
    stats = timings(root, cache)
    stats.update(
        gate=gate,
        trials=Counter(r["stage"] for r in history),
        refined=len(refined),
        verified=len(verified),
        solves=len(cache),
        distinct_solves=len(used),
        flux_solves=len(load(root, "flux")),
    )
    return validation, history, refined, verified, stats


def read_field(root, row):
    return np.load(root / (row["target"]["key"] + ".npy"), allow_pickle=False)


def write_stl(file, sheets):
    """Standard binary STL with two open patches. FP64 coefficients are authoritative."""
    faces = np.concatenate(
        [s.mesh(TARGET.cells, TARGET.grading).triangles for s in sheets]
    )
    rec = np.zeros(
        len(faces),
        dtype=[("normal", "<f4", 3), ("vertices", "<f4", (3, 3)), ("attr", "<u2")],
    )
    rec["vertices"] = faces
    a, b, c = np.moveaxis(rec["vertices"].astype(float), 1, 0)
    normal = np.cross(b - a, c - a)
    rec["normal"] = normal / np.linalg.norm(normal, axis=1)[:, None]
    file.write_bytes(
        b"CasimirSearch two open sheets".ljust(80)
        + len(rec).to_bytes(4, "little")
        + rec.tobytes()
    )
    np.testing.assert_allclose(read_stl(file).triangles, faces, atol=6e-8, rtol=0)
