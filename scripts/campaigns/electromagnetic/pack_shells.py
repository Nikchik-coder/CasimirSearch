"""Audit each durable solve and extract portable tables and selected FP64 fields."""

import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from pack_topology import attempts, table
from shell_field import probes, summarize

from casimir_search.em.shell import Shell, build
from casimir_search.em.targets import sample

RUNS = (
    "shells",
    "sources",
    "cuts",
    "verify",
    "check",
    "free",
    "targets",
    "bridges",
    "local",
)
BOUNDS = ("relaxation", "clipped", "skew", "envelope_trace")


def audit(source, out):
    info = json.loads((source / "study.json").read_text())
    rows = info.pop("records")
    cache = {}
    with (source / "cache.jsonl").open() as stream:
        for line in stream:
            for r in json.loads(line):
                if r["key"] in cache:
                    raise ValueError("Duplicate cache")
                cache[r["key"]] = r
    jobs = attempts(source)
    if (
        info["stage"] != "complete"
        or jobs[-1]["exit"]
        or {r["key"] for r in rows} != cache.keys()
    ):
        raise ValueError("Incomplete campaign")
    run = source.name
    dest = out / run
    dest.mkdir()
    scores = []
    spectra = []
    for r in rows:
        key = r["key"]
        name = r["name"]
        label = r["level"]
        raw = info["inputs"][name]
        rule = info["rules"][label]
        s = Shell(**raw)
        check = hashlib.sha256(
            json.dumps([raw, rule], sort_keys=True, allow_nan=False).encode()
        ).hexdigest()
        if key != check or dict(name=name, level=label, **cache[key]) != r:
            raise ValueError(f"{run} {name} cache mismatch")
        if not (
            0 < r["area"] <= 18 + 1e-10
            and r["clearance"] >= 0.35 - 1e-9
            and 0 <= r["pool"] <= 24 * 1024**3
        ):
            raise ValueError(key)
        p, w = (
            probes(s.side, rule["grid"])
            if s.target == "cube"
            else sample(s, rule["grid"])
        )
        with np.load(source / (key + ".npz")) as f:
            np.testing.assert_allclose(f["p"], p, atol=2e-13, rtol=0)
            np.testing.assert_allclose(f["w"], w, atol=2e-13, rtol=0)
            stats = summarize(f["t"], f["e"], f["m"], w)
            np.testing.assert_allclose(
                list(stats.values()), [r[k] for k in stats], atol=2e-11, rtol=1e-10
            )
            tri = f["triangles"]
            if len(tri) != r["faces"]:
                raise ValueError("Mesh count")
            if rule.get("spectral"):
                spec = f["spectrum"]
                np.testing.assert_allclose(
                    spec[:, 2:].sum(0), [r["electric"], r["magnetic"]], atol=1e-11
                )
                for k, wt, e, m in spec:
                    spectra.append(
                        {
                            "level": label,
                            "name": name,
                            "kappa": k,
                            "weight": wt,
                            "electric": e,
                            "magnetic": m,
                            "total": e + m,
                        }
                    )
            keep = (
                (run == "verify-01" and label == "local18")
                or (
                    run == "check-01"
                    and label == "dual18"
                    and name in ("offset", "sphere", "cube")
                )
                or (
                    label in ("fine18", "accuracy")
                    and run in ("free-01", "targets-01")
                    and "-" not in name
                )
                or (label == "pilot-rwg16" and name in ("handle", "overlap"))
            )
            if keep:
                if len(tri):
                    bodies, _ = build(s, rule["n"], rule["flip"], rule["grade"])
                    np.testing.assert_allclose(
                        tri,
                        np.concatenate([b.triangles for b in bodies]),
                        atol=1e-11,
                        rtol=0,
                    )
                np.savez_compressed(dest / f"{name}-{label}.npz", **dict(f))
        scores.append(
            dict(
                kind=s.kind,
                target=s.target,
                side=s.side,
                k=s.k,
                port=s.port,
                nominal_gap=s.gap,
                solver=rule["solver"],
                n=rule["n"],
                **({**r, **{k: r.get(k) for k in BOUNDS}}),
            )
        )
    table(dest / "scores.csv", scores)
    if spectra:
        table(dest / "spectra.csv", spectra)
    duration = int((source / "duration").read_text())
    script = (source / "parent").read_text().strip()
    info.update(
        run=run,
        attempts=jobs,
        solves=len(cache),
        requests=len(rows),
        precision="float64",
        command=f"CUDA_VISIBLE_DEVICES=0,1 bash scripts/campaigns/electromagnetic/topology.sh {run} {script} {duration}",
        seeds={
            "free-01": list(range(72001, 72008)),
            "targets-01": list(range(72008, 72016)),
        }.get(run, []),
        seconds_by_card=[
            sum(r["seconds"] for r in cache.values() if r["device"] == i)
            for i in range(2)
        ],
        calibration=json.loads((source / "calibration.json").read_text()),
    )
    (dest / "manifest.json").write_text(
        json.dumps(info, allow_nan=False, sort_keys=True) + "\n"
    )
    print(run, len(cache), jobs, flush=True)


def pack(root, dest, runs):
    dest.mkdir(exist_ok=True)
    for name in runs:
        audit(root / (name + "-01"), dest)
    for run, names in [
        ("controls-01", ("controls", "radial")),
        ("limits-01", ("limits",)),
    ]:
        folder = root / run
        if int((folder / "status").read_text()):
            raise ValueError(run)
        for name in names:
            shutil.copyfile(folder / (name + ".csv"), dest / (name + ".csv"))
        (dest / (run + ".json")).write_text(
            json.dumps(
                {
                    "revision": (folder / "revision").read_text().strip(),
                    "script": f"scripts/campaigns/electromagnetic/controls/{names[0]}.py",
                }
            )
            + "\n"
        )


if __name__ == "__main__":
    pack(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:] or RUNS)
