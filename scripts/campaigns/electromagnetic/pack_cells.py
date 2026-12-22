"""Audit and extract portable field data. Does not launch solvers."""

import csv
import json
import shutil
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from casimir_search.em.accessible import stress_scores
from casimir_search.em.cavity import image_density
from casimir_search.em.cells import planes, vertices

SOURCES = {
    "laminates-01": "periodic.csv finite.csv stack_check.csv profiles.npz",
    "voids-01": "voids.csv spheres.npz",
    "void-check-01": "radial_check.csv",
    "nitride-01": "nitride.csv",
    "assemblies-01": "devices.csv sharing.csv scaling.csv pareto.csv search.csv cube_map.npz",
}
RUNS = {"cellular-01": 36, "cell-cpu-01": 60, "cellular-02": 62}


def table(path, rows):
    with path.open("x") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=dict.fromkeys(k for r in rows for k in r),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def scores(a):
    w = a[:, 3]
    t = a[:, 4:].reshape(-1, 4, 4)
    d = stress_scores(t, w)
    avg = np.average(t, axis=0, weights=w)
    for i, j in combinations(range(1, 4), 2):
        d[f"p{i}{j}"] = avg[i, j]
    for i, u in enumerate("xyz", 1):
        d[f"p{u}"] = avg[i, i]
    d["least"] = d["mean"] + d["pressure0"]
    d["isotropic"] = 4 * d["mean"] / 3
    return d


def protocols(row, fields):
    V, A, D = row["volume"], row["area"], row["span"]
    # Outer wall is a homothetic expansion by .05 about the origin in
    # scale coordinates (normal thickness .025 on a unit cube face).
    budget = 1.05**3 - 1
    s = brentq(lambda x: V * ((x + 0.05) ** 3 - x**3) - budget, 0, 10)
    for test, scale in [
        ("clearance", 1),
        ("volume", V ** (-1 / 3)),
        ("area", np.sqrt(6 / A)),
        ("outer", 1.05 / D - 0.05),
        ("metal", s),
    ]:
        yield {
            "key": row["key"],
            "run": row["run"],
            "protocol": test,
            "scale": scale,
            "wall_volume": V * ((scale + 0.05) ** 3 - scale**3),
            "outer_span": (scale + 0.05) * D,
            "area": A * scale**2,
            "void": V * scale**3,
            "clearance": 0.35 * scale,
            "mask": fields["volume"] * scale**3,
            "mean": fields["mean"] / scale**4,
            "negative": fields["negative"] / scale,
            "least": fields["least"] / scale**4,
        }


def geometry(name, a):
    v = vertices(name)
    eq = planes(v)
    incidence = np.abs(v @ eq[:, :3].T + eq[:, 3]) < 1e-8
    angles = [
        180 - np.rad2deg(np.arccos(np.clip(eq[i, :3] @ eq[j, :3], -1, 1)))
        for i, j in combinations(range(len(eq)), 2)
        if sum(incidence[:, i] & incidence[:, j]) == 2
    ]
    return {
        "angle_min": min(angles),
        "angle_max": max(angles),
        "vertex_degree": int(incidence[0].sum()),
        "face": a[0, 4],
        "edge": a[1, 4],
        "vertex": a[2, 4],
    }


def export(parent, root):
    root.mkdir(exist_ok=False)
    manifest = {}
    for run, names in SOURCES.items():
        p = parent / run
        assert (p / "exit").read_text().strip() == "0"
        manifest[run] = (p / "manifest").read_text().splitlines()
        for file in names.split():
            shutil.copyfile(p / file, root / file)
    raw = {}
    meshes = {}
    scoreset = []
    pores = []
    features = []
    similar = []
    for run, count in RUNS.items():
        p = parent / run
        rows = [
            r
            for line in (p / "cache.jsonl").read_text().splitlines()
            for r in json.loads(line)
        ]
        rows.sort(key=lambda r: r["key"])
        assert len({r["key"] for r in rows}) == len(rows) == count
        if run == "cell-cpu-01":
            assert (p / "exit").read_text().strip() == "0"
            manifest[run] = (p / "manifest").read_text().splitlines()
        else:
            meta = []
            for path in sorted(p.glob("topology.*.manifest")):
                lines = path.read_text().splitlines()
                meta.append(
                    {
                        "launch": lines[:6],
                        "end": lines[-1],
                        "status": int(path.with_suffix(".exit").read_text()),
                    }
                )
            manifest[run] = {
                "attempts": meta,
                "calibration": json.loads((p / "calibration.json").read_text()),
                "completed": count,
            }
        sealed = {}
        for row in rows:
            if row["name"] == "sealed":
                with np.load(p / (row["key"] + ".npz")) as z:
                    a = z["cell0"]
                    ref = np.average(image_density(a[:, :3]), weights=a[:, 3])
                    sealed[row["stage"], row["subdiv"]] = (scores(a), ref)
        for row in rows:
            k = row["key"]
            row.update(run=run)
            key = run + "_" + k
            with np.load(p / (k + ".npz")) as z:
                assert len(z["tri"]) == row["nodes"]
                if run != "cell-cpu-01" and (
                    row["stage"] or not (parent / "cellular-02" / (k + ".npz")).exists()
                ):
                    meshes[k] = z["tri"]
                parts = {name: z[name] for name in z.files if name != "tri"}
            assert sum(map(len, parts.values())) == row["grid"]
            for label, a in parts.items():
                raw[key + "_" + label] = a
                if label == "features":
                    features.append(dict(**row, **geometry(row["name"], a)))
                else:
                    stats = scores(a)
                    scoreset.append(
                        {
                            **row,
                            "mask": label,
                            "void_volume": row.get("volume"),
                            **stats,
                        }
                    )
                    if label == "ball" and row["name"] != "dent":
                        similar.extend(protocols(row, stats))
            if "cell0" in parts:
                base, ref = sealed[row["stage"], row["subdiv"]]
                mask = [a for name, a in parts.items() if name.startswith("cell")]
                s = scores(np.vstack(mask))
                delta = s["mean"] - base["mean"]
                ray = parts.get("ray")
                pores.append(
                    dict(
                        **row,
                        N=len(mask),
                        mean=s["mean"],
                        sealed=base["mean"],
                        exact_box=ref,
                        center=scores(mask[len(mask) // 2])["mean"],
                        first=scores(mask[0])["mean"],
                        delta=delta,
                        delta_E=delta * s["volume"],
                        delta_negative=s["negative"] - len(mask) * base["negative"],
                        least=s["least"],
                        delta_least=s["least"] - base["least"],
                        null_x=s["mean"] + s["px"],
                        path=None
                        if ray is None
                        else ray[:, 3] @ (ray[:, 4] + ray[:, 9]),
                        ray_min=None if ray is None else np.min(ray[:, 4] + ray[:, 9]),
                        ray_max=None if ray is None else np.max(ray[:, 4] + ray[:, 9]),
                    )
                )
    np.savez_compressed(root / "fields.npz", **raw)
    np.savez_compressed(root / "mesh.npz", **meshes)
    for file, items in [
        ("fields", scoreset),
        ("channels", pores),
        ("features", features),
        ("protocols", similar),
    ]:
        print(file, len(items))
        table(root / (file + ".csv"), items)
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    export(Path("runs/electromagnetic"), Path(sys.argv[1]))
