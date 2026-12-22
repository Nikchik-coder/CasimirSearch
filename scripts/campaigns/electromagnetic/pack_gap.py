"""Portable evidence from the private clearance campaign. Recompute weighted GPU scores."""

import ast
import csv
import importlib.metadata
import json
import shutil
from datetime import datetime
from pathlib import Path

import gap_scan
import gap_validate
import numpy as np

from casimir_search.em.accessible import measure, stress_scores

RUN = Path("runs/electromagnetic")
OUT = Path("results/electromagnetic/clearance-01")
CPU = {
    "physical-01": ["physical.csv"],
    "threshold-01": ["threshold.csv"],
    "clearance-01": ["volume.csv", "layer.csv"],
    "transition-01": ["crossings.csv", "optimum.csv"],
    "interior-01": [],
    "interior-02": ["terms.csv", "interior.csv"],
    "interior-audit-01": [],
    "plates-01": ["plates.csv"],
    "capacity-01": ["capacity.csv"],
    "dipole-cross-01": ["dipole_transition.csv"],
    "bound-01": ["bound.csv"],
    "profiles-01": ["profiles.csv", "profiles.npz"],
    "bulk-01": ["planar_limit.csv", "bulk.csv"],
    "thermal-01": ["warm_limit.csv", "thermal.csv"],
}


def gpu(name, module, arrays):
    root = RUN / name
    (meta,) = root.glob("*.manifest")
    lines = meta.read_text().splitlines()
    checks = json.loads((root / "calibration.json").read_text())
    if (root / "topology.exit").read_text().strip() != "0" or max(
        map(max, checks.values())
    ) > 1e-9:
        raise RuntimeError(name)
    records = [
        r
        for s in (root / "cache.jsonl").read_text().splitlines()
        for r in json.loads(s)
    ]
    for (key, args), row in zip(module.plan(), records, strict=True):
        if (
            row["key"] != key
            or args != (row["name"], row["h"], row["stage"])
            or key in arrays
        ):
            raise RuntimeError(key)
        if row["pool"] > 24 * 2**30 or row["area"] > 18:
            raise ValueError(key)
        with np.load(root / (key + ".npz")) as f:
            p, w, t = f["p"], f["w"], f["t"]
        if t.dtype != np.float64 or not np.isfinite(t).all() or len(p) != row["grid"]:
            raise ValueError(key)
        np.testing.assert_allclose(w.sum(), 0.027, atol=1.0e-13, rtol=0)
        np.testing.assert_allclose(t, t.transpose(0, 2, 1), rtol=0, atol=2.0e-10)
        arrays[key] = np.column_stack(
            [
                p,
                w,
                t[:, 0, 0],
                t[:, 1, 1],
                t[:, 2, 2],
                t[:, 3, 3],
                t[:, 1, 2],
                t[:, 1, 3],
                t[:, 2, 3],
            ]
        )
        source = module == gap_scan or args[-1] == 2
        if key.startswith("bowl"):
            m = np.eye(4)
            m[1:3, 1:3] = [[0, -1], [1, 0]]
            parts = [t]
            for _ in range(3):
                parts.append(m @ parts[-1] @ m.T)
            t = np.concatenate(parts)
            w = np.tile(w / 4, 4)
        scores = stress_scores(t, w, octant=source and not key.startswith("bowl"))
        for k, v in scores.items():
            if v is None:
                if row[k] is not None:
                    raise ValueError(key, k)
            else:
                np.testing.assert_allclose(v, row[k], atol=2.0e-11, rtol=2.0e-10)

    def stamp(s):
        return datetime.strptime(s, "%a %b %d %H:%M:%S UTC %Y")

    return records, {
        "revision": lines[0],
        "command": lines[2],
        "python": lines[4],
        "versions": ast.literal_eval(lines[5]),
        "start": lines[1],
        "end": lines[-1],
        "seconds": (stamp(lines[-1]) - stamp(lines[1])).total_seconds(),
        "calibration": checks,
        "count": len(records),
    }


def cpu(name, files):
    root = RUN / name
    log = (root / "manifest").read_text().splitlines()
    code = int((root / "exit").read_text())
    if code != (1 if name == "interior-01" else 0):
        raise RuntimeError(name)
    for f in files:
        shutil.copyfile(root / f, OUT / f)
    return {
        "revision": log[0],
        "command": log[2],
        "start": log[1],
        "end": log[-1],
        "python": log[3],
        "versions": log[4].split(),
        "exit": code,
    }


def curves():
    data = {}
    with (OUT / "volume.csv").open() as stream:
        for r in csv.DictReader(stream):
            if r["q"] != "1":
                continue
            key = f"{r['kind']}-{r['h']}"
            with np.load(RUN / "clearance-01" / (key + "-1.npz")) as f:
                u, v = f["rho"], f["vol"]
                np.testing.assert_allclose(
                    measure(u, v)["mean"], float(r["mean"]), rtol=1.0e-12
                )
                if "x" in f:
                    data[key + "-axis"] = f["x"]
                if "pt" in f and r["kind"] != "circum":
                    data[key + "-radial"] = np.column_stack([f["r"], f["pr"], f["pt"]])
                if not r["kind"].startswith("ball"):
                    n = round(len(v) ** (1 / 3))
                    ii = np.array(
                        [
                            (i, j, k)
                            for i in range(n)
                            for j in range(i + 1)
                            for k in range(j + 1)
                        ]
                    )
                    indices = np.ravel_multi_index(ii.T, (n, n, n))
                    multiplicity = np.where(
                        ii[:, 0] == ii[:, 2],
                        1,
                        np.where((ii[:, 0] == ii[:, 1]) | (ii[:, 1] == ii[:, 2]), 3, 6),
                    )
                    u, v = u[indices], v[indices] * multiplicity
                np.testing.assert_allclose(v.sum(), float(r["volume"]), rtol=1.0e-12)
                np.testing.assert_allclose(u @ v, float(r["signed"]), rtol=1.0e-11)
                data[key] = np.column_stack([u, v])
    np.savez_compressed(OUT / "curves.npz", **data)


def main():
    OUT.mkdir(exist_ok=True)
    for f in CPU["interior-02"]:
        if (RUN / "interior-02" / f).read_bytes() != (
            RUN / "interior-audit-01" / f
        ).read_bytes():
            raise ValueError(f)
    manifest = {n: cpu(n, f) for n, f in CPU.items()}
    manifest["flint"] = importlib.metadata.version("python-flint")
    shutil.copyfile(RUN / "interior-01" / "terms.csv", OUT / "incomplete.csv")
    curves()
    records = []
    arrays = {}
    for name, module in [("gap-01", gap_scan), ("gap-check-01", gap_validate)]:
        rows, manifest[name] = gpu(name, module, arrays)
        records.extend(rows)
    with (OUT / "fields.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    np.savez_compressed(OUT / "stress.npz", **arrays)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("verified", len(records), "GPU evaluations", len(CPU), "CPU runs")


if __name__ == "__main__":
    main()
