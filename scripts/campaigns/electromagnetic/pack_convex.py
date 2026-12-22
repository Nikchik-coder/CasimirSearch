"""Audit the two GPU scans and five radial controls before portable export."""

import ast
import csv
import json
import shutil
from datetime import datetime
from pathlib import Path

import bowl_check
import convex_study
import numpy as np

RUNS = Path("runs/electromagnetic")
OUT = Path("results/electromagnetic/convex-01")
CPU = {
    "pressure-01": ["pressure", "certified"],
    "strong-01": ["direct"],
    "strong-02": ["direct", "dipole"],
    "green-01": ["limits", "crossing"],
    "family-01": ["family"],
}


def gpu(run, module, arrays):
    root = RUNS / run
    if (root / "topology.exit").read_text().strip() != "0":
        raise RuntimeError(run)
    (meta,) = root.glob("*.manifest")
    (log,) = root.glob("*.log")
    lines = meta.read_text().splitlines()

    def stamp(s):
        return datetime.strptime(s, "%a %b %d %H:%M:%S UTC %Y")

    rows = [
        row
        for ln in (root / "cache.jsonl").read_text().splitlines()
        for row in json.loads(ln)
    ]
    if [r["key"] for r in rows] != [k for k, _ in module.plan()]:
        raise RuntimeError("Case mismatch")
    for row, (key, args) in zip(rows, module.plan(), strict=True):
        if tuple(row["params"]) != args or key in arrays or row["pool"] > 24 * 2**30:
            raise RuntimeError(key)
        _, ev, lower, p, w = convex_study.setup(*args[:4])
        with np.load(root / (key + ".npz")) as f:
            g, s = f["grad"], f["spec"]
        if (
            g.shape != (len(ev.xyz), 2)
            or s.shape != (args[-2], 2)
            or not np.isfinite(g).all()
            or not np.isfinite(s).all()
            or g.dtype != np.float64
            or s.dtype != np.float64
        ):
            raise ValueError(key)
        if (
            (g[:, 0] > 0).any()
            or (g[:, 1] < 0).any()
            or lower < 0.35
            or ev.area.sum() > 18
            or len(p) != row["probes"]
        ):
            raise ValueError(key)
        np.testing.assert_allclose(w.sum(), 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(s.sum(0), [row["E"], row["B"]], atol=2e-12)
        np.testing.assert_allclose(s.sum(), row["U"], atol=2e-12)
        for k, v in convex_study.statistics(ev, g).items():
            np.testing.assert_allclose(row[k], v, atol=2e-12, rtol=1e-12)
        arrays[key] = g
        arrays[key + "-spectrum"] = s
    checks = [
        ast.literal_eval(s.removeprefix("Pointwise errors "))
        for s in log.read_text().splitlines()
        if s.startswith("Pointwise errors ")
    ]
    if len(checks) != 2 or np.max(checks) > 1e-9:
        raise ArithmeticError("Calibration")
    return {
        "revision": lines[0],
        "command": lines[2],
        "python": lines[4],
        "versions": ast.literal_eval(lines[5]),
        "gpu_count": 2,
        "seconds": (stamp(lines[-1]) - stamp(lines[1])).total_seconds(),
        "calibration": checks,
        "records": rows,
    }


def main():
    OUT.mkdir(exist_ok=True)
    arrays = {}
    data = {
        name: gpu(name, m, arrays)
        for name, m in [("convex-01", convex_study), ("bowl-01", bowl_check)]
    }
    np.savez_compressed(OUT / "traces.npz", **arrays)
    with (OUT / "fields.csv").open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        for entry in data.values():
            for r in entry["records"]:
                if not f.tell():
                    out.writerow([k for k in r if k != "params"])
                out.writerow([v for k, v in r.items() if k != "params"])
    for run, names in CPU.items():
        d = RUNS / run
        if (d / "exit").read_text().strip() != "0":
            raise RuntimeError(run)
        lines = (d / "manifest").read_text().splitlines()
        data[run] = {
            "revision": lines[1],
            "command": lines[2],
            "python": lines[3],
            "versions": lines[4].split(),
            "tables": names,
        }
        for name in names:
            dest = "overflow" if run == "strong-01" else name
            shutil.copyfile(d / (name + ".csv"), OUT / (dest + ".csv"))
    (OUT / "manifest.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print(
        "Validated", len(arrays) // 2, "Maxwell cases and copied", len(CPU), "CPU runs"
    )


if __name__ == "__main__":
    main()
