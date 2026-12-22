"""Replay the three deterministic manifests, check field sums and export compact evidence."""

import ast
import json
import shutil
from datetime import datetime
from pathlib import Path

import gradient
import gradient_bound
import gradient_rwg
import numpy as np

RUNS = Path("runs/electromagnetic")
OUT = Path("results/electromagnetic/gradient-01")


def archive(module, run):
    root = RUNS / run
    if (root / "topology.exit").read_text().strip() != "0":
        raise RuntimeError(run)
    (meta,) = root.glob("*.manifest")
    lines = meta.read_text().splitlines()

    def stamp(line):
        return datetime.strptime(line, "%a %b %d %H:%M:%S UTC %Y")

    duration = (stamp(lines[-1]) - stamp(lines[1])).total_seconds()
    cases = dict(module.plan())
    records = [
        row
        for line in (root / "cache.jsonl").read_text().splitlines()
        for row in json.loads(line)
    ]
    if [r["key"] for r in records] != list(cases):
        raise RuntimeError("Cache does not match planned cases")
    for row in records:
        key = row["key"]
        if tuple(row["params"]) != cases[key]:
            raise RuntimeError("Inputs changed")
        if module is gradient_bound:
            src = root / (key + ".csv")
            spec = np.genfromtxt(src, names=True, delimiter=",")
            for name in spec.dtype.names[2:]:
                np.testing.assert_allclose(spec[name].sum(), row[name], atol=2e-12)
            shutil.copyfile(src, OUT / src.name)
        elif row["params"][0] != "panel":
            with np.load(root / (key + ".npz")) as f:
                if set(f.files) != {"grad", "area", "normal", "xyz", "spec"}:
                    raise RuntimeError("Unexpected archive data")
                if any(
                    f[k].dtype != np.float64 or not np.isfinite(f[k]).all()
                    for k in f.files
                ):
                    raise ValueError("Non-finite or wrong precision")
                np.testing.assert_allclose(
                    f["spec"].sum(0), [row["E"], row["B"]], atol=2e-12
                )
                v = f["grad"].sum(1)
                np.testing.assert_allclose(
                    [v.min(), v.max(), f["area"] @ v, f["area"].sum()],
                    [row[n] for n in ("gmin", "gmax", "slope", "area")],
                    atol=2e-12,
                )
                if np.any(f["grad"][:, 0] > 0) or np.any(f["grad"][:, 1] < 0):
                    raise ValueError("Signed terms inverted")
                label = "current" if module is gradient_rwg else "source"
                # Preserve raw FP64 gradient samples, including failed source traces.
                np.savez_compressed(
                    OUT / f"{label}-{key}.npz", **{k: f[k] for k in f.files}
                )
    (log,) = root.glob("*.log")
    (diff,) = [
        s.removeprefix("Pointwise errors ")
        for s in log.read_text().splitlines()
        if s.startswith("Pointwise errors ")
    ]
    return {
        "revision": lines[0],
        "command": lines[2],
        "python": lines[4],
        "numpy_scipy_cupy": ast.literal_eval(lines[5]),
        "wall_seconds": duration,
        "gpu_count": 2,
        "pointwise_errors": ast.literal_eval(diff),
        "records": records,
    }


def main():
    OUT.mkdir(exist_ok=True)
    data = {
        name: archive(module, name)
        for module, name in [
            (gradient, "gradient-01"),
            (gradient_rwg, "currents-01"),
            (gradient_bound, "multiplier-01"),
        ]
    }
    for name, files in [
        ("annulus-01", ["ball", "layers"]),
        ("hollow-01", ["proof", "hollow"]),
    ]:
        src = RUNS / name
        if (src / "exit").read_text().strip() != "0":
            raise RuntimeError(name)
        data[name] = {
            "revision": (src / "revision").read_text().strip(),
            "tables": files,
        }
        for f in files:
            shutil.copyfile(src / f"{f}.csv", OUT / f"{f}.csv")
    (OUT / "manifest.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print("Validated", sum(len(v.get("records", [])) for v in data.values()), "cases")


if __name__ == "__main__":
    main()
