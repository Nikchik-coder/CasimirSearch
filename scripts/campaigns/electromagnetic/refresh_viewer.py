"""Refresh the embedded comparison data in the offline HTML report."""

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3] / "results/electromagnetic"
START = '<script type="application/json" id="maps">'
END = "</script>"


def datasets(root):
    data = {}
    for path in sorted(root.glob("pec-*/*-map-*/map.csv")):
        name = path.parent.name
        if name in data:
            raise ValueError(f"Duplicate run ID {name}")
        rows = np.loadtxt(path, skiprows=1, delimiter=",")
        axes = np.unique(rows[:, 0])
        z, y, x = np.meshgrid(axes, axes, axes, indexing="ij")
        np.testing.assert_allclose(
            rows[:, :3], np.stack((x, y, z), axis=-1).reshape(-1, 3)
        )
        data[name] = {
            "axis": axes.round(10).tolist(),
            "values": rows[:, 3:6].T.round(11).tolist(),
        }
    return data


def main():
    report = ROOT / "compare.html"
    start, body = report.read_text().split(START)
    _, end = body.split(END, 1)
    payload = json.dumps(
        datasets(ROOT), allow_nan=False, indent=None, separators=(",", ":")
    )
    report.write_text(start + START + payload.replace("},", "},\n") + END + end)


if __name__ == "__main__":
    main()
