"""Rebuild the accessible-channel viewer from the portable campaign archive."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from casimir_search.em.bore import shape

LABELS = ["Narrow waist", "Double taper", "Long chamber", "Drilled sphere"]


def table(root, tag):
    def value(k, v):
        return v if k in {"name", "run", "method", "metal", "shift"} else float(v)

    with (root / (tag + ".csv")).open() as f:
        return [{k: value(k, v) for k, v in row.items()} for row in csv.DictReader(f)]


def path_data(rows):
    z, f = np.array([(r["z"], r["delta"]) for r in rows]).T
    p = PchipInterpolator(z, f)
    # Split exactly at interpolated sign changes.
    roots = p.roots(extrapolate=False)
    z = np.unique(np.r_[z, roots[np.isfinite(roots)]])
    area = np.diff(p.antiderivative()(z))
    neg = np.r_[0, np.cumsum(np.maximum(-area, 0))]
    pos = np.r_[0, np.cumsum(np.maximum(area, 0))]
    return np.column_stack([z, p(z), pos, neg]).round(8).tolist()


def main(root):
    names = json.loads((root / "manifest.json").read_text())["finalists"]
    surface = table(root, "surface")
    tensor = table(root, "tensor")
    profiles = table(root, "profiles")
    disks = table(root, "disks")
    designs = []
    board = []
    for i, name in enumerate(names):
        best = next(r for r in surface if r["name"] == name and r["q"] == 4)
        ref = next(
            r for r in table(root, "refine") if r["name"] == name and r["q"] == 4
        )

        def select(rows, name=name):
            return [r for r in rows if r["name"] == name]

        z = np.linspace(-184.5, 184.5, 161)
        geom = np.column_stack([z, shape(name, 80, z)[0]]).round(5)
        vectors = []
        for r in select(tensor):
            if r["q"] != 2:
                continue
            v = [r["E" + d] + r["B" + d] for d in ("r", "p", "z", "rz")]
            vectors.append([r["z"], r["r"], *v])
        thermal = [
            r
            for r in select(surface)
            if r["q"] == 3 and r["run"] == "de" and r["hole"] == 80
        ]
        chain = [r for r in select(table(root, "check")) if r["q"] == 1]
        designs.append(
            {
                "label": LABELS[i],
                "best": best,
                "grid": ref,
                "geom": geom.tolist(),
                "thermal": thermal,
                "chain": chain,
                "gravity": select(table(root, "gravity"))[0],
                "vectors": np.round(vectors, 7).tolist(),
                "path": path_data(
                    [
                        r
                        for r in select(profiles)
                        if not r["T"] and r["method"] == "surface"
                    ]
                ),
            }
        )
        for method, row in [("surface", best), ("grid", ref)]:
            for k, unit in [
                ("local", "J/m3"),
                ("negative", "nJ/m2"),
                ("longest", "nm"),
                ("window", "J/m3"),
            ]:
                board.append(
                    {
                        "objective": k,
                        "method": method,
                        "name": name,
                        "hole": 80,
                        "value": row[k],
                        "unit": unit,
                    }
                )
    for r in disks:
        if r["q"] == max(
            t["q"]
            for t in disks
            if (t["name"], t["hole"], t["method"])
            == (r["name"], r["hole"], r["method"])
        ):
            board.append(
                {
                    "objective": "area",
                    "method": r["method"],
                    "name": r["name"],
                    "hole": r["hole"],
                    "value": r["area"],
                    "unit": "nm2",
                }
            )
    board.sort(
        key=lambda t: (
            t["objective"],
            t["method"],
            t["value"] * (1 if t["objective"] in ("window", "local") else -1),
        )
    )
    with (root / "leaders.csv").open("w") as f:
        writer = csv.DictWriter(f, board[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(board)
    areas = [b for b in board if b["objective"] == "area" and b["name"] == "sphere"]
    data = json.dumps(
        {"designs": designs, "areas": areas}, allow_nan=False, separators=(",", ":")
    )
    html = Path(__file__).with_name("passage_view.html").read_text()
    (root / "report.html").write_text(html.replace('"PASSAGE_DATA"', data))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
