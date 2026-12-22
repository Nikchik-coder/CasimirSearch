"""Build the offline clearance explorer and scalable figures from archived measurements."""

import csv
import json
from pathlib import Path

import numpy as np

from casimir_search.em.accessible import pec_floor

ROOT = Path("results/electromagnetic/clearance-01")


def read(name, keys):
    with (ROOT / (name + ".csv")).open() as stream:
        return [
            {
                k: (r[k] if k in ("kind", "model", "name") else float(r[k]))
                for k in keys.split()
            }
            for r in csv.DictReader(stream)
            if r.get("q", "1") == "1"
        ]


def figure(title, xlabel, ylabel, curves, xlim, ylim, xmarks, ymarks):
    def X(x):
        return 101 + 692 * (x - xlim[0]) / (xlim[1] - xlim[0])

    def Y(y):
        return 379 - 276 * (y - ylim[0]) / (ylim[1] - ylim[0])

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="840" height="455" viewBox="0 0 840 455">',
        f'<title>{title}</title><rect width="840" height="455" fill="white"/><g fill="#152e43" font-family="Arial,sans-serif" font-size="16"><text x="34" y="34" font-size="22" font-weight="bold">{title}</text>',
    ]
    for y in ymarks:
        out.append(
            f'<path d="M101 {Y(y)}h692" stroke="#bccbd4"/><text x="89" y="{Y(y) + 5}" text-anchor="end">{y:g}</text>'
        )
    for x in xmarks:
        out.append(
            f'<path d="M{X(x)} 379v6" stroke="#152e43"/><text x="{X(x)}" y="405" text-anchor="middle">{x:g}</text>'
        )
    out.append(
        f'<path d="M101 103v276h692" stroke="#152e43" fill="none"/><text x="447" y="438" text-anchor="middle">{xlabel}</text><text transform="translate(24 241)rotate(-90)" text-anchor="middle">{ylabel}</text>'
    )
    for i, (name, xy) in enumerate(curves.items()):
        color = ["#00685d", "#c04917", "#3657a4"][i]
        points = " ".join(f"{X(a):.3f},{Y(b):.3f}" for a, b in sorted(xy))
        dash = ["none", "9 5", "2 3"][i]
        out.append(
            f'<path d="M{98 + i * 243} 69h36" stroke="{color}" stroke-width="3" stroke-dasharray="{dash}"/><text x="{142 + i * 243}" y="74">{name}</text><polyline fill="none" points="{points}" stroke="{color}" stroke-width="2.5" stroke-dasharray="{dash}"/>'
        )
        for x, y in xy:
            out.append(f'<circle cx="{X(x)}" cy="{Y(y)}" r="3" fill="{color}"/>')
    return "".join(out) + "</g></svg>"


def audit_distance():
    with (
        (ROOT / "fields.csv").open() as source,
        (ROOT / "floor.csv").open("w") as stream,
        np.load(ROOT / "stress.npz") as tab,
    ):
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["key", "floor", "minimum", "below_floor", "samples"])
        for row in csv.DictReader(source):
            key = row["key"]
            # Use only the common lower clearance, with a small allowance
            # for the whole-facet tolerance in the mesh certificate.
            floor = float(pec_floor(float(row["h"]) - 1.0e-9))
            samples = tab[key][:, 4]
            out.writerow(
                [key, floor, samples.min(), int((samples < floor).sum()), len(samples)]
            )


def main():
    audit_distance()
    opt = read("optimum", "h a best offset outer gain")
    vol = read("volume", "kind h mean negative")
    pressure = read(
        "profiles", "h a delta mean positive negative radial_mean tangent_mean ray"
    )
    materials = read("thermal", "nm T model a total induced")
    with np.load(ROOT / "curves.npz") as tab:
        curves = {}
        for name in tab.files:
            if "-fixed-" in name and not name.endswith(("-axis", "-radial")):
                u, v = tab[name].T
                # Preserve the exact weighted steps in curves.npz. Plot a log threshold grid.
                z = np.geomspace(0.01, 1.0e6, 321)
                i = np.argsort(u)
                y = np.r_[0, np.cumsum(v[i])][np.searchsorted(u[i], -z)]
                curves[name] = y.round(10).tolist()
    a = figure(
        "Inner radius selected by the target mean",
        "Minimum clearance h / L",
        "Radius a / L",
        {
            "Best found": [(x["h"], x["a"]) for x in opt],
            "Uniform offset": [(x["h"], 0.75 - x["h"]) for x in opt],
        },
        (0.05, 0.35),
        (0, 0.7),
        np.arange(0.05, 0.36, 0.05),
        np.arange(0, 0.71, 0.1),
    )
    b = figure(
        "Fixed walls as the observation region expands",
        "Excluded distance δ / L",
        "δ² J₂  (normalized)",
        {
            label: [
                (x["h"], x["negative"] * x["h"] ** 2) for x in vol if x["kind"] == k
            ]
            for label, k in [
                ("Cube, side 1", "cube-fixed"),
                ("Sphere, radius 0.5", "ball-fixed"),
            ]
        },
        (0, 0.35),
        (0, 0.012),
        np.arange(0, 0.36, 0.05),
        np.arange(0, 0.013, 0.002),
    )
    for name, svg in [("radius", a), ("exclusion", b)]:
        (ROOT / (name + ".svg")).write_text(svg + "\n")
    data = json.dumps(
        {"opt": opt, "vol": vol, "pr": pressure, "mat": materials, "curves": curves},
        separators=(",", ":"),
        allow_nan=False,
    )
    template = Path(__file__).with_name("gap_view.html").read_text()
    (ROOT / "report.html").write_text(
        template.replace("/*DATA*/", data)
        .replace("<!--RADIUS-->", a)
        .replace("<!--EXCLUSION-->", b)
    )


if __name__ == "__main__":
    main()
