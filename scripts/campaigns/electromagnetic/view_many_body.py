"""Generate the self-contained mechanism and scaling explorer from portable data."""

import json
from pathlib import Path

from phase6_analysis import groups, read


def series(folder, level):
    panels = groups(folder)
    terms = {
        int(t["mask"]): float(t["mean"])
        for t in read(folder, "subsets.csv")
        if t["level"] == level
    }
    return [[0.0, 0.0]] + [
        [float(panels[f"mask-{i:02}"][level]["mean"]), terms[i]] for i in range(1, 64)
    ]


def data(root):
    count = groups(root / "scaling")
    axes = (2, 3, 4, 5, 6, 8, 12, 16, 20, 32)
    gaps = (0.3, 0.2, 0.1, 0.075, 0.05, 0.025, 0.01)
    surface = groups(root)
    volume = groups(root / "volume")
    return {
        "masks": {
            "Surface · 50": series(root, "mesh50"),
            "Surface · graded": series(root, "rim"),
            "Volume · graded": series(root / "orders", "graded18"),
        },
        "numbers": [
            [n, *[float(count[f"nested-{n}-{g}"]["high"]["mean"]) for g in (0.1, 1.0)]]
            for n in axes
        ],
        "gaps": [
            [
                g,
                float(surface[f"gap-{g}"]["edge52"]["mean"]),
                float(volume[f"gap-{g}"]["graded18"]["mean"]),
            ]
            for g in gaps
        ],
        "targets": read(root, "targets.csv"),
    }


def render(root):
    template = Path(__file__).with_name("many_body.html").read_text()
    return template.replace(
        "__DATA__", json.dumps(data(root), allow_nan=False, separators=(",", ":"))
    )


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[3] / "results/electromagnetic/mechanism-01"
    (root / "report.html").write_text(render(root))
