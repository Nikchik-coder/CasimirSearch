"""Generate an offline ranking explorer using only audited tables and analytic surfaces."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from deform import DESIGNS
from spot import depth_profiles


def read(folder, name):
    with (folder / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def model(folder):
    cases = {**DESIGNS, **depth_profiles()}
    axis = np.linspace(0, 1, 17)
    sheets = {
        name: [
            {"w": round(s.width, 8), "h": s.profile.evaluate(axis).round(7).tolist()}
            for s in pair
        ]
        for name, pair in cases.items()
    }
    ranked = [
        r
        for r in read(folder, "runs")
        if r["worker"] != "cpu" and r["stage"] != "check"
    ]
    ranked.extend(
        r for r in read(folder, "sensitivity") if r["label"].startswith("depth")
    )
    ranked.extend(read(folder, "depth_check"))
    data = {name: {} for name in cases}
    for r in ranked:
        data[r["name"]][r["cells"]] = [
            float(r[k]) for k in ("mean", "negative_magnitude", "min_mean_null")
        ]
    return {"series": data, "sheets": sheets, "original": list(DESIGNS)}


def render(folder):
    source = Path(__file__).with_name("deform_view.html").read_text()
    encoded = json.dumps(model(folder), separators=(",", ":"), allow_nan=False)
    (folder / "report.html").write_text(source.replace("__DATA__", encoded))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    render(parser.parse_args().archive)
