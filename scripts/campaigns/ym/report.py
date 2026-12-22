"""Embed measured points, never interpolate a negative interval."""

import argparse
import csv
import json
from pathlib import Path


def data(root, name, keys):
    with (root / (name + ".csv")).open() as stream:
        return [
            {
                k: v
                if k in {"tag", "name", "multiplier", "sector"}
                else float(f"{float(v):.9g}")
                for k, v in row.items()
                if k in keys.split()
            }
            for row in csv.DictReader(stream)
            if row.get("block", "32") == "32"
        ]


def render(root):
    template = Path(__file__).with_name("view.html").read_text()
    table = {
        "flux": data(
            root,
            "flux",
            "name stout R T t tag rho rho_se pz pz_se Nz Nz_se Nr Nr_se W W_se a_fm n denominator clear",
        ),
        "mirrors": data(root, "mirrors", "name sector multiplier D D_fm a3 a3_se"),
        "sections": data(
            root,
            "transverse",
            "name stout t R T core core_se outer outer_se total total_se",
        ),
        "walls": data(root, "boundaries", "name sector D t z rho rho_se Nz Nz_se"),
    }
    text = json.dumps(table, separators=(",", ":"), allow_nan=False).replace(
        "<", r"\u003c"
    )
    (root / "report.html").write_text(template.replace("__PILOT__", text))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    render(parser.parse_args().archive)
