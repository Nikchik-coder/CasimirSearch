"""Build an offline display of the compact determinant and flat response."""

import argparse
import csv
import json
from pathlib import Path


def load(path, fields):
    with path.open() as file:
        return [
            [float(row[key]) for key in fields.split()] for row in csv.DictReader(file)
        ]


def render(directory):
    compact = load(directory / "sweep.csv", "b m tau phase rho nz bath_nz nz_step")
    with (directory / "flat.csv").open() as file:
        flat = list(csv.DictReader(file))
    if len(compact) != 13464 or len(flat) != 84:
        raise ValueError("incomplete campaign")
    template = Path(__file__).with_name("view.html").read_text()
    page = template.replace("__COMPACT__", json.dumps(compact, allow_nan=False))
    page = page.replace(
        "__FLAT__", json.dumps(flat, allow_nan=False).replace("<", "\\u003c")
    )
    (directory / "report.html").write_text(page)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    render(parser.parse_args().archive)
