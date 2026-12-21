"""Extract portable comparison tables from a completed two-family pilot."""

import argparse
import csv
import math
from pathlib import Path

from casimir_search.tables import COLS, KEYS
from casimir_search.validation import GRIDS, HEAD

ROOT = Path(__file__).resolve().parents[3]
FAMILIES = ("sector", "paired")
CASES = ("spheres", "ellipsoids", "candidate")


def read_table(path, header):
    with path.open(newline="") as stream:
        table = csv.DictReader(stream)
        if table.fieldnames != header:
            raise ValueError(f"Unexpected columns in {path.name}")
        rows = list(table)
    for row in rows:
        if not all(math.isfinite(float(row[k])) for k in header[1:]):
            raise ValueError(f"Nonfinite result in {path.name}")
    return rows


def extract(folder, worker):
    """Check the selected candidate, all four validation grids and both controls."""
    family = FAMILIES[worker]
    search = read_table(folder / f"search{worker}.csv", COLS)
    if (
        sum(r["stage"] == "sobol" for r in search) != 256
        or sum(r["stage"] == "evolution" for r in search) != 288
    ):
        raise ValueError(f"Incomplete or different search budget for {family}")
    best = min(search, key=lambda row: float(row["minimal"]))
    check = folder / f"recheck{worker}"
    with (check / "candidate.csv").open(newline="") as stream:
        table = csv.reader(stream)
        next(table)
        values = [float(cell) for row in table for cell in row]
    if values != [float(best[key]) for key in KEYS]:
        raise ValueError(f"Candidate does not match the minimum for {family}")
    checks = read_table(check / "checks.csv", HEAD)
    grids = [(r["design"], *(float(r[k]) for k in HEAD[1:10])) for r in checks]
    if grids != [(name, *spec) for spec in GRIDS[:4] for name in CASES]:
        raise ValueError(f"Missing or unexpected validation rows for {family}")
    return [family, len(search), *[best[k] for k in COLS]], [
        [family, *[r[k] for k in HEAD]] for r in checks
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    args = parser.parse_args()
    if Path(args.run_id).name != args.run_id or args.run_id in ("", ".", ".."):
        parser.error("Expected one run directory name")
    source = ROOT / "runs/shapes_3d" / args.run_id
    dest = ROOT / "results/shapes_3d" / args.run_id
    pairs = [extract(source, i) for i in range(len(FAMILIES))]
    dest.mkdir(parents=True, exist_ok=False)
    with (
        (dest / "winners.csv").open("x", newline="") as winners,
        (dest / "checks.csv").open("x", newline="") as checks,
    ):
        selected = csv.writer(winners, lineterminator="\n")
        validation = csv.writer(checks, lineterminator="\n")
        selected.writerow(["family", "evaluations", *COLS])
        validation.writerow(["family", *HEAD])
        for winner, rows in pairs:
            selected.writerow(winner)
            validation.writerows(rows)


if __name__ == "__main__":
    main()
