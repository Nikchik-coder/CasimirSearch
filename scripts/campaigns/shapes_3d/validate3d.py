"""Re-evaluate the pilot and a sphere control. Saves convergence and profile CSVs."""

import argparse
import csv
from pathlib import Path

import numpy as np

from casimir_search.ellipsoids import ORDER, aligned, regular
from casimir_search.tables import load_design, write_validation
from casimir_search.validation import GRIDS, HEAD, refine_height, validate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--paired", action="store_true", help="Use aligned height-tuned controls"
    )
    parser.add_argument("--gpu", action="store_true")
    parser.add_argument("--out", required=True, type=Path, help="new directory")
    parser.add_argument("--search", type=Path, help="also check winner of a search CSV")
    parser.add_argument("--metric", default="minimal", choices=("minimal", "conformal"))
    parser.add_argument(
        "--levels", type=int, choices=range(1, len(GRIDS) + 1), default=4
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    cases = {}
    for label, u, v in [("spheres", 0.0, 0.0), ("ellipsoids", -0.25, 0.18)]:
        h = refine_height(u, v, args.gpu, args.paired)
        print(label, h, flush=True)
        cases[label] = (aligned if args.paired else regular)(h, u, v)
    if args.search:
        cases["candidate"] = load_design(args.search, args.metric)
    for label, d in cases.items():
        np.savetxt(
            args.out / (label + ".csv"),
            d,
            header=",".join(ORDER),
            comments="",
            delimiter=",",
        )
    with (args.out / "checks.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(HEAD)
        for i, spec in enumerate(GRIDS[: args.levels]):
            for label, d in cases.items():
                result = validate(label, d, spec, args.gpu, i == args.levels - 1)
                write_validation(writer, args.out, result)
                print(label, spec[0], np.array(result.row[10:]), flush=True)


if __name__ == "__main__":
    main()
