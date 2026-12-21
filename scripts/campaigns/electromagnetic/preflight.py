"""Estimate two-device search work from measurements, without running a search."""

import argparse
import csv
from pathlib import Path

from phase2 import write_rows

from casimir_search.em.ranking import OBJECTIVES

BUDGET = {"sobol": 4096, "de": 10000, "cma": 2000}


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def estimate(timings, rankings, extended):
    """Balanced throughput with equal split and synchronization between stages."""
    extra = {(r["objective"], int(r["cells"])): r for r in extended}
    rates = {(int(t["cells"]), t["worker"]): float(t["mean_s"]) for t in timings}

    def seconds(n, count):
        return max(
            (count // 2) * rates[n, "gpu0"], (count - count // 2) * rates[n, "gpu1"]
        )

    for objective in OBJECTIVES:
        rows = [
            r for r in rankings if r["objective"] == objective and int(r["cells"]) <= 32
        ]
        if len(rows) != 4:
            raise ValueError("Missing screening comparisons")
        for r in rows:
            n = int(r["cells"])
            stage = {key + "_s": seconds(n, count) for key, count in BUDGET.items()}
            verify = seconds(48, 50) + seconds(56, 50)
            added = extra.get((objective, n))
            primary_ok = r["pass"] == "True" and r["screen_winner"] == r["fine_winner"]
            extended_ok = (
                added is not None
                and added["pass"] == "True"
                and added["screen_winner"] == added["fine_winner"]
            )
            yield {
                "objective": objective,
                "cells": n,
                "primary_pass": primary_ok,
                "extended_pass": extended_ok if added else "",
                "screen_pass": primary_ok and extended_ok,
                **stage,
                "verify_50_s": verify,
                "projected_hours": (sum(stage.values()) + verify) / 3600,
                "independent_5_s": "",
            }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    folder = parser.parse_args().archive
    write_rows(
        folder / "costs.csv",
        estimate(
            read(folder / "timings.csv"),
            read(folder / "rankings.csv"),
            read(folder / "holdout.csv"),
        ),
    )
