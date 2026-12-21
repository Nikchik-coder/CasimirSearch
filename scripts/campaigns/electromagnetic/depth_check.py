"""Recheck the eight added depths independently at both screening budgets."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from deform import DESIGNS, Case, run
from phase2 import write_rows
from spot import depth_profiles


def checks():
    return [Case(name, n) for n in (24, 32) for name in depth_profiles()]


def worker_setup():
    DESIGNS.update(depth_profiles())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    folder = parser.parse_args().dest
    folder.mkdir()
    with ProcessPoolExecutor(16, initializer=worker_setup) as pool:
        write_rows(
            folder / "summary.csv", pool.map(partial(run, dest=folder), checks())
        )
