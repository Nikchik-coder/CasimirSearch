"""CSV schema for six-body scalar searches."""

import csv

import numpy as np

from .ellipsoids import ORDER
from .optimization import Trial

KEYS = [f"b{i}_{k}" for i in range(6) for k in ORDER]
METRICS = ("minimal", "conformal")
COLS = ["stage", *METRICS, *KEYS]


def load_design(path, metric="minimal"):
    from contextlib import nullcontext

    with nullcontext(path) if hasattr(path, "read") else open(path, newline="") as fp:
        row = min(csv.DictReader(fp), key=lambda r: float(r[metric]))
    return np.array([float(row[k]) for k in KEYS]).reshape(6, 5)


class SearchTable:
    def __init__(self, stream):
        self.writer = csv.writer(stream, lineterminator="\n")
        self.writer.writerow(COLS)

    def __call__(self, trial: Trial):
        self.writer.writerow(
            [trial.stage, *(trial.scores[k] for k in METRICS), *trial.design.ravel()]
        )


def write_validation(writer, dest, result):
    label = result.row[0]
    for suffix, data, header in [
        ("axis", result.axis_profile, "z,minimal,conformal"),
        ("volume", result.volume_profile, "x,y,z,weight,minimal,conformal"),
    ]:
        if data is not None:
            np.savetxt(
                dest / f"{label}_{suffix}.csv",
                data,
                delimiter=",",
                header=header,
                comments="",
            )
    writer.writerow(result.row)
