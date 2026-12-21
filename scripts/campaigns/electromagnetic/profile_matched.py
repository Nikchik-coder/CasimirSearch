"""Re-estimate negative lengths between stored midpoints without another field solve."""

import argparse
import re
from dataclasses import asdict

import matched
import numpy as np
from pack_panels import collect
from phase2 import ROOT, write_rows
from scipy.interpolate import PchipInterpolator

from casimir_search.em.metrics import column_fractions


def lengths(z, u, width):
    # Extrapolate the last sample's sign over the end half-cells only.
    h = width / 2
    extended = np.r_[-h, z, h]
    estimate = column_fractions(extended, np.vstack((u[0], u, u[-1])))

    def cubic(column):
        curve = PchipInterpolator(z, column, extrapolate=False)
        roots = curve.solve(0, extrapolate=False)
        if not np.isfinite(roots).all():
            raise ValueError("Flat zero interval in column")
        split = np.r_[z[0], roots, z[-1]]
        total = np.diff(split) @ (curve((split[1:] + split[:-1]) / 2) < 0)
        if column[0] < 0:
            total += z[0] + h
        if column[-1] < 0:
            total += h - z[-1]
        return total / width

    return {**asdict(estimate), "pchip": np.mean([cubic(col) for col in u.T])}


def summaries(fields):
    for t in matched.cases():
        u = fields[t].reshape(t.grid, -1)
        z = t.target.points[:: t.grid**2, 2]
        np.testing.assert_allclose(u, u[::-1], atol=2e-11, rtol=2e-10)
        yield {
            **asdict(t),
            "midpoint": (u < 0).mean(),
            "outer_negative": (u[-1] < 0).mean(),
            "outer_min": u[-1].min(),
            "outer_max": u[-1].max(),
            "penultimate_min": u[-2].min(),
            "penultimate_max": u[-2].max(),
            **lengths(z, u, t.target.extent),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a simple run ID")
    _, fields = collect(ROOT / "runs/electromagnetic" / args.run_id)
    rows = list(summaries(fields))
    write_rows(
        ROOT / "results/electromagnetic" / args.run_id / "matched_signs.csv", rows
    )


if __name__ == "__main__":
    main()
