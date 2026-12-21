"""Inclusion-exclusion of all body subsets at one fixed target and quadrature."""

import argparse
import csv
from pathlib import Path

import numpy as np

from casimir_search.field3d import cylinder, geometry, stress


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", type=Path, default=Path("aligned/ellipsoids.csv"))
    parser.add_argument("--dir", type=Path, required=True)
    parser.add_argument("--n", type=int, nargs="+", default=[40, 72])
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()
    args.dir.mkdir(exist_ok=False)
    c, A = geometry(np.loadtxt(args.design, delimiter=",", skiprows=1))
    p, w = cylinder(2, 12, 5)
    with (
        (args.dir / "subsets.csv").open("x", newline="", buffering=1) as f,
        (args.dir / "orders.csv").open("x", newline="", buffering=1) as summary,
    ):
        raw = csv.writer(f)
        table = csv.writer(summary)
        raw.writerow(
            [
                "n",
                "mask",
                "size",
                "minimal",
                "conformal",
                "minimal_irreducible",
                "conformal_irreducible",
            ]
        )
        table.writerow(
            [
                "n",
                "size",
                "minimal_sum",
                "conformal_sum",
                "minimal_cumulative",
                "conformal_cumulative",
            ]
        )
        for n in args.n:
            terms = {}
            sums = np.zeros((6, 2))
            for mask in range(1, 64):
                group = (mask >> np.arange(6)) & 1 == 1
                val = w @ stress(
                    (c[group], A[group]),
                    p,
                    n=n,
                    nf=20,
                    eta=0.65,
                    gpu=args.gpu,
                    improved=True,
                )
                correction = sum(
                    (v for code, v in terms.items() if code & mask == code),
                    start=np.zeros(2),
                )
                terms[mask] = val - correction
                size = mask.bit_count()
                sums[size - 1] += terms[mask]
                raw.writerow([n, mask, size, *val, *terms[mask]])
            cum = sums.cumsum(axis=0)
            np.testing.assert_allclose(cum[-1], val, atol=1.0e-14)
            for i, (term, total) in enumerate(zip(sums, cum)):
                table.writerow([n, i + 1, *term, *total])
                print(n, i + 1, term, total, flush=True)


if __name__ == "__main__":
    main()
