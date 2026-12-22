"""High-order Fourier replay for maps and tests of the derivative expansion."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casimir_search.em.guide_modes import SI, D, derivative, modes
from casimir_search.em.ripple import variation
from casimir_search.em.tunnels import SCALES


def check(pair):
    scale, eps = pair
    Q = 2 * np.pi / ((1 - eps) * scale)
    a = modes(Q, eps, 9, 66, 33)
    c = np.bincount(abs(np.arange(-9, 10)), a) * SI * (100 * (1 - eps) / D) ** 4
    x = np.linspace(-0.5, 0.5, 16001)
    f = np.cos(2 * np.pi * x[:, None] * np.arange(10)) @ c
    neg = np.trapezoid(np.maximum(0, -f), x) * scale * D
    return dict(
        scale=scale,
        eps=eps,
        ratio=1 + c[0] * scale * D / neg,
        negative=neg,
        center=sum(c),
        **{f"h{i}": v for i, v in enumerate(c)},
    )


def expansion(pair):
    Q, n = pair
    mean, linear, h2 = variation(Q, n, 24)
    return {
        "Q": Q,
        "n": n,
        "first": -derivative(Q, 120, 31) / Q**2,
        "linear": -linear / Q**2,
        "mean": mean / Q**2,
        "second": h2 / Q**2,
        "curvature": (mean + h2) / (3 * Q**2),
        "gradient": (mean - h2) / Q**2,
    }


def run(root):
    with (root.parent / "tunnel-weak-01" / "weak.csv").open() as f:
        rows = list(csv.DictReader(f))
    jobs = [(s, e) for s in SCALES for e in (0.002, 0.02, 0.08)]
    for target in ("1", "10", "30", "50"):
        r = min(
            [r for r in rows if r["target"] == target], key=lambda r: float(r["ratio"])
        )
        jobs.append((float(r["scale"]), float(r["eps"])))
    with ProcessPoolExecutor(8) as pool:
        for name, work, cases in [
            ("harmonics", check, jobs),
            (
                "expansion",
                expansion,
                [(2.0 ** (-k), n) for k in range(9) for n in (170, 240)],
            ),
        ]:
            with (root / (name + ".csv")).open("x") as f:
                for i, row in enumerate(pool.map(work, cases)):
                    if i == 0:
                        w = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                        w.writeheader()
                    w.writerow(row)
                    print(name, i, row)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
