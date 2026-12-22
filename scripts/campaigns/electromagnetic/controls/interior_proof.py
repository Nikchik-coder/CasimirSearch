"""Certify a feasible hollow layer whose optimal inner radius is interior."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb, arb, ctx
from pressure_proof import geometry, integrand

LIMIT = 160
MODES = 148
CASES = (
    ("center", 0),
    ("increment", 490),
    ("increment", 550),
    ("slope", 480),
    ("slope", 495),
)


def tail():
    k = arb(1) / 2
    q = arb(4) / 5

    def far(x, y):
        return (-k * x).exp() * (y**3 / k + 3 * y**2 / k**2 + 6 * y / k**3 + 6 / k**4)

    l = MODES + 1
    t = l + 1
    # Ratio between successive upper bounds below .7, sum by four first terms.
    high = 4 * (t * (2 * t) ** 3 * q ** (2 * l + 1) + far(t, 2 * t))
    finite = MODES * far(LIMIT, LIMIT + MODES + 1)
    c, _, _, V = geometry()
    return 8192 * (finite + high) / (arb.pi() * V * c)


def term(task):
    ctx.prec = 112
    kind, a, l = task
    c, d, _, V = geometry()
    R = d + arb(1) / 5
    vals = []
    for r in c, d:
        y = acb.integral(
            integrand(l, r, R, arb(a) / 1000, kind),
            0,
            LIMIT,
            abs_tol=arb(2) ** -59,
            rel_tol=arb(2) ** -59,
            eval_limit=250000,
        )
        if not y.is_finite() or not y.imag.contains(0):
            raise ArithmeticError(task)
        vals.append(y.real / r)
    return ((vals[1] - vals[0]) / (2 * arb.pi() * V)).str(26)


def summarize(rows):
    c, d, _, _V = geometry()
    R = d + arb(1) / 5
    a = arb(11) / 20
    if not (
        a / c < arb(".74")
        and d / R < arb(".8")
        and R / d > arb("1.25")
        and 3 * (a / R) ** 3 < arb(".58")
        and 4 * arb.pi() * (a * a + R * R) < 18
    ):
        raise ValueError("outside tail proof")
    if set(rows) != {(k, i, l) for k, i in CASES for l in range(1, MODES + 1)}:
        raise ValueError("missing term")
    vals = [
        sum(arb(rows[k, i, l]) for l in range(1, MODES + 1)) + arb(0, tail())
        for k, i in CASES
    ]
    u, v, w, left, right = vals
    if not (v < 0 and v < w and left < 0 and right > 0):
        raise ArithmeticError(vals)
    return {
        "removed": u,
        "U490": u + v,
        "U550": u + w,
        "delta_remove": v,
        "delta_offset": v - w,
        "gain_offset": 100 * (v - w) / (u + w),
        "gain_removed": 100 * v / u,
        "slope480": left,
        "slope495": right,
        "tail": tail(),
    }


if __name__ == "__main__":
    ctx.prec = 112
    dest = Path(sys.argv[1])
    tasks = [(k, i, l) for k, i in CASES for l in range(1, MODES + 1)]
    with ProcessPoolExecutor(8) as pool, (dest / "terms.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["kind", "milli", "mode", "ball"])
        rows = {}
        for job, value in zip(tasks, pool.map(term, tasks), strict=True):
            rows[job] = value
            writer.writerow([*job, value])
            if len(rows) % 20 == 0:
                print(len(rows), len(tasks), flush=True)
                stream.flush()
    with (dest / "interior.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["key", "ball"])
        for key, value in summarize(rows).items():
            print(key, value)
            writer.writerow([key, value.str(24)])
