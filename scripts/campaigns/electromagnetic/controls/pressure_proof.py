"""Arb validation of the radial stress at both ends of a hollow target."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import factorial
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

LIMIT = 96
MODES = 88
RADII = (400, 399, 350, 300, 200)
BITS = 112


@lru_cache(None)
def polynomial(l, bits):
    # e_l(x) = exp(-x) (2l-1)!! P(x) / x^l.
    f = factorial
    return acb_poly(
        [
            arb(2**j * f(2 * l - j) * f(l)) / (f(l - j) * f(j) * f(2 * l))
            for j in range(l + 1)
        ]
    )


def waves(l, z):
    # Remove powers and double factorials before forming determinants.
    v = z * z / 4
    s = v.hypgeom_0f1(l + 1.5)
    d = (l + 1) * s + 4 * v / (2 * l + 3) * v.hypgeom_0f1(l + 2.5)
    k = (-z).exp()
    e = k * polynomial(l, ctx.prec)(z)
    f = l * e + 4 * v / (2 * l - 1) * k * polynomial(l - 1, ctx.prec)(z)
    return s, d, e, f


def integrand(l, r, R, a, kind):
    """8 pi² r⁴ times radial pressure, increment, derivative or cubic coefficient."""
    b, p, m, n = R / r, a / r, l * (l + 1), 2 * l + 1
    outer = b ** (-n)
    inner = p**n

    def value(x, analytic):
        # Entire numerator and denominator. Complex balls including poles return nonfinite.
        s, d, e, f = waves(l, x)
        S, D, E, F = waves(l, b * x)
        u, v = outer * E / S, -outer * F / D
        h = m + x * x
        if kind == "center":
            return -(u + v) * (d * d - h * s * s)

        def stress(y):
            return (f + y * d) ** 2 - h * (e - y * s) ** 2

        if kind == "cubic":
            return (2 * stress(v) - stress(u)) / r**3
        z = p * x
        sa, da, ea, fa = waves(l, z)
        A = ea - inner * sa * u
        B = fa + inner * da * v
        if kind == "increment":
            return inner * (da * stress(v) / B - sa * stress(u) / A)
        if kind == "slope":
            return inner * n / a * ((m + z * z) * stress(v) / B**2 - stress(u) / A**2)
        raise ValueError(kind)

    return value


def geometry():
    c = arb(3) / 4
    V = arb(27) / 1000
    d = (c**3 + 3 * V / (4 * arb.pi())).root(3)
    return c, d, d + arb(7) / 20, V


def term(args):
    ctx.prec = BITS
    kind, i, l = args
    c, d, R, V = geometry()
    vals = []
    for r in (c, d):
        f = integrand(l, r, R, arb(i) / 1000, kind)
        y = acb.integral(
            f, 0, LIMIT, abs_tol=arb(2) ** -64, rel_tol=arb(2) ** -64, eval_limit=250000
        )
        if not y.is_finite() or not y.imag.contains(0):
            raise ArithmeticError(args)
        vals.append(y.real / r)
    return ((vals[1] - vals[0]) / (2 * arb.pi() * V)).str(28)


def tails():
    # Bound one mean (outer alone, increment alone, derivative or C3).
    q = arb(69) / 100
    L = MODES + 1
    k = arb(9) / 10

    def far(x, y):
        return (-k * x).exp() * (y**3 / k + 3 * y**2 / k**2 + 6 * y / k**3 + 6 / k**4)

    finite = MODES * far(LIMIT, LIMIT + MODES + 1)
    # Split high modes at x=l+1. Both majorants shrink by >2 per mode.
    t = L + 1
    high = 2 * (t * (2 * t) ** 3 * q ** (2 * L + 1) + far(t, 2 * t))
    return 2048 * (finite + high) * 2 / (2 * arb.pi() * geometry()[3] * geometry()[0])


def plan():
    for kind, i in [("center", 0), ("slope", 400), ("cubic", 0)] + [
        ("increment", i) for i in RADII
    ]:
        for l in range(1, 2 if kind == "cubic" else MODES + 1):
            yield kind, i, l


def summarize(terms):
    if set(terms) != set(plan()):
        raise ArithmeticError("Incomplete mode ledger")
    c, d, R, _V = geometry()
    if not (
        4 * arb.pi() * (R * R + arb("0.4") ** 2) < 18
        and d / R < arb(".69")
        and R / d > arb("1.45")
        and R / c < arb("1.5")
    ):
        raise ArithmeticError("Tail domain")
    data = {}
    for (kind, i, l), val in terms.items():
        data[kind, i] = data.get((kind, i), 0) + arb(val)
    err = arb(0, tails())
    out = {
        "outer": data["center", 0] + err,
        "dU_da": data["slope", 400] + err,
        "C3": data["cubic", 0] + err,
    }
    for i in RADII:
        out[f"U{i}"] = out["outer"] + data["increment", i] + err
    for i in (*RADII[1:], 0):
        out[f"gain{i}"] = 100 * (
            (out[f"U{i}"] if i else out["outer"]) / out["U400"] - 1
        )
    if not (out["dU_da"] > 0 and out["C3"] > 0 and out["gain0"] > 20):
        raise ArithmeticError("Unresolved")
    for x in out.values():
        if not x.is_finite() or not x.rad() < arb("1e-10"):
            raise ArithmeticError(x)
    return out


if __name__ == "__main__":
    ctx.prec = BITS
    root = Path(sys.argv[1])
    jobs = list(plan())
    terms = {}
    with ProcessPoolExecutor(8) as pool, (root / "pressure.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["part", "a_milli", "l", "ball"])
        for task, value in zip(jobs, pool.map(term, jobs), strict=True):
            terms[task] = value
            writer.writerow([*task, value])
            if len(terms) % 20 == 0:
                print(len(terms), len(jobs), flush=True)
                stream.flush()
    with (root / "certified.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["observable", "ball"])
        for k, y in summarize(terms).items():
            print(k, y, flush=True)
            writer.writerow([k, y.str(25)])
