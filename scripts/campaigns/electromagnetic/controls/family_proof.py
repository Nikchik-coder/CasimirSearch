"""One-sided derivative bound for every 0 < p <= .55 and q >= 1.45."""

import csv
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import arb, arb_poly, ctx
from pressure_proof import polynomial

MODES = 32
BINS = 55
LIMIT = 96


def mode(l):
    ctx.prec = 96
    q = arb(145) / 100
    n, m = 2 * l + 1, l * (l + 1)

    def poly(k):
        return arb_poly([c.real for c in polynomial(k, ctx.prec).coeffs()])

    P = poly(l)
    X = arb_poly([0, 1])
    Q = l * P + X * X * poly(l - 1) * (arb(1) / (2 * l - 1))
    # Differences are formed as polynomials before interval evaluation.
    H = (m - X * X) * P * P + Q * Q
    J = (m + X * X) * P * P - Q * Q

    def t(z):
        f = z * z / 4
        return (
            l
            + 1
            + 4
            * f
            / (2 * l + 3)
            * f.hypgeom_0f1(l + arb(5) / 2)
            / f.hypgeom_0f1(l + arb(3) / 2)
        )

    def u(z):
        return Q(z) / P(z)

    def E(z):
        return (-z).exp() * P(z)

    ps = [arb(i) / 100 for i in range(BINS + 1)]
    powers = [v ** (n - 3) for v in ps] if n > 3 else [arb(1)] * len(ps)
    fractions = [v**n for v in ps]
    sums = [arb(0) for _ in ps[1:]]
    for start, stop, steps in [
        (0, 6, 96),
        (6, 12, 48),
        (12, 24, 12),
        (24, 48, 3),
        (48, LIMIT, 1),
    ]:
        for i in range(start * steps, stop * steps):
            lo, hi = arb(i) / steps, arb(i + 1) / steps
            x = lo.union(hi)
            tl, th = t(lo), t(hi)
            ul, uh = u(lo), u(hi)
            H0 = H(x) / P(x) ** 2
            A = th * uh - m + hi**2
            B = th**2 + m - lo**2
            b = (E(q * lo) / E(lo)) ** 2 * (t(q * lo) + u(q * lo)) / (q**n * (tl + ul))
            y = b * u(q * hi) / t(q * lo)
            top = 2 * A * b + B * b * b
            base = n * (E(hi).union(E(lo))) ** 2
            for j, (pl, ph) in enumerate(itertools.pairwise(ps)):
                z = b * fractions[j + 1]
                v = (pl * lo).union(ph * hi)
                den = (1 / Q(pl * lo) ** 2).union(1 / Q(ph * hi) ** 2)
                g = J(v) * den
                # (m+v²)/u_v²=1+g. Discard the positive quadratic in H_N.
                loss = (top + H0 * (2 * z - z * z)) / (1 - z) ** 2 + 2 * A * y * (
                    1 + g
                ) / (1 - 3 * z) ** 2
                W = (
                    base
                    * powers[j].union(powers[j + 1])
                    * (1 / E(pl * lo) ** 2).union(1 / E(ph * hi) ** 2)
                )
                sums[j] += W * (H0 * g - loss) / steps
    return [s.lower().str(22) for s in sums]


def tail():
    # Bound |J_l| by 256 M^3 min(p^(2l-2),p^-3 exp(-.9 x)).
    # For l>=2 interpolate with weight .4 on the exponential.
    k = arb(36) / 100

    def far(x, y):
        return (-k * x).exp() * (y**3 / k + 3 * y**2 / k**2 + 6 * y / k**3 + 6 / k**4)

    t = MODES + 1
    split = 3 * t
    high = 2 * (
        split * (4 * t + 1) ** 3 * arb(".55") ** (2 * t - 2) + far(split, 4 * t + 1)
    )
    low = MODES * far(LIMIT, LIMIT + MODES + 1)
    dipole = 2 * (LIMIT + 2) ** 5 * arb("-86.4").exp()
    return 256 * (high + low + dipole)


if __name__ == "__main__":
    ctx.prec = 96
    with (
        ProcessPoolExecutor(8) as pool,
        (Path(sys.argv[1]) / "family.csv").open("x") as f,
    ):
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["l", *[f"bin{i}" for i in range(BINS)]])
        totals = [arb(0) for _ in range(BINS)]
        for l, row in enumerate(pool.map(mode, range(1, MODES + 1)), 1):
            out.writerow([l, *row])
            f.flush()
            totals = [a + arb(b) for a, b in zip(totals, row, strict=True)]
            print(l, min(float(t) for t in totals), flush=True)
        print("tail", tail())
        for j, t in enumerate(totals):
            if not t > tail():
                raise ArithmeticError(j, t)
