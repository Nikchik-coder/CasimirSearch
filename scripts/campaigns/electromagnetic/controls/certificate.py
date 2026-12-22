"""Directed integer interval check for nested PEC spheres. No FP in the proof."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import factorial
from typing import NamedTuple

B = 1 << 96


class Interval(NamedTuple):
    lo: int
    hi: int

    def __add__(self, x):
        if isinstance(x, int):
            return Interval(self.lo + B * x, self.hi + B * x)
        return Interval(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if isinstance(x, int):
            return Interval(self.lo * x, self.hi * x) if x >= 0 else (-self) * (-x)
        if self.lo >= 0 and x.lo >= 0:
            return Interval(self.lo * x.lo // B, -(-self.hi * x.hi // B))
        z = [a * b for a in self for b in x]
        return Interval(min(z) // B, -(-max(z) // B))

    __rmul__ = __mul__

    def __truediv__(self, x):
        if isinstance(x, int) and x > 0:
            return Interval(self.lo // x, -(-self.hi // x))
        if x.lo <= 0:
            raise ArithmeticError("nonpositive denominator")
        return Interval(
            self.lo * B // (x.hi if self.lo >= 0 else x.lo),
            -(-self.hi * B // (x.lo if self.hi >= 0 else x.hi)),
        )

    def __pow__(self, n):
        if n < 0:
            raise ValueError(n)
        if n == 0:
            return ONE
        z = self
        for _ in range(n - 1):
            z = z * self
        return z


ONE = Interval(B, B)


def decay(z):
    """exp(-z), using a positive series on [0,1] and inversion."""
    if z.lo < 0 or z.hi > 128 * B:
        raise ArithmeticError("exp range")
    y = z / 128
    t = ONE
    for j in range(24, 0, -1):
        t = 1 + t * y / j
    t = ONE / (t + Interval(0, -(-2 * B // factorial(25))))
    for _ in range(7):
        t = t * t
    return t


def slopes(l, z):
    """t=x s'/s, u=-x e'/e, increasing. Bound continued fraction endpointwise."""

    def at(x):
        # t_{l+m} in [l+m+1, l+m+1+x], with fixed-point endpoint x.
        xx = x * x
        t = l + 49 + Interval(0, x.hi)
        for j in range(l + 48, l, -1):
            t = j + xx / (j + t)
        u = x
        for j in range(1, l + 1):
            u = j + xx / (j + u)
        return t, u

    low = at(Interval(z.lo, z.lo))
    high = at(Interval(z.hi, z.hi))
    return [Interval(a.lo, b.hi) for a, b in zip(low, high, strict=True)]


def poly(l, z):
    # e_l = z^-l exp(-z) P_l(z)
    a, b = ONE, 1 + z
    for j in range(2, l + 1):
        a, b = b, (2 * j - 1) * b + z * z * a
    return b


def box(l, x, p, q):
    """Enclose both normalized density difference and radius derivative."""
    t, u = slopes(l, x)
    v = p * x
    h, j = slopes(l, v)
    m, n = slopes(l, q * x)
    a, b, c = poly(l, v), poly(l, x), poly(l, q * x)
    ratio = (c / b) ** 2 * decay(2 * (q - 1) * x) / q ** (2 * l + 1) * (m + n) / (t + u)
    cross = (
        (p / q) ** (2 * l + 1)
        * (c / a) ** 2
        * decay(2 * (q - p) * x)
        * (m + n)
        / (h + j)
    )
    L = l * (l + 1)

    def F(y):
        return (u + y * t) ** 2 + (L - x * x) * (1 - y) ** 2

    D = F(ratio)
    N = F(-ratio * n / m)
    A = 1 - cross
    C = 1 - cross * h * n / (j * m)
    weight = (2 * l + 1) * p ** (2 * l - 2) * (b / a) ** 2 * decay(2 * (1 - p) * x)
    return weight * (N * h / j / C - D / A) / (h + j), weight * (
        N * (L + v * v) / (j * j * C * C) - D / (A * A)
    )


def integrate(args):
    l, lo, hi, parts = args
    p = Interval(lo * B // (8 * parts), hi * B // (8 * parts))
    q = Interval(184 * B // 100, -(-191 * B // 100))
    value = slope = 0
    for start, stop, steps in [(0, 5, 128), (5, 10, 32), (10, 32, 8)]:
        for i in range(start * steps, stop * steps):
            z, d = box(l, Interval(i * B // steps, (i + 1) * B // steps), p, q)
            value += z / steps
            slope += d / steps
    return [l, lo, hi, parts, value.lo, value.hi, slope.lo, slope.hi]


def tails():
    # 256*(l+1+x)^3 times min(p^(2l-2), p^-3 exp(-7x/4)).
    # l>=8, interpolate with exponent 3/4 and round down exponent of p.
    v = Fraction(7, 16)
    integral = 9**3 / v + 3 * 9**2 / v**2 + 6 * 9 / v**3 + 6 / v**4
    high = 256 * integral * Fraction(1, 8**9) * 2
    # l<=7, x>=32, exp(-56)<2^-80 from the first terms of exp(.7).
    assert sum(Fraction(7, 10) ** i / factorial(i) for i in range(6)) > 2
    far = sum(
        256 * (l + 33) ** 3 * Fraction(33 ** (2 * l), 8 ** (2 * l - 2) * 2**80)
        for l in range(1, 8)
    )
    return high + far


def main():
    parts = 4
    if __debug__ is False:
        raise RuntimeError("Run without -O")
    with ProcessPoolExecutor(4) as pool:
        jobs = [(l, i, i + 1, parts) for i in range(parts) for l in range(1, 8)]
        records = list(pool.map(integrate, jobs))
    print("l,bin,end,bins,value_lo,value_hi,derivative_lo,derivative_hi")
    for row in records:
        print(*row, sep=",")
    for i in range(parts):
        for j in (4, 6):
            lower = Fraction(sum(r[j] for r in records if r[1] == i), B) - tails()
            if lower <= 0:
                raise ArithmeticError(f"unresolved {i} {j} {lower}")


if __name__ == "__main__":
    main()
