"""Interior electromagnetic energy density in a closed PEC cube, in hbar*c/L**4.
Compare empty-space subtraction with the restricted sums in CBPF-NF-013/03,
Eq. (4.9), https://cbpfindex.cbpf.br/publication_pdfs/nf01303.2010_06_15_10_22_31.pdf .
For the first quantity keep ALL two-axis reflection images in the target.
For the second, remove j=0 from each reflected family as in that equation.
NumPy + SciPy. Centered target and perfectly sharp, joined walls."""

from functools import lru_cache
from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre, zeta


@lru_cache(None)
def translations():
    # Mellin transform of the Jacobi theta cube split at t=1.
    def f(t):
        theta = 1 + 2 * sum(exp(-pi * k * k * t) for k in range(1, 7))
        return (t + t ** (-1.5)) * (theta**3 - 1)

    return pi * pi * (1.5 + quad(f, 1, 25, epsabs=1.0e-12)[0])


def axis(u, v, cut):
    # Unit cavity coordinates in (0,1). The third coordinate drops out.
    # Sum first over the axial translation j. For radial distance s:
    # D(s) = sum_j (3*j**2-s**2)/(j**2+s**2)**3
    #      = -4*pi**3/s sum_(k>=1) k**2 exp(-2*pi*k*s).
    m = np.arange(-cut, cut)
    s = np.hypot((u + m)[:, None], v + m)
    q = np.exp(-2 * pi * s)
    D = np.sum(-4 * pi**3 / s * q * (1 + q) / (1 - q) ** 3)
    # Dropping j=0 adds sum_{m,n} ((m+u)^2+(n+v)^2)^(-2).
    # Poisson-sum the m index, integrate the zero mode using Hurwitz zeta.
    b = pi / 2 * (zeta(3, v) + zeta(3, 1 - v))
    t = np.abs(v + m)
    h = np.exp(2 * pi * (-t + 1j * u))
    # Sum all nonzero Fourier harmonics in closed form.
    b += pi * np.real(np.sum((h / (1 - h) + 2 * pi * t * h / (1 - h) ** 2) / t**3))
    return np.array([D, D + b])


def mean(a, side, n, cut):
    if not 0 <= side < a:
        raise ValueError("target must be inside")
    x, w = roots_legendre(n)
    # For each of three equivalent axes, the target mean reduces to 2D.
    # Mirror symmetry allows integration on one quadrant about the center.
    p = 0.5 + side * (1 + x) / (4 * a)
    family = sum(
        w[i] * w[j] * axis(u, v, cut) / 4
        for i, u in enumerate(p)
        for j, v in enumerate(p)
    )
    return (-translations() + 3 * family) / (16 * pi**2 * a**4)


def check():
    # Independent algebraic check of the j sum in the centered nearest image.
    s = sqrt(0.5)
    j = np.arange(-30000.0, 30001.0)
    direct = np.sum((3 * j**2 - s**2) / (j**2 + s**2) ** 3)
    q = exp(-2 * pi * s)
    assert abs(direct + 4 * pi**3 / s * q * (1 + q) / (1 - q) ** 3) < 1.0e-10
    # At (1/2,1/2) the j=0 correction is 12*zeta(2)*Catalan.
    catalan = (zeta(2, 0.25) - zeta(2, 0.75)) / 16
    A, B = axis(0.5, 0.5, 9)
    assert abs((B - A) - 12 * zeta(2, 1) * catalan) < 1e-10
    assert abs(translations() - 16.53231595976) < 1.0e-9
    # The complete integral of the restricted sums gives Eq. (4.7).
    assert (
        abs(
            mean(1.0, 0.999999, 20, 7)[1] - (-translations() / (16 * pi * pi) + pi / 16)
        )
        < 2.0e-5
    )


if __name__ == "__main__":
    check()
    print("Z3(2) =", translations())
    print(
        "case,box_side,clearance,area,target_side,quadrature,cut,empty_space_only,eq4_9"
    )
    for label, a in [("clearance", 1.0), ("area", sqrt(18 / 6))]:
        for side in [0.0, 0.30]:
            values = []
            for n, cut in [(4, 3), (7, 5), (10, 8)]:
                result = mean(a, side, n, cut)
                print(
                    label, a, (a - 0.3) / 2, 6 * a * a, side, n, cut, *result, sep=","
                )
                values.append(result)
            assert np.max(np.abs(values[-1] - values[-2])) < 1e-7
