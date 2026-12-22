"""Additional Maxwell checks and an exact causal waveguide impulse control."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from light_pulse import CASES, tube
from light_rays import read, write
from scipy.constants import alpha, c, hbar
from scipy.integrate import quad
from scipy.special import jnp_zeros

from casimir_search.em.optics import INDEX, REDUCED, phase_time, segment_bound
from casimir_search.em.pulse import TIME_FS, guide_tail, transmission


def spectral(job):
    (name, L), i = job
    pts = tube(name, L, 6.5)
    q = 2.4 + i * 0.075
    T, recip, residual = transmission(pts, [-L / 2 - 60, L / 2 + 60], q, 3, 80)
    return {
        "name": name,
        "L": L,
        "level": 3,
        "i": i,
        "q": q,
        "real": T.real,
        "imag": T.imag,
        "reciprocity": recip,
        "residual": residual,
        "panels": len(pts),
    }


def controls(root):
    # Straight infinite guide, one TE11 mode. Time in femtoseconds.
    a = 320 / 100 * TIME_FS
    b = jnp_zeros(1, 1)[0] / (0.4 * TIME_FS)
    for s in (1, 2, 4):
        lap = quad(
            lambda u, s=s: np.exp(-s * u) * guide_tail(u, a, b),
            a,
            65,
            limit=350,
            epsabs=1e-13,
            epsrel=0,
        )[0]
        measured = lap + np.exp(-a * s)
        exact = np.exp(-a * np.hypot(s, b))
        print("impulse", s, measured, exact)
        assert abs(measured - exact) < 1e-12
    t = a + np.linspace(-0.75, 4, 951)
    tail = guide_tail(t, a, b)
    write(
        root,
        "front",
        [
            {"t_fs": v, "tail_per_fs": y, "delta_time_fs": a}
            for v, y in zip(t, tail, strict=True)
        ],
    )
    for gap in (40, 100, 1000):
        N = -(np.pi**2) * hbar * c / (180 * (gap * 1e-9) ** 4)
        analytic = -11 * np.pi**2 / 8100 * alpha**2 * (REDUCED / (gap * 1e-9)) ** 4
        np.testing.assert_allclose(INDEX * N, analytic, rtol=2e-15, atol=0)
        print("parallel plates", gap, N, analytic)
    print("index", INDEX, "universal", 0.88 * INDEX * hbar / (40e-9) ** 3)
    print(
        "floor",
        [
            (
                r["scale"],
                phase_time(r["negative"]),
                phase_time(r["positive"] - r["negative"]),
            )
            for r in sorted(
                [r for r in read("weak") if r["target"] == 10],
                key=lambda r: r["positive"] - r["negative"],
            )[:2]
        ],
    )
    write(
        root,
        "limits",
        [
            {"length_nm": w, "bound_s": segment_bound(w, 40)}
            for w in np.geomspace(0.1, 1e9, 201)
        ],
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    controls(root)
    with ProcessPoolExecutor(10) as pool:
        out = list(pool.map(spectral, product(CASES, range(8, 89, 2))))
    write(root, "higher", out)
    print("Completed", len(out))
