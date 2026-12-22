"""NbTiN screening. Response uncertainty brackets are scenarios, not bounds."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from laminates import SIZES, TEMP, table
from scipy.constants import c, hbar, k

from casimir_search.em.bcs import Nitride
from casimir_search.em.radial_medium import medium


def run(job):
    nm, t, T, core, q = job
    L = nm * 1.0e-9
    bath = np.pi**2 / 15 * (k * T * L / (hbar * c)) ** 4

    def pressure(on):
        model = Nitride(T, on, core, (8, 16)[q])
        return (
            3
            * medium(
                0,
                0.5,
                [0.15],
                L,
                model,
                (18, 24)[q],
                (88, 144)[q],
                (34, 52)[q],
                temperature=T,
                film=t * 1e-9,
            )[0, 1, 0]
            + bath
        )

    normal = pressure(False)
    mean = pressure(True) if T < 13.6 else normal
    return {
        "nm": nm,
        "t": t,
        "T": T,
        "core": core,
        "q": q,
        "normal": normal,
        "mean": mean,
        "delta": mean - normal,
        "bath": bath,
        "J_m3": mean * hbar * c / L**4,
    }


if __name__ == "__main__":
    with ProcessPoolExecutor(5) as pool:
        table(
            Path(sys.argv[1]),
            "nitride",
            pool.map(run, product(SIZES[3:], (50, 200), TEMP, (1, 10), range(2))),
        )
