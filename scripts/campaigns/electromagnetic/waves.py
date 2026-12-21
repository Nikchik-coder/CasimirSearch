"""CPU checks for finite sinusoidal plates at fixed projected width and mean gap."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path

import numpy as np
from phase2 import write_rows

from casimir_search.em.corrugation import periodic_coefficients
from casimir_search.em.green import VacuumKernel
from casimir_search.em.mesh import triangulate
from casimir_search.em.panels import PanelRule
from casimir_search.em.solver import solve


def run(case):
    n, amplitude, a, b = case
    p = np.linspace(-1.5, 1.5, n + 1)
    x, y = np.meshgrid(p, p, indexing="ij")
    wave = amplitude * np.cos(2 * np.pi * x / 3)
    pair = [
        triangulate(np.stack((x, y, z), axis=-1))
        for z in (-0.5 + a * wave, 0.5 + b * wave)
    ]
    field = solve(
        pair,
        [[0, 0, 0]],
        order=24,
        cutoff=24.0,
        kernel_factory=partial(VacuumKernel, panels=PanelRule(5, near=1.5)),
    )
    np.testing.assert_allclose(field.forces.sum(0), 0, atol=1e-13)
    print(case, field.interaction_energy, field.forces[1, 2], flush=True)
    return [field.interaction_energy, field.forces[1, 2]]


def results(pool):
    reference = periodic_coefficients(1, 3)
    for n, amp in product((8, 12, 16), (0.03, 0.06)):
        pp, pm, mp, mm = np.asarray(
            list(pool.map(run, product([n], [amp], (1, -1), (1, -1))))
        )
        np.testing.assert_allclose(pp, mm, atol=1e-9, rtol=0)
        e, f = (pp + mm - pm - mp) / (4 * amp**2 * 9)
        yield {
            "cells": n,
            "amplitude": amp,
            "energy": e,
            "normal_force": f,
            "periodic_energy": reference[0],
            "periodic_force": reference[1],
            "energy_ratio": e / reference[0],
            "force_ratio": f / reference[1],
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    with ProcessPoolExecutor(4) as pool:
        write_rows(args.dest, results(pool))
