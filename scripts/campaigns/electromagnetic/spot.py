"""Fixed sensitivity tests of the dent versus the flat control."""

import argparse
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
from deform import DESIGNS, Case, observations, summarize
from phase2 import write_rows

from casimir_search.em.deformations import family
from casimir_search.em.design import equal_area
from casimir_search.em.integrate import integrate
from casimir_search.em.mesh import Surface
from casimir_search.em.pair import integrate_pair
from casimir_search.em.panels import PanelRule
from casimir_search.em.runtime import cuda


@dataclass(frozen=True)
class Test:
    label: str
    cells: int = 40
    grid: int = 10
    grading: float = 1.6
    cutoff: float = 32.0
    order: int = 32
    degree: int = 5
    panel: int = 6


TESTS = (
    Test("reference"),
    Test("solver32", cells=32),
    Test("order16", cells=32, order=16),
    Test("isolated"),
    Test("isolated44", cells=44),
    Test("pair44", cells=44),
    Test("flip"),
    Test("tail", order=48, cutoff=48.0),
    Test("probe", degree=8),
    Test("panel", panel=7),
    Test("uniform48", cells=48, grading=0.0),
    Test("uniform56", cells=56, grading=0.0),
    Test("target", cells=56, grid=20),
)
NAMES = ("flat", "dent-03")


def solve(t, name, runtime, dest):
    runtime.xp.get_default_memory_pool().free_all_blocks()
    case = Case(name, t.cells, t.grid, t.order, t.grading, t.degree, t.panel)
    bodies, cube, points = case.inputs()
    if t.label == "flip":
        # Both selected graphs are even in x. Reverse the diagonal on one sheet.
        bodies[0] = Surface(bodies[0].triangles * [-1, 1, 1])
    solver = integrate_pair
    if t.label.startswith("isolated"):
        bodies = bodies[:1]
        solver = integrate
    runtime.sync()
    start = perf_counter()
    field = solver(
        bodies,
        points,
        panels=PanelRule(t.panel, near=1.5),
        probe_degree=t.degree,
        order=t.order,
        cutoff=t.cutoff,
        runtime=runtime,
        batch=128,
    )
    runtime.sync()
    seconds = perf_counter() - start
    values = observations(field)
    np.savetxt(dest / f"{t.label}-{name}.csv", values, delimiter=",")
    info = summarize(values, cube.count)
    print(t.label, name, info["mean"], seconds, flush=True)
    return {"label": t.label, "name": name, **info, "solver_s": seconds}


def tasks(worker):
    for test in TESTS:
        yield test, NAMES[worker]
    for n in (48, 56):
        for depth in (1, 2, 4, 5, 6, 7, 8, 9)[worker::2]:
            yield Test(f"depth{n}", cells=n), f"dent-{depth:02d}"


def depth_profiles():
    # Fixed hundredth-unit increments. The primary sweep already includes 0.03.
    return {
        f"dent-{i:02d}": equal_area(*family("dent", i / 100))
        for i in range(1, 10)
        if i != 3
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("stage", choices=["spot"])
    parser.add_argument("--worker", type=int, choices=(0, 1), required=True)
    args = parser.parse_args()
    DESIGNS.update(depth_profiles())
    target = args.root / f"spot{args.worker}"
    target.mkdir()
    device = cuda()
    if (
        device.xp.cuda.runtime.getDeviceCount() != 1
        or not 0 < device.xp.get_default_memory_pool().get_limit() <= 24 * 1024**3
    ):
        raise RuntimeError("Require one visible GPU and a bounded pool")
    write_rows(
        target / "summary.csv",
        (solve(t, name, device, target) for t, name in tasks(args.worker)),
    )
