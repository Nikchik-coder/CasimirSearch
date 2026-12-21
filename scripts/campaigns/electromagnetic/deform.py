"""FP64 validation and fixed comparisons. No adaptive design or optimization."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from functools import partial
from pathlib import Path
from time import perf_counter

import numpy as np
from phase2 import write_rows

from casimir_search.em.deformations import designs
from casimir_search.em.design import verify_contact
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.matched import faceted_area
from casimir_search.em.mesh import Surface
from casimir_search.em.mirror import integrate_mirror
from casimir_search.em.pair import integrate_pair
from casimir_search.em.panels import PanelRule
from casimir_search.em.ranking import scores
from casimir_search.em.runtime import CPU, cuda

DESIGNS = designs()
CONTROLS = ("flat", "paraboloids-30", "mixed-12", "offset-30", "wave2-12")
STEP = 1e-4


@dataclass(frozen=True)
class Case:
    name: str
    cells: int
    grid: int = 6
    order: int = 16
    grading: float = 1.6
    degree: int = 5
    panel: int = 6

    @property
    def filename(self):
        return "_".join(map(str, asdict(self).values())) + ".csv"

    def inputs(self):
        bodies = [s.mesh(self.cells, self.grading) for s in DESIGNS[self.name]]
        verify_contact(bodies)
        cube = Cube((0, 0, 0), 0.3, self.grid)
        sites = np.array(
            [
                [0.09, 0.13, -0.04],
                [-0.11, 0.07, 0.131],
                [0.02, -0.04, -0.129],
                [0.0, 0.0, 0.0],
            ]
        )
        shifts = STEP * np.vstack([np.eye(3), -np.eye(3)])
        probes = np.vstack([cube.points, (sites[:, None, :] + shifts).reshape(-1, 3)])
        return bodies, cube, probes


def observations(field):
    np.testing.assert_allclose(
        field.electric + field.magnetic, field.density, atol=2e-13, rtol=1e-12
    )
    return np.column_stack(
        [field.tensor.reshape(-1, 16), field.electric, field.magnetic]
    )


def summarize(data, grid):
    if data.shape != (grid**3 + 24, 18) or not np.isfinite(data).all():
        raise ValueError("Missing or non-finite probes")
    t = data[:, :16].reshape(-1, 4, 4)
    checks = t[-24:, 1:, 1:].reshape(-1, 6, 3, 3)
    divergence = np.einsum("niij->nj", checks[:, :3] - checks[:, 3:]) / (2 * STEP)
    return {
        **scores(t[:-24], 0.3**3),
        "max_div": np.linalg.norm(divergence, axis=1).max(),
        "max_trace": abs(t[:, 0, 0] - np.trace(t[:, 1:, 1:], axis1=1, axis2=2)).max(),
    }


def error(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-10, atol=2e-11, equal_nan=False)
    return float(abs(a - b).max())


def run(case, dest, runtime=CPU, reference=None, validate=False):
    if runtime is not CPU:
        runtime.xp.get_default_memory_pool().free_all_blocks()
    start = perf_counter()
    bodies, cube, probes = case.inputs()
    options = {
        "order": case.order,
        "cutoff": 32.0,
        "runtime": runtime,
        "panels": PanelRule(case.panel, near=1.5),
        "probe_degree": case.degree,
    }
    runtime.sync()
    prepared = perf_counter()
    field = integrate_pair(bodies, probes, **options)
    runtime.sync()
    finish = perf_counter()
    data = observations(field)
    info = summarize(data, cube.count)
    errors = {"direct": "", "mirror": "", "reflect": "", "swap": "", "cpu": ""}
    if validate:
        errors["direct"] = error(
            data, observations(integrate(bodies, probes, **options))
        )
        errors["swap"] = error(
            data, observations(integrate_pair(bodies[::-1], probes, **options))
        )
        if case.name in CONTROLS[:2]:
            errors["mirror"] = error(
                data, observations(integrate_mirror(bodies, probes, **options))
            )
        signs = np.array([1, 1, -1])
        transformed = [Surface(s.triangles * signs) for s in bodies[::-1]]
        mirror = observations(integrate_pair(transformed, probes * signs, **options))
        r = np.r_[1, signs]
        mirror[:, :16] *= np.outer(r, r).ravel()
        errors["reflect"] = error(data, mirror)
    if reference:
        errors["cpu"] = error(
            data, np.loadtxt(reference / case.filename, delimiter=",")
        )
    np.savetxt(dest / case.filename, data, delimiter=",")
    print(
        case.filename,
        "mean",
        info["mean"],
        "seconds",
        round(finish - start, 3),
        flush=True,
    )
    lo, hi = DESIGNS[case.name]
    return {
        **asdict(case),
        "edges": field.edges,
        "lower_width": lo.width,
        "upper_width": hi.width,
        "lower_area": faceted_area(bodies[0]),
        "upper_area": faceted_area(bodies[1]),
        **info,
        **errors,
        "solver_s": finish - prepared,
        "total_s": finish - start,
    }


def cases(stage):
    if stage in ("cpu", "check"):
        return [Case(s, 8, 4, 16, 0.0) for s in CONTROLS]
    if stage == "screen":
        return [Case(s, n) for n in (12, 16, 24) for s in DESIGNS]
    if stage == "medium":
        return [Case(s, 32) for s in DESIGNS]
    if stage == "verify":
        return [Case(s, n, 10, 32) for n in (40, 48, 56) for s in CONTROLS]
    if stage == "fine":
        return [
            Case(s, n, 10, 32) for n in (48, 56) for s in DESIGNS if s not in CONTROLS
        ]
    raise ValueError(stage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "stage", choices=("cpu", "screen", "medium", "check", "verify", "fine")
    )
    parser.add_argument("--worker", type=int, choices=(0, 1))
    parser.add_argument("--processes", type=int, choices=range(1, 17), default=6)
    args = parser.parse_args()
    stage = args.stage
    jobs = cases(stage)
    if args.worker is None:
        dest = args.root / stage
        dest.mkdir()
        with ProcessPoolExecutor(min(args.processes, len(jobs))) as pool:
            write_rows(
                dest / "summary.csv",
                pool.map(partial(run, dest=dest, validate=stage == "cpu"), jobs),
            )
        return
    runtime = cuda()
    limit = runtime.xp.get_default_memory_pool().get_limit()
    if runtime.xp.cuda.runtime.getDeviceCount() != 1 or not 0 < limit <= 24 * 1024**3:
        raise RuntimeError("Require one visible GPU and a bounded pool")
    print("pool", limit)
    dest = args.root / f"{stage}{args.worker}"
    dest.mkdir()
    ref = args.root / "cpu" if stage == "check" else None
    if not ref:
        jobs = jobs[args.worker :: 2]
    write_rows(dest / "summary.csv", (run(c, dest, runtime, ref) for c in jobs))


if __name__ == "__main__":
    main()
