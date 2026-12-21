"""One-boundary quadrature controls, closed-box checks and mesh refinements."""

import argparse
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from functools import partial
from math import isqrt
from time import perf_counter

import numpy as np
from phase2 import CONTROLS, ROOT, write_rows

from casimir_search.em.cavity import box_surface, image_density
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import check_cube_clearance
from casimir_search.em.metrics import measure
from casimir_search.em.panels import PanelRule
from casimir_search.em.refinement import Case, controlled_pair, scene
from casimir_search.em.runtime import CPU, cuda


@dataclass(frozen=True)
class Method:
    panels: PanelRule | None = None
    probe_degree: int = 2
    composite_level: int = 0


NEAR = PanelRule(6, near=1.5)
METHODS = {
    "legacy": Method(),
    "probe5": Method(None, 5),
    "probe8": Method(None, 8),
    "self": Method(PanelRule(6, 3), 8),
    "edge": Method(PanelRule(6, 2), 8),
    "touch": Method(PanelRule(6), 8),
    "near4": Method(PanelRule(4, near=1.5), 8),
    "near6": Method(NEAR, 8),
    "near8": Method(PanelRule(8, near=1.5), 8),
    "wide": Method(PanelRule(6, near=2.25), 8),
    "split1": Method(None, 8, 1),
    "split2": Method(None, 8, 2),
    "matrix": Method(NEAR),
    "full": Method(NEAR, 5),
    "higher": Method(PanelRule(7, near=1.5), 5),
}


@dataclass(frozen=True)
class Trial:
    shape: str
    faces: int
    method: str
    part: str = "all"
    grid: int = 10
    grading: float = 0.0
    order: int = 32

    @property
    def stem(self):
        return "_".join(map(str, asdict(self).values()))

    @property
    def target(self):
        return Cube((0.0, 0.0, 0.0), 0.6 if self.shape == "shell" else 0.3, self.grid)

    def geometry(self):
        if self.shape == "box":
            bodies = [box_surface(isqrt(self.faces // 12))]
        elif self.shape == "fixed":
            bodies = dict(controlled_pair(CONTROLS, 10, 0.0))["split"]
        else:
            bodies = scene(
                Case(self.shape, faces=self.faces, grading=self.grading), CONTROLS
            )
        if sum(len(s.triangles) for s in bodies) != self.faces:
            raise ValueError(f"Bad face count for {self}")
        if self.part == "all":
            return bodies
        return [bodies[{"lower": 0, "upper": 1}[self.part]]]


def cpu_cases():
    return [
        Trial(shape, 144, m, "lower", 4) for shape in ("flat", "bowls") for m in METHODS
    ] + [Trial("box", 108, "full", grid=4), Trial("bowls", 144, "full", grid=4)]


def checks():
    return [
        t
        for t in cpu_cases()
        if t.part == "all"
        or (t.shape == "bowls" and t.method in ("near8", "split1", "matrix", "wide"))
    ]


def study_cases():
    for n in (250, 500, 1000, 2000, 4000):
        for shape in ("flat", "bowls", "shell"):
            yield Trial(shape, n, "full")
    for n in (2, 4, 8, 12, 16, 18):
        for m in ("legacy", "full"):
            yield Trial("box", 12 * n * n, m, grid=4)
    for shape, n in (("bowls", 400), ("fixed", 1600), ("bowls", 1600)):
        for part in ("all", "lower", "upper"):
            if (shape, n, part) != ("bowls", 400, "lower"):
                yield Trial(shape, n, "full", part)
    for n in (400, 1024):
        for m in METHODS:
            if m == "split2" and n > 400:
                continue
            for shape in ("flat", "bowls"):
                yield Trial(shape, n, m, "lower")
    for n in (2000, 4000):
        for m in ("matrix", "probe5", "near6", "higher", "wide"):
            for shape in ("flat", "bowls"):
                yield Trial(shape, n, m)
    for grading in (0.0, 1.6):
        for n in (1024, 2304, 4096):
            for shape in ("flat", "bowls"):
                yield Trial(shape, n, "full", grading=grading)
    for n in (2000, 4000):
        for shape in ("flat", "bowls"):
            yield Trial(shape, n, "full", order=64)
            yield Trial(shape, n, "full", grid=20)
    for shape in ("flat", "bowls"):
        yield Trial(shape, 4000, "full", grid=40)


def sample(t, runtime, dest, reference=None, solver=integrate):
    bodies = t.geometry()
    cube = t.target
    check_cube_clearance(bodies, cube.center, cube.extent)
    probes = cube.points
    config = METHODS[t.method]
    runtime.sync()
    start = perf_counter()
    field = solver(
        bodies,
        probes,
        order=t.order,
        cutoff=32.0,
        runtime=runtime,
        panels=config.panels,
        probe_degree=config.probe_degree,
        composite_level=config.composite_level,
    )
    runtime.sync()
    seconds = perf_counter() - start
    u = field.density
    np.testing.assert_allclose(
        field.electric + field.magnetic, u, atol=2e-13, rtol=1e-12
    )
    values = np.column_stack(
        [field.tensor.reshape(-1, 16), field.electric, field.magnetic]
    )
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite field")
    path = dest / (t.stem + ".csv")
    difference = ""
    if reference is not None:
        cpu = np.loadtxt(reference / path.name, delimiter=",")
        np.testing.assert_allclose(values, cpu, atol=2e-11, rtol=2e-10, equal_nan=False)
        difference = abs(values - cpu).max()
    np.savetxt(path, values, delimiter=",")
    image_mean = image_error = ""
    if t.shape == "box":
        target = image_density(probes)
        np.testing.assert_allclose(
            target, image_density(probes, terms=14, order=72), rtol=0, atol=2e-13
        )
        image_mean = target.mean()
        image_error = np.max(abs(u / target - 1))
    print(t.stem, f"mean={u.mean():.9g} time={seconds:.3f}s", flush=True)
    return {
        **asdict(t),
        "solved_faces": sum(len(b.triangles) for b in bodies),
        "edges": field.edges,
        **asdict(measure(u, cube.extent**3)),
        "electric_mean": field.electric.mean(),
        "magnetic_mean": field.magnetic.mean(),
        "min_density": u.min(),
        "max_density": u.max(),
        "image_mean": image_mean,
        "max_relative_image_error": image_error,
        "max_abs_cpu_error": difference,
        "seconds": seconds,
    }


def cpu_sample(t, dest):
    return sample(t, CPU, dest)


def mirror_checks():
    return [
        Trial(s, 4 * n * n, "full", grid=4, grading=g)
        for n, g in ((8, 0.0), (12, 1.6))
        for s in ("flat", "bowls")
    ]


def mirror_cases():
    # Keep both mesh distributions from the earlier convergence campaign.
    for n in (32, 40, 48, 56):
        for g in (0.0, 1.6):
            for shape in ("flat", "bowls"):
                yield Trial(shape, 4 * n * n, "full", grading=g)
    for shape in ("flat", "bowls"):
        yield Trial(shape, 12544, "higher", grading=1.6)
    for n in (48, 56):
        for shape in ("flat", "bowls"):
            yield Trial(shape, 4 * n * n, "full", grading=1.6, grid=20)
    for shape in ("flat", "bowls"):
        yield Trial(shape, 12544, "full", grading=1.6, grid=40)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("phase", choices=["cpu", "check", "study"])
    parser.add_argument("--worker", type=int, choices=(0, 1))
    parser.add_argument("--mirror", action="store_true")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic" / args.run_id
    if args.mirror:
        from casimir_search.em.mirror import integrate_mirror

        run_campaign(
            root / "mirror",
            args.phase,
            args.worker,
            mirror_checks(),
            mirror_checks(),
            list(mirror_cases()),
            integrate_mirror,
        )
    else:
        run_campaign(
            root,
            args.phase,
            args.worker,
            cpu_cases(),
            checks(),
            list(study_cases()),
            integrate,
        )


def run_campaign(root, phase, worker, cpu, bench, trials, solver):
    if phase == "cpu":
        dest = root / "cpu"
        dest.mkdir(parents=True)
        with ProcessPoolExecutor(min(4, len(cpu))) as pool:
            write_rows(
                dest / "summary.csv",
                pool.map(
                    partial(cpu_sample, dest=dest),
                    cpu,
                ),
            )
        return
    if worker is None:
        raise ValueError("Select a worker")
    if phase == "study" and (root / "check.exit").read_text().strip() != "0":
        raise RuntimeError("Both workers must pass the CPU comparison first")
    dest = root / f"{phase}{worker}"
    dest.mkdir()
    runtime = cuda()
    limit = runtime.xp.get_default_memory_pool().get_limit()
    if runtime.xp.cuda.runtime.getDeviceCount() != 1 or not 0 < limit <= 24 * 1024**3:
        raise RuntimeError("Select exactly one GPU and bound the memory pool")
    print("Worker", worker, "pool limit", limit)
    benchmark = phase == "check"
    cases = bench if benchmark else trials[worker::2]

    def rows():
        for t in cases:
            if solver is not integrate:
                runtime.xp.get_default_memory_pool().free_all_blocks()
            yield sample(t, runtime, dest, root / "cpu" if benchmark else None, solver)

    write_rows(dest / "summary.csv", rows())


if __name__ == "__main__":
    main()
