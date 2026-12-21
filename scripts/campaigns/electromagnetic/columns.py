"""Resolve sign transitions within the curved pair's fixed target cube."""

import argparse
import re
from dataclasses import asdict, dataclass
from time import perf_counter

import numpy as np
from panel_study import METHODS, Trial
from phase2 import ROOT, write_rows

from casimir_search.em.mesh import check_cube_clearance
from casimir_search.em.metrics import column_fractions
from casimir_search.em.mirror import integrate_mirror
from casimir_search.em.runtime import cuda


@dataclass(frozen=True)
class Scan:
    faces: int
    grid: int = 20
    grading: float = 1.6
    order: int = 32
    cutoff: float = 32.0

    @property
    def name(self):
        return "_".join(map(str, asdict(self).values())) + ".csv"

    @property
    def z(self):
        # Cover the center and resolve the final 5% of each half of the box.
        return np.r_[np.linspace(0, 0.1425, 11)[:-1], np.linspace(0.1425, 0.15, 17)]

    def points(self):
        xy = (np.arange(self.grid) - (self.grid - 1) / 2) * (0.3 / self.grid)
        z, y, x = np.meshgrid(self.z, xy, xy, indexing="ij")
        return np.stack((x, y, z), axis=-1).reshape(-1, 3)


def scans():
    # Matched mesh, mesh distribution, lateral sampling and frequency controls.
    return [
        Scan(9216),
        Scan(12544),
        Scan(12544, grading=0.0),
        Scan(4096),
        Scan(12544, 10),
        Scan(12544, 10, order=64),
        Scan(4000, grading=0.0),
        Scan(12544, 10, order=64, cutoff=48.0),
    ]


def analyze(scan, u):
    u = u.reshape(len(scan.z), scan.grid**2)
    result = column_fractions(scan.z, u)
    # Omit alternate edge layers to measure interpolation sensitivity.
    coarse = np.r_[np.arange(10), np.arange(10, 27, 2)]
    return {
        **asdict(result),
        "coarser_linear": column_fractions(scan.z[coarse], u[coarse]).linear,
        "center_max": u[0].max(),
        "face_min": u[-1].min(),
        "face_max": u[-1].max(),
        "positive_columns": int((u[-1] > 0).sum()),
        "multiple_crossings": int(
            (np.count_nonzero(np.diff(u < 0, axis=0), axis=0) > 1).sum()
        ),
    }


def sample(scan, directory, runtime):
    runtime.xp.get_default_memory_pool().free_all_blocks()
    t = Trial("bowls", scan.faces, "full", grading=scan.grading)
    bodies = t.geometry()
    check_cube_clearance(bodies, t.target.center, t.target.extent)
    method = METHODS[t.method]
    start = perf_counter()
    field = integrate_mirror(
        bodies,
        scan.points(),
        order=scan.order,
        cutoff=scan.cutoff,
        runtime=runtime,
        panels=method.panels,
        probe_degree=method.probe_degree,
    )
    runtime.sync()
    elapsed = perf_counter() - start
    u = field.density
    np.testing.assert_allclose(
        field.electric + field.magnetic, u, atol=2e-13, rtol=1e-12
    )
    np.savetxt(
        directory / scan.name,
        np.column_stack([u, field.electric, field.magnetic]),
        delimiter=",",
    )
    info = analyze(scan, u)
    print(scan.name, info, round(elapsed, 2), flush=True)
    return {**asdict(scan), **info, "seconds": elapsed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--worker", type=int, required=True, choices=(0, 1))
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic" / args.run_id / "mirror"
    if (root / "study.exit").read_text().strip() != "0":
        raise RuntimeError("Run and verify the mirror sweep first")
    dest = root / f"columns{args.worker}"
    dest.mkdir()
    runtime = cuda()
    limit = runtime.xp.get_default_memory_pool().get_limit()
    if runtime.xp.cuda.runtime.getDeviceCount() != 1 or not 0 < limit <= 24 * 1024**3:
        raise RuntimeError("Select exactly one GPU and bound the memory pool")
    write_rows(
        dest / "summary.csv",
        (sample(s, dest, runtime) for s in scans()[args.worker :: 2]),
    )


if __name__ == "__main__":
    main()
