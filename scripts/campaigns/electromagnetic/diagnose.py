"""Warm timings, fixed-facet subdivision and finer-grid follow-ups."""

import argparse
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from statistics import median

import numpy as np
from phase2 import BENCH, CONTROLS, ROOT, sample, stem, write_rows

from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import check_cube_clearance
from casimir_search.em.metrics import measure
from casimir_search.em.refinement import Case, controlled_pair
from casimir_search.em.runtime import CPU, cuda


def timing(case, reference, runtime=CPU):
    expected = np.loadtxt(reference / (stem(case) + ".csv"), delimiter=",")
    times = []
    errors = []
    for i in range(4):
        info, field = sample(case, runtime)
        actual = np.column_stack(
            [field.tensor.reshape(-1, 16), field.electric, field.magnetic]
        )
        np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=2e-10)
        errors.append(np.max(np.abs(actual - expected)))
        if i:
            times.append(info["seconds"])
    return {
        **asdict(case),
        "median_s": median(times),
        "min_s": min(times),
        "max_s": max(times),
        "max_abs_error": max(errors),
    }


def attribution(runtime, worker, dest):
    """Compare the full solution to the sum of two independent one-body solves."""
    groups = [(10, 0.0), (16, 0.0), (16, 1.6)]
    for cells, grading in groups[worker::2]:
        models = list(controlled_pair(CONTROLS, cells, grading))
        for kind, bodies in models:
            cube = Cube((0.0, 0.0, 0.0), 0.3, 10)
            check_cube_clearance(bodies, cube.center, cube.extent)
            p = cube.points
            total = integrate(bodies, p, runtime=runtime)
            isolated = sum(integrate([b], p, runtime=runtime).density for b in bodies)
            residual = total.density - isolated
            if kind == "base":
                base = total.density
            if kind == "split":
                split = total.density
            delta = total.density - (split if kind == "resampled" else base)
            moved = (
                max(
                    np.linalg.norm(b.triangles - s.triangles, axis=2).max()
                    for b, s in zip(bodies, models[1][1])
                )
                if kind == "resampled"
                else 0.0
            )
            row = {
                "cells": cells,
                "grading": grading,
                "model": kind,
                "faces": sum(len(b.triangles) for b in bodies),
                "max_vertex_motion": moved,
                **asdict(measure(total.density, cube.extent**3)),
                "electric_mean": total.electric.mean(),
                "magnetic_mean": total.magnetic.mean(),
                "isolated_sum": isolated.mean(),
                "interaction": residual.mean(),
                "mean_delta": delta.mean(),
                "max_abs_delta": np.max(np.abs(delta)),
                "changed_signs_from_base": int(
                    np.count_nonzero((base < 0) != (total.density < 0))
                ),
            }
            np.savetxt(
                dest / f"{cells}_{grading}_{kind}.csv",
                np.column_stack([p, total.density, isolated, residual]),
                delimiter=",",
            )
            print(kind, cells, grading, row["mean"], flush=True)
            yield row


def fine_cases(worker):
    if worker == 0:
        yield from [Case(s, 4000, 32, 20) for s in ("flat", "shell", "bowls")]
        yield from [Case("bowls", n, 64, 10) for n in (2000, 4000)]
    else:
        yield from [Case(s, 2000, 32, 20) for s in ("flat", "shell", "bowls")]
        yield Case("bowls", 4000, 32, 40)


def fine(runtime, worker, dest):
    for case in fine_cases(worker):
        row, field = sample(case, runtime)
        print(case, row["mean"], row["seconds"], flush=True)
        np.savetxt(dest / (stem(case) + ".csv"), field.density, delimiter=",")
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("phase", choices=["timing", "diagnose"])
    parser.add_argument("--device", type=int, choices=[0, 1])
    parser.add_argument("--cpu-id", required=True)
    args = parser.parse_args()
    if any(
        not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", n)
        for n in (args.run_id, args.cpu_id)
    ):
        parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic"
    reference = root / args.cpu_id / "cpu"
    cases = [c for c in BENCH if c.faces == 500]
    if args.phase == "timing":
        dest = root / args.run_id / "timing"
        dest.mkdir(exist_ok=False, parents=True)
        with ProcessPoolExecutor(3) as pool:
            write_rows(
                dest / "timing.csv", pool.map(timing, cases, [reference] * len(cases))
            )
        return
    if args.device is None:
        parser.error("Provide a worker index")
    dest = root / args.run_id / f"diagnose{args.device}"
    dest.mkdir(exist_ok=False, parents=True)
    device = cuda()
    if device.xp.cuda.runtime.getDeviceCount() != 1:
        raise ValueError("Select exactly one GPU per worker")
    print(
        "CuPy pool limit", device.xp.get_default_memory_pool().get_limit(), flush=True
    )
    write_rows(dest / "timing.csv", (timing(c, reference, device) for c in cases))
    write_rows(dest / "attribution.csv", attribution(device, args.device, dest))
    write_rows(dest / "fine.csv", fine(device, args.device, dest))


if __name__ == "__main__":
    main()
