"""One-axis FP64 experiments. Keep per-probe CSV evidence in the raw run directory."""

import argparse
import csv
import json
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path
from time import perf_counter

import numpy as np

from casimir_search.em.benchmarks import references
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import check_cube_clearance
from casimir_search.em.metrics import measure
from casimir_search.em.refinement import Case, scene, sequences, width_series
from casimir_search.em.runtime import CPU, cuda

ROOT = Path(__file__).resolve().parents[3]
CONTROLS = json.loads((Path(__file__).parent / "configs/bowls.json").read_text())
SHAPES = ("flat", "shell", "bowls")
BENCH = [Case(s, faces=n) for n in (250, 500) for s in SHAPES]


def workload():
    base = [c for shape in SHAPES for group in sequences(shape).values() for c in group]
    # Compare identical shapes, grids and counts with a different mesh distribution.
    extra = [
        Case("bowls", faces=n, grading=g)
        for n in (1024, 2304, 4096)
        for g in (0.0, 1.6)
    ]
    return list(dict.fromkeys([*base, *extra, *width_series()]))


def sample(case, runtime):
    surfaces = scene(case, CONTROLS)
    if sum(len(s.triangles) for s in surfaces) != case.faces:
        raise ValueError(f"Incorrect tessellation for {case}")
    cube = Cube((0.0, 0.0, 0.0), case.extent, case.grid)
    check_cube_clearance(surfaces, cube.center, cube.extent)
    probes = cube.points
    runtime.sync()
    start = perf_counter()
    field = integrate(
        surfaces, probes, order=case.order, cutoff=case.cutoff, runtime=runtime
    )
    runtime.sync()
    seconds = perf_counter() - start
    u = field.density
    np.testing.assert_allclose(
        field.electric + field.magnetic, u, atol=2e-13, rtol=1e-12
    )
    summary = {
        **asdict(case),
        "edges": field.edges,
        "extent": case.extent,
        **asdict(measure(u, case.extent**3)),
        "electric_mean": field.electric.mean(),
        "magnetic_mean": field.magnetic.mean(),
        "min_density": u.min(),
        "max_density": u.max(),
        "seconds": seconds,
    }
    return summary, field


def write_rows(path, rows):
    with path.open("x", newline="") as stream:
        writer = None
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(
                    stream, fieldnames=row.keys(), lineterminator="\n"
                )
                writer.writeheader()
            writer.writerow(row)
            stream.flush()


def stem(case):
    return "_".join(str(v) for v in asdict(case).values())


def timed(case, runtime, dest, reference=None):
    info, field = sample(case, runtime)
    values = np.column_stack(
        [field.tensor.reshape(-1, 16), field.electric, field.magnetic]
    )
    if reference is not None:
        previous = np.loadtxt(reference / (stem(case) + ".csv"), delimiter=",")
        np.testing.assert_allclose(values, previous, atol=2e-11, rtol=2e-10)
        info["max_abs_error"] = np.max(np.abs(values - previous))
    np.savetxt(dest / (stem(case) + ".csv"), values, delimiter=",")
    print(case, "mean", info["mean"], "seconds", round(info["seconds"], 3), flush=True)
    return info


def cpu_worker(args):
    case, dest = args
    sample(replace(case, faces=64, grid=2, order=4), CPU)
    return timed(case, CPU, dest)


def cpu_phase(dest, workers):
    checks = [
        {
            "name": name,
            "value": value,
            "reference": expected,
            "atol": tolerance,
            "condition": "minimum" if name.startswith("exterior_") else "equal",
            "passed": int(
                value >= expected
                if name.startswith("exterior_")
                else abs(value - expected) <= tolerance
            ),
        }
        for name, value, expected, tolerance in references()
    ]
    write_rows(dest / "references.csv", checks)
    if not all(row["passed"] for row in checks):
        raise ValueError("Reference check failed")
    print(len(checks), "reference checks passed", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        write_rows(
            dest / "benchmark.csv", pool.map(cpu_worker, [(c, dest) for c in BENCH])
        )


def gpu_phase(dest, worker, reference, phase):
    runtime = cuda()
    device = runtime.xp.cuda.Device()
    print(
        "Device",
        device.id,
        "pool limit",
        runtime.xp.get_default_memory_pool().get_limit(),
        flush=True,
    )
    if runtime.xp.cuda.runtime.getDeviceCount() != 1:
        raise ValueError("Select exactly one GPU per worker")
    if phase == "benchmark":
        sample(Case("flat", faces=64, grid=2, order=4), runtime)
        write_rows(
            dest / "benchmark.csv", (timed(c, runtime, dest, reference) for c in BENCH)
        )
    else:

        def rows():
            for case in [c for c in workload() if c not in BENCH][worker::2]:
                info, field = sample(case, runtime)
                path = dest / (stem(case) + ".csv")
                np.savetxt(
                    path,
                    np.column_stack([field.density, field.electric, field.magnetic]),
                    delimiter=",",
                )
                print(
                    case,
                    "mean",
                    info["mean"],
                    "seconds",
                    round(info["seconds"], 3),
                    flush=True,
                )
                yield info

        write_rows(dest / "sweep.csv", rows())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("phase", choices=["cpu", "benchmark", "sweep"])
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=3)
    parser.add_argument("--device", type=int, choices=(0, 1))
    parser.add_argument("--cpu-id")
    args = parser.parse_args()
    for name in (args.run_id, args.cpu_id or args.run_id):
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", name):
            parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic"
    if args.phase == "cpu":
        dest = root / args.run_id / "cpu"
        dest.mkdir(exist_ok=False, parents=True)
        cpu_phase(dest, args.workers)
    else:
        if args.device is None or not args.cpu_id:
            parser.error("Provide the worker index and CPU run ID")
        dest = root / args.run_id / f"{args.phase}{args.device}"
        dest.mkdir(exist_ok=False, parents=True)
        gpu_phase(dest, args.device, root / args.cpu_id / "cpu", args.phase)


if __name__ == "__main__":
    main()
