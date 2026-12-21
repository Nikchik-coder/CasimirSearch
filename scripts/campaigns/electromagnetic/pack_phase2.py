"""Audit raw probe values and produce small, machine-independent Phase 2 tables."""

import argparse
import csv
import json
import re
from dataclasses import asdict

import numpy as np
from diagnose import fine_cases
from phase2 import BENCH, ROOT, SHAPES, stem, workload, write_rows

from casimir_search.em.metrics import measure, variation
from casimir_search.em.observables import infinite_plates
from casimir_search.em.refinement import Case, sequences, width_series

TOLERANCE = 0.02


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, where):
    if not ok:
        raise ValueError(f"Missing or inconsistent evidence in {where}")


def check_cases(path, cases):
    table = rows(path)
    require(len(table) == len(cases), path)
    for row, case in zip(table, cases):
        require(all(row[k] == str(v) for k, v in asdict(case).items()), path)
        require(
            all(np.isfinite(float(v)) for k, v in row.items() if k != "shape"), path
        )
    return table


def read_density(path, c):
    data = np.loadtxt(path / (stem(c) + ".csv"), delimiter=",", ndmin=2)
    require(len(data) == c.grid**3 and np.isfinite(data).all(), path)
    if data.shape[1] == 18:
        np.testing.assert_allclose(data[:, 0], data[:, 16] + data[:, 17], atol=2e-13)
    elif data.shape[1] == 3:
        np.testing.assert_allclose(data[:, 0], data[:, 1] + data[:, 2], atol=2e-13)
    else:
        require(data.shape[1] == 1, path)
    return data[:, 0]


def verify_metrics(row, u, c):
    expected = asdict(measure(u, c.extent**3))
    for k, target in expected.items():
        np.testing.assert_allclose(float(row[k]), target, atol=1e-14, rtol=1e-12)


def collect(cpu, gpu):
    recorded = {}
    samples = {}
    timed = []
    for device, folder in (
        ("cpu", cpu / "cpu"),
        ("gpu0", gpu / "benchmark0"),
        ("gpu1", gpu / "benchmark1"),
    ):
        for c, r in zip(BENCH, check_cases(folder / "benchmark.csv", BENCH)):
            u = read_density(folder, c)
            verify_metrics(r, u, c)
            if device != "cpu":
                file = stem(c) + ".csv"
                actual = np.loadtxt(folder / file, delimiter=",")
                reference = np.loadtxt(cpu / "cpu" / file, delimiter=",")
                np.testing.assert_allclose(actual, reference, atol=2e-11, rtol=2e-10)
            timed.append(
                {"device": device, **r, "max_abs_error": r.get("max_abs_error", "")}
            )
            if device == "gpu0":
                recorded[c] = {
                    "device": device,
                    **{k: v for k, v in r.items() if k != "max_abs_error"},
                }
                samples[c] = u
    for worker in (0, 1):
        for phase, name, cases in (
            ("sweep", "sweep", [c for c in workload() if c not in BENCH][worker::2]),
            ("diagnose", "fine", list(fine_cases(worker))),
        ):
            folder = gpu / f"{phase}{worker}"
            for c, r in zip(cases, check_cases(folder / f"{name}.csv", cases)):
                require(c not in recorded, c)
                u = read_density(folder, c)
                verify_metrics(r, u, c)
                recorded[c] = {"device": f"gpu{worker}", **r}
                samples[c] = u
    return recorded, samples, timed


def compare(recorded, samples):
    comparisons = []
    decisions = {}
    for shape in SHAPES:
        groups = sequences(shape)
        groups["mesh_grid20"] = [Case(shape, n, 32, 20) for n in (1000, 2000, 4000)]
        if shape == "bowls":
            groups["mesh_order64"] = [
                Case(shape, n, 64, 10) for n in (1000, 2000, 4000)
            ]
            groups["grid_faces4000"] = [Case(shape, 4000, 32, n) for n in (10, 20, 40)]
            for g in (0.0, 1.6):
                groups[f"regular_mesh_grade{g}"] = [
                    Case(shape, n, grading=g) for n in (1024, 2304, 4096)
                ]
        decisions[shape] = {}
        for axis, cases in groups.items():
            previous = None
            for c in cases:
                row = recorded[c]
                delta = {}
                for k in ("mean", "negative_energy", "negative_volume"):
                    value = (
                        variation(float(recorded[previous][k]), float(row[k]))
                        if previous
                        else None
                    )
                    delta[k + "_step"] = "unbounded" if value == np.inf else value
                changed = None
                if previous and c.grid == previous.grid:
                    changed = np.count_nonzero(
                        (samples[previous] < 0) != (samples[c] < 0)
                    )
                step = delta["mean_step"]
                passed = (
                    None
                    if not previous
                    else int(step != "unbounded" and step < TOLERANCE)
                )
                comparisons.append(
                    {
                        "axis": axis,
                        **row,
                        **delta,
                        "changed_signs": changed,
                        "mean_pass": passed,
                    }
                )
                previous = c
            decisions[shape][axis] = bool(passed)
    return comparisons, decisions


def widths(recorded):
    for case in width_series():
        row = recorded[case]
        count = 1 if case.shape == "one_plane" else 2
        expected = 0.0 if count == 1 else infinite_plates(1.0)[0, 0]
        u = float(row["mean"])
        yield {
            "planes": count,
            "width": case.width,
            "cell_pitch": case.width / np.sqrt(case.faces / (count * 2)),
            "faces": case.faces,
            "electric": row["electric_mean"],
            "magnetic": row["magnetic_mean"],
            "center_density": u,
            "infinite_reference": expected,
            "absolute_gap": abs(u - expected),
            "relative_gap": variation(expected, u) if expected else None,
        }


def attribution(gpu):
    table = []
    layers = []
    for worker in (0, 1):
        folder = gpu / f"diagnose{worker}"
        for r in rows(folder / "attribution.csv"):
            label = f"{r['cells']}_{r['grading']}_{r['model']}"
            data = np.loadtxt(folder / (label + ".csv"), delimiter=",")
            require(data.shape == (1000, 6) and np.isfinite(data).all(), label)
            verify_metrics(r, data[:, 3], Case("bowls"))
            np.testing.assert_allclose(data[:, 3], data[:, 4] + data[:, 5], atol=1e-14)
            table.append(r)
            for block in data.reshape(10, 100, 6):
                layers.append(
                    {
                        "case": label,
                        "z": block[0, 2],
                        "mean": block[:, 3].mean(),
                        "negative_fraction": np.mean(block[:, 3] < 0),
                        "isolated_sum": block[:, 4].mean(),
                        "interaction": block[:, 5].mean(),
                    }
                )
    require(len(table) == 9, "subdivision controls")
    return table, layers


def profiles(samples):
    for c, u in samples.items():
        if c.shape != "bowls" or c.order != 32 or c.cutoff != 32 or c.grading:
            continue
        for i, layer in enumerate(u.reshape(c.grid, -1)):
            yield {
                "faces": c.faces,
                "grid": c.grid,
                "z": c.extent * ((i + 0.5) / c.grid - 0.5),
                "mean": layer.mean(),
                "min": layer.min(),
                "max": layer.max(),
                "negative_fraction": np.mean(layer < 0),
            }


def pack(cpu, gpu, dest):
    references = rows(cpu / "cpu/references.csv")
    require(
        len(references) == 34 and all(r["passed"] == "1" for r in references),
        "references",
    )
    recorded, samples, timed = collect(cpu, gpu)
    comparisons, decisions = compare(recorded, samples)
    table, layers = attribution(gpu)
    times = []
    for device, folder in (
        ("cpu", cpu / "timing"),
        ("gpu0", gpu / "diagnose0"),
        ("gpu1", gpu / "diagnose1"),
    ):
        for r in check_cases(
            folder / "timing.csv", [c for c in BENCH if c.faces == 500]
        ):
            times.append({"device": device, **r})
    dest.mkdir(parents=True, exist_ok=False)
    for name, items in [
        ("references", references),
        ("initial", timed),
        ("warm", times),
        ("convergence", comparisons),
        ("width", widths(recorded)),
        ("subdivision", table),
        ("layers", layers),
        ("profiles", profiles(samples)),
    ]:
        write_rows(dest / (name + ".csv"), items)
    report = {
        "threshold": TOLERANCE,
        "last_step_pass": decisions,
        "all_last_steps_pass": all(all(d.values()) for d in decisions.values()),
    }
    (dest / "status.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpu_id")
    parser.add_argument("gpu_id")
    parser.add_argument("result_id")
    args = parser.parse_args()
    if any(
        not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", n) for n in vars(args).values()
    ):
        parser.error("Use simple run IDs")
    raw = ROOT / "runs/electromagnetic"
    pack(
        raw / args.cpu_id,
        raw / args.gpu_id,
        ROOT / "results/electromagnetic" / args.result_id,
    )


if __name__ == "__main__":
    main()
