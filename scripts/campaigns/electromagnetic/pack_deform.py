"""Audit raw probe CSVs, compare with controls and export portable tables."""

import argparse
import csv
import re
from dataclasses import asdict
from pathlib import Path

import numpy as np
from deform import DESIGNS, cases, error, summarize
from depth_check import checks
from phase2 import ROOT, write_rows
from spot import depth_profiles, tasks

from casimir_search.em.corrugation import periodic_coefficients
from casimir_search.em.ranking import OBJECTIVES, compare_ranks


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def require(passed, message):
    if not passed:
        raise ValueError(message)


def completed(root, tag):
    require((root / f"{tag}.exit").read_text().strip() == "0", f"{tag} incomplete")


def revision(path):
    value = path.read_text().strip()
    require(re.fullmatch(r"[a-f0-9]{40}", value), path)
    return value


def inspect_field(path, row, grid):
    data = np.loadtxt(path, delimiter=",")
    for key, value in summarize(data, grid).items():
        np.testing.assert_allclose(float(row[key]), value, rtol=1e-11, atol=2e-14)
    np.testing.assert_allclose(
        data[:, 0], data[:, 16] + data[:, 17], rtol=1e-12, atol=2e-13
    )
    np.testing.assert_allclose(
        data[:, 0], data[:, 5] + data[:, 10] + data[:, 15], rtol=1e-12, atol=2e-13
    )
    return data


def main_rows(root):
    controls = rows(ROOT / "results/electromagnetic/quadrature-01/matched.csv")
    archived = {
        ("flat" if r["shape"] == "flat5" else "paraboloids-30", int(r["faces"])): float(
            r["mean"]
        )
        for r in controls
        if r["grid"] == "10" and r["grading"] == "1.6"
    }
    require(len(archived) == 6, "Missing Phase 2 controls")
    for stage in ("cpu", "screen", "check", "verify", "medium", "fine"):
        platforms = [""] if stage == "cpu" else ["0", "1"]
        if stage == "screen":
            platforms.insert(0, "")
        for worker in platforms:
            tag = ("gpu-" if worker else "") + stage
            completed(root, tag)
            rev = revision(root / (f"{tag}.revision" if worker else "revision"))
            folder = root / (stage + worker)
            jobs = cases(stage)
            if worker and stage != "check":
                jobs = jobs[int(worker) :: 2]
            for c, r in zip(jobs, rows(folder / "summary.csv"), strict=True):
                for key, val in asdict(c).items():
                    require(str(val) == r[key], f"Wrong {key} for {c}")
                data = inspect_field(folder / c.filename, r, c.grid)
                diff = old = ""
                if worker and stage in ("check", "screen"):
                    reference = (
                        root / ("cpu" if stage == "check" else "screen") / c.filename
                    )
                    diff = error(data, np.loadtxt(reference, delimiter=","))
                if stage == "verify" and (c.name, 4 * c.cells**2) in archived:
                    old = abs(float(r["mean"]) - archived[c.name, 4 * c.cells**2])
                    require(old < 1e-11, c.filename)
                yield {
                    "stage": stage,
                    "worker": f"gpu{worker}" if worker else "cpu",
                    **r,
                    "max_cpu_delta": diff,
                    "phase2_delta": old,
                    "revision": rev,
                }


def spot_rows(root):
    completed(root, "gpu-spot")
    rev = revision(root / "gpu-spot.revision")
    for worker in (0, 1):
        folder = root / f"spot{worker}"
        for (t, name), r in zip(
            tasks(worker), rows(folder / "summary.csv"), strict=True
        ):
            require(r["label"] == t.label and r["name"] == name, r)
            inspect_field(folder / f"{t.label}-{name}.csv", r, t.grid)
            yield {**asdict(t), **r, "worker": f"gpu{worker}", "revision": rev}


def index(rows):
    by_key = {}
    for r in rows:
        key = (r["name"], int(r["cells"]))
        require(key not in by_key, key)
        by_key[key] = r
    return by_key


def leaderboards(table, names):
    for objective, sign in OBJECTIVES.items():

        def loss(name, n, objective=objective, sign=sign):
            return sign * float(table[name, n][objective])

        for rank, name in enumerate(sorted(names, key=lambda x: loss(x, 56)), 1):
            before = loss(name, 48)
            now = loss(name, 56)
            margin = loss("flat", 56) - now
            prior = loss("flat", 48) - before
            yield {
                "objective": objective,
                "rank": rank,
                "name": name,
                "value48": sign * before,
                "value56": sign * now,
                "step": abs(now - before) / abs(before) if before else "",
                "gain48": prior,
                "gain56": margin,
                "gain_step": abs(margin - prior),
                "gain_percent": 100 * margin / abs(loss("flat", 56)),
            }


def depth_rows(root):
    completed(root, "depth")
    rev = revision(root / "depth.revision")
    folder = root / "depth"
    for case, r in zip(checks(), rows(folder / "summary.csv"), strict=True):
        for key, val in asdict(case).items():
            require(str(val) == r[key], f"Wrong {key} for {case}")
        inspect_field(folder / case.filename, r, case.grid)
        yield {**r, "revision": rev}


def rankings(table, names=DESIGNS, levels=(12, 16, 24, 32, 48)):
    for objective, sign in OBJECTIVES.items():
        fine = np.array([sign * float(table[name, 56][objective]) for name in names])
        flat = list(names).index("flat")
        leaders = np.argsort(fine)[:5]
        for n in levels:
            screen = np.array(
                [sign * float(table[name, n][objective]) for name in names]
            )
            changed = np.sign(screen - screen[flat]) != np.sign(fine - fine[flat])
            delta = max(abs(screen[leaders] / fine[leaders] - 1))
            stats = compare_ranks(screen, fine)
            yield {
                "objective": objective,
                "cells": n,
                "screen_winner": list(names)[np.argmin(screen)],
                "fine_winner": list(names)[np.argmin(fine)],
                **stats,
                "flat_reversals": int(changed.sum()),
                "max_top5_relative_error": delta,
                "pass": stats["rank_pass"] and not changed.any() and delta < 0.02,
            }


def timing(runs):
    for worker in ("cpu", "gpu0", "gpu1"):
        for n in (12, 16, 24, 32, 48, 56):
            times = [
                float(r["total_s"])
                for r in runs
                if r["worker"] == worker and int(r["cells"]) == n
            ]
            if times:
                yield {
                    "worker": worker,
                    "cells": n,
                    "cases": len(times),
                    "median_s": np.median(times),
                    "mean_s": np.mean(times),
                    "p90_s": np.percentile(times, 90),
                }


def export(root, waves, dest):
    runs = list(main_rows(root))
    spot = list(spot_rows(root))
    ranked = [r for r in runs if r["worker"] != "cpu" and r["stage"] != "check"]
    table = index(ranked)
    base = list(leaderboards(table, DESIGNS))
    depths = list(depth_rows(root))
    combined = index(
        ranked + depths + [r for r in spot if r["label"].startswith("depth")]
    )
    final = list(leaderboards(combined, [*DESIGNS, *depth_profiles()]))
    completed(waves, "run")
    wave_table = rows(waves / "waves.csv")
    require(len(wave_table) == 6, "Incomplete wave study")
    for r in wave_table:
        r["revision"] = revision(waves / "revision")
        np.testing.assert_allclose(
            [float(r[k]) for k in ("periodic_energy", "periodic_force")],
            periodic_coefficients(1, 3),
            rtol=1e-10,
        )
    outputs = {
        "depth_check": depths,
        "holdout": list(
            rankings(combined, [*DESIGNS, *depth_profiles()], (24, 32, 48))
        ),
        "runs": runs,
        "sensitivity": spot,
        "leaders": base,
        "extended": final,
        "rankings": list(rankings(table)),
        "timings": list(timing(runs)),
        "waves": wave_table,
    }
    dest.mkdir()
    for name, records in outputs.items():
        write_rows(dest / (name + ".csv"), records)
        print(name, len(records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "waves", "destination"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    export(args.run, args.waves, args.destination)
