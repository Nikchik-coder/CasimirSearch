"""Recheck every panel-study CSV and export only portable summaries."""

import argparse
import re
from dataclasses import asdict, replace
from itertools import pairwise

import matched
import numpy as np
from columns import analyze, scans
from pack_phase2 import TOLERANCE, require, rows
from panel_study import (
    Trial,
    checks,
    cpu_cases,
    mirror_cases,
    mirror_checks,
    study_cases,
)
from phase2 import ROOT, write_rows

from casimir_search.em.cavity import image_density
from casimir_search.em.matched import faceted_area, sheet_area
from casimir_search.em.metrics import measure, variation


def audit(folder, t, row, reference=None):
    path = folder / (t.stem + ".csv")
    require(all(row[k] == str(v) for k, v in asdict(t).items()), path)
    data = np.loadtxt(path, delimiter=",", ndmin=2)
    require(data.shape == (t.grid**3, 18) and np.isfinite(data).all(), path)
    u, e, b = data[:, 0], data[:, 16], data[:, 17]
    np.testing.assert_allclose(e + b, u, atol=2e-13, rtol=1e-12)
    np.testing.assert_allclose(data[:, [5, 10, 15]].sum(1), u, atol=2e-13, rtol=1e-12)
    expect = {
        **asdict(measure(u, t.target.extent**3)),
        "solved_faces": t.faces if t.part == "all" else t.faces // 2,
        "electric_mean": e.mean(),
        "magnetic_mean": b.mean(),
        "min_density": u.min(),
        "max_density": u.max(),
    }
    if t.shape == "box":
        target = image_density(t.target.points, order=72, terms=14)
        expect.update(
            image_mean=target.mean(), max_relative_image_error=abs(u / target - 1).max()
        )
    if reference is not None:
        np.testing.assert_allclose(data, reference, atol=2e-11, rtol=2e-10)
        expect["max_abs_cpu_error"] = abs(data - reference).max()
    for key, value in expect.items():
        np.testing.assert_allclose(float(row[key]), value, atol=1e-14, rtol=1e-12)
    require(int(row["edges"]) > 0 and 0 < float(row["seconds"]) < 1200, path)
    return data


def collect(root):
    records = []
    fields = {}
    for mode, cpu, check, cases in (
        ("direct", cpu_cases(), checks(), list(study_cases())),
        ("mirror", mirror_checks(), mirror_checks(), list(mirror_cases())),
        ("matched", matched.checks(), matched.checks(), list(matched.cases())),
    ):
        directory = root if mode == "direct" else root / mode
        for stage in ("cpu", "check", "study"):
            require(
                (directory / (stage + ".exit")).read_text().strip() == "0",
                directory / stage,
            )
        revision = (directory / "revision").read_text().strip()
        require(re.fullmatch(r"[a-f0-9]{40}", revision), directory)
        reference = {}
        for group, trials in [
            ("cpu", cpu),
            ("check0", check),
            ("check1", check),
            ("study0", cases[::2]),
            ("study1", cases[1::2]),
        ]:
            folder = directory / group
            table = rows(folder / "summary.csv")
            require(len(table) == len(trials), folder)
            for t, row in zip(trials, table):
                data = audit(
                    folder, t, row, reference[t] if group.startswith("check") else None
                )
                overlap = ""
                if group == "cpu":
                    reference[t] = data
                if group.startswith("study"):
                    if t in fields:
                        require(mode == "mirror" and t.faces == 4096, t)
                        np.testing.assert_allclose(
                            data, fields[t], atol=2e-11, rtol=2e-10
                        )
                        overlap = abs(data - fields[t]).max()
                    else:
                        fields[t] = data
                records.append(
                    {
                        "series": mode,
                        "worker": group,
                        **row,
                        "max_abs_direct_error": overlap,
                        "revision": revision,
                    }
                )
    require(sum(r["max_abs_direct_error"] != "" for r in records) == 4, "overlap")
    return records, {t: data[:, 0] for t, data in fields.items()}


def comparisons():
    for s in ("flat", "bowls", "shell"):
        base = Trial(s, 4000, "full")
        yield "mesh", [replace(base, faces=n) for n in (250, 500, 1000, 2000, 4000)]
        if s == "shell":
            continue
        yield "target", [replace(base, grid=n) for n in (10, 20, 40)]
        yield "frequency", [base, replace(base, order=64)]
        for m in ("matrix", "probe5", "near6", "higher", "wide"):
            yield "method", [base, replace(base, method=m)]
        for g in (0.0, 1.6):
            yield (
                "regular",
                [
                    replace(base, faces=4 * n * n, grading=g)
                    for n in (16, 24, 32, 40, 48, 56)
                ],
            )
        fine = replace(base, faces=12544, grading=1.6)
        yield "fine_target", [replace(fine, grid=n) for n in (10, 20, 40)]
        yield "fine_mesh20", [replace(fine, grid=20, faces=n) for n in (9216, 12544)]
        yield "fine_method", [fine, replace(fine, method="higher")]
        for n in (4096, 6400, 9216, 12544):
            yield "grading", [replace(base, faces=n, grading=g) for g in (0.0, 1.6)]
        for n in (400, 1024):
            single = replace(base, faces=n, part="lower")
            for m in (
                "legacy",
                "probe8",
                "self",
                "edge",
                "touch",
                "near4",
                "near6",
                "wide",
                "split1",
                "split2",
            ):
                if n == 1024 and m == "split2":
                    continue
                yield (
                    "isolated",
                    [replace(single, method="near8"), replace(single, method=m)],
                )


def compare(fields):
    for axis, series in comparisons():
        for a, b in pairwise(series):
            x, y = fields[a], fields[b]
            row = {
                "axis": axis,
                "shape": b.shape,
                "previous": a.stem,
                "current": b.stem,
            }
            volume = b.target.extent**3
            old, new = asdict(measure(x, volume)), asdict(measure(y, volume))
            for key in old:
                row[key] = new[key]
                row[key + "_step"] = variation(old[key], new[key])
            row["changed_signs"] = (
                np.count_nonzero((x < 0) != (y < 0)) if a.grid == b.grid else ""
            )
            row["mean_step_below_2pct"] = int(row["mean_step"] < TOLERANCE)
            yield row


def subdivisions(fields):
    last = None
    for s, n in (("bowls", 400), ("fixed", 1600), ("bowls", 1600)):
        total, lo, hi = [
            fields[Trial(s, n, "full", part)] for part in ("all", "lower", "upper")
        ]
        isolated = lo + hi
        yield {
            "geometry": s,
            "faces": n,
            "mean": total.mean(),
            "isolated": isolated.mean(),
            "interaction": (total - isolated).mean(),
            "negative_samples": np.count_nonzero(total < 0),
            "changed_signs": ""
            if last is None
            else np.count_nonzero((last < 0) != (total < 0)),
        }
        last = total


def profiles(fields):
    for n, g in ((4000, 0.0), (12544, 1.6)):
        for grid in (10, 20, 40):
            t = Trial("bowls", n, "full", grid=grid, grading=g)
            for z, layer in zip(
                t.target.points[:: grid**2, 2], fields[t].reshape(grid, -1)
            ):
                yield {
                    "faces": n,
                    "grading": g,
                    "grid": grid,
                    "z": z,
                    "mean": layer.mean(),
                    "min": layer.min(),
                    "max": layer.max(),
                    "negative_fraction": (layer < 0).mean(),
                }


def box_points(fields):
    full = Trial("box", 3888, "full", grid=4)
    p = full.target.points
    for (x, y, z), target, old, new in zip(
        p, image_density(p), fields[replace(full, method="legacy")], fields[full]
    ):
        yield {"x": x, "y": y, "z": z, "reference": target, "legacy": old, "full": new}


def verified_columns(root, fields):
    folder = root / "mirror"
    require((folder / "columns.exit").read_text().strip() == "0", folder)
    revision = (folder / "columns.revision").read_text().strip()
    require(re.fullmatch(r"[a-f0-9]{40}", revision), folder)
    summaries = []
    layers = []
    for worker in (0, 1):
        directory = folder / f"columns{worker}"
        expected = scans()[worker::2]
        table = rows(directory / "summary.csv")
        require(len(expected) == len(table), directory)
        for scan, row in zip(expected, table):
            require(all(row[k] == str(v) for k, v in asdict(scan).items()), directory)
            data = np.loadtxt(directory / scan.name, delimiter=",")
            require(
                data.shape == (len(scan.z) * scan.grid**2, 3)
                and np.isfinite(data).all(),
                scan,
            )
            np.testing.assert_allclose(
                data[:, 0], data[:, 1] + data[:, 2], atol=2e-13, rtol=1e-12
            )
            u = data[:, 0].reshape(len(scan.z), -1)
            for key, v in analyze(scan, u).items():
                np.testing.assert_allclose(float(row[key]), v, atol=1e-14, rtol=1e-12)
            t = Trial(
                "bowls",
                scan.faces,
                "full",
                grid=scan.grid,
                grading=scan.grading,
                order=scan.order,
            )
            if scan.grid == 20 and t in fields:
                np.testing.assert_allclose(
                    u[10], fields[t][-(scan.grid**2) :], atol=2e-11, rtol=2e-10
                )
            summaries.append({"worker": worker, **row, "revision": revision})
            for z, layer in zip(scan.z, u):
                layers.append(
                    {
                        **asdict(scan),
                        "z": z,
                        "mean": layer.mean(),
                        "min": layer.min(),
                        "max": layer.max(),
                        "negative_fraction": (layer < 0).mean(),
                    }
                )
    return summaries, layers


def verified_controls(fields):
    previous = {}
    for t in matched.cases():
        lower, upper = t.geometry()
        width = float(np.ptp(lower.triangles[:, :, 0]))
        rise = matched.RISE[t.shape]
        area = sheet_area(width, rise, order=48)
        np.testing.assert_allclose(area, 9, atol=2e-12, rtol=0.0)
        gap = upper.triangles[:, :, 2].min() - lower.triangles[:, :, 2].max()
        np.testing.assert_allclose(gap, 1, atol=1e-14, rtol=0.0)
        key = t.shape, t.grading
        metrics = measure(fields[t], t.target.extent**3)
        step = variation(previous[key], metrics.mean) if key in previous else ""
        if t.shape == "flat5":
            baseline = Trial("flat", t.faces, "full", grid=t.grid, grading=t.grading)
            np.testing.assert_allclose(fields[t], fields[baseline], atol=2e-8, rtol=0)
        yield {
            **asdict(t),
            "rise": rise,
            "width": width,
            "smooth_area": area,
            "facet_area": faceted_area(lower),
            "gap": gap,
            "clearance": (gap - t.target.extent) / 2,
            **asdict(metrics),
            "axis": "target" if t.grid == 20 else "mesh",
            "mean_step": step,
        }
        previous[key] = metrics.mean


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic" / args.run_id
    records, fields = collect(root)
    columns, layers = verified_columns(root, fields)
    tables = {
        "runs": records,
        "steps": list(compare(fields)),
        "subdivision": list(subdivisions(fields)),
        "profiles": list(profiles(fields)),
        "box": list(box_points(fields)),
        "columns": columns,
        "outer_layers": layers,
        "matched": list(verified_controls(fields)),
    }
    dest = ROOT / "results/electromagnetic" / args.run_id
    dest.mkdir(parents=True)
    for name, table in tables.items():
        write_rows(dest / (name + ".csv"), table)
        print(name, len(table))


if __name__ == "__main__":
    main()
