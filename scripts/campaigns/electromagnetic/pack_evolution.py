"""Audit an entire campaign and publish portable scores, nets, meshes and viewer."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from evolution_analysis import (
    PAIRED,
    boards,
    comparisons,
    contributions,
    history_curves,
    level,
    pareto,
    short_list,
)
from evolution_archive import (
    audit_records,
    portable_trial,
    read_field,
    save_inputs,
    write_stl,
)
from search_stage import reconstruct
from verify_stage import INDEPENDENT, RULES

from casimir_search.em.contacts import certificate
from casimir_search.em.design import BASIS
from casimir_search.em.observables import null_stress
from casimir_search.em.ranking import OBJECTIVES, compare_ranks

INDEX = ("index", "run", "stage", "generation", "chart", "label")
SCORES = (*OBJECTIVES, "negative_volume", "axial_mean_null", "local_min_null")
PROOF = (
    "lower_width",
    "upper_width",
    "lower_area",
    "upper_area",
    "gap_x",
    "gap_y",
    "gap",
    "clearance",
)


def table(path, name, rows):
    data = list(rows)
    with (path / f"{name}.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def pick(row, keys):
    return {k: row[k] for k in keys}


def records(rows, tags):
    for r in rows:
        for tag in tags:
            if tag != "screen" and tag not in r:
                continue
            info = level(r, tag)
            yield {
                **pick(r, INDEX),
                "resolution": tag,
                **pick(info, SCORES),
                "max_control_shift": info.get("max_control_shift", ""),
            }


def coefficients(r):
    nets = r["nets"] if "nets" in r else reconstruct(r).tolist()
    sheets, proof = certificate(r["chart"], nets)
    return {
        **pick(r, INDEX),
        **proof,
        **({"genes": r["genes"]} if "genes" in r else {}),
        "nets": nets,
        "centers": [float(s.profile.evaluate([0.5])[0, 0]) for s in sheets],
    }


def view_case(root, out, r):
    sheets, _ = certificate(r["chart"], reconstruct(r))
    write_stl(out / "stl" / f"trial-{r['index']}.stl", sheets)
    field = read_field(root, r)
    direction = np.linalg.eigh(field.mean(0)[1:, 1:])[1][:, 0]
    if direction[2] < 0:
        direction = -direction
    axis = np.linspace(0, 1, 25)
    stress = null_stress(field, direction)
    np.testing.assert_allclose(
        stress.mean(), r["target"]["min_mean_null"], rtol=0, atol=2e-14
    )
    return {
        **pick(r, INDEX + ("lower_width", "upper_width")),
        "geometry": [s.profile.evaluate(axis).round(10).tolist() for s in sheets],
        "density": field[:, 0, 0].round(11).tolist(),
        "nulls": stress.round(11).tolist(),
        "direction": direction.tolist(),
        "series": {
            tag: pick(level(r, tag), SCORES)
            for tag in ("screen", *PAIRED, "minus", "plus")
            if tag == "screen" or tag in r
        },
    }


def render(root, out, history, verified, stats):
    frontier = list(pareto(history))
    table(out, "pareto", (pick(r, INDEX + SCORES) for r in frontier))
    cases = [view_case(root, out, r) for r in verified]
    data = {
        "cases": cases,
        "comparisons": comparisons(verified),
        "parts": list(contributions(verified)),
        "curves": history_curves(history),
        "cloud": [
            [round(r["mean"], 11), round(r["min_mean_null"], 11)] for r in history
        ],
        "frontier": [r["index"] for r in frontier],
        "stats": stats,
    }
    template = Path(__file__).with_name("evolution.html").read_text()
    encoded = json.dumps(data, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    (out / "report.html").write_text(template.replace("{{DATA}}", encoded))


def pack(root, out):
    validation, history, refined, verified, stats = audit_records(root)
    stats["refinement_rankings"] = {
        tag: compare_ranks(
            [level(r, tag)["mean"] for r in refined],
            [r["fine"]["mean"] for r in refined],
        )
        for tag in ("screen", "medium")
    }
    out.mkdir(parents=True, exist_ok=False)
    (out / "stl").mkdir()
    table(out, "history", (pick(r, INDEX + SCORES + ("key",)) for r in history))
    save_inputs(out / "screened.npz", history)
    table(
        out,
        "holdout",
        (
            {"case": i, "chart": r["chart"], "resolution": tag, **pick(r[tag], SCORES)}
            for i, r in enumerate(validation)
            for tag in ("screen", "fine")
        ),
    )
    table(out, "refinement", records(refined, ("screen", "medium", "fine")))
    table(out, "shortlist", short_list(refined, verified))
    table(
        out, "verification", records(verified, (*RULES, *INDEPENDENT, "minus", "plus"))
    )
    table(out, "leaderboards", boards(history, refined, verified))
    table(out, "comparisons", comparisons(verified))
    table(out, "contributions", contributions(verified))
    table(
        out,
        "constraints",
        (
            {
                **pick(r, INDEX + PROOF),
                **dict(
                    zip(
                        ("lower_center", "upper_center"),
                        coefficients(r)["centers"],
                        strict=True,
                    )
                ),
            }
            for r in refined
        ),
    )
    nets = {
        "degree": 3,
        "knots": BASIS.t.tolist(),
        "sheets": ["lower", "upper"],
        "coordinates": "x=w*(u-0.5), y=w*(v-0.5), z=sign*(0.5+B(u) H B(v)^T)",
        "signs": [-1, 1],
        "verified": [r["index"] for r in verified],
        "refined": [coefficients(r) for r in refined],
    }
    for name, obj in (("coefficients", nets), ("summary", stats)):
        (out / f"{name}.json").write_text(
            json.dumps(obj, allow_nan=False, indent=2) + "\n"
        )
    render(root, out, history, verified, stats)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument(
        "--trial",
        type=int,
        help="Reconstruct one net from a portable results directory",
    )
    args = parser.parse_args()
    if args.trial is None:
        pack(args.root, args.destination)
    else:
        record = portable_trial(args.root / "history.csv", args.trial)
        with args.destination.open("x") as stream:
            print(
                json.dumps(coefficients(record), indent=2, allow_nan=False), file=stream
            )
