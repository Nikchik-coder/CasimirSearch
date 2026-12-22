"""Matched statistics for an evolution archive, without device or file I/O."""

from itertools import permutations

import numpy as np

from casimir_search.em.ranking import OBJECTIVES

PAIRED = ("medium", "fine", "spatial", "target", "alternate", "flux24", "flux32")
CHANGES = {
    "mesh": ("medium", "fine"),
    "volume": ("fine", "spatial"),
    "frequency": ("spatial", "target"),
    "diagonal_and_spacing": ("target", "alternate"),
    "basis_and_mesh": ("target", "flux32"),
    "flux_mesh": ("flux24", "flux32"),
}


def comparison(row, reference):
    """Positive gains favor row. Compute differences before estimating sensitivity."""
    margins = {tag: reference[tag]["mean"] - row[tag]["mean"] for tag in PAIRED}
    terms = {name: abs(margins[a] - margins[b]) for name, (a, b) in CHANGES.items()}
    spread = sum(terms.values())
    margin = margins["target"]
    verdict = "unresolved"
    if min(margins.values()) > 0 and margin > spread:
        verdict = "ahead"
    elif max(margins.values()) < 0 and margin < -spread:
        verdict = "behind"
    return dict(
        trial=row["index"],
        reference=reference["index"],
        **margins,
        gain_percent=100 * margin / abs(reference["target"]["mean"]),
        **terms,
        spread=spread,
        verdict=verdict,
    )


def comparisons(rows):
    return [comparison(r, s) for r, s in permutations(rows, 2)]


def short_list(rows, verified):
    """Keep every candidate. Flag D differences smaller than the paired mesh change."""
    ids = {r["index"] for r in verified}
    ordered = sorted(rows, key=lambda r: r["fine"]["mean"])
    best = ordered[0]
    for rank, row in enumerate(ordered, 1):
        dm = row["medium"]["mean"] - best["medium"]["mean"]
        df = row["fine"]["mean"] - best["fine"]["mean"]
        yield {
            "rank": rank,
            "trial": row["index"],
            "run": row["run"],
            "chart": row["chart"],
            "leader": best["index"],
            "deficit_medium": dm,
            "deficit_fine": df,
            "paired_mesh_change": abs(df - dm),
            "within_mesh_change": df <= abs(df - dm),
            "stage_e": row["index"] in ids,
        }


def contributions(rows):
    for row in rows:
        for method, tags in (
            ("RWG", ("pair44", "lower44", "upper44")),
            ("BDM1", ("flux32", "lower32", "upper32")),
        ):
            pair, lower, upper = [row[t]["mean"] for t in tags]
            yield {
                "trial": row["index"],
                "method": method,
                "pair": pair,
                "lower": lower,
                "upper": upper,
                "interaction": pair - lower - upper,
            }


def level(row, tag):
    return row if tag == "screen" else row[tag]


def boards(history, refined, verified):
    for tag, rows in (
        ("screen", history),
        ("medium", refined),
        ("fine", refined),
        ("spatial", verified),
        ("target", verified),
        ("alternate", verified),
        ("flux32", verified),
    ):
        for metric, sign in OBJECTIVES.items():
            ordered = sorted(rows, key=lambda r: sign * level(r, tag)[metric])
            for i, row in enumerate(ordered[:50], 1):
                yield {
                    "resolution": tag,
                    "objective": metric,
                    "rank": i,
                    "trial": row["index"],
                    "value": level(row, tag)[metric],
                    "population": len(rows),
                }


def pareto(rows):
    """Two minimands. Preserve all exact ties on the efficient frontier."""
    best = np.inf
    last = None
    for r in sorted(rows, key=lambda x: (x["mean"], x["min_mean_null"])):
        key = (r["mean"], r["min_mean_null"])
        if key[1] < best or key == last:
            best, last = key[1], key
            yield r


def history_curves(rows):
    """Per-scramble running best after each batch, excluding shared controls."""
    curves = {}
    counts = {}
    for r in rows:
        run = r["run"]
        if not run:
            continue
        curve = curves.setdefault(run, [])
        counts[run] = counts.get(run, 0) + 1
        batch = [r["stage"], r["generation"]]
        value = min(r["mean"], curve[-1][3]) if curve else r["mean"]
        point = [*batch, counts[run], value]
        if curve and curve[-1][:2] == batch:
            curve[-1] = point
        else:
            curve.append(point)
    return curves
