"""Three independent target-region objectives and mesh ranking diagnostics."""

import numpy as np
from scipy.stats import rankdata

from .metrics import measure
from .observables import minimum_null_stress, null_stress

# Multiply by the sign to convert each objective to a minimization.
OBJECTIVES = {"mean": 1, "negative_magnitude": -1, "min_mean_null": 1}


def scores(tensor, volume):
    """Choose one common null direction for the whole region after averaging."""
    t = np.asarray(tensor, dtype=float)
    if t.ndim != 3 or t.shape[1:] != (4, 4) or not np.isfinite(t).all():
        raise ValueError("Expected finite static stress tensors")
    m = measure(t[:, 0, 0], volume)
    return {
        "mean": m.mean,
        "negative_magnitude": -m.negative_energy,
        "negative_volume": m.negative_volume,
        "min_mean_null": float(minimum_null_stress(t.mean(0))),
        "axial_mean_null": float(null_stress(t).mean()),
        "local_min_null": float(minimum_null_stress(t).min()),
    }


def compare_ranks(early, late, top=5):
    """Compare losses on the same panel of designs. Ties at cutoff are ambiguous."""
    a, b = np.asarray([early, late], dtype=float)
    if a.ndim != 1 or not 1 <= top < len(a) or not np.isfinite([a, b]).all():
        raise ValueError("Expected matched finite scores and a valid top count")
    r, s = rankdata(a), rankdata(b)
    rho = float(np.corrcoef(r, s)[0, 1]) if min(np.ptp(r), np.ptp(s)) > 0 else None

    def leaders(x):
        cutoff = np.sort(x)[top - 1]
        return set(np.flatnonzero(x <= cutoff))

    first, second = leaders(a), leaders(b)
    ties = max(len(first), len(second)) > top
    return {
        "spearman": rho,
        "top_overlap": len(first & second),
        "cutoff_ties": ties,
        "rank_pass": bool(
            rho is not None and rho >= 0.98 and first == second and not ties
        ),
    }
