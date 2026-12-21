"""Numerical operations used by the FP64 batched field integrator."""

from collections.abc import Callable
from contextlib import nullcontext
from dataclasses import dataclass
from types import ModuleType

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.spatial.distance import cdist


@dataclass(frozen=True)
class Runtime:
    xp: ModuleType
    distance: Callable
    sparse: Callable
    factor: Callable
    whiten: Callable
    host: Callable
    errors: Callable
    sync: Callable


def _cpu_factor(m):
    return cholesky(m, lower=True, check_finite=False)


def _cpu_whiten(f, rhs):
    return solve_triangular(f, rhs, lower=True, check_finite=False)


CPU = Runtime(
    np,
    cdist,
    lambda a: a,
    _cpu_factor,
    _cpu_whiten,
    np.asarray,
    nullcontext,
    lambda: None,
)


def cuda():
    """CuPy's FP64 Cholesky calls cuSOLVER, triangular solves use cuBLAS."""
    import cupy as cp
    import cupyx
    from cupyx.scipy import sparse
    from cupyx.scipy.linalg import solve_triangular as triangular

    # Subtract coordinates before squaring to avoid cancellation at short range.
    norm = cp.ElementwiseKernel(
        "float64 x, float64 y, float64 z, float64 u, float64 v, float64 w",
        "float64 r",
        "r=sqrt((x-u)*(x-u)+(y-v)*(y-v)+(z-w)*(z-w));",
        "pec_distance",
    )

    def distance(a, b):
        return norm(
            a[:, 0, None],
            a[:, 1, None],
            a[:, 2, None],
            b[None, :, 0],
            b[None, :, 1],
            b[None, :, 2],
        )

    def whiten(f, rhs):
        return triangular(f, rhs, lower=True, check_finite=False)

    return Runtime(
        cp,
        distance,
        lambda a: sparse.csc_matrix(a.tocsc()),
        cp.linalg.cholesky,
        whiten,
        cp.asnumpy,
        lambda: cupyx.errstate(linalg="raise"),
        lambda: cp.cuda.get_current_stream().synchronize(),
    )
