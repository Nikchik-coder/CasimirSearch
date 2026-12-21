"""Device-specific operations for the dense boundary solve."""

from collections.abc import Callable
from contextlib import nullcontext
from dataclasses import dataclass
from types import ModuleType

import numpy as np
from scipy.linalg import solve
from scipy.spatial.distance import cdist


@dataclass(frozen=True)
class DenseBackend:
    arrays: ModuleType
    distance: Callable
    solve: Callable
    to_host: Callable
    error_context: Callable


def _cpu_solve(matrix, rhs):
    return solve(matrix, rhs, check_finite=False, assume_a="gen")


CPU = DenseBackend(np, cdist, _cpu_solve, np.asarray, nullcontext)


def cuda_backend():
    # Keep CUDA entirely optional for CPU installations.
    import cupy as cp
    import cupyx

    def distance(a, b):
        squared = (a * a).sum(1)[:, None] + (b * b).sum(1)[None, :] - 2 * a @ b.T
        return cp.sqrt(cp.maximum(0, squared))

    return DenseBackend(
        cp,
        distance,
        cp.linalg.solve,
        cp.asnumpy,
        lambda: cupyx.errstate(linalg="raise"),
    )
