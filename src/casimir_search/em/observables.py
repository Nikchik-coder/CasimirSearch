"""Static electromagnetic observables in units with hbar = c = 1."""

import numpy as np


def stress_tensor(covariance):
    """Map the scattered equal-time EE + BB covariance to covariant T_mu,nu."""
    c = np.asarray(covariance, float)
    if c.shape[-2:] != (3, 3) or not np.isfinite(c).all():
        raise ValueError("Expected finite 3 by 3 covariance matrices")
    tensor = np.zeros((*c.shape[:-2], 4, 4))
    energy = np.trace(c, axis1=-1, axis2=-2) / 2
    tensor[..., 0, 0] = energy
    tensor[..., 1:, 1:] = energy[..., None, None] * np.eye(3) - c
    return tensor


def null_stress(tensor, direction=(0, 0, 1)):
    """Evaluate T_mu,nu k^mu k^nu for k=(1,n) with n a unit vector."""
    n = np.asarray(direction, float)
    if n.shape != (3,) or not np.isfinite(n).all() or np.linalg.norm(n) == 0:
        raise ValueError("Expected a finite nonzero 3-vector")
    k = np.r_[1, n / np.linalg.norm(n)]
    return np.einsum("i,...ij,j->...", k, tensor, k)


def minimum_null_stress(tensor):
    """Least null projection over directions for a static state with T_0i = 0."""
    return tensor[..., 0, 0] + np.linalg.eigvalsh(tensor[..., 1:, 1:])[..., 0]


def infinite_plates(gap):
    """Exact vacuum stress between parallel PEC planes normal to z."""
    if not np.isfinite(gap) or gap <= 0:
        raise ValueError("Expected positive separation")
    return -(np.pi**2) / (720 * gap**4) * np.diag([1.0, -1.0, -1.0, 3.0])
