"""One-loop small-flow matching and paired statistical estimators."""

from math import exp, log, pi, sqrt

import numpy as np

HC = 0.1973269804  # GeV fm
GEV = 1.602176634e-10
B0 = 11 / (4 * pi) ** 2
B1 = 102 / (4 * pi) ** 4


def spacing(beta):
    if not 5.7 <= beta <= 6.92:
        raise ValueError("outside the scale interpolation")
    x = beta - 6
    return 0.5 * exp(-1.6804 - 1.7331 * x + 0.7849 * x * x - 0.4428 * x**3)


def matching(beta, t, lambda_r0=0.602):
    """Truncated two-loop running at mu = 1/sqrt(8t) and one-loop flow matching."""
    l = -2 * log(sqrt(8 * t) * spacing(beta) * lambda_r0 / 0.5)
    if l <= 0:
        raise ValueError("scale below Lambda")
    g2 = (1 - B1 / B0**2 * log(l) / l) / (B0 * l)
    U = g2 * (1 + 2 * B0 * (7 / 22 + np.euler_gamma / 2 - log(2)) * g2)
    E = (1 + 2 * B0 * 27 / 484 * g2) / (2 * B0)
    if min(U, E) <= 0:
        raise ValueError("unusable matching scale")
    return U, E


FIELDS = ("rho", "pz", "pr", "pphi", "Nz", "Nr", "Nphi", "trace")


def stress(diff, U, E):
    """Input is vacuum-subtracted H ordered t,z,r,phi. Last axis carries components."""
    scalar = diff.mean(axis=-1, keepdims=True)
    tensor = (diff - scalar) / U + scalar / (4 * E)
    rho = -tensor[..., 0:1]
    pressure = tensor[..., 1:]
    return np.concatenate([rho, pressure, rho + pressure, -scalar / E], axis=-1)


def flow_tensor(delta, U, E):
    """Full Euclidean matching. Symmetric last axes in any fixed coordinate order."""
    if delta.shape[-2:] != (4, 4):
        raise ValueError("need a 4x4 tensor")
    scalar = np.trace(delta, axis1=-2, axis2=-1)[..., None, None] / 4
    return delta / U + np.eye(4) * scalar * (1 / (4 * E) - 1 / U)


def jackknife(blocks, fn):
    """One deletion acts on all correlated terms, including the loop denominator."""
    n = len(blocks)
    if n < 4:
        raise ValueError("insufficient blocks")
    avg = blocks.mean(0)
    estimates = fn((n * avg - blocks) / (n - 1))
    return fn(avg), estimates.std(axis=0) * np.sqrt(n - 1)


def wilson(obs, U, E):
    h = obs[..., 1:5] / obs[..., 0:1] - obs[..., 5:6]
    return stress(h, U, E)


def wall(h, U, E):
    tang = h[..., [0, 1, 3]].mean(axis=-1)
    return stress(np.stack([tang, h[..., 2], tang, tang], axis=-1), U, E)


def blocked(obs, group):
    if len(obs) % group:
        raise ValueError("incomplete block")
    return obs.reshape((-1, group) + obs.shape[1:]).mean(axis=1)


def mean_error(groups):
    return groups.std(axis=0, ddof=1) / np.sqrt(len(groups))
