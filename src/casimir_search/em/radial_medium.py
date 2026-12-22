"""Neutral induced stress between two homogeneous half-spaces in radius."""

import numpy as np
from scipy.constants import Boltzmann, c, hbar

from .films import dispersion
from .interiors import unit_rule
from .radial_stress import propagation


def medium(
    a,
    R,
    r,
    length,
    model,
    modes,
    order,
    cutoff,
    *,
    temperature=0.0,
    interface_changes=False,
):
    """Rows are outer only, both interfaces and the opposite subtraction order."""
    r = np.atleast_1d(r)
    if interface_changes:
        if not (
            0 < a < R
            and np.array_equal(r, [a, R])
            and min(length, modes, order, cutoff) > 0
        ):
            raise ValueError("Surface differences require both nonzero interfaces")
    elif not 0 <= a < r.min() <= r.max() < R or min(length, modes, order, cutoff) <= 0:
        raise ValueError("Check vacuum radii and physical unit")
    if not np.isfinite(temperature) or temperature < 0:
        raise ValueError("Invalid temperature")
    if temperature:
        step = 2 * np.pi * Boltzmann * temperature * length / (hbar * c)
        if cutoff / step > 5000:
            raise ValueError(
                "Use a colder-limit quadrature or split the Matsubara rule"
            )
        k = np.arange(0, cutoff, step)[:, None]
        w = np.full_like(k, step)
        w[0] *= 0.5
    else:
        x, w = unit_rule(order)
        k = cutoff * x[:, None] ** 2
        w = w[:, None] * 2 * cutoff * x[:, None]
    weight = w / (8 * np.pi**2 * r**3)
    X = k * r
    if model not in ("PEC", "vacuum"):
        z = dispersion(k, length, model)[0]
        km = np.sqrt(k * k + z)
        inv = np.divide(k * k, k * k + z, out=np.zeros_like(k), where=k > 0)
        top = modes + int(np.ceil(np.max(km) * a)) + 50
        T = top + 1 + km * a
        reg = []
        for i in range(top, 1, -1):
            T = i + (km * a) ** 2 / (i + T)
            if i <= modes + 1:
                reg.append(T)
        G = km * R
    result = np.zeros(2) if interface_changes else np.zeros((3, 3, len(r)))
    for l, h, t, b, j, v, g, alpha, beta in propagation(
        a or r.min() / 4, R, r, k, modes
    ):
        if model == "PEC":
            coeff = ((1, 1), (-h / j, -g / b))
        elif model == "vacuum":
            coeff = ((0, 0), (0, 0))
        else:
            H = reg.pop()
            G = l + (km * R) ** 2 / (l + G)
            coeff = [
                ((H * y - h) / (H * y + j), (G * y - g) / (G * y + b)) for y in (1, inv)
            ]

        def F(y, d, l=l):
            tang = np.broadcast_to(l * (l + 1) * y * y, X.shape)
            shared = d * d - X**2 * y * y
            return np.stack((shared + tang, shared - tang, tang))

        for inner, outer in coeff:
            u = inner * alpha if a else 0
            z = outer * beta
            det = 1 - u * z
            if interface_changes:
                # Take only the opposite-wall correction to T_rr at each
                # vacuum face. Never subtract divergent local self terms.
                left = -z * F(1 - u, t + u * v)[1] / det
                right = -u * F(1 - z, v + z * t)[1] / det
                result += (
                    weight
                    * (2 * l + 1)
                    / (t + v)
                    * np.column_stack([left[:, 0], right[:, 1]])
                ).sum(axis=0)
                continue
            single = -z * F(1, t)
            pair = single - u * F(1 - z, v + z * t) / det
            reverse = -u * F(1, v) - z * F(1 - u, t + u * v) / det
            result += (
                weight * (2 * l + 1) / (t + v) * np.stack([single, pair, reverse])
            ).sum(axis=2)
    if not np.isfinite(result).all():
        raise ArithmeticError("Nonfinite field")
    if interface_changes:
        return result
    np.testing.assert_allclose(result[1], result[2], rtol=2e-9, atol=2e-10)
    return result
