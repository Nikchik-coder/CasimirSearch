"""Mattis-Bardeen intraband correction for the NbTiN sensitivity study.
Bimonte, arXiv:1902.09136 appendix. All frequency arguments as energies (eV).
"""

from dataclasses import dataclass

import numpy as np
from scipy.constants import c, e, hbar, k

from .interiors import unit_rule


@dataclass(frozen=True)
class Nitride:
    temperature: float
    superconducting: bool = True
    core: float = 1.0
    order: int = 12
    tc: float = 13.6
    plasma: float = 5.33
    damping: float = 0.465 / 1.12

    def correction(self, xi):
        T = self.temperature
        a = np.asarray(xi, float)
        if T < 0 or (a < 0).any() or self.core < 1:
            raise ValueError("Invalid response")
        if not self.superconducting or T >= self.tc:
            return np.zeros_like(a)
        delta = (
            1.764
            * k
            / e
            * self.tc
            * np.sqrt(1 - T / self.tc)
            * (0.9963 + 0.7735 * T / self.tc)
        )
        gamma = self.damping
        x, w = unit_rule(self.order)
        eps = delta * np.exp((np.arange(-26, 15)[:, None] + x).ravel())
        E = np.hypot(eps, delta)
        weight = 2 * np.tile(w, 41) * eps / E
        if T:
            weight *= np.tanh(E * e / (2 * k * T))
        out = np.zeros(a.size)
        static = a.ravel() == 0
        # Narrow xi->0 term plus regular part at zero.
        out[static] = np.pi * delta / gamma * (
            np.tanh(delta * e / (2 * k * T)) if T else 1.0
        ) - weight @ (2 * delta**2 / (gamma**2 + 4 * eps**2))
        for ids in np.array_split(np.flatnonzero(~static), 1 + a.size // 192):
            z = 1j * a.ravel()[ids, None]
            Q = np.sqrt(eps**2 + z * (2 * E + z))
            A = eps**2 + 2 * delta**2 + E * z
            G = (eps**2 * Q + (Q + 1j * gamma) * A) / (
                Q * (-z * (2 * E + z) + gamma**2 - 2j * gamma * Q)
            )
            out[ids] = G.real @ weight
        return out.reshape(a.shape)

    def __call__(self, z, length):
        unit = hbar * c / (length * e)
        xi = z * unit
        gamma = self.damping if self.temperature < 300 else 0.465
        return (self.core - 1) * z * z + (self.plasma / unit) ** 2 * (
            xi / (xi + gamma) + self.correction(xi)
        )
