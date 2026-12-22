"""Uniform reference cells for dimensional comparisons at zero temperature."""

from math import pi

from scipy.constants import c, elementary_charge, hbar, mu_0

HC = hbar * c
GEV = 1e9 * elementary_charge
FM = 1e-15
GEV_FM = HC / GEV / FM


def reference(length: float, magnetic: bool, flux: int = 0):
    """Uniform plates or compact massless lowest Landau level, one L³ cell."""
    if (
        length <= 0
        or (magnetic and (flux < 1 or flux != int(flux)))
        or (not magnetic and flux)
    ):
        raise ValueError("require positive length and compatible integer flux")
    b = 2 * pi * hbar * flux / (elementary_charge * length**2)
    u = -pi * flux / 6 if magnetic else -(pi**2) / 720
    n = (2 if magnetic else 4) * u
    scale = HC / length**4
    field = b**2 / (2 * mu_0)
    return {
        "model": "compact LLL" if magnetic else "ideal plates",
        "L_m": length,
        "L_inv_GeV": length * GEV / HC,
        "flux": flux,
        "B_T": b,
        "rho_L4": u,
        "N_L4": n,
        "rho_GeV4": u * (HC / length / GEV) ** 4,
        "N_GeV4": n * (HC / length / GEV) ** 4,
        "rho_J_m3": u * scale,
        "N_J_m3": n * scale,
        "E_negative_J": -u * scale * length**3,
        "N_segment_J_m2": n * scale * length,
        "E_field_J": field * length**3,
        "sector_mass_kg": u * scale * length**3 / c**2,
    }
