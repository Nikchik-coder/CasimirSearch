"""Translate finite masks to explicitly conditional device projections in SI."""

import math

import numpy as np
from scipy.constants import c, hbar

# Nominal bulk rho (kg/m3), E (GPa), nu. See CELLULAR.md.
MATERIALS = {
    "Au": (19300, 74, 0.43),
    "Ag": (10490, 82.7, 0.367),
    "Al": (2700, 70.3, 0.34),
}


def shell_count(side, diameter, nearest, lattice):
    """Integer coordinates on a half lattice, inside the eroded device box."""
    if side < diameter or nearest < diameter or diameter <= 0:
        raise ValueError("Invalid pitch or envelope")
    a = nearest * {"sc": 1, "bcc": 2 / math.sqrt(3), "fcc": math.sqrt(2)}[lattice]
    m = 1 + math.floor((side - diameter) * 2 / a + 1.0e-10)
    even, odd = (m + 1) // 2, m // 2
    return {"sc": even**3, "bcc": even**3 + odd**3, "fcc": even**3 + 3 * even * odd**2}[
        lattice
    ]


def project(row, lattice, side, seam=50):
    """An isolated-shell sum or a bulk laminate with finite layer counting.
    Core values are partial integrals. Include a distinct support allowance.
    """
    nm, t = int(row["nm"]), int(row["t"])
    d, w = nm * 1e-9, t * 1e-9
    rho, E, nu = MATERIALS[row["model"]]
    E *= 1.0e9
    vol = side**3
    scale = hbar * c / d**4
    f = 0.01
    if lattice == "film":
        count = math.floor((side - w) / (d + w) + 1.0e-10)
        if count <= 0:
            raise ValueError("No complete layer")
        area = (1 - f) * side**2
        metal = (count + 1) * w * area
        support = f * vol
        void = count * d * area
        mask = void * 0.3
        px, pz = scale * row["px"], scale * row["pz"]
        peak = max(abs(px), abs(pz))
        load = scale * abs(row["load"])
        # Linear clamped panel over an illustrative circular span 10d.
        compliance = (5 * d) ** 4 * 12 * (1 - nu**2) / (64 * E * w**3)
        critical = None
        connected = mask / count * row["occupied"]
        mass_each = w * area * rho
        budget_count = max(0, math.floor(1 / mass_each) - 1)
        pressure = load
    else:
        diameter = d + 2 * w
        count = shell_count(side, diameter, diameter + seam * 1e-9, lattice)
        void = count * math.pi / 6 * d**3
        metal = count * math.pi / 6 * (diameter**3 - d**3)
        support = f * vol
        mask = void * 0.3**3
        px = pz = scale * row["mean"] / 3
        peak = scale * row["peak_stress"]
        load = None
        R = (d + w) / 2
        compliance = (1 - nu) * R**2 / (2 * E * w)
        critical = 2 * E * (w / R) ** 2 / math.sqrt(3 * (1 - nu**2))
        connected = mask / count * row["occupied"]
        budget_count = math.floor(count / (rho * metal))
        pressure = 1.0  # radial compliance per Pa only
    if metal + support + void > vol * (1 + 1e-10):
        raise ValueError("Excess material")
    negative = scale * row["negative"] * mask
    positive = scale * row["positive"] * mask
    signed = scale * row["mean"] * mask
    null = scale * row["mean"] + min(px, pz)
    return {
        "model": row["model"],
        "lattice": lattice,
        "side_m": side,
        "nm": nm,
        "t": t,
        "T": int(row["T"]),
        "separation_nm": 0 if lattice == "film" else seam,
        "N": count,
        "metal_kg": rho * metal,
        "support_kg": rho * support,
        "void_fraction": void / vol,
        "mask_fraction": mask / vol,
        "all_vacuum_fraction": 1 - (metal + support) / vol,
        "negative_fraction": row["occupied"] * mask / vol,
        "largest_component_m3": connected,
        "positive_J": positive,
        "negative_J": negative,
        "signed_J": signed,
        "split_residual_J": positive - negative - signed,
        "device_J_m3": signed / vol,
        "field_kg": -negative / c**2,
        "Pxx_Pa": px * mask / vol,
        "Pzz_Pa": pz * mask / vol,
        "peak_core_Pa": peak,
        "wall_load_Pa": load,
        "core_null": null,
        "device_null": null * mask / vol,
        "random_null": 4 * signed / (3 * vol),
        "J_kg": negative / (rho * metal),
        "per_volume": negative / vol,
        "one_kg_count": budget_count,
        "one_kg_J": negative / count * budget_count,
        "compliance_m_Pa": compliance,
        "flex_ratio_per_Pa": compliance / d,
        "buckle_Pa": critical,
        "displacement_m": compliance * pressure if lattice == "film" else None,
        "supported_partial_kg": rho * (metal + support) + signed / c**2,
    }


def frontier(rows):
    """Seven simultaneous objectives. Equal performance retains both candidates."""
    a = np.array(
        [
            [
                r["negative_J"],
                r["per_volume"],
                r["J_kg"],
                -r["device_null"],
                r["largest_component_m3"],
                r["T"],
                -r["flex_ratio_per_Pa"],
            ]
            for r in rows
        ]
    )
    if not np.isfinite(a).all():
        raise ValueError("Nonfinite objective")
    for row, x in zip(rows, a, strict=True):
        if not ((a >= x).all(1) & (a > x).any(1)).any():
            yield row
