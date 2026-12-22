"""Embed selected calculated trajectories and all scaling series in one HTML file."""

import json
from pathlib import Path

import numpy as np
from tunnel_analysis import ROOT, harmonics, paths, read

from casimir_search.em.tunnels import D, bore


def track(r, z, f):
    L = r["scale"] * D
    periodic = "eps" in r
    name = r.get("name", "period")
    t = np.linspace(0, 1, 1 + max(160, int(L / 125) * 16))
    if periodic:
        radius = D * (1 - r["eps"] * np.cos(t * 2 * np.pi)) / (1 - r["eps"])
        z, f = z[::10], f[::10]
    elif name.startswith("twist"):
        turns = name.split("_")[1]
        radius = D * (
            1
            + (
                0.83
                + (
                    0
                    if turns == "None"
                    else 0.36 * np.cos(2 * np.pi * float(turns) * t)
                )
            )
            * np.sin(t * np.pi) ** 2
        )
    else:
        radius = bore(name, t)
    if name.startswith("twist") and turns != "None":
        other = D * (
            1
            + (0.83 - 0.36 * np.cos(2 * np.pi * float(turns) * t))
            * np.sin(t * np.pi) ** 2
        )
    else:
        other = radius
    if not periodic:
        mask = abs(z) <= L / 2 + 200
        z, f = z[mask], f[mask]

    def data(x):
        return [float(f"{v:.7g}") for v in x]

    fields = (
        "scale",
        "negative",
        "positive",
        "ratio",
        "span",
        "repay",
        "end_share",
        "between",
        "T",
        "bath",
        "oxide",
        "metal",
        "eps",
    )
    return dict(
        **{k: r.get(k) for k in fields},
        periodic=periodic,
        name=name,
        z=data(z),
        f=data(f),
        r=data(radius),
        bottom=data(other),
    )


def charts():
    paths_by_id = paths()
    waves = list(harmonics())
    paths_by_id.update({r["path"]: (r, z, f) for r, z, f in waves})
    tracks = {}
    groups = {}

    def add(group, name, key):
        groups.setdefault(group, []).append([name, key])
        tracks[key] = track(*paths_by_id[key])

    for material in ("PEC", "Al"):
        for amp in (".02", ".0002685791502314169", ".002"):
            for count in (32, 16, 8, 4, 2, 1):
                key = next(
                    k
                    for k, (r, *_) in paths_by_id.items()
                    if r.get("name") == f"ripple_{count}_0{amp}"
                    and r["metal"] == material
                )
                add(
                    f"Open ripples · {material}",
                    f"{count} × 125 nm · {float(amp) * 100:.5g}%",
                    key,
                )
    for i, floor in enumerate((1, 10, 30, 50)):
        add("Periodic · PEC", f"Floor {floor} nJ/m² · 125 nm", f"wave-{24 + i}")
    for e in (0.002, 0.02, 0.08):
        for r, z, f in waves[:24]:
            if r["eps"] == e:
                add(
                    "Periodic · PEC",
                    f"{40 * r['scale']:g} nm · {100 * e:g}%",
                    r["path"],
                )
    for key, label in (
        ("refine-410", "Al · surface currents"),
        ("pair-2", "Al · volume"),
        ("refine-422", "Al · 300 K"),
        ("pair-44", "Al · 300 K · 3 nm film"),
        ("refine-767", "PEC · surface currents"),
        ("pair-11", "PEC · volume"),
    ):
        add("Optimized splines", label, key)
    curves = {}
    fits = read("fits")
    for name in ("cosine", "drift", "flare", "waves", "spline", 0.002, 0.02, 0.08):
        series = []
        for key, (r, z, f) in paths_by_id.items():
            if (r.get("name") or r.get("eps")) != name:
                continue
            if type(name) == str:
                add("Long tapers · PEC", f"{name.title()} · L/d = {r['scale']:g}", key)
            if r["span"] > 0:
                series.append([r["span"], r["avg"], key, r["scale"]])
        fit = next(v for v in fits if v["family"] == name and v["abscissa"] == "span")
        curves[name.title() if type(name) == str else f"Periodic · {100 * name:g}%"] = {
            "pts": sorted(series),
            "fit": fit,
        }
    for key, (r, *_) in paths_by_id.items():
        if r.get("name", "").startswith("twist_"):
            turns = r["name"][6:]
            add(
                "Helical sheet · PEC",
                f"{'Circular' if turns == 'None' else turns + ' turns'} · L/d = {r['scale']:g}",
                key,
            )
    checks = {r["path"]: r for r in read("bounds") if r["path"] in tracks}
    return {"tracks": tracks, "groups": groups, "curves": curves, "checks": checks}


if __name__ == "__main__":
    template = Path(__file__).with_name("tunnel_view.html").read_text()
    (ROOT / "report.html").write_text(
        template.replace(
            '"DATA_HERE"', json.dumps(charts(), allow_nan=False, separators=(",", ":"))
        )
    )
