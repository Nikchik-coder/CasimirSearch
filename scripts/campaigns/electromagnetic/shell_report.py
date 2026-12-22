"""Rebuild the signed comparisons, offline map and vector figures from the Git evidence."""

import csv
import json
from pathlib import Path

import numpy as np

from casimir_search.em.radial import ORBIT, SITES, surface
from casimir_search.em.shell import Shell
from casimir_search.em.targets import axes

ROOT = Path(__file__).resolve().parents[3] / "results/electromagnetic/shells-01"
TARGETS = [
    "ball",
    "ellipsoid",
    "cylinder",
    "rod",
    "A",
    "slab",
    "cube45",
    "cube60",
    "cube90",
]
NAMES = [
    "Sphere",
    "Ellipsoid",
    "Cylinder",
    "Box 2×1×1",
    "Cube 0.30",
    "Box 2×2×1",
    "Cube 0.45",
    "Cube 0.60",
    "Cube 0.90",
]


def read(run, table="scores"):
    with (ROOT / (run + "-01") / (table + ".csv")).open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (ROOT / (name + ".csv")).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def scores(run):
    return {(r["level"], r["name"]): r for r in read(run)}


def u(s, label, name):
    return float(s[label, name]["mean"])


def diff(s, label, name, parent):
    return u(s, label, name) - u(s, label, parent)


def sensitivity():
    c = scores("check")
    f = scores("local")
    xyz = surface(SITES, Shell(0.15))
    records = []
    for i, (p, o) in enumerate(zip(xyz, ORBIT, strict=True)):
        j = ORBIT.index(o)
        row = {
            "site": i,
            "orbit": o,
            "x": p[0],
            "y": p[1],
            "z": p[2],
            "direct": diff(c, "map", f"b{i:02d}", "offset") / 0.005,
            "representative": j,
        }
        for width in (0.14, 0.07, 0.035):
            amp = 0.005 if width == 0.14 else 0.0025
            v = c if width == 0.14 else f
            name = f"b{j:02d}" if width == 0.14 else f"{o}-{width}-{amp}"
            half = f"half{j:02d}" if width == 0.14 else f"{o}-{width}-{amp / 2}"
            labs = [
                "dual18",
                "dual16" if width == 0.14 else "dual14",
                "mesh18" if width == 0.14 else "rwg18",
            ]
            a, b, d = [diff(v, label, name, "offset") / amp for label in labs]
            h = diff(v, labs[0], half, "offset") / (amp / 2)
            for k, val in zip(
                ("dual", "previous", "mesh", "half", "slope", "spread"),
                (a, b, d, h, 2 * h - a, max(abs(a - b), abs(a - d), abs(a - h))),
                strict=True,
            ):
                row[f"{k}_{width}"] = val
        records.append(row)
    save("sensitivity", records)
    return records


def paired():
    b = scores("bridges")
    rows = []
    for run in ("free", "targets"):
        s = scores(run)
        for label, name in s:
            if label != "fine18" or "-" not in name:
                continue
            group = name.split("-")[0]
            closed = s[label, name]["kind"] == "A"
            baseline = "independent18" if closed else "flux16"
            mesh = diff(s, "fine18", name, group)
            alt = diff(s, baseline, name, group)
            lock = diff(b, "matched18", name, group)
            second = alt if closed else diff(b, "matched-flux", name, group)
            prev = diff(b, "matched12", name, group)
            improved = (
                (
                    diff(s, "accuracy", name, group)
                    if run == "targets"
                    else diff(b, "accurate", "exact-" + name, "exact-A")
                )
                if closed
                else second
            )
            vals = [lock, prev, second, improved]
            # Changes within one fixed numerical comparison only.
            span = max(vals) - min(vals)
            rows.append(
                {
                    "group": group,
                    "challenger": name,
                    "mesh18": mesh,
                    "alternative": alt,
                    "matched12": prev,
                    "matched18": lock,
                    "check": second,
                    "refined": improved if closed else "",
                    "spread": span,
                    "decision": "parent favored"
                    if min(vals) > span
                    else "unresolved"
                    if max(vals) >= -span
                    else "candidate favored",
                }
            )
    save("paired", rows)
    return rows


def select():
    free = scores("free")
    check = scores("check")
    b = scores("bridges")
    t = scores("targets")
    models = []
    for name, title in zip(TARGETS, NAMES, strict=True):
        base = name == "A"
        design = check["dual18", "offset"] if base else t["accuracy", name]
        models.append(
            (
                title + " · offset",
                design,
                "free" if base else "targets",
                name + "-fine18",
            )
        )
    models[0], models[4] = models[4], models[0]
    for name, k in (("sphere", 0.0), ("cube", 0.5)):
        models.append(
            (
                name.title() + " · cube target",
                check["dual18", name],
                "verify",
                f"A30-{k:.7f}-local18",
            )
        )
    for name in ("B0.05", "B0.10", "B0.20", "C0.02", "C0.05", "C0.10"):
        models.append(
            (
                ("Port " if name[0] == "B" else "Seam ") + name[1:] + " L",
                free["fine18", name],
                "free",
                name + "-fine18",
            )
        )
    for name in ("handle", "overlap"):
        models.append(
            (
                name.title() + " · pilot",
                b["pilot-rwg16", name],
                "bridges",
                name + "-pilot-rwg16",
            )
        )
    data = []
    for title, r, source, filename in models:
        with np.load(ROOT / (source + "-01") / (filename + ".npz")) as f:
            p, idx = np.unique(
                f["triangles"].reshape(-1, 3), axis=0, return_inverse=True
            )
        s = Shell(float(r["side"]) / 2, side=float(r["side"]), target=r["target"])
        data.append(
            dict(
                title=title,
                v=p.round(6).tolist(),
                faces=idx.reshape(-1, 3).tolist(),
                half=(
                    axes(s) if s.target != "cube" else np.full(3, s.side / 2)
                ).tolist(),
                target=s.target,
                method="Dual sources" if r["solver"] == "dual" else "RWG panels",
                **{
                    key: float(r[key])
                    for key in (
                        "mean",
                        "area",
                        "electric",
                        "magnetic",
                        "min_mean_null",
                        "components",
                        "clearance",
                        "scale",
                    )
                },
            )
        )
    return data


def spectrum():
    data = read("check", "spectra")
    lines = {}
    for name in ("offset", "sphere", "cube"):
        rows = [r for r in data if r["level"] == "dual18" and r["name"] == name]
        lines[name] = np.array(
            [
                [
                    float(r["kappa"]),
                    *[
                        float(r[k]) / float(r["weight"])
                        for k in ("electric", "magnetic", "total")
                    ],
                ]
                for r in rows
            ]
        )
    return lines


def vector(title, desc, parts, height=475):
    return (
        f'''<svg xmlns="http://www.w3.org/2000/svg" width="960" height="{height}" viewBox="0 0 960 {height}" role="img">
<title>{title}</title><desc>{desc}</desc>
<rect width="100%" height="100%" fill="white"/>
<g fill="#172d43" font-family="DejaVu Sans, sans-serif" font-size="16"><text x="30" y="39" font-size="23" font-weight="bold">{title}</text><text x="30" y="69">{desc}</text>
'''
        + "\n".join(parts)
        + "</g></svg>\n"
    )


def rankings():
    """Order the same six equal-volume targets independently for each metric."""
    rows = []
    for group in TARGETS[:6]:
        if group == "A":
            a = scores("check")
            label = "offset"
            source, mesh, prev = (
                a["dual18", label],
                a["mesh18", label],
                a["mesh14", label],
            )
        else:
            a = scores("targets")
            source, mesh, prev = (
                a["accuracy", group],
                a["fine18", group],
                a["fine14", group],
            )
        row = {"target": group}
        for key in ("mean", "min_mean_null", "T11", "T22", "T33", "area"):
            row[key] = float(source[key])
            row["mesh_" + key] = float(mesh[key])
            row["previous_" + key] = float(prev[key])
        rows.append(row)
    for metric in ("mean", "min_mean_null"):
        for rank, r in enumerate(sorted(rows, key=lambda x, m=metric: x[m]), 1):
            r[metric + "_rank"] = rank
    save("equal_volume", rows)
    return rows


def sensitivity_figure(sens):
    parts = []
    names = {
        "002": "Face center",
        "012": "Face flank",
        "022": "Edge center",
        "112": "Face diagonal",
        "122": "Near corner",
        "222": "Corner",
    }
    reps = {r["orbit"]: r for r in sens if r["representative"] == r["site"]}
    for i, angle in enumerate(("30.7°", "21.6°", "15.2°")):
        x = 175 + 261 * i
        parts.append(f'<text x="{x}" y="108" font-weight="bold">{angle} cap</text>')
        for tick in (0, 0.04, 0.08):
            p = x + tick * 2710
            parts.append(
                f'<path d="M{p} 124v254" stroke="#c3cdd5"/><text x="{p}" y="403" text-anchor="middle">{tick:.2f}</text>'
            )
        for j, (o, label) in enumerate(names.items()):
            v = reps[o]
            width = (0.14, 0.07, 0.035)[i]
            y = 144 + j * 43
            if i == 0:
                parts.append(f'<text x="23" y="{y + 5}">{label}</text>')
            m = x + 2710 * v[f"mesh_{width}"]
            d = x + 2710 * v[f"dual_{width}"]
            parts.append(
                f'<path d="M{x} {y}h{d - x}" stroke="#c1dfdf" stroke-width="8"/><rect x="{m - 4}" y="{y + 1}" width="8" height="8" fill="#b3471b"/><circle cx="{d}" cy="{y - 4}" r="5" fill="#087e82"/>'
            )
    parts.append(
        '<circle cx="32" cy="446" r="5" fill="#087e82"/><text x="45" y="451">Dual sources</text><rect x="206" y="442" width="8" height="8" fill="#b3471b"/><text x="227" y="451">Panel currents</text><text x="456" y="451">Positive values mean weaker negative density.</text>'
    )
    (ROOT / "sensitivity.svg").write_text(
        vector(
            "Cost of a localized outward displacement",
            "ΔU / peak displacement in ℏc / L⁵, at n = 18. Cap angle measures angular support from its center.",
            parts,
        )
    )


def figures(sens):
    sensitivity_figure(sens)

    t = scores("targets")
    c = scores("check")
    parts = []
    for i, (key, name) in enumerate(zip(TARGETS, NAMES, strict=True)):
        y = 115 + 38 * i + (20 if i >= 6 else 0)
        val = -u(t, "accuracy", key) if key != "A" else -u(c, "dual18", "offset")
        panel = -u(t, "fine18", key) if key != "A" else -u(c, "mesh18", "offset")
        color = "#087e82" if i < 6 else "#3661a0"
        parts.append(
            f'<text x="30" y="{y + 6}">{name}</text><rect x="182" y="{y - 11}" width="{val * 1080:.3f}" height="22" fill="{color}"/><path d="M{182 + panel * 1080:.3f} {y - 14}v28" stroke="#181826" stroke-width="2"/><text x="816" y="{y + 6}">−{val:.6f}</text>'
        )
    parts.append(
        '<path d="M30 335h895" stroke="#c3cdd5"/><text x="30" y="493">Blue bars vary cube volume. Black ticks show the independently solved, clearance-corrected mesh.</text>'
    )
    (ROOT / "targets.svg").write_text(
        vector(
            "Mean density inside the uniform offset  ·  ℏc / L⁴",
            "Green bars compare equal volumes of 0.027 L³. Every target has 0.35 L minimum clearance.",
            parts,
            518,
        )
    )
    lines = spectrum()
    parts = []
    for col, name in enumerate(("sphere", "cube")):
        x0 = 85 + col * 456
        parts.append(
            f'<text x="{x0}" y="110" font-weight="bold">Offset minus {name}</text>'
        )
        diff = lines["offset"][:, 1:] - lines[name][:, 1:]
        x = lines["offset"][:, 0]
        for j in range(-3, 3):
            y = 235 - 45 * j
            parts.append(
                f'<path d="M{x0} {y}h370" stroke="#b4c4d2"/><text x="{x0 - 10}" y="{y + 5}" text-anchor="end">{j * 0.05:.2f}</text>'
            )
        for j in range(0, 21, 5):
            parts.append(
                f'<text x="{x0 + 18.5 * j}" y="402" text-anchor="middle">{j}</text>'
            )
        for j, color in enumerate(("#c15520", "#2862a2", "#141f33")):
            points = " ".join(
                f"{x0 + 18.5 * k:.1f},{235 - 900 * v:.1f}"
                for k, v in zip(x, diff[:, j], strict=True)
                if k <= 20
            )
            parts.append(
                f'<polyline points="{points}" stroke="{color}" fill="none" stroke-width="{2.7 if j != 2 else 3.5}"/>'
            )
    parts.append(
        '<text x="72" y="448" fill="#c15520">Electric</text><text x="185" y="448" fill="#2862a2">Magnetic</text><text x="320" y="448">Total</text><text x="541" y="448">Imaginary wavenumber κL</text>'
    )
    (ROOT / "spectrum.svg").write_text(
        vector(
            "Where the energy difference accumulates",
            "Change in mean density per unit κL. Same cubic target, quadrature and clearance for every shell.",
            parts,
        )
    )
    bands = []
    for name in lines:
        raw = [
            r
            for r in read("check", "spectra")
            if r["level"] == "dual18" and r["name"] == name
        ]
        for lo, hi in ((0, 2), (2, 5), (5, 10), (10, 40)):
            bands.append(
                dict(
                    name=name,
                    lo=lo,
                    hi=hi,
                    **{
                        k: sum(float(r[k]) for r in raw if lo <= float(r["kappa"]) < hi)
                        for k in ("electric", "magnetic", "total")
                    },
                )
            )
    save("bands", bands)


if __name__ == "__main__":
    sens = sensitivity()
    figures(sens)
    pairs = paired()
    data = {
        "models": select(),
        "sites": sens,
        "comparisons": pairs,
        "ranking": rankings(),
    }
    template = Path(__file__).with_name("shell_view.html").read_text()
    (ROOT / "report.html").write_text(
        template.replace(
            "/*DATA*/", json.dumps(data, allow_nan=False, separators=(",", ":"))
        )
    )
