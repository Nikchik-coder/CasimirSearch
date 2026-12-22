"""Rebuild paired slope data, transition cuts and the offline surface atlas."""

import base64
import csv
import json
from pathlib import Path

import numpy as np

from casimir_search.em.radial import SITES, unit
from casimir_search.em.shell import Shell, build
from casimir_search.em.trace_currents import torus

OUT = Path("results/electromagnetic/gradient-01")
NAMES = {
    "cube30": "Cube · 0.30 L",
    "cube45": "Cube · 0.45 L",
    "cube60": "Cube · 0.60 L",
    "cube90": "Cube · 0.90 L",
    "ball": "Ball",
    "cylinder": "Cylinder",
    "ellipsoid": "Ellipsoid · 2:1:0.75",
    "rod": "Box · 2:1:1",
    "slab": "Box · 2:2:1",
    "needle": "Ellipsoid · 10:1:1",
    "ring": "Ring torus",
}


def save(name, rows):
    with (OUT / name).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def comparisons():
    with (OUT.parent / "shells-01/sensitivity.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    data = []
    for width in (0.14, 0.07, 0.035):
        entries = []
        for i, row in enumerate(rows):
            assert int(row["site"]) == i
            entries.append(
                {
                    "site": i,
                    "orbit": row["orbit"],
                    "width": width,
                    "direct": float(row["direct"]) if width == 0.14 else "",
                    "rep": int(row["representative"]),
                    "slope": float(row[f"slope_{width}"]),
                    "paired_RWG": float(row[f"mesh_{width}"]),
                }
            )
        for key in [
            "current-cube30-12",
            "current-cube30-18",
            "source-cube30-14",
            "source-cube30-22",
        ]:
            with np.load(OUT / f"{key}.npz") as f:
                u = unit(f["xyz"])
                normal_motion = (u * f["normal"]).sum(1)
                cap = np.maximum(0, 1 - (1 - u @ unit(SITES).T) / width) ** 3
                slopes = cap.T @ (normal_motion * f["grad"].sum(1) * f["area"])
                for entry, val in zip(entries, slopes, strict=True):
                    entry[key] = float(val)
        data += entries
    save("caps.csv", data)


def model(target):
    if target == "ring":
        major = 0.69
        return torus(
            major, 0.35 + np.sqrt(0.027 / (2 * np.pi**2 * major)), 16
        ).triangles
    if target.startswith("cube"):
        side = int(target[4:]) / 100
        s = Shell(side / 2, side)
    else:
        s = Shell(0.15, target=target)
    return build(s, 18)[0][0].triangles


def atlas():
    packed = []
    table = []
    for target, label in NAMES.items():
        record = {"target": target}
        for level in (12, 18):
            with np.load(OUT / f"current-{target}-{level}.npz") as f:
                g = f["grad"].sum(1)
                for key, val in zip(
                    ["min", "max", "sum", "mean"],
                    [g.min(), g.max(), f["area"] @ g, f["spec"].sum()],
                    strict=True,
                ):
                    record[f"{key}_{level}"] = val
                if level == 18:
                    tri = model(target)
                    np.testing.assert_allclose(tri.mean(1), f["xyz"], atol=2e-12)
                    vertices, idx = np.unique(
                        tri.reshape(-1, 3), axis=0, return_inverse=True
                    )

                    def code(a, dtype):
                        return base64.b64encode(a.astype(dtype).tobytes()).decode()

                    packed.append(
                        {
                            "name": label,
                            "vertices": code(vertices, "<f4"),
                            "faces": code(idx, "<u2"),
                            "fields": code(np.c_[g, f["grad"]], "<f4"),
                            "area": float(f["area"].sum()),
                            "slope": record["sum_18"],
                            "coarse": record["sum_12"],
                        }
                    )
        table.append(record)
    save("maps.csv", table)
    template = Path(__file__).with_name("gradient_view.html").read_text()
    template = template.replace("<!--CUTS-->", (OUT / "transitions.svg").read_text())
    (OUT / "report.html").write_text(
        template.replace("/*DATA*/", json.dumps(packed, ensure_ascii=False))
    )


def page(title, sub, body, H=447):
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="{H}" viewBox="0 0 1000 {H}" role="img">
<title>{title}</title><desc>{sub}</desc><rect width="100%" height="100%" fill="#fff"/>
<g font-family="DejaVu Sans, sans-serif" fill="#132f40" font-size="15">
<text x="29" y="41" font-weight="bold" font-size="24">{title}</text><text x="30" y="73">{sub}</text>
{"".join(body)}</g></svg>'''


def nested():
    r = np.genfromtxt(OUT / "hollow.csv", names=True, delimiter=",")
    q = r[r["n"] == 10]
    R = q["R"][0]
    body = []
    for v, color in [
        (R, "#234059"),
        (0.41300152, "#07847f"),
        (0.4, "#07847f"),
        (0.05, "#c14b29"),
    ]:
        body.append(
            f'<circle cx="185" cy="248" r="{v * 175:.5f}" fill="none" stroke="{color}" stroke-width="2.8"/>'
        )
    for x, y, x2, y2, txt in [
        (186, 115, 319, 118, "Outer PEC"),
        (247, 212, 319, 185, "Target"),
        (193, 248, 319, 263, "Inner PEC"),
    ]:
        body.append(
            f'<path d="M{x} {y}L{x2 - 7} {y2 - 4}" stroke="#637982"/><text x="{x2}" y="{y2}">{txt}</text>'
        )
    body.append('<text x="67" y="416">Meridional section, to scale</text>')
    for i in range(4):
        y = 355 - i * 72
        body.append(
            f'<path d="M524 {y}H950" stroke="#bcccd2"/><text x="512" y="{y + 5}" text-anchor="end">{i}.0</text>'
        )
    for i in range(6):
        body.append(
            f'<text x="{524 + 84 * i}" y="380" text-anchor="middle">{i / 100:.2f}</text>'
        )
    body.append(
        '<text x="735" y="414" text-anchor="middle">Inner conductor radius  a / L</text><text x="524" y="111">ΔU  [10⁻³ ℏc / L⁴]</text>'
    )
    pts = [
        (524 + 8400 * x, 355 - 72000 * y)
        for x, y in [(0, 0), *zip(q["a"][::-1], q["delta"][::-1])]
    ]
    body.append(
        '<polyline fill="none" stroke="#c14b29" stroke-width="2.5" points="'
        + " ".join(f"{x:.3f},{y:.3f}" for x, y in pts)
        + '"/>'
    )
    for x, y in pts:
        body.append(f'<circle cx="{x}" cy="{y}" r="4.3" fill="#c14b29"/>')
    body.append(
        '<text x="570" y="168">Offset  +0.002926</text><path d="M733 164L931 147" stroke="#c14b29"/>'
    )
    (OUT / "hollow.svg").write_text(
        page(
            "Filling the central void raises the mean energy",
            "Fixed hollow target and outer wall. ΔU is the cost of the inner PEC sphere relative to an empty center.",
            body,
        )
    )


def transitions():
    body = []
    rows = []
    for j in (0, 1):
        left = 70 + j * 476
        # Along (1, t, 0) the flat face ends at t=.3. Along (1, 1, t) use t/sqrt(2).
        change = (
            np.arctan(
                0.3 / (1 if j == 0 else np.sqrt(2) * (0.15 + 0.35 / np.sqrt(2)) / 0.5)
            )
            * 180
            / np.pi
        )
        end = 45 if j == 0 else np.arctan(1 / np.sqrt(2)) * 180 / np.pi

        def px(x, start=left, span=end):
            return start + 390 * x / span

        body.append(
            f'<rect x="{left}" y="129" width="{px(change) - left}" height="221" fill="#eff3f6"/>'
        )
        for k in (0.4, 0.6, 0.8, 1.0, 1.2):
            y = 350 - 260 * (k - 0.4)
            body.append(
                f'<path d="M{left} {y}h390" stroke="#cfdce1"/><text x="{left - 10}" y="{y + 5}" text-anchor="end">{k:.1f}</text>'
            )
        body.append(
            f'<path d="M{px(change)} 129v221" stroke="#243445" stroke-dasharray="4 4"/>'
        )
        for x, t in [
            (left, "Face" if not j else "Edge"),
            (px(change) + 13, "Edge" if not j else "Corner"),
        ]:
            body.append(f'<text x="{x}" y="115" font-weight="bold">{t}</text>')
        for angle in [0, 10, 20, 30, end]:
            body.append(
                f'<text x="{px(angle)}" y="374" text-anchor="middle">{angle:.1f}°</text>'
            )
        for lev, color in [(12, "#c14b29"), (18, "#067b79")]:
            with np.load(OUT / f"current-cube30-{lev}.npz") as f:
                # Take exactly one representative row of adjacent facet centers.
                x, y, z = f["xyz"].T
                v = f["grad"].sum(1)
                mask = (x > 0) & (y > 0) & (z > 0) & (x > y) & (y > z)
                if j == 0:
                    t = np.arctan2(y, x)
                    dist = z / x
                else:
                    t = np.arctan2(z, np.hypot(x, y))
                    dist = (x - y) / x
                idx = np.where(mask & (dist < np.tan(np.pi / (2 * lev)) * 0.88))[0]
                for i in idx[np.argsort(t[idx])]:
                    angle = np.degrees(t[i])
                    rows.append(
                        {
                            "cut": j,
                            "n": lev,
                            "angle": angle,
                            "x": x[i],
                            "y": y[i],
                            "z": z[i],
                            "G": v[i],
                            "GE": f["grad"][i, 0],
                            "GB": f["grad"][i, 1],
                        }
                    )
                    body.append(
                        f'<circle cx="{px(angle):.3f}" cy="{350 - 260 * (v[i] - 0.4):.3f}" r="{4 if lev == 12 else 3.2}" fill="{color}"/>'
                    )
    body.append(
        '<text x="70" y="416" fill="#c14b29">●  1,728 facets</text><text x="240" y="416" fill="#067b79">●  3,888 facets</text><text x="466" y="416">Dashed lines mark ideal curvature transitions.</text>'
    )
    save("transitions.csv", rows)
    (OUT / "transitions.svg").write_text(
        page(
            "Boundary sensitivity near curvature transitions",
            "Uniform offset of the 0.30 L cube. G in ℏc / L⁷ at facet centers near two radial sections. Angles start at left.",
            body,
        )
    )


if __name__ == "__main__":
    comparisons()
    nested()
    transitions()
    atlas()
