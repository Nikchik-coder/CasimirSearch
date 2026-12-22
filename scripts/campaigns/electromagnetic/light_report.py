"""Rebuild the offline signed optical phase and pulse explorer from portable data."""

import json
from pathlib import Path

import numpy as np
from pack_devices import read
from scipy.interpolate import PchipInterpolator

from casimir_search.em.optics import phase_time

ROOT = Path(__file__).resolve().parents[3] / "results/electromagnetic/light-01"


def points(values):
    return [float(f"{v:.9g}") for v in values]


def tracks():
    rows = read(ROOT / "pitch_check.csv")
    raw = read(ROOT / "open_traces.csv")
    for row in reversed(rows):
        if row["m"] != "11":
            continue
        L = float(row["scale"]) * 40
        edge = float(row["width_nm"]) / (2 * L)
        t = np.sort(np.r_[np.linspace(-0.5, 0.5, 1001), -edge, edge])
        h = np.array([float(row[f"h{i}"]) for i in range(12)])
        n = np.cos(2 * np.pi * t[:, None] * np.arange(len(h))) @ h
        net = float(row["net_s"])
        label = f"Periodic · {100 * float(row['eps']):g}% · {L:.2f} nm"
        width = float(row["width_nm"])
        yield {
            "label": label,
            "L": L,
            "z": points(t * L),
            "N": points(n),
            "time": points(
                phase_time(PchipInterpolator(t * L, n).antiderivative()(t * L)) * 1e44
            ),
            "net": net * 1e44,
            "lo": -width / 2,
            "hi": width / 2,
        }
    for row in read(ROOT / "open.csv"):
        method = row["method"]
        if int(row["q"]) != (3 if method == "grid" else 2):
            continue
        L = float(row["scale"]) * 40
        xy = np.array(
            [(float(r["z_nm"]), float(r["N"])) for r in raw if r["path"] == row["path"]]
        )
        z, v = xy.T
        curve = PchipInterpolator(z, v)
        p = curve.antiderivative()
        z = np.unique(
            np.r_[
                np.linspace(-L / 2 - 130, L / 2 + 130, 1601),
                float(row["start_nm"]),
                float(row["end_nm"]),
            ]
        )
        n = 1 if L < 200 else 4
        label = f"Open × {n} · {row['metal']} · {method}"
        yield {
            "label": label,
            "L": L,
            "z": points(z),
            "N": points(curve(z)),
            "time": points(phase_time(p(z) - p(-L / 2)) * 1e44),
            "net": float(row["net_s"]) * 1e44,
            "lo": float(row["start_nm"]),
            "hi": float(row["end_nm"]),
        }


def pulses():
    rows = read(ROOT / "envelopes.csv")
    for r in read(ROOT / "pulse.csv"):
        if r["level"] != "3":
            continue
        name = r["name"]
        data = np.array(
            [
                (float(v["t_fs"]), float(v["free"]), float(v["with_wall"]))
                for v in rows
                if v["name"] == name and v["L"] == r["L"]
            ]
        )
        x, f, g = data.T
        yield {
            "label": f"{'2% ripple' if 'ripple' in name else name.title()} · {r['L']} nm",
            "x": points(x),
            "free": points(f / f.max()),
            "wall": points(g / g.max()),
            "shift": float(r["shift_fs"]),
        }


if __name__ == "__main__":
    data = {"tracks": list(tracks()), "pulse": list(pulses())}
    page = Path(__file__).with_name("light_view.html").read_text()
    (ROOT / "report.html").write_text(
        page.replace(
            '"LIGHT_DATA"', json.dumps(data, allow_nan=False, separators=(",", ":"))
        )
    )
