"""Generate one portable explorer from recorded fields. No live solver or network."""

import csv
import json
from pathlib import Path

import numpy as np
from cellular import NETWORKS
from scipy.constants import c, hbar

from casimir_search.em.cells import NAMES, boundary, channel, dent, fan, vertices

P = Path("results/electromagnetic/cells-01")


def read(name, **filters):
    with (P / (name + ".csv")).open() as stream:
        return [
            r
            for r in csv.DictReader(stream)
            if all(r[k] == str(v) for k, v in filters.items())
        ]


def shorten(a):
    return np.round(a, 7).tolist()


def spheres():
    raw = np.load(P / "spheres.npz")["fields"]
    wide = np.load(P / "radial_map.npz")
    masks = {
        (r["case"], r["mask"]): float(r["occupied"])
        for r in read("regions", n=151, quantity="T00")
    }
    rows = {}
    for i, r in enumerate(read("voids", q=1)):
        m, n, t, T = [r[k] for k in ("model", "nm", "t", "T")]
        if m == "PEC":
            continue
        p = raw[i].copy()
        p[:, 1:] *= hbar * c / (float(n) * 1.0e-9) ** 4
        if t == "50" and T == "300" and m + n in wide:
            p = wide[m + n][::2]
        unit = hbar * c / (float(n) * 1.0e-9) ** 4
        wide_masks = {}
        if len(p) > 20:
            for z in read("radial_check", nm=n, t=t, model=m):
                wide_masks[str(round(200 * float(z["r"])))] = [
                    float(z["J_m3"]),
                    masks[m + n, z["r"]],
                    unit * float(z["negative"]),
                    unit * float(z["positive"]),
                ]
        rows[f"{m}-{n}-{t}-{T}"] = [
            float(r["J_m3"]),
            float(r["occupied"]),
            p.tolist(),
            unit * float(r["negative"]),
            unit * float(r["positive"]),
            wide_masks,
        ]
    return rows


def solids():
    a = np.load(P / "fields.npz")
    items = {}
    for r in read("fields", mask="ball", run="cellular-02"):
        name = r["name"]
        if name not in NAMES:
            continue
        radius = float(r["r"])
        if name == "dent":
            mesh = dent(1).triangles
        elif radius:
            mesh = boundary(vertices(name), radius, 6)[0].triangles
        else:
            mesh = fan(vertices(name))
        k = r["key"]
        p = a["cellular-02_" + k + "_ball"]
        samples = p[:, :5].copy()
        samples[:, 3] = p[:, 4] + p[:, 19]
        items[k] = [
            shorten(mesh),
            shorten(samples),
            float(r["mean"]),
            float(r["least"]),
        ]
    return items


def pores():
    a = np.load(P / "fields.npz")
    items = {}
    for r in read("channels", stage=1, run="cellular-02"):
        if r["name"] == "sealed":
            continue
        k = r["key"]
        mesh = channel(
            NETWORKS[r["name"]], 4, float(r["r"]), r["name"] == "stagger"
        ).triangles
        base = "cellular-02_" + k + "_"
        p = np.vstack([a[base + "cell" + str(i)] for i in range(int(r["N"]))])
        ray = a[base + "ray"]
        samples = p[:, :5].copy()
        samples[:, 3] = p[:, 4] + p[:, 19]
        items[k] = [
            shorten(mesh),
            shorten(samples),
            float(r["mean"]),
            float(r["least"]),
            float(r["sealed"]),
            float(r["path"]),
            shorten(np.c_[ray[:, 0], ray[:, 4] + ray[:, 9]]),
        ]
    return items


if __name__ == "__main__":
    data = {"spheres": spheres(), "solids": solids(), "channels": pores()}
    html = Path(__file__).with_name("cell_view.html").read_text()
    (P / "report.html").write_text(
        html.replace(
            "__FIELDS__", json.dumps(data, allow_nan=False, separators=(",", ":"))
        )
    )
