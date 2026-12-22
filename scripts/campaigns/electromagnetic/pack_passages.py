"""Audit private checkpoint sets and export only portable SI measurements."""

import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from pack_devices import read, write
from scipy.constants import G, c
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator

from casimir_search.em.bore import scores, shape
from casimir_search.em.passage import bath


def current(root):
    return [
        r
        for l in (root / "cache.jsonl").read_text().splitlines()
        for r in json.loads(l)
    ]


def density(r, f):
    # Positive radius of the connected central negative disk for axial rays.
    if f[0] >= 0:
        return 0.0
    if max(f) < 0:
        return r[-1]
    return PchipInterpolator(r, f).roots(extrapolate=False)[0]


def evaluate(z, f):
    tails = [simpson(f[i], x=z[i]) for i in [z <= -184.5, z >= 184.5]]
    return scores(z, f, 369, tails)


def gravity(name, f):
    # Integrate the Newtonian field of the annular slices exactly in radius.
    z = np.linspace(-184.5, 184.5, 8193)
    a, b = shape(name, 80, z)
    mass = np.pi * 2700 * 1e-27 * simpson(b * b - a * a, x=z)
    A, B = [np.hypot(z, x) for x in (a, b)]
    g = 2 * np.pi * G * 2700
    return {
        "name": name,
        "mass_kg": mass,
        "rest_J": mass * c**2,
        "gz_m_s2": g * 1e-9 * simpson(z * (1 / A - 1 / B), x=z),
        "tide_s2": g
        * simpson((a * a - 2 * z * z) / A**5 - (b * b - 2 * z * z) / B**5, x=z),
        "Ricci_min_m2": 8 * np.pi * G / c**4 * f.min(),
    }


def run(dst, base):
    def loc(tag):
        return base / ("passage-" + tag + "-01")

    names = json.loads((loc("de") / "names.json").read_text())
    manifest = {"benchmark": "abba4d6", "finalists": names, "runs": {}}

    def stamp(tag, count, gpu):
        root = loc(tag)
        assert (root / ("topology.exit" if gpu else "exit")).read_text().strip() == "0"
        m = next(root.glob("*.manifest")) if gpu else root / "manifest"
        logs = m.read_text().splitlines()

        def time(s):
            return datetime.strptime(s, "%a %b %d %H:%M:%S UTC %Y")

        record = {
            "revision": logs[0],
            "cases": count,
            "backend": "H100 pair" if gpu else "CPU",
            "seconds": (time(logs[-1]) - time(logs[1])).total_seconds(),
        }
        if gpu:
            rows = np.loadtxt(
                next(root.glob("*.memory.csv")), delimiter=",", usecols=(1, 2)
            )
            record["peak_MiB"] = [int(rows[rows[:, 0] == i, 1].max()) for i in (0, 1)]
        manifest["runs"][root.name] = record

    profiles = []

    def save(name, hole, method, T, z, f):
        for x, v in zip(z, f, strict=True):
            profiles.append(
                {
                    "name": name,
                    "hole": hole,
                    "method": method,
                    "T": T,
                    "z": x,
                    "delta": v,
                }
            )

    for tag, num in [("scan", 84), ("chains", 56), ("evolve", 438), ("check", 94)]:
        rows = read(loc(tag) / "scan.csv")
        assert len(rows) == num
        stamp(tag, num, False)
        for r in rows:
            z, f = np.load(loc(tag) / (r["id"] + ".npy")).T
            length = 369 * int(r["N"])
            s = scores(z, f, length, [float(r["left"]), float(r["right"])])
            np.testing.assert_allclose(s["complete"], float(r["complete"]))
            r.update(s)
        write(dst, tag, rows)
    g = []
    for tag, num in [("de", 851), ("surface", 124), ("field", 227)]:
        rows = current(loc(tag))
        stamp(tag, len(rows), True)
        assert len(rows) == num
        for r in rows:
            if "hole" not in r:
                continue
            key = r["key"]
            z, f = np.load(loc(tag) / (key + ".npy")).T
            T = r["T"]
            r.update(
                run=tag,
                bath=4 * bath(T) / 3,
                physical=r["path"] + 369 * 4 * bath(T) / 3,
            )
            for k in ("key", "pool", "seconds", "device"):
                r.pop(k)
            g.append(r)
            if tag == "de" and (r["q"] == 4 or r["q"] == 3 and T == 300):
                save(r["name"], r["hole"], "surface", T, z, f)
    write(dst, "surface", g)
    disks = []
    seen = set()
    radial = []

    def disk(method, name, hole, q, x, v):
        key = method, name, hole, q
        if key in seen:
            return
        seen.add(key)
        f = v[:, [0, 1, 4, 5]].sum(1)
        radius = density(x, f)
        disks.append(
            {
                "method": method,
                "name": name,
                "hole": hole,
                "q": q,
                "radius": radius,
                "area": np.pi * radius**2,
                "saturated": int(radius == x[-1]),
            }
        )
        for t, b in zip(x, f, strict=True):
            radial.append(
                {
                    "method": method,
                    "name": name,
                    "hole": hole,
                    "q": q,
                    "r": t,
                    "axial": b,
                }
            )

    tensor = []
    ray = []
    grav = []
    rows = current(loc("field"))
    for name, q in sorted({(r["name"], r["q"]) for r in rows if r.get("m", -1) >= 0}):

        def mode(m, name=name, q=q):
            return np.load(loc("field") / f"{name}.{q}.{m}.npy")

        data = [mode(m) for m in range([6, 8, 11][q])]
        values = sum(d[:, 2:] for d in data)
        for i, (r, z) in enumerate(data[0][:, :2]):
            tensor.append(
                dict(
                    name=name,
                    q=q,
                    r=r,
                    z=z,
                    **dict(
                        zip(
                            ["Er", "Ep", "Ez", "Erz", "Br", "Bp", "Bz", "Brz"],
                            values[i],
                            strict=True,
                        )
                    ),
                    last=abs(data[-1][i, 2:]).max(),
                )
            )
        if q == 2:
            tails = mode(-1)
            fine = next(r for r in g if r["name"] == name and r["q"] == 4)
            ray.append(
                {
                    "name": name,
                    "left": tails[0],
                    "body": tails[1],
                    "right": tails[2],
                    "compact": tails.sum(),
                    "fine": fine["complete"],
                    "delta": tails.sum() - fine["complete"],
                }
            )
    write(dst, "tensor", tensor)
    write(dst, "tails", ray)
    periodic = []
    checks = []
    for tag, num in [("limit", 44), ("area", 18), ("peak", 28)]:
        files = sorted(loc(tag).glob("*.npy"))
        assert len(files) == num
        stamp(tag, num, False)
        for file in files:
            parts = file.stem.split(".")
            data = np.load(file)
            if len(parts) == 2:
                hole, q = parts
                if q == "center":
                    z, f = data.T
                    v = np.r_[-z[:0:-1], z]
                    u = np.r_[f[:0:-1], f]
                    checks.append(
                        dict(
                            name="sphere",
                            hole=hole,
                            q=2,
                            method="surface",
                            **evaluate(v, u),
                        )
                    )
                else:
                    disk(
                        "surface",
                        "sphere",
                        int(hole),
                        int(q),
                        data[:, 0],
                        data[:, 2:10],
                    )
                continue
            name, hole, q, kind = parts
            if kind == "disk":
                disk("grid", name, int(hole), int(q), data[:, 0], data[:, 1:])
            else:
                z, f = data.T
                if kind == "ray":
                    checks.append(
                        dict(name=name, hole=hole, q=q, method="grid", **evaluate(z, f))
                    )
                    if q == "4":
                        save(name, int(hole), "grid", 0, z, f)
                        grav.append(gravity(name, f))
                else:
                    result = scores(z, f, 369, [0.0, 0.0])
                    # Use adjacent images to interpolate across the periodic seam.
                    wrapped = PchipInterpolator(
                        np.r_[z[-2] - 369, z, z[1] + 369], np.r_[f[-2], f, f[1]]
                    )
                    result["path_unwrapped"] = result["path"]
                    result["path"] = wrapped.integrate(-184.5, 184.5)
                    result["positive"] = result["negative"] + result["path"]
                    periodic.append(
                        dict(
                            name=name,
                            hole=hole,
                            q=q,
                            **{
                                k: result[k]
                                for k in [
                                    "local",
                                    "negative",
                                    "positive",
                                    "longest",
                                    "path",
                                    "path_unwrapped",
                                ]
                            },
                        )
                    )
    for tag, data in [
        ("periodic", periodic),
        ("refine", checks),
        ("gravity", grav),
        ("disks", disks),
        ("radial", radial),
        ("profiles", profiles),
    ]:
        write(dst, tag, data)
    (dst / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(manifest)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
