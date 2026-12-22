"""Validate and export selected aggregate device data from completed runs."""

import csv
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np


def write(root, name, rows):
    with (root / (name + ".csv")).open("x") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def cells(dst, rows):
    rows.sort(key=lambda r: r["key"])
    sizes = np.arange(80, 202, 4)
    for r in rows:
        signed = np.array(r.pop("means"))
        # D is the reference diameter. The radius is multiplied by
        # (1+2t/D) for both independent and shared-wall field models.
        D, t, V = r["nm"], r["t"], r["V"]
        raw = signed * np.pi / 6 * sizes**3 * 1e3
        i = int(np.argmin(raw))
        r["target"] = sizes[i]
        r["mean"] = signed[i]
        r["mJ_m3"] = -raw[i] / (V * (D + 2 * t + 50) ** 3)
        r["shared_proxy"] = -raw[i] / (V * (D + t) ** 3)
        r["kg_m3"] = (
            2700 * r["volume"] * ((D + 2 * t) ** 3 - D**3) / (V * (D + 2 * t + 50) ** 3)
        )
        r["shared_kg_proxy"] = 2700 * (1 - r["volume"] * D**3 / (V * (D + t) ** 3))
        r["params"] = " ".join(str(x) for x in r["params"])
        r.update({f"u_{sz}": u for sz, u in zip(sizes, signed, strict=True)})
    write(dst, "shapes", rows)


def time(s):
    return datetime.strptime(s, "%a %b %d %H:%M:%S UTC %Y")


def main(src, dst):
    dst.mkdir(parents=True, exist_ok=False)
    history = {}
    for run, names in [
        ("device-check-01", []),
        ("device-search-01", ["grid", "polished"]),
        ("device-final-01", []),
        ("device-final-02", ["verified", "zeros", "profiles"]),
        ("device-material-01", []),
        ("device-web-01", ["web_grid", "web"]),
        ("device-web-check-01", ["web_check"]),
        ("device-array-01", ["array"]),
        ("device-coating-01", ["coating"]),
        ("device-material-02", ["films", "roughness", "thermal_films", "tolerance"]),
        (
            "device-audit-01",
            ["wide", "independent", "packing", "fixed", "tails", "cpu_bloch"],
        ),
    ]:
        path = src / run
        if not names and not path.exists():
            continue
        meta = (path / "manifest").read_text().splitlines()
        status = int((path / "exit").read_text())
        if status and names:
            raise ValueError(run)
        history[run] = {
            "revision": meta[0],
            "exit": status,
            "start": meta[1],
            "end": meta[-1],
            "seconds": (time(meta[-1]) - time(meta[1])).total_seconds(),
            "python": meta[3],
            "numpy_scipy": meta[4],
            "exports": names,
        }
        for name in names:
            data = read(path / (name + ".csv"))
            write(dst, name, data)
    for name in ("verified", "zeros", "profiles"):
        a = read(src / "device-check-01" / (name + ".csv"))
        b = read(dst / (name + ".csv"))
        assert a == b[: len(a)]
    lattice = []
    shapes = []
    for run, count in [("device-lattice-01", 68), ("device-cells-01", 335)]:
        path = src / run
        assert int((path / "topology.exit").read_text()) == 0
        lines = (path / "cache.jsonl").read_text().splitlines()
        rows = [r for line in lines for r in json.loads(line)]
        assert len(rows) == len({r["key"] for r in rows}) == count
        for r in rows:
            (shapes if r["key"].startswith("shape") else lattice).append(r)
        records = []
        for file in sorted(path.glob("topology.*.manifest")):
            meta = file.read_text().splitlines()
            mem = np.loadtxt(
                file.with_suffix(".memory.csv"), delimiter=",", usecols=(1, 2)
            )
            records.append(
                {
                    "revision": meta[0],
                    "start": meta[1],
                    "end": meta[-1],
                    "seconds": (time(meta[-1]) - time(meta[1])).total_seconds(),
                    "peak_MiB": [float(mem[mem[:, 0] == i, 1].max()) for i in (0, 1)],
                    "versions": meta[5],
                }
            )
        history[run] = {"cases": count, "attempts": records}
    write(dst, "lattice", lattice)
    cells(dst, shapes)
    refs = read(dst / "verified.csv")
    fixed = read(dst / "fixed.csv")
    coupled = []
    for r in lattice:
        entries = refs + fixed
        match = next(
            v
            for v in entries
            if float(v["nm"]) == r["nm"]
            and float(v["t"]) == r["t"]
            and float(v.get("target", v.get("d"))) == r["d"]
            and v.get("q", "1") == "1"
        )
        fill = (
            np.pi
            / 6
            * (
                {"FCC": np.sqrt(2), "BCC": 3 * np.sqrt(3) / 4, "HCP": np.sqrt(2)}[
                    r["lattice"]
                ]
            )
            * (r["d"] / (r["nm"] + 2 * r["t"] + 50)) ** 3
        )
        mean = float(match["mean"])
        coupled.append(
            {
                "key": r["key"],
                "nm": r["nm"],
                "t": r["t"],
                "target": r["d"],
                "lattice": r["lattice"],
                "mask_fraction": fill,
                "isolated": mean * fill * 1000,
                "paired": (mean + r["correction"]) * fill * 1000,
                "delta": r["correction"] * fill * 1000,
            }
        )
    write(dst, "coupled", coupled)
    (dst / "manifest.json").write_text(
        json.dumps(history, indent=2, allow_nan=False) + "\n"
    )
    print("verified", len(refs), "lattices", len(lattice), "shapes", len(shapes))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
