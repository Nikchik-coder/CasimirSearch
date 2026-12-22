"""Check raw paths and checkpoints before publishing portable tunnel evidence."""

import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from pack_devices import read, write

from casimir_search.em.tunnels import D, split


def run(dst, base):
    def loc(tag):
        return base / ("tunnel-" + tag + "-01")

    def load(tag, name):
        return json.loads((loc(tag) / (name + ".json")).read_text())

    finalists = {k: load("refine", k) for k in ("Al", "PEC")}
    finalists["search"] = load("search", "names")
    names = {p[0] for group in finalists.values() for p in group}
    manifest = {
        "benchmark": "1fa99e3",
        "clearance_nm": D,
        "floor_nJ_m2": 10,
        "finalists": finalists,
        "runs": {},
    }

    def stamp(tag, count, gpu=False):
        root = loc(tag)
        assert (root / ("topology.exit" if gpu else "exit")).read_text().strip() == "0"
        m = next(root.glob("*.manifest")) if gpu else root / "manifest"
        logs = m.read_text().splitlines()

        def time(s):
            return datetime.strptime(s, "%a %b %d %H:%M:%S UTC %Y")

        data = {
            "revision": logs[0],
            "cases": count,
            "backend": "H100 pair" if gpu else "CPU",
            "utc": time(logs[1]).isoformat() + "Z",
            "seconds": int((time(logs[-1]) - time(logs[1])).total_seconds()),
            "python": logs[4 if gpu else 3],
            "versions": logs[5 if gpu else 4],
        }
        if gpu:
            rows = np.loadtxt(
                next(root.glob("*.memory.csv")), delimiter=",", usecols=(1, 2)
            )
            data["peak_MiB"] = [int(rows[rows[:, 0] == i, 1].max()) for i in (0, 1)]
        manifest["runs"][root.name] = data

    profiles = []
    for tag, num in [
        ("grid", 152),
        ("pair", 118),
        ("coated", 54),
        ("search", 931),
        ("refine", 861),
        ("twist", 150),
    ]:
        root = loc(tag)
        gpu = tag in ("search", "refine", "twist")
        if gpu:
            rows = [
                r
                for line in (root / "cache.jsonl").read_text().splitlines()
                for r in json.loads(line)
            ]
            assert len({r["key"] for r in rows}) == num
            assert {r["device"] for r in rows} == {0, 1} and max(
                r["pool"] for r in rows
            ) <= 24 * 1024**3
        else:
            rows = read(root / "grid.csv")
        assert len(rows) == num, (tag, len(rows))
        stamp(tag, num, gpu)
        for i, r in enumerate(rows):
            r["path"] = f"{tag}-{i}"
            z, f = np.load(root / (str(r["key" if gpu else "id"]) + ".npy")).T
            assert np.isfinite(f).all() and (np.diff(z) > 0).all()
            params = None if gpu else (float(r["left"]), float(r["right"]))
            length = float(r["scale"]) * D
            s = split(z, f, length, params)
            for k in ("complete", "positive", "negative", "longest", "amount"):
                np.testing.assert_allclose(s[k], float(r[k]), atol=1e-8, rtol=1e-10)
            r["half_grid_negative"] = split(z[::2], f[::2], length)["negative"]
            mask = abs(z) <= length / 2 + min(1200, (max(z) - length / 2) * 0.9)
            r["outer_tail"] = float(r["complete"]) - float(
                np.trapezoid(f[mask], z[mask])
            )
            if (
                tag == "refine"
                and r["q"] == 3
                and (r["key"].endswith("True") or r["name"] in names)
                or tag == "twist"
                and r["q"] == (2 if r["name"].startswith("twist") else 3)
                or tag == "pair"
                and int(r["q"]) >= 2
                and r["name"] in names
                and int(r["oxide"]) in (0, 3)
                or tag == "search"
                and r["name"] in names
                and r["q"] == 3
            ):
                profiles.extend(
                    {"path": r["path"], "z": f"{x:.11g}", "N": f"{v:.11g}"}
                    for x, v in zip(z, f, strict=True)
                )
        write(dst, tag, rows)
        print(tag, num, len(profiles), flush=True)
    write(dst, "profiles", profiles)
    for tag, datasets in [
        ("modes", {"period": 72}),
        ("weak", {"weak": 132}),
        ("limit", {"harmonics": 28, "expansion": 18}),
        ("ends", {"pitch": 9, "ends": 6}),
    ]:
        for name, num in datasets.items():
            rows = read(loc(tag) / (name + ".csv"))
            assert len(rows) == num
            write(dst, name, rows)
        stamp(tag, sum(datasets.values()))
    (dst / "manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    )
    print("ok")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
