"""Add reviewed adaptive search records to the device archive."""

import json
import sys
from pathlib import Path

import numpy as np
from pack_devices import time, write


def main(src, dst):
    root = src / "device-free-01"
    assert int((root / "topology.exit").read_text()) == 0
    rows = [
        r
        for line in (root / "cache.jsonl").read_text().splitlines()
        for r in json.loads(line)
    ]
    assert len(rows) == len({r["key"] for r in rows})
    assert all(
        r["pitch"] - (r["nm"] + 2 * r["t"]) * r["factor"] > 49.9999 for r in rows
    )
    manifest = dst / "manifest.json"
    data = json.loads(manifest.read_text())
    (file,) = root.glob("topology.*.manifest")
    meta = file.read_text().splitlines()
    mem = np.loadtxt(file.with_suffix(".memory.csv"), delimiter=",", usecols=(1, 2))
    info = {
        "revision": meta[0],
        "start": meta[1],
        "end": meta[-1],
        "seconds": (time(meta[-1]) - time(meta[1])).total_seconds(),
        "peak_MiB": [float(mem[mem[:, 0] == i, 1].max()) for i in (0, 1)],
        "versions": meta[5],
    }
    data[root.name] = {"cases": len(rows), "attempts": [info]}
    write(dst, "free", rows)
    manifest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    for r in rows:
        if r["q"] in (2, 5):
            print(r["key"], r["target"], r["signed"], r["at140"])


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
