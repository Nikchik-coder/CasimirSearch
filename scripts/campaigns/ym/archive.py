"""Remove gauge links, preserve every observation and correlated block."""

import argparse
import json
from pathlib import Path

import numpy as np
from pilot import schedules

JOBS = ("cpu-01", "probe-02", "flux-01", "walls-01", "audit-01")


def pack(source, out):
    out.mkdir(exist_ok=True, parents=True)
    records, arrays = {}, {}
    for job in JOBS:
        root = source / job
        mode = job.split("-")[0]
        if (root / "exit").read_text().strip() != "0":
            raise ValueError(job)
        log = (root / "manifest").read_text().splitlines()
        meta = json.loads((root / (mode + ".json")).read_text())
        if len(meta["chains"]) != len(schedules(mode)):
            raise ValueError(mode)
        for cfg, chain in zip(schedules(mode), meta["chains"]):
            if json.loads(json.dumps(cfg)) != chain["config"]:
                raise ValueError(cfg)
            name, _, _, _, warm, n, stride, block, _, _ = cfg
            with np.load(root / (name + ".npz")) as f:
                obs, b = f["obs"], f["blocks"]
                assert int(f["step"]) == 8 * (warm + n * stride)
                assert obs.shape == (n, 4) and np.isfinite(obs).all()
                np.testing.assert_allclose(obs.mean(axis=0), chain["mean"], atol=1e-14)
                arrays[name + "_obs"] = obs
                if mode != "cpu":
                    assert len(b) == n // block and np.isfinite(b).all()
                    arrays[name + "_blocks"] = b
        meta.update(
            revision=log[1],
            command=log[2].strip(),
            start=log[0],
            end=log[-1],
            python=log[3],
            numpy_scipy=log[4],
        )
        if mode != "cpu":
            raw = (root / "device.log").read_text().splitlines()[1:]
            meta["sampled_MiB"] = max(
                int(row.split(",")[2].strip().split()[0]) for row in raw
            )
        records[job] = meta
    np.savez_compressed(out / "moments.npz", **arrays)
    (out / "manifest.json").write_text(
        json.dumps(records, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    pack(args.source, args.folder)
