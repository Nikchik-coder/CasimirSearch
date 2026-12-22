"""Smaller mesh fallback. Retain the same observation domains."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from cellular import NETWORKS, compute, resolved_plan


def plan():
    for k, v in resolved_plan().items():
        if v[0] != "sealed":
            yield k, v
    for stage in range(2):
        for n in (4, 6, 8):
            yield f"sealed-{n}-{stage}", ("sealed", n, stage)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tasks = sorted(
        plan(),
        key=lambda kv: (kv[1][0] not in NETWORKS and kv[1][0] != "sealed", kv[1][-1]),
    )
    with ProcessPoolExecutor(12) as pool, (root / "cache.jsonl").open("x") as f:
        active = {pool.submit(compute, root, k, v, True): k for k, v in tasks}
        for job in as_completed(active):
            try:
                row = job.result()
            except (
                ValueError,
                ArithmeticError,
                MemoryError,
                np.linalg.LinAlgError,
            ) as e:
                print("failed", active[job], repr(e), flush=True)
                continue
            print(active[job], round(row["seconds"], 2), flush=True)
            print(json.dumps([row], allow_nan=False), file=f, flush=True)
