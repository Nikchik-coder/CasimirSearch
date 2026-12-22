"""Run a deterministic real-frequency control on the cluster CPUs."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tunnel_gpu import tube

from casimir_search.em.pulse import transmission

CASES = (("straight", 125), ("ripple_1_0.02", 125), ("cosine", 320), ("straight", 320))


def solve(entry):
    (name, L), level, i = entry
    h, g, a = [(12, 2, 46), (8, 2, 58), (5.5, 2, 72)][level]
    pts = tube(name, L, h)
    q = 2.4 + i * 0.075
    T, recip, residual = transmission(pts, [-L / 2 - 60, L / 2 + 60], q, g, a)
    return {
        "name": name,
        "L": L,
        "level": level,
        "i": i,
        "q": q,
        "real": T.real,
        "imag": T.imag,
        "reciprocity": recip,
        "residual": residual,
        "panels": len(pts),
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    jobs = list(product(CASES, (0, 1), range(97)))
    jobs.extend(product(CASES, (2,), range(8, 89, 2)))
    with ProcessPoolExecutor(12) as pool, (root / "transfer.csv").open("x") as f:
        for i, row in enumerate(pool.map(solve, jobs)):
            if not i:
                writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if not i % 20:
                f.flush()
                print(i, len(jobs), row["name"], row["level"], row["i"], flush=True)
    print("Completed", len(jobs))
