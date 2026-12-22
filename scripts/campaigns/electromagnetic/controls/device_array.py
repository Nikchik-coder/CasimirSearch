"""Coupled freeform verification with the full interior/exterior scattering matrix."""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from laminates import table

from casimir_search.em.cell_array import array_shift


def run(args):
    nm, t, d, a, b, M, L, q, radius, cut = args
    answer = array_shift(*args)
    print(args, answer["mJ_change"], flush=True)
    return dict(
        nm=nm, t=t, target=d, a=a, b=b, M=M, L=L, q=q, radius=radius, cut=cut, **answer
    )


if __name__ == "__main__":
    jobs = [
        (366, t, 140, 0.09, 0.0525, *rule)
        for t in (34, 35)
        for rule in [
            (7, 3, 4, 2.1, 18),
            (9, 4, 4, 2.1, 20),
            (11, 5, 5, 2.6, 22),
            (11, 6, 5, 2.6, 22),
            (13, 6, 5, 2.6, 22),
            (13, 7, 6, 3.1, 24),
        ]
    ]
    jobs.extend(
        (366, 35, 140.8, 0.0, 0.0, *rule)
        for rule in [(6, 4, 4, 2.1, 20), (8, 5, 5, 2.6, 24)]
    )
    with ProcessPoolExecutor(8) as pool:
        table(Path(sys.argv[1]), "array", pool.map(run, jobs))
