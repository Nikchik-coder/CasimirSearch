"""Explore 6x5 shape and placement controls. One independent search per process."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize_scalar
from scipy.stats import qmc

from casimir_search.field3d import (
    ALT,
    HIGH,
    LOW,
    ORDER,
    PI,
    aligned,
    cylinder,
    objective,
    regular,
)

KEYS = [f"b{i}_{k}" for i in range(6) for k in ORDER]
COLS = ["stage", "minimal", "conformal"] + KEYS


def load_design(path, metric="minimal"):
    with open(path, newline="") as fp:
        row = min(csv.DictReader(fp), key=lambda r: float(r[metric]))
    return np.array([float(row[k]) for k in KEYS]).reshape(6, 5)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--paired",
        action="store_true",
        help="separate two triplets in z and let upper bodies rotate up to 60 degrees further",
    )
    p.add_argument("--gpu", action="store_true")
    p.add_argument("--seed", type=int, default=41)
    p.add_argument("--out", required=True)
    p.add_argument("--n", type=int, default=22, help="boundary nodes per body")
    p.add_argument("--nf", type=int, default=16)
    p.add_argument(
        "--grid", type=int, nargs=3, default=[1, 6, 3], metavar=("NR", "NA", "NZ")
    )
    p.add_argument("--eta", type=float, default=0.6)
    p.add_argument("--rot", type=int, default=0)
    p.add_argument(
        "--random",
        type=int,
        default=128,
        help="number of Sobol samples rounded up to power of two",
    )
    p.add_argument(
        "--rounds", type=int, default=4, help="differential evolution generations"
    )
    p.add_argument("--pop", type=int, default=36, help="population, minimum 8")
    p.add_argument("--metric", choices=("minimal", "conformal"), default="minimal")
    p.add_argument("--init", type=Path, help="seed from another search CSV")
    p.add_argument(
        "--skip-prescan", action="store_true", help="skip repeated control sweeps"
    )
    args = p.parse_args()
    idx = ("minimal", "conformal").index(args.metric)
    lo, hi = np.tile(LOW, (6, 1)), np.tile(HIGH, (6, 1))
    design = aligned if args.paired else regular
    if args.paired:
        lo[::2, 0] = 0.60
        hi[1::2, 0] = -0.60
        hi[::2, 1] += PI / 3
    rng = np.random.default_rng(args.seed)
    quad = cylinder(*args.grid)
    best = np.inf
    current = None
    count = 0
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(COLS)

        def run(d, stage):
            nonlocal current, best, count
            d = np.asarray(d).reshape(6, 5)
            val = objective(
                d,
                quad,
                n=args.n,
                nf=args.nf,
                gpu=args.gpu,
                eta=args.eta,
                rot=args.rot,
                improved=True,
            )
            count += 1
            writer.writerow([stage, *val, *d.ravel()])
            if val[idx] < best:
                best = val[idx]
                current = d.copy()
                print(f"#{count:04d} {stage:14s} {best:.9g}", flush=True)
            return val[idx]

        def height(u, v, signs, stage):
            opt = minimize_scalar(
                lambda h: run(regular(h, u, v, signs=signs), stage),
                bounds=(0.5, 2.1),
                method="bounded",
                options={"xatol": 0.001},
            )
            return opt.x

        if args.init:
            start = load_design(args.init, args.metric)
            if np.any((start < lo - 1e-10) | (start > hi + 1e-10)):
                raise ValueError("Warm start lies outside this search family")
            run(start, "warm-start")
        if args.paired and not args.skip_prescan:
            for u, v in [(0.0, 0.0), (-0.25, 0.18)]:
                opt = minimize_scalar(
                    lambda h, u=u, v=v: run(aligned(h, u, v), "paired-height"),
                    bounds=(0.61, 2.1),
                    method="bounded",
                    options={"xatol": 0.001},
                )
                for a in np.linspace(0, PI / 3, 13):
                    d = regular(opt.x, u, v)
                    d[::2, 1] = PI / 3 - a
                    run(d, "relative-angle")
        elif not args.skip_prescan:
            run(regular(0.0), "equator")
            height(0.0, 0.0, ALT, "sphere-height")
            height(0.0, 0.0, np.ones(6), "one-ring")
            h = height(-0.25, 0.18, ALT, "shape-height")
            for mask in range(64):
                signs = 1 - 2 * ((mask >> np.arange(6)) & 1)
                run(regular(h, -0.25, 0.18, signs=signs), "assignment")
            for u in (-0.25, 0.0, 0.25):
                for v in (0.0, 0.09, 0.18):
                    for tilt in [0.0] if v == 0 else [0.0, PI / 4, PI / 2]:
                        run(regular(h, u, v, tilt), "shape-grid")
        if current is None:
            run(design(1.06, -0.25, 0.18), "warm-start")
        if args.random > 0:
            samples = qmc.Sobol(30, scramble=True, seed=args.seed).random_base2(
                int(np.ceil(np.log2(args.random)))
            )
            for sample in samples:
                run(lo + (hi - lo) * sample.reshape(6, 5), "sobol")
        if args.rounds > 0:
            if args.pop < 8:
                raise ValueError("pop should be at least 8")
            # Warm-start around several geometries including a staggered arrangement.
            init = [current.copy(), design(1.06, -0.25, 0.18), design(1.07)]
            for j in range(3, args.pop):
                d = current + rng.normal(size=(6, 5)) * [0.10, 0.028, 0.045, 0.04, 0.27]
                if j % 5 == 0 and not args.paired:
                    d[:, 0] *= rng.choice([-1.0, 1.0], 6)
                if j % 7 == 0:
                    d = rng.uniform(lo, hi, size=(6, 5))
                init.append(np.clip(d, lo, hi))
            differential_evolution(
                lambda x: run(x, "evolution"),
                bounds=list(zip(lo.ravel(), hi.ravel())),
                init=np.array(init).reshape(-1, 30),
                maxiter=args.rounds,
                seed=args.seed,
                polish=False,
                recombination=0.65,
                tol=0.0,
                atol=0.0,
            )
        print(
            f"{count} evaluations. Lowest coarse {args.metric} score {best:.10g}. Refine before interpreting."
        )


if __name__ == "__main__":
    main()
