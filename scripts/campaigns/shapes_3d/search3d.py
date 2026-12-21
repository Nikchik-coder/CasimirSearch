"""Explore shape and placement under the constraints of the six-body pilot."""

import argparse
from functools import partial
from pathlib import Path

from casimir_search.field3d import cylinder, objective
from casimir_search.optimization import DifferentialEvolution, Search, Sobol
from casimir_search.pilot import SixBodyFamily
from casimir_search.tables import METRICS, SearchTable, load_design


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
    p.add_argument("--metric", choices=METRICS, default="minimal")
    p.add_argument("--init", type=Path, help="seed from another search CSV")
    p.add_argument(
        "--skip-prescan", action="store_true", help="skip repeated control sweeps"
    )
    args = p.parse_args()

    family = SixBodyFamily(args.paired)
    start = load_design(args.init, args.metric) if args.init else None
    stages = [partial(family.initialize, start=start, prescan=not args.skip_prescan)]
    if args.random:
        stages.append(Sobol(family.bounds, args.random, args.seed))
    if args.rounds:
        population = partial(family.population, size=args.pop, seed=args.seed)
        stages.append(
            DifferentialEvolution(family.bounds, population, args.rounds, args.seed)
        )

    quad = cylinder(*args.grid)

    def evaluate(design):
        values = objective(
            design,
            quad,
            n=args.n,
            nf=args.nf,
            gpu=args.gpu,
            eta=args.eta,
            rot=args.rot,
            improved=True,
        )
        return dict(zip(METRICS, values, strict=True))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", newline="", buffering=1) as stream:
        table = SearchTable(stream)

        def report(trial):
            print(
                f"#{trial.number:04d} {trial.stage:14s} {trial.scores[args.metric]:.9g}",
                flush=True,
            )

        search = Search(evaluate, args.metric, table, on_improvement=report)
        best = search.run(stages)
        print(
            f"{search.count} evaluations. Lowest coarse {args.metric} score "
            f"{best.scores[args.metric]:.10g}. Refine before interpreting."
        )


if __name__ == "__main__":
    main()
