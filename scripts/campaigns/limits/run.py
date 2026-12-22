"""Build the conditional force bracket and two matched-length benchmarks."""

import argparse
import csv
from dataclasses import asdict
from math import pi
from pathlib import Path

from casimir_search.limits.scales import FM, GEV, GEV_FM, reference
from casimir_search.limits.string import moment_increment, regulated_modes, string_state


def write(folder, name, rows):
    with (folder / f"{name}.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def force_brackets():
    source = Path(__file__).parent / "configs" / "force.csv"
    with source.open() as stream:
        samples = list(csv.DictReader(stream))
    for beta in sorted({s["beta"] for s in samples}):
        rows = [s for s in samples if s["beta"] == beta]
        for i in range(len(rows) - 1):
            block = rows[i:]
            bound = moment_increment(
                *([float(s[k]) for s in block] for k in ("x", "force", "error"))
            )
            x = float(block[0]["x"])
            yield dict(
                beta=beta,
                start_r0=x,
                end_r0=2,
                **asdict(bound),
                leading=pi / 6 * (1 / x - 0.5),
                lower_GeV=bound.lower * GEV_FM / 0.5,
                upper_GeV=bound.upper * GEV_FM / 0.5,
            )


def strings():
    for fm in (1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 4, 5, 6):
        r = fm / GEV_FM
        for model in ("leading", "square root"):
            energy, force, n = string_state(r, 0.44**2, root=model != "leading")
            yield {
                "model": model,
                "R_fm": fm,
                "E_GeV": energy,
                "force_GeV2": force,
                "N_line_GeV2": n,
                "N_line_J_m": n * GEV / (FM * GEV_FM),
                "M_GeV": r * n,
                "M_J": r * n * GEV,
                "relative_to_tension": n / 0.44**2,
            }


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    write(out, "bounds", list(force_brackets()))
    write(out, "string", list(strings()))
    write(
        out,
        "matched",
        [
            reference(r, flux > 0, flux)
            for r in (FM, 2 * FM, 3 * FM, 386.159e-15, 40e-9, 1e-6)
            for flux in (0, 1, 16, 256)
        ],
    )
    write(
        out,
        "modes",
        [
            {
                "epsilon": eps,
                "regulated": (val := regulated_modes(eps)),
                "exact": -pi / 12,
                "residual": val + pi / 12,
            }
            for eps in (0.4, 0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625)
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
