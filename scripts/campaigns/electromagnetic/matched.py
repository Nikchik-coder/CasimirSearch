"""One fixed curved control against a flat patch with the same sheet area."""

import argparse
import re
from math import isqrt

from panel_study import Trial, run_campaign
from phase2 import ROOT

from casimir_search.em.matched import matched_controls
from casimir_search.em.mesh import spline_surface
from casimir_search.em.mirror import integrate_mirror

RISE = {"flat5": 0.0, "curved5": 0.3}


class Control(Trial):
    def geometry(self):
        n = isqrt(self.faces // 4)
        if 4 * n * n != self.faces or n % 2:
            raise ValueError("Use an even number of cells per side")
        return [
            spline_surface(c, n, grading=self.grading)
            for c in matched_controls(RISE[self.shape])
        ]


def checks():
    return [Control(s, 256, "full", grid=4) for s in RISE]


def cases():
    for n in (40, 48, 56):
        for g in (0.0, 1.6):
            for s in RISE:
                yield Control(s, 4 * n * n, "full", grading=g)
    for s in RISE:
        yield Control(s, 12544, "full", grading=1.6, grid=20)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("phase", choices=["cpu", "check", "study"])
    parser.add_argument("--worker", type=int, choices=(0, 1))
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a simple run ID")
    root = ROOT / "runs/electromagnetic" / args.run_id / "matched"
    run_campaign(
        root,
        args.phase,
        args.worker,
        checks(),
        checks(),
        list(cases()),
        integrate_mirror,
    )


if __name__ == "__main__":
    main()
