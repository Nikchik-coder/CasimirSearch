"""Evaluate a small PEC scene on a cubic target. Results are exploratory."""

import argparse
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import scipy

from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube, save_map
from casimir_search.em.mesh import (
    check_cube_clearance,
    read_stl,
    spherical_shell,
    spline_surface,
    square,
)
from casimir_search.em.observables import null_stress
from casimir_search.em.runtime import CPU, cuda
from casimir_search.em.solver import solve

ROOT = Path(__file__).resolve().parents[3]


def bodies(args):
    if args.stl:
        return [read_stl(path) for path in args.stl]
    if args.splines:
        return [
            spline_surface(p, args.cells, grading=args.grading)
            for p in json.loads(args.splines.read_text())
        ]
    if args.shell is not None:
        return [spherical_shell(1, args.shell)]
    if not np.isfinite(args.gap) or args.gap <= 0:
        raise ValueError("Plate gap must be positive")
    return [
        square(args.width, z, args.cells, grading=args.grading)
        for z in (-args.gap / 2, args.gap / 2)
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument(
        "--field-backend",
        choices=("cpu", "cuda"),
        help="Batched fields only. Omit for forces and interaction energy on CPU.",
    )
    source = parser.add_mutually_exclusive_group()
    source.add_argument(
        "--stl", type=Path, nargs="+", help="One STL per rigid conductor"
    )
    source.add_argument(
        "--splines", type=Path, help="JSON list of B-spline control grids"
    )
    source.add_argument(
        "--shell",
        type=int,
        choices=(0, 1, 2, 3),
        help="Unit spherical shell subdivision level",
    )
    parser.add_argument(
        "--cells", type=int, default=8, help="Subdivisions per square or spline axis"
    )
    parser.add_argument(
        "--grading",
        type=float,
        default=0.0,
        help="Concentrate spline or square mesh near the center (0 to 3)",
    )
    parser.add_argument("--gap", type=float, default=1.0)
    parser.add_argument("--width", type=float, default=3.0)
    parser.add_argument(
        "--grid", type=int, default=3, help="Midpoint samples along each target axis"
    )
    parser.add_argument(
        "--extent", type=float, default=0.3, help="Full side length of target cube"
    )
    parser.add_argument("--center", type=float, nargs=3, default=[0.0, 0.0, 0.0])
    parser.add_argument("--direction", type=float, nargs=3, default=[0.0, 0.0, 1.0])
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument("--cutoff", type=float, default=24.0)
    args = parser.parse_args()
    if (
        not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id)
        or not 1 <= args.cells <= 32
    ):
        parser.error("Use a fresh simple run ID and 1 to 32 surface subdivisions")
    dest = ROOT / "runs/electromagnetic" / args.run_id
    try:
        cube = Cube(tuple(args.center), args.extent, args.grid)
        null_stress(np.eye(4), args.direction)
        scene = bodies(args)
        check_cube_clearance(scene, cube.center, cube.extent)
        dest.mkdir(exist_ok=False, parents=True)
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            check=False,
            text=True,
            capture_output=True,
        ).stdout.strip()
        metadata = {
            "arguments": vars(args),
            "revision": revision,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "model": "static PEC, zero temperature, hbar=c=1",
            "faces": [len(b.triangles) for b in scene],
        }
        (dest / "config.json").write_text(
            json.dumps(metadata, default=str, indent=2) + "\n"
        )
        np.savez(
            dest / "surfaces.npz",
            **{f"body_{i}": b.triangles for i, b in enumerate(scene)},
        )
        settings = {"order": args.order, "cutoff": args.cutoff}
        points = cube.points
        if args.field_backend:
            runtime = cuda() if args.field_backend == "cuda" else CPU
            sol = integrate(scene, points, runtime=runtime, **settings)
            other = {"electric": sol.electric, "magnetic": sol.magnetic}
            extras = {}
        else:
            sol = solve(scene, points, **settings)
            other = {"interaction_tensor": sol.interaction_tensor, "forces": sol.forces}
            extras = {"interaction_energy": sol.interaction_energy}
            np.savetxt(
                dest / "forces.csv",
                np.column_stack([np.arange(len(scene)), sol.forces]),
                delimiter=",",
                header="body,Fx,Fy,Fz",
                comments="",
                fmt=["%d"] + ["%.16g"] * 3,
            )
        estimates = save_map(dest, cube, sol.tensor, args.direction)
        np.savez(dest / "fields.npz", points=points, tensor=sol.tensor, **other)
        summary = dict(
            **estimates,
            **extras,
            edges=sol.edges,
            warning="Exploratory. Refine the mesh, frequency integration and probe grid before interpreting signs.",
        )
        output = json.dumps(summary, indent=2, allow_nan=False)
        (dest / "summary.json").write_text(output + "\n")
        print(dest.relative_to(ROOT), output, sep="\n")
    except (OSError, ValueError, np.linalg.LinAlgError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
