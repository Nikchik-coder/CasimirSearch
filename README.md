# CasimirSearch

Can six curved bodies surrounding a clear light path produce more negative
**local null stress** than six spheres with the same volume and clearance?
CasimirSearch is a computational field theory project for exploring that
question in three dimensions.

![Two views of the six-body seed, showing the clear tube and central sampling region](research/shapes_3d/seed.svg)

The first design places two staggered groups of three tilted spheroids around
the z axis. The search will vary shape, orientation and placement, and give
the sphere control its own spacing search. The score is the mean null stress
inside a fixed central ball. We will separately integrate along the complete
light ray to see how positive and negative contributions balance.

**Current scope.** The CPU preview builds both geometries and checks their
constraints. The field solver, optimizer and GPU backend are planned. No
configuration has a verified stress score yet.

## Try the geometry

From the repository root with Python 3.10 or later, run the following
commands. The preview and tests use only the standard library.

```bash
export PYTHONPATH=src
python3 scripts/campaigns/shapes_3d/preview.py
python3 -m unittest discover -s tests -v
```

The preview prints JSON with six centers, unit axes and pairs of semiaxes
for each design. To try another geometry, copy the [seed configuration](scripts/campaigns/shapes_3d/configs/staggered.json)
and pass its path to `preview.py`. The [design notes](research/shapes_3d/PLAN.md)
explain the parameters and the conservative separation check.

For an editable install, run `uv sync --locked` and use `.venv/bin/python`
in place of `python3`. This route needs no `PYTHONPATH` setting.

## Research tracks

| Study | First comparison | Progress |
| --- | --- | --- |
| [3D shape search](research/shapes_3d/PLAN.md) | Tilted shapes versus equal-volume spheres at fixed clearance | [Geometry ready](research/shapes_3d/STATUS.md) |
| [Perforated plates](research/apertures/STATUS.md) | Single-plate benchmark, then stacks of aligned apertures | Pilot excerpt awaiting reproduction |

See the [repository map](MAP.md) for code, research notes and data locations.
[Agent instructions](AGENTS.md) cover validation and run handling. Cluster
access details stay in the Git-ignored `CLUSTER_GPU.local.md` on configured
workstations.
