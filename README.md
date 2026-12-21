# CasimirSearch

Which 3D arrangement of six bodies produces the most negative **mean null
stress** inside a clear tube? CasimirSearch varies shape, tilt and placement
at fixed body volume and axis clearance. The first model is a massless
Dirichlet scalar field in flat space.

[Download the interactive 3D viewer](results/shapes_3d/pilot/Casimir-3D.html)
and open it locally to rotate the four supplied configurations. Each uses
its own tuned height. The viewer displays precomputed data.

## Pilot comparison

The supplied CPU study reports the following dimensionless scores multiplied
by 1,000. The target is a cylinder of radius 0.35a and half-height 0.4a,
where a is the tube radius. The full-ray integral includes both infinite tails.

| Design | Minimal mean | Conformal mean | Full ray, minimal |
| --- | ---: | ---: | ---: |
| Staggered spheres | −1.471 | −0.093 | +0.893 |
| Staggered ellipsoids | −1.734 | −0.110 | +1.101 |
| Aligned spheres | −1.488 | −0.106 | +0.876 |
| Aligned ellipsoids | −1.752 | −0.123 | +1.084 |

The aligned ellipsoids give a 17.7% larger negative magnitude than the
aligned spheres in the minimal model. Both shape parameters reached their
search bounds. The complete-ray integral remains positive. These results
apply to the tested scalar configurations. Electromagnetic performance
and global optimality remain open.

See the [study status](research/shapes_3d/STATUS.md) for reproduction and
hardware checks, [methods](research/shapes_3d/PLAN.md) for definitions and
the [supplied data](results/shapes_3d/pilot/README.md) for the numerical tables.

## Run locally

Use Python 3.10 or later and uv. The default installation is CPU-only.

```bash
uv sync --locked
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python scripts/campaigns/shapes_3d/smoke.py
```

The [campaign guide](scripts/campaigns/shapes_3d/README.md) covers CPU
reproduction, a bounded two-GPU search and independent numerical checks.
The [geometry preview](scripts/campaigns/shapes_3d/preview.py) is a separate
spheroid example. Run it with `.venv/bin/python scripts/campaigns/shapes_3d/preview.py`.

[Repository map](MAP.md) · [Agent instructions](AGENTS.md) ·
[Perforated plate benchmark](research/apertures/STATUS.md)

Cluster details stay in the Git-ignored `CLUSTER_GPU.local.md` on configured
workstations. Synchronize project files through Git push and pull only.
