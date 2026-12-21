# 3D shape search

Updated 2026-12-21. [Design and validation plan](PLAN.md) · [Repository map](../../MAP.md)

## Live and queued

No CasimirSearch runs launched or queued here. Remote state has not been checked.

## What is verified

The [preview](../../scripts/campaigns/shapes_3d/preview.py) builds two triples
and a sphere control from the [seed](../../scripts/campaigns/shapes_3d/configs/staggered.json).
[CPU tests](../../tests/test_geometry.py) check volume, clearance, placement
and rejection of invalid inputs. The example dimensions are illustrative.

The initial suggestion that staggered triples perform well is unverified.
There are no stress data, optimized controls or GPU results in this checkout.

## Next steps

1. Implement a CPU reference for the local stress with explicit vacuum
   subtraction. Check it against a known scalar boundary problem.
2. Measure the seed and the sphere control with the same sampling scheme.
   Refine the surface mesh and quadrature independently.
3. Search spacing and twist for the spheres as well as the shaped bodies.
   Re-evaluate leading candidates at higher resolution and integrate both
   tails of the axial ray before drawing conclusions.

Save reviewed comparisons under `results/shapes_3d/` using the
[results guide](../../results/README.md).
