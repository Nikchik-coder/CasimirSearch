# Electromagnetic CPU experiments

Run from the repository root with the [project environment](../../../README.md#run-locally).
Each command creates a new directory in `runs/electromagnetic/`. Keep the
same unit for all coordinates. The solver uses inverse length for the
frequency cutoff. Use fresh run IDs on repeats.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
em=scripts/campaigns/electromagnetic
.venv/bin/python "$em/validate.py" pec-check-01 --workers 4
.venv/bin/python "$em/simulate.py" shell-map-01 --shell 2 --grid 7 --extent 0.6
.venv/bin/python "$em/simulate.py" plates-map-01 --gap 1 --width 3 --cells 12 --grid 5
.venv/bin/python "$em/simulate.py" bowls-map-01 --splines "$em/configs/bowls.json" --cells 10 --grid 5
```

With no geometry option, the plates lie at z = ±gap/2. For a curved pair,
edit the [control points](configs/bowls.json). Each entry in the outer list
is one rectangular control net with three coordinates per point. Increasing
`--cells` retessellates the same surface. Use `--grading 1.6` to place more triangles
near the center of the square or spline parameter grid. Zero selects uniform
spacing. Values up to 3 are allowed. Check stretched triangles separately. For other geometries use
`--stl first.stl second.stl` with one ASCII or binary STL per rigid object.
The order sets the zero-based indices used for forces. A closed mesh models
a hollow conducting shell. Meshes have no inferred material, scale or thickness.

The dense implementation allows 1,280 triangles across all surfaces and
4,096 sample points. Use conforming meshes with shared vertex coordinates,
disjoint bodies, no self-intersections and a target cube entirely in vacuum.
The map command rejects triangles intersecting the target cube, including
between sample points. Check any additional clearance required by the study.
Basic checks catch on-panel probes, degenerate or isolated triangles, duplicate faces,
non-manifold edges and intersection between bodies. There is no mesh repair.
Refine especially near corners, thin gaps or probes close to a surface.

## Reading a run

- `config.json` and `surfaces.npz` record settings and the exact geometry.
- `map.vtk` opens in ParaView. Select a scalar and use Slice or Threshold.
  `map.csv` includes positions and all 16 components in time, x, y, z order.
  The grid contains the centers of equal cells in the cube `--extent` wide
  about `--center X Y Z`. The default null projection is along z.
  `--direction X Y Z` selects another spatial direction, normalized at use.
- `negative_density` uses the sign of the full scattered energy density.
  `nec_violation` uses the least null projection across directions. Both
  flags are raw estimates with a zero threshold. Check their stability
  under refinement before attributing meaning to any individual point.
- `fields.npz` stores the full tensor and the interaction tensor after
  subtracting all isolated-body tensors. `forces.csv` gives each net force.
  `summary.json` contains midpoint estimates of the target energy and
  flagged volumes, and the separate system interaction energy.
- `validate.py` writes `checks.csv` for the center of a unit spherical
  shell and the midpoint between finite squares of side 3 and gap 1.
  The infinite-plane comparison includes finite-size effects. Increase
  `--order` and `--cutoff` independently of the surface resolution and
  refine `--grid` for integrated target values.

See [study status](../../../research/electromagnetic/STATUS.md) for limitations
and [the model](../../../research/electromagnetic/METHOD.md) for conventions.
The [offline report](../../../results/electromagnetic/compare.html) embeds
three fields from the nine reviewed CSV maps. Use
`.venv/bin/python "$em/refresh_viewer.py"` to refresh values after updating
the curated tables. Keep the report labels and geometry descriptions
synchronized with those inputs.

## Resolution checks

Reproduce the finer maps after the first examples. The shell check has 1,280
faces. The last two plate runs vary the width and grade the mesh, keeping
the central cell size approximately fixed as the outer edges move.

```bash
.venv/bin/python "$em/simulate.py" bowls-map-02 --splines "$em/configs/bowls.json" --cells 16 --grid 5
.venv/bin/python "$em/simulate.py" plates-map-02 --gap 1 --width 3 --cells 16 --grid 5
.venv/bin/python "$em/simulate.py" shell-map-02 --shell 3 --grid 7 --extent 0.6
.venv/bin/python "$em/simulate.py" bowls-map-03 --splines "$em/configs/bowls.json" --cells 16 --grid 5 --grading 1.6
.venv/bin/python "$em/simulate.py" plates-map-03 --gap 1 --width 3 --cells 16 --grid 5 --grading 1.6
.venv/bin/python "$em/simulate.py" plates-map-04 --gap 1 --width 5 --cells 16 --grid 5 --grading 2.4
```
