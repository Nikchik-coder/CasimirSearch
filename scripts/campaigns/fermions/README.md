# Charged fermion controls

[Equations, assumptions and sources](../../../research/fermions/STATUS.md) ·
[Run ledger](../../../STATUS.md)

From the repository root with a synced environment and a fresh output directory,
use a single BLAS thread per worker. The two CPU controls use independent files.
The GPU command requires a separate authorized device allocation as described
in the repository guidelines. Set `CUDA_VISIBLE_DEVICES` before startup.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
out=runs/fermions/example-01
tool=scripts/campaigns/fermions
.venv/bin/python "$tool/pilot.py" cpu "$out"
.venv/bin/python "$tool/flat.py" "$out"
.venv/bin/python "$tool/pilot.py" gpu "$out"
.venv/bin/python "$tool/report.py" "$out"
```

Use `replay` instead of `gpu` in a fresh directory for a full NumPy
recalculation. The GPU path first compares every 97th case with NumPy
at step 0.1 before running 512-row batches at both step sizes. Its
24 GiB pool ceiling is independent of context overhead. Seed 6100
is reserved, the pilot itself uses deterministic quadrature.
Atomic `part-*.csv` files permit resumption only for identical source,
configuration, mode and environment. Keep these private. A resumed
sweep time excludes work already saved.

For the report, combine reviewed `reference.csv`, `tubes.csv`, `physical.csv`,
`cpu.json`, `flat.csv`, `sweep.csv` and `gpu.json` in the same archive.
Pass that directory to `report.py`. Open the resulting `report.html`
in a browser. The report uses local data only.

The `sweep.csv` columns without a prefix contain the compact excess.
The `bath_` columns are the thermal line relative to the cold line.
`pt` is either transverse pressure. Both `nz` and `rho` use the
same dimensionless units. The `_step` columns are absolute changes
in quadrature. `physical.csv` uses the antiperiodic case with SI
units in column names. `tubes.csv` contains energy per unit length.
`flat.csv` contains energy per cell and spatially averaged stress.
No field-level output represents the total energy of an apparatus.
