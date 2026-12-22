# Replaying the independent study

Run the deterministic CPU controls from the repository root in a fresh directory.

```bash
export OPENBLAS_NUM_THREADS=1
.venv/bin/python scripts/campaigns/limits/run.py runs/limits/force-01
.venv/bin/python scripts/campaigns/limits/report.py runs/limits/force-01
```

Open `report.html` in a browser. The report takes all numerical inputs from the
four tables. See the [mathematics and caveats](../../../research/limits/STATUS.md).

- [force.csv](configs/force.csv) transcribes the four-dimensional rows
  with x ≥ 1 from [Table 4](https://arxiv.org/pdf/hep-lat/0207003#page=18).
  Here x = R/r₀. Force and marginal error use units ħc/r₀².
- `bounds.csv` gives changes in V − RF up to 2r₀ in ħc/r₀ units plus an
  illustrative GeV conversion. SD ceilings cover reported statistics only.
- `string.csv` gives one-dimensional string predictions with endpoint
  constants removed. M has energy units. The signed line stress has
  force units. Neither gives a three-dimensional minimum or ray integral.
- `modes.csv` monitors regulator convergence in R δE/(ħc).
- `matched.csv` gives uniform sector densities, negative energy magnitudes
  in L³ and signed integrals over length L. These are uniform over that
  interval by assumption. Mass denotes a formal sector equivalent.
  E_field counts the classical B field in the cell only. Total apparatus
  energy, gravitational mass and complete-ray compensation are unknown.
