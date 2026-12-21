# CPU verification of the six-body pilot

Run `cpu-check-01`, 2026-12-21. Source `846e32c`. Python 3.10.12, NumPy
2.2.6, SciPy 1.15.2, float64. A separate CPU environment used the cluster's
preinstalled numerical libraries while the locked GPU environment installed.
Each process had one BLAS thread, a 6 GiB address-space cap and 600 seconds.
Four independent jobs ran together, followed by two 320-node checks.

## Reproduction

From the repository root with the package installed, choose a fresh directory.
The commands below show the cases in sequence. The two 320-node checks
were appended to the corresponding 192 and 256-node tables.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py="$PWD/.venv/bin/python"
scripts="$PWD/scripts/campaigns/shapes_3d"
pilot="$PWD/results/shapes_3d/pilot"
mkdir -p runs/shapes_3d
mkdir runs/shapes_3d/cpu-verify || exit 1
cd runs/shapes_3d/cpu-verify || exit 1
"$py" "$scripts/paired.py"
for family in aligned verified; do
    "$py" "$scripts/crosscheck.py" "$pilot/$family" --n 192 256 320 --out "$family.csv"
done
"$py" "$scripts/subsets.py" --design "$pilot/aligned/ellipsoids.csv" --dir interactions --n 96 144
```

## Results

The [height fit](height-fit.csv) reproduced the supplied aligned minimal
means at 192 nodes. The physical-surface check used a 2 × 9 × 5 cylinder
rule, 20 frequency nodes and a cutoff of 12. The table shows the signed
minimal mean multiplied by 1,000. Lengths use the clearance radius a.

| Single-layer solve | 192 nodes | 256 nodes | 320 nodes |
| --- | ---: | ---: | ---: |
| [Staggered spheres](verified.csv) | −1.46996 | −1.47020 | −1.47038 |
| [Staggered ellipsoids](verified.csv) | −1.73349 | −1.73380 | −1.73400 |
| [Aligned spheres](aligned.csv) | −1.48732 | −1.48757 | −1.48774 |
| [Aligned ellipsoids](aligned.csv) | −1.75100 | −1.75131 | −1.75152 |

At 320 nodes per body the aligned magnitude improves by 17.73%. The
aligned ellipsoid mean differs by about 0.022% from the 192-node
interior-source estimate. This difference measures sensitivity to the methods and grids. A rigorous
error bound remains open.

The [interaction orders](orders.csv) use [all 63 nonempty subsets](subsets.csv)
of the aligned ellipsoid design at each resolution. At 144 nodes, in the
same scaled units, the conformal sum of isolated bodies is +0.18360.
Adding the pair terms takes it to −0.22406. Including every order gives
−0.12324. This sign change concerns the mean over the target cylinder.
