# Magnetic field and fermion pilot

[Open the interactive comparison](report.html) · [Theory and literature](../../../research/fermions/STATUS.md) · [Commands](../../../scripts/campaigns/fermions/README.md) · [Flux tubes](../../ym/flux-01/report.html)

**A negative electron-vacuum contribution survives in structured magnetic fields in this approximation. The Maxwell field more than offsets it in every tested cell average.** The axial result for a straight static tube is exactly zero by boost symmetry at zero temperature.

| 1 T RMS, one reduced Compton width, period 16 widths | Quantum contribution to mean N (J/m³) | Classical contribution (J/m³) |
| --- | ---: | ---: |
| Straight | 0 | 0 |
| Torus | −448.39 | 795,775 |
| Bottle | −101.29 | 92,046 |
| Coupled | −164.35 | 159,155 |
| Twist | −833.60 | 663,146 |
| Chain | −88.21 | 78,088 |
| Localized core and returns | −166.31 | 159,155 |

At Fourier cutoff 24 the twist cancels just 0.126% of the positive field term. Varying the cutoff from 16 to 24 moves its sea term by 0.028 J/m³. Required RMS current density in this example is 6.62 × 10¹⁸ A/m². These are formal background fields with repeating sources, continuous electron momenta and on-shell charge subtraction at quadratic order. Local minima, negative lengths, ray integrals, production costs and support energies remain unmeasured.

## What changes in a compact direction?

In units of ħc/L⁴ with antiperiodic spinors and zero temperature, the massless lowest level at b=1000 gives ρ=−83.3333 and N=−166.667. At the same dimensionless field and mL=10 these become −0.018895 and −0.217934. For mL=50 the latter is about −9 × 10⁻¹⁸. Degeneracy grows linearly with flux. It cannot remove exponential suppression at fixed field or at polynomially increasing field. For a physical electron, even 100 critical fields at L=0.1 nm yield roughly −3.9 × 10⁻⁸⁹ J/m³ axial compact excess at zero temperature. Exact zeros far into the massive tail in [physical.csv](physical.csv) can be underflow. A massless or compact sector requires separate physical justification.

## Evidence

- Cluster `landau-cpu-01` and `landau-gpu-01` at e2c1cfc, [CPU](cpu.json) and [GPU](gpu.json), FP64, deterministic seed 6100. [48 independent winding comparisons](reference.csv) agree within 7.7 × 10⁻¹² absolute. [20 return-flux controls](tubes.csv) and 192 dimensional cases. [13,464 thermal and twist cases](sweep.csv) on one H100, peak sampled 709 MiB. The CPU subset comparison used absolute 2 × 10⁻⁹ plus relative 2 × 10⁻¹¹ tolerance. Absolute maximum difference 2.33 × 10⁻⁸ across the full output including large bath values. Halving the log step moves the compact N by at most 7.28 × 10⁻¹².
- [84 spectral tests](flat.csv) in `flat-01` at 7e3707a, CPU. The [strain check](../../../tests/test_fermions.py) tests the stress independently. Compare the sea and field at fixed normalization. Add thermal background only once when changing references.
- Next resolve the local stress including source forces before optimizing. Full finite-field Dirac scattering, supporting matter and a self-consistent geometry remain open.
