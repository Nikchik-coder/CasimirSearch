# Removing an inner wall and recessing a connected wall

[Radial derivation and certificate](../../../research/electromagnetic/RADIAL.md) · [Convexity and bowl geometry](../../../research/electromagnetic/CONVEXITY.md) · [Run instructions](../../../scripts/campaigns/electromagnetic/README.md#radial-and-convex-controls)

Neutral perfect conductors, zero temperature, free vacuum subtracted. Densities in $\hbar c/L^4$. Keep $V=0.027$, clearance 0.35 and area at most 18. The hollow layer starts at 0.75. Its outer radius 0.75380042843144845 follows from the volume. The outer wall is fixed at 1.10380042843144845, maximum area 17.32118.

| Inner radius | Mean | Gain in magnitude |
| ---: | ---: | ---: |
| 0.400 | −0.11476170861145 | reference |
| 0.399 | −0.11510833051659 | 0.30204% |
| 0.350 | −0.12695439612510 | 10.62435% |
| 0.300 | −0.13279571765480 | 15.71431% |
| 0.200 | −0.13717879382877 | 19.53359% |
| removed | −0.13837956657620 | 20.57991% |

[Interval radii](certified.csv) for these means are below $9\times10^{-15}$. At 0.4 the radius derivative is +0.34935360850132. The cubic coefficient at zero is +0.130313768973998. The inner TE term −0.13370645 is outweighed by TM +0.15732431. [Volume quadrature](direct.csv) reproduces the pressure calculation. Removal gains for inner target radii 0.4, 0.5, 0.6, 0.7 and 0.765 are 1.086%, 8.788%, 16.079%, 19.938% and 20.625%. Each compares only its own target.

[Pressure intervals](pressure.csv) and [55 bins](family.csv) cover the numerical certificate and a continuous sign proof respectively. The sign of the pointwise [dipole coefficient](dipole.csv) changes once at $1.356896909<R/r<1.356896910$ by [interval tests](crossing.csv) and monotonicity. [Limit checks](limits.csv) resolve a sign ambiguity in the printed two-sphere additions. [Failed direct waves](overflow.csv) preserve high-mode overflow. The scaled recurrence avoids that failure. Replays pressure-audit-01 and family-audit-01 at `1438d61` reproduced the three pressure, summary and family tables byte for byte.

## Two Maxwell methods

| Case | Surface currents | Auxiliary sources |
| --- | ---: | ---: |
| Inner 0.400 → removed, change in mean | −0.02352326 | −0.02361781 |
| 50° bowl, recess 0.05 | −0.00274508 | −0.00290593 |
| 70° bowl, recess 0.05 | −0.00356905 | −0.00374226 |

For 70° the refined means went from −0.14711436 to −0.15068341 (2.426%) and −0.15143419 to −0.15517645 (2.471%). Electric and magnetic changes were −0.033805 and +0.030236 for currents, −0.037167 and +0.033424 for sources. The absolute baseline spread of 0.00432 exceeds the gain. Paired shifts range from −0.00377745 to −0.00340356 including coarse grids. This is empirical evidence, with no rigorous error bar. The 36° recess has one method only. At 95° and 120° only gradients were tested. No convex target yielded a negative sampled derivative.

[Fields](fields.csv) and [manifest](manifest.json) record 64 survey and 26 verification cases. [Arrays](traces.npz) store signed electric and magnetic slopes by key and weighted frequency contributions with suffix `-spectrum`. Keep coarse false negatives on the isolated sphere. Both GPU runs passed calibration and replay in 220 seconds per card (0.1222 allocated GPU-hours total). No retries.
