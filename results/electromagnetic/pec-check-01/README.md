# Initial electromagnetic checks and target maps

Cluster CPU run `pec-check-01`, 2026-12-21, source `b9cf932`. Reproduce with
the [campaign commands](../../../scripts/campaigns/electromagnetic/README.md)
through `plates-map-02`. Deterministic float64, Python 3.12.14, NumPy 2.5.5,
SciPy 1.18.1. Four independent validation workers and up to three concurrent
maps, one BLAS thread each. The memory limit was 6 GiB per process. The
validation limit was 240 seconds and the map limit 180 seconds per case.
All exited successfully. No random seeds or checkpoints.

[Checks](checks.csv) lists center values under mesh and frequency refinement.
A unit conducting shell should approach −0.0381 at the center
([Saharian, Eq. 8.32](https://arxiv.org/pdf/hep-th/0002239#page=30)).
The differences at 20, 80 and 320 faces were 80.3%, 18.7% and 4.6%.
Changing the frequency order and cutoff from 20 and 16 to 32 and 24 at 320
faces shifted the density by less than 2 × 10⁻¹⁰.

For squares of width 3 and gap 1, the midpoint density changes sign between
6 and 8 cells per axis. At 16 cells, the magnitude is 22.8% below the
[infinite-plate limit](https://doi.org/10.1103/PhysRev.184.1272).
The difference includes edge and mesh effects. At 12 cells, increasing
frequency order and cutoff together shifts the density by 2.55 × 10⁻⁶.
The much larger mesh dependence prevents a precise inference from that value.

## Target maps

The cube has side 0.6 for the shell and 0.3 for both pairs. At each center
of a grid cell, the map contains the full tensor, the z-null projection,
the least null projection and two sign flags. Each linked directory also
includes net forces and the cube integral. All maps use order 20 and cutoff
24. Density is in units of ℏc per fourth power of the chosen length unit.

| Run | Faces | Samples | Mean density | Negative samples | Force on body 0 along z |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Shell 01](shell-map-01/) | 320 | 343 | −0.051408 | 343 | 0 |
| [Plates 01](plates-map-01/) | 576 | 125 | −0.005834 | 125 | 0.24927 |
| [Plates 02](plates-map-02/) | 1,024 | 125 | −0.009179 | 125 | 0.25243 |
| [Bowls 01](bowls-map-01/) | 400 | 125 | +0.001628 | 25 | 0.07429 |
| [Bowls 02](bowls-map-02/) | 1,024 | 125 | −0.000579 | 75 | 0.07608 |

The two bowl meshes give opposite signs for the **mean** while their
central samples are both negative. The two estimates of negative volume
differ by a factor of three. No shape ranking is supported.
