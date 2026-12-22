# Independent force and compensation tests

[Interactive controls](report.html) · [Derivation, literature and feasibility](../../../research/limits/STATUS.md) · [Reproduce](../../../scripts/campaigns/limits/README.md) · [Lattice test](../../ym/flux-01/report.html)

The leading four-dimensional effective string at 1 fm with √σ = 0.44 GeV has positive energy 0.92945 GeV after a constant endpoint subtraction. Its energy per unit length falls short of its tension by 0.02039 GeV² (16,554 J/m). This is a one-dimensional prediction. Converting it to a local density by picking a tube area would assume the conclusion we want to test.

**Independent test.** The monotone-force integral brackets the rise of V − RF from 0.5 to 1 fm between 111 and 129 MeV at β=6, compared with about 103 MeV at leading string order. The interval describes interpolation ambiguity on central data. Marginal statistical errors add at most about 1.0 MeV in standard deviation per endpoint. The coarsest input instead gives 117 to 136 MeV. The discrepancy cautions against applying the asymptotic string formula to short sources. The additive energy constant drops out of this difference.

- [Force brackets](bounds.csv) use [published force data](https://arxiv.org/pdf/hep-lat/0207003#page=18). No new ensembles enter the analysis.
- [Regulated sum](modes.csv) approaches −π/12 with final error 5.12 × 10⁻⁷ and about fourfold improvement per halving. [String models](string.csv) include a square-root comparison.
- [Matched lengths](matched.csv) compare ideal plates and a compact massless lowest Landau sector in natural and SI units. No complete source, apparatus mass or ray ratio follows from these models.
- CPU `force-01` at e2c1cfc, deterministic double precision, one thread. Test the transverse integral against the force at independently matched separations before inferring the microscopic distribution.
