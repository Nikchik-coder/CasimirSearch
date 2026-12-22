# Prior work on clearance and vacuum energy

Review updated 2026-12-22. [Question and results](OFFSET.md) · [Concentric sign convention](HOLLOW.md) · [Multiplier comparison](MULTIPLIER.md)

**Search finding.** I found exact formulas covering the spherical geometries, precedents for the boundary differentiation, and several related domain comparisons. I found no equivalent extremum theorem for the signed, full, renormalized electromagnetic ground-state density averaged over a fixed spatial target with a clearance obstacle. This is a targeted search result. It cannot establish priority. The supplied universal conjecture fails in the multiple-wall class.

The search covered arXiv, journal abstracts and available full texts. Combinations included Maxwell Hadamard derivative, PEC domain perturbation, cavity eigenvalue optimization, obstacle resolvent ordering, electromagnetic Casimir density between concentric spherical shells, shape optimization, local quantum inequalities, signed response bounds, uniform offset and Minkowski sum. I checked the normalization, single-wall limits and two-shell display in Saharian's original PDF. Some other entries below were screened by abstract or relevant section. No systematic citation census or check of all non-English primary sources was performed.

## Closest physical precedents

| Work | Scope and implications |
| --- | --- |
| [Saharian, generalized Abel–Plana formula, §§14.1–14.2](https://arxiv.org/pdf/0708.1187#page=59) | Equations 14.15–22 supply the interior partial waves. Equations 14.24–25 relate a spherical average to radial pressure. The exterior sign and the concentric configuration already appear in 14.42–50. The new comparison here poses the inner radius as a feasible design variable and bounds its derivative over a finite parameter rectangle. See the [sign discrepancy](HOLLOW.md). |
| [Graham, Olum and Schwartz-Perlov, exterior of a dielectric ball](https://arxiv.org/abs/gr-qc/0407006) | Exterior electromagnetic energy conditions give a physical reason to suspect an inner inclusion can add a positive cost. A surrounding reflecting wall changes the Green function, so the isolated result does not settle the comparison. |
| [Sopova and Ford, dielectric half-space](https://arxiv.org/abs/quant-ph/0204125) | Electric and magnetic contributions can cancel or compete, depending on the material limit. The ideal PEC and dispersive problems must be distinguished. |
| [Strohmaier and Waters, relative trace formula](https://arxiv.org/abs/2111.15331) | Rigorous electromagnetic boundary and trace machinery for relative scattering quantities. Removing the isolated objects changes the observable. Here both isolated self terms remain in the local density. |

## Shape derivatives, geometry and monotonicity

* [Lamberti and Zaccaron](https://arxiv.org/abs/2004.11316) derive analytic dependence and Hadamard formulas for Maxwell cavity spectral quantities and examine critical balls. [Lamberti, Pauly and Zaccaron](https://arxiv.org/abs/2502.12670) extend the study to de Rham complexes, mixed boundaries and Lipschitz deformations. Eigenvalue stationarity under a volume constraint differs from the one-sided derivative of a target integral.
* [Hettlich's domain-derivative notes](https://events.math.unipd.it/electromathseminar/sites/default/files/Hettlich_talk_feb21.pdf) and [the PEC perturbation formula in §3 of this scattering study](https://www.research-collection.ethz.ch/server/api/core/bitstreams/2e4737c0-affe-4d84-9033-c03e569caf01/content#page=10) treat moving electromagnetic walls. [Costabel and Le Louër](https://arxiv.org/abs/1105.2479) address differentiability of electromagnetic boundary operators for dielectric obstacles. These methods motivate the trace calculation. The vacuum subtraction and interchange of the imaginary-frequency integral require additional hypotheses.
* [Gradient-based cavity eigenvalue optimization](https://arxiv.org/abs/2310.15751) and [robust RF cavity optimization](https://arxiv.org/abs/1905.13693) demonstrate sensitivity-based design for resonant observables. [Monotonicity in Maxwell inverse scattering](https://www.aimsciences.org/article/doi/10.3934/ipi.2022032) concerns order properties of scattering data. Those orderings do not imply an ordering of the signed electromagnetic stress.
* [Kenneth and Klich](https://arxiv.org/abs/quant-ph/0601011) obtain attraction for reflection-related bodies. A force sign under a translation has no immediate implication for an arbitrary local wall variation.

## Bounds and inverse design

* [Fewster and Pfenning on spin-one quantum inequalities](https://arxiv.org/abs/gr-qc/0303106) give lower bounds for time-sampled energy densities under geometric and state assumptions. Their [local covariance study](https://arxiv.org/abs/math-ph/0602042) derives geometric constraints on ground-state densities from locally flat regions. These are important precedents for distance-dependent floors. Transferring a specific constant requires checking the field, topology, spacetime patch and sampling prescription.
* [Venkataram et al.](https://arxiv.org/abs/1911.10295) use Maxwell positivity and a bounding domain to constrain Casimir–Polder forces. This is a close methodological precedent. Here the signed electric and magnetic blocks arise together from a single PEC response. The [review of electromagnetic limits](https://www.nature.com/articles/s42254-022-00468-w) places such operator and conservation-law relaxations in context.
* [Bennett and Buhmann](https://doi.org/10.1088/1367-2630/abac3a) formulate inverse design in macroscopic QED. [Matuszak, Buhmann and Bennett](https://arxiv.org/abs/2209.03873) implement shape changes with level sets. These establish substantial prior work on Green-tensor optimization for light–matter observables.

## Questions for independent review

1. Check the two-shell sign against additional editions and original references [34–37] in Saharian. The interval calculation is conditional on the specified radial Green reduction.
2. Seek existing sharp electric-to-magnetic extension inequalities in trace spaces and local energy bounds for the same static subtraction. The multiplier proof here is offered for checking without a priority claim.
3. Test whether convexity of the **target**, connectedness of the **conductor**, or absence of bounded complementary components of the **offset** gives a provable sign. Those are different restrictions.
