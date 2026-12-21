# Supplied 3D scalar pilot

Source archive `Casimir-3D-kit.zip`, dated 2026-12-21. Its SHA-256 digest is
`c15657c7daaef55153253c3b87d517132780d40b223f5028373b70d5ffcda079`.
These are the supplied tables with normalized line endings and the
[standalone viewer](Casimir-3D.html). Open the downloaded HTML locally.
The viewer uses saved data. Each configuration has its own tuned height.

[CPU reproduction commands](../../../scripts/campaigns/shapes_3d/README.md)
and [physical conventions](../../../research/shapes_3d/PLAN.md) describe
the implementation in this repository. The archive did not record exact
package versions or a source commit.

| Evidence | Contents |
| --- | --- |
| [Sector search](pilot.csv) and [paired search](pilot-paired.csv) | Seeds 41 and 88, respectively 659 and 588 evaluations including controls |
| [Staggered inputs](verified/) and [refinement](refined/checks.csv) | Tuned designs and convergence through 256 surface nodes per body |
| [Aligned cases](aligned/checks.csv) | Height-tuned designs through 192 nodes |
| [Twist sweep](twist.csv) | Rotation at fixed height |
| [Staggered](crosscheck.csv) and [aligned](aligned/crosscheck.csv) cross-checks | Physical-surface solver using finite differences |
| [Interaction orders](interactions/orders.csv) | Inclusion–exclusion over [63 subsets](interactions/subsets.csv) at two resolutions |

Treat the data as numerical evidence for the stated model. The two
discretizations share the geometry and stress formula. Their difference
measures sensitivity to the method and gives no rigorous error bound.
