# Clearance selects between three radial regimes

[Data](../../results/electromagnetic/clearance-01/README.md) · [Radial identities](RADIAL.md) · [General bounds](CLEARANCE.md)

Use the original hollow layer $c=3/4$, $d=(c^3+3V/(4\pi))^{1/3}$, $V=0.027$. At clearance $h$, fix the outer radius $R=d+h$ and allow $0\le a\le c-h$ if the area permits. Zero removes the inner wall. No imposed charge or static bias. This is a one-dimensional constrained optimization for each $h$. The partial-wave solutions include both self and interaction fields.

## Interior optimum at h = 0.20

At $h=1/5$ the full interval $[0,0.55]$ fits the area ceiling. [Validated intervals](../../results/electromagnetic/clearance-01/interior.csv) give

$$
U(0.490)-U(0)<-0.03354,\qquad
U(0.490)-U(0.550)<-0.03841.
$$

Continuity including removal follows from the [small-wall expansion](RADIAL.md) and positive minimum gap. Compactness gives a global minimizer **strictly inside this radial interval**. Also $U'(0.480)<-0.07844$, $U'(0.495)>0.04846$, so at least one local minimum lies between those radii. The data do not certify its uniqueness or that the global minimizer is in this tighter bracket. The estimated stationary point at 0.49022809 comes from two independent numerical refinements and the mean −0.70090930 from direct radial integration as well as pressure reduction.

The [Arb calculation](../../scripts/campaigns/electromagnetic/controls/interior_proof.py) uses the regularized waves and endpoint formula of [the original proof](RADIAL.md). Each retained term encloses the finite complex-ball quadrature, with 144-bit working precision, modes through 110 and dimensionless frequency $x$ through 96. This replaces a failed attempt with a longer finite interval and lower precision, which returned an unresolved ball in mode 45. Replaying all 550 terms reproduced the ledger and interval summary byte for byte.

For the tail let $p=a/r$, $q=R/r$, $M=\ell+1+x$. Here $p<0.74$, $q>1.25$, $1/q<0.8$, $q<1.28$. For either propagation ratio the previous Wronskian estimate gives

$$
\min(0.8^{2\ell+1}, e^{-x/2}).
$$

The round-trip ratio is at most $(a/R)^{2\ell+1}$. Even allowing a factor 3 for polarization, it is below 0.58. Hence the inverse determinant is below 2.39 and its square below 5.67. The pressure quadratics are bounded by $8M^2$ for the reflected solution and $2M^2$ for an individual wave. The radius derivatives here are evaluated only for $a\ge0.48$, so $(t(px)+u(px))/a\le5M$ by $t(z)\le\ell+1+z$, $u(z)\le\ell+z$. The polarization factors for their sum are bounded by $1+3$. Together with $(2\ell+1)/(t+u)\le1$ this gives the conservative common majorant $8192M^3$ times the propagation estimate above.

Integrate the exponential from 96 for each retained mode. For $\ell\ge111$ split at $\ell+1$, use the power on the left and the exponential on the right. Each majorant shrinks by a factor below 0.70 per mode (bound the polynomial growth by $(113/112)^4$), so four times the first term suffices. Apply the two-endpoint normalization $1/(\pi Vc)$. The resulting absolute remainder is below $5.276\times10^{-7}$ per component. This is a computer-assisted bound under the stated Maxwell model. External mathematical review is outstanding.

## The three different questions

1. **Should an infinitesimal inner body be inserted?** The volume-weighted dipole coefficient $C_3(h)$ increases strictly by the monotonicity of $J((d+h)/r)$ proved in [RADIAL](RADIAL.md). Evaluating its pressure primitive at the endpoints gives [opposite interval signs](../../results/electromagnetic/clearance-01/dipole_transition.csv) at 0.2664445745 and 0.2664445746. The [calculation](../../scripts/campaigns/electromagnetic/controls/dipole_crossing.py) bounds the tail after 64 by $24\cdot66^4 e^{-128}/r^3$ before endpoint normalization. The root is unique. Below it a sufficiently small wall lowers the mean. Above it the mean increases. The local ratio 1.356896909… is averaged over a layer of nonzero thickness here.
2. **Does complete removal beat the offset?** The two endpoint energies cross numerically at $h\approx0.19770819$.
3. **Is a small recession from the offset favorable?** The computed radius slope at the offset crosses zero near $h\approx0.14027097$. Positive slope means a recession lowers the mean. Both [finite-wall roots](../../results/electromagnetic/clearance-01/crossings.csv) come from bracketed FP64 solves. Neither has a uniqueness certificate.

At 0.15, removal is worse than offset, yet a small recession improves on offset. At 0.20 both extremes are inferior. Near 0.35 the earlier monotonicity proof applies. This separates three distinct design decisions. As clearance decreases, the negative interaction of the opposing walls competes with the positive exterior term of an isolated inner sphere. At 0.10 the offset is far more negative than the outer-only value. The sign of curvature on each wall and the topology remain unchanged. Even at fixed inner radius and fixed target, varying the outer wall can change the response to a small inner body. A rule using only the sign of mean or Gaussian curvature cannot capture this dependence.

The broader first-order criterion is the signed target integral of the Maxwell boundary traces in [OFFSET](OFFSET.md). A permitted nonnegative normal velocity supported on a negative patch gives descent with area slack. Positive traces give first-order resistance, without controlling distant alternatives. For the [connected bowl](CONVEXITY.md), the two solvers agree on a finite recess at 0.25 and 0.20 but disagree at 0.15. Inferring a critical concavity or importing the spherical threshold into that chart would require stronger error control.
