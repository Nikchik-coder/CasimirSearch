# Clearance, accessible energy and distance bounds

[Results](../../results/electromagnetic/clearance-01/README.md) · [Radial proof](RADIAL.md) · [Material models](DISPERSION.md) · [Run instructions](../../scripts/campaigns/electromagnetic/README.md#variable-clearance)

## Three objectives and two distances

Use the [neutral zero-temperature PEC problem](OFFSET.md) unless specified. The physical unit is $L$. Densities and pressures use $\hbar c/L^4$, integrated energies use $\hbar c/L$, null integrals use $\hbar c/L^3$. Count each boundary once. The ceiling is $18L^2$. The main target $K$ is a centered cube of side 0.30. Equal-volume filled balls, hollow layers and bowls change the target. Compare only within each target.

* $h$ is the minimum distance from $K$ to any conductor. Moving the wall changes the physical problem.
* $\delta$ is an independent exclusion from every conductor within the observed vacuum component. Varying it at fixed walls only changes what is counted. Inside a cube of half-side $s$ the retained cube has half-side $s-\delta$. Between radii $a,R$ retain $a+\delta<r<R-\delta$. With no inner wall retain the center.
* $J_1$ is the signed target mean. On any fixed observation region $\Omega$ define $J_2=\int_\Omega(-\rho)_+$, $P=\int_\Omega(\rho)_+$, signed energy $P-J_2$, ratio $J_2/P$ (blank if $P=0$), and $J_3(t)=|\{x\in\Omega:-\rho(x)>t\}|$. The layer-cake identity gives $J_2=\int_0^\infty J_3(t)\,dt$. A discrete curve has a step of size equal to each volume weight at each negative sample magnitude. A peak is resolution dependent. Uniformity uses standard deviation divided by absolute mean when meaningful.
* Report fixed-target scores and cavity-wide scores separately. The latter can reward more space. The size search uses the same cube, $h\ge0.10$, the same area ceiling and either $\delta=0.025$ or $0.05$. It allows unused material. The [size grid](../../scripts/campaigns/electromagnetic/controls/capacity.py) has 13 cube sizes and 13 sphere sizes from first admissibility to the area ceiling. Different sized domains do not measure greater concentration at the same point.

## A pointwise bound and a volume consequence

Let $d$ be the distance to the nearest PEC boundary at a vacuum probe. Under the [positive Maxwell form hypotheses](MULTIPLIER.md), the multiplier gives $B_S\le C(kd)^2 E_S$ for nonnegative magnetic and electric losses. Nesting puts $B_S$ below the magnetic loss at the center of the empty ball of radius $d$, by first using radii strictly below $d$. Combine these estimates **at each frequency** and use [the center dipole kernel](ENCLOSURES.md). In dimensionless units,

$$
\rho(x)\ge-\frac{\gamma}{d^4},\qquad
\gamma=\frac{1}{4\pi^2}\int_0^\infty
x^3\frac{e_1(x)}{s_1(x)}(1-C(x)^{-2})\,dx
<0.068022183815 .
$$

Here $C(x)=(1+x)(1+\sqrt{9+4x^2})/[2(1+x+x^2)]$. The [ball arithmetic check](../../scripts/campaigns/electromagnetic/controls/distance_bound.py) integrates regularized waves through 48. Since $e_1/s_1\le 3e^{-2x}$ beyond 48, the discarded integral before normalization is below $3\cdot48^3 e^{-96}$. The [intervals](../../results/electromagnetic/clearance-01/bound.csv) give 0.11866278989 without coupling the losses. This improves the simple pointwise magnetic-only bound. A geometry-specific operator bound can still be tighter. The coefficient is an upper estimate on magnitude, with no example saturating it.

For a convex body $K$, let $s(x)$ be depth inside its boundary. Then $d(x)\ge h+s(x)$ by ball inclusion. Inner parallel sets $K_u$ at depth $u$ are convex with surface area at most $A_K$ by monotonicity of projected areas. The distance function has unit gradient almost everywhere in the interior. Coarea up to the inradius $r_*$ yields

$$
-J_1 \le J_2(K)/V \le \frac{\gamma}{V}
\int_0^{r_*}\frac{|\partial K_u|}{(h+u)^4}\,du
\le \min\left(\frac{\gamma}{h^4},\frac{\gamma A_K}{3Vh^3}\right).
$$

For positive threshold $t$, $J_3(K;t)$ is at most the volume in the outer layer of thickness $[(\gamma/t)^{1/4}-h]_+$, capped at $V$. For any bounded observation region at distance at least $\delta$, $J_2\le\gamma|\Omega|/\delta^4$ and $tJ_3(t)\le J_2$. These bounds require a positive distance. They do not establish the optimal exponent or a material-independent limit.

## Why an exclusion is essential

For a plane the single-reflection electric and magnetic energy densities cancel. A pair of planes leaves the constant $-\pi^2/(720g^4)$ for gap $g$. For a spherical interior of radius $R$ at distance $s=R-r$, use [Saharian (14.21)](https://arxiv.org/pdf/0708.1187#page=60). One can recover the leading term by taking $\nu=\ell+1/2$, $p=\nu/R$, $Q=\sqrt{k^2+p^2}$ in the radial waves. The growing and decaying WKB logarithmic slopes at the wall are $RQ\pm p^2/(2Q^2)$ in the positive $t,u$ convention. The residual $1-u/t$ is $p^2/(RQ^3)$ to leading order. The round-trip factor tends to $e^{-2Qs}$, $t+u\sim 2RQ$, and the energy quadratic tends to $2R^2p^2$. Replacing the sum by the transverse momentum integral gives

$$
\rho\sim-\frac{1}{4\pi^2R}\int_0^\infty\!\!dk\int_0^\infty\!\!dp\,
\frac{p^5}{Q^4}e^{-2Qs}
=-\frac{1}{30\pi^2Rs^3}.
$$

Here $\int_0^{\pi/2}\sin^5\theta\,d\theta=8/15$. Conservation gives $p_r\sim-1/(60\pi^2 R^2s^2)$ and $p_t\sim\rho/2$. Integrating the leading negative layer gives $J_2\sim R/(15\pi\delta^2)$. The inner sphere viewed from outside has opposite leading energy sign. A signed cancellation would not remove either absolute integral.

For the sharp cube of side $b$ sum Cartesian images. At separation $d$ with unit direction $n$ an even image contributes $(2nn^T-I)Q/(\pi^2d^4)$ to half the summed electric and magnetic covariance, where $Q$ is the diagonal reflection matrix. Odd images cancel. A translation gives $-1/(\pi^2d^4)$. A double reflection preserving axis $i$ gives $(4n_i^2-1)/(\pi^2d^4)$. At a right-angle edge the nearest such image gives

$$
\rho_{\rm edge}=-[16\pi^2(x^2+y^2)^2]^{-1}.
$$

Here $x,y$ are perpendicular face distances. The corner adds the three edge terms. The nearest triple reflection cancels. Subtract the twelve edge kernels on their finite face-distance ranges. The remaining images have nonzero separation uniformly and give bounded bulk density. The integral of $(x^2+y^2)^{-2}$ over both distances above $\delta$ has leading coefficient $(\pi-2)/(8\delta^2)$ by polar coordinates. Thus

$$
J_2=\frac{12(b-2\delta)(\pi-2)}{128\pi^2\delta^2}+O(1).
$$

The shortened edge length accounts for the order $\delta^{-1}$ endpoint correction. The peak scales as $\delta^{-4}$ in the corner. Neither the finite bulk nor a new independent corner source produces the leading divergence. The [fixed-wall data](../../results/electromagnetic/clearance-01/volume.csv) approach these coefficients.

**No finite optimum exists for the original signed cube mean if arbitrarily small clearances are admitted in the PEC model.** Take $b=0.30+2h$ and $\delta=h$ so that $\Omega=K$ exactly. The area tends to 0.54, below budget, while $J_1$ goes to minus infinity as $h^{-2}$. The same construction with a filled ball needs no edges. This is a failure of the ideal optimization problem. It gives no mechanism for unlimited physical extraction or storage. A simultaneous dilation of *all* dimensions would instead give $J_1\propto L^{-4}$, $J_2\propto L^{-1}$ and $J_3(t)\propto L^3$ at correspondingly rescaled threshold. At fixed target size inspect $h^4J_1$ and ratios at the same $h$.

## Counting connected regions

[Cartesian heat sums](../../src/casimir_search/em/interiors.py) factor the density into a negative translation constant and three pair terms. In each pair the longitudinal factor $\sum_n(2t(2bn)^2-1)e^{-t(2bn)^2}$ is strictly negative by Poisson summation. The other two factors are positive periodic Gaussian sums centered at the faces. Each increases from the center to the face by the Jacobi product (each nonconstant factor increases with cosine of the phase from the nearest face). The magnitude therefore increases with every absolute coordinate. Every superlevel component reaches a corner by a coordinatewise outward path. Crossing an octant plane requires reaching it where the other two coordinates are at their largest. Below this bridge threshold all eight corners communicate along the retained edges. From the bridge threshold up to the peak there are eight components, then zero. A sphere gives one connected shell or ball below peak by [radial monotonicity](CONVEXITY.md).

The cube calculation uses the heat representation $d^{-4}=\int_0^\infty t e^{-td^2}dt$. Below dimensionless $t=0.04$ keep the Poisson zero term, above it sum 39 translates per coordinate through the nearest-image exponent 48. For tensor averages restore reflection symmetry of the missing octants. For the smallest volumes [invert the third coordinate](../../scripts/campaigns/electromagnetic/controls/threshold.py) and compare two graded grids. Keep finite radial or axial path integrals separate from complete ANEC. No unbounded straight vacuum ray crosses a closed cavity.
