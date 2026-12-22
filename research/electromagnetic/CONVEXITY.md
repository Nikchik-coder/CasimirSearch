# Does convexity protect the offset?

[Measured fields](../../results/electromagnetic/convex-01/README.md) · [Radial theorem](RADIAL.md) · [First variation](OFFSET.md)

Let $K$ be a convex vacuum target with nonempty interior. Assume the closed offset $D=K+B_h$ is feasible. Compare bounded vacuum domains $\Omega\supset D$ with connected piecewise smooth PEC boundary and area at most 18. The question is whether $U(\Omega)\ge U(D)$ for the mean renormalized density on **the same** $K$. Use zero temperature, no static bias and the vacuum outward normal. Even the local condition $G_D\ge0$ for the [shape gradient](OFFSET.md) remains open in general. With area slack a negative continuous patch gives an admissible descent direction. At active area constraints one must test velocities in the feasible cone.

## What we can prove

For concentric spherical outer walls, increasing the radius increases the interior density pointwise for any fixed target mask. In the [filled sphere representation](OFFSET.md) the regular wave contribution is proportional to $-F(x)/x^2$ with positive mode weights, $F=s'^2+(m/x^2-1)s^2$, $m=\ell(\ell+1)$, $t=xs'/s$. Differentiation gives

$$
xF'-2F=\frac{2s^2}{x^2}[x^2-t^2+2m(t-1)]
=\frac{2s^2}{x^2}[(2m-1)t-3m+xt']>0.
$$

Here $xt'=t+m+x^2-t^2$ and $t$ increases strictly from $\ell+1$ by the positive power series for $s$ (the derivative in log scale is a variance). The density in a unit ball is negative and decreases with radius. Scaling gives $R^{-4}\rho_1(r/R)$, proving the comparison. More generally the derivative under dilation of a cavity about the origin is $-U-|K|^{-1}\int_{\partial K}\rho\,x\cdot n\,dA$ by scaling and integration by parts. It is positive for a star-shaped target about the origin with strictly negative density throughout. This only tests one direction.

A tempting stronger argument fails. The resolvent difference on $D$ is positive semidefinite by extension of PEC test fields by zero. Its factors solve homogeneous Maxwell equations inside $D$. A stress contribution involves $|\nabla\times q|^2-\kappa^2|q|^2$. Both $q=e_y\cosh(\kappa x)$ and $q=e_y\sinh(\kappa x)$ solve those equations. The differences are respectively $-\kappa^2$ and $+\kappa^2$ throughout a convex target. Positivity of the resolvent alone cannot settle the sign. These fields need not be realizable as separate boundary perturbations.

## Convex and toroidal controls

Two resolutions cover prolate ellipsoids of aspect ratios 8, 18, 32, oblate ones at 8, 24, 48, three tapered solids and two rounded boxes. The tapered radius is proportional to $\sqrt{1-z^2}(1+0.46z)$ in normalized height. Its second derivative has numerator $-(1+3tz-2tz^3)$ with $t=0.46$, strictly negative. The boxes are Minkowski sums with balls. All 46,776 sampled convex facet gradients were positive. The smallest fine value was 0.0363 for the longest solid. The mean for that solid moved from about −0.365 to −0.549. Two toroidal targets also gave positive samples. Large discretization shifts and spurious negative samples for coarse empty spheres preclude inferring a theorem from these traces.

## A connected wall with a concave target

Use the full azimuth and $\alpha\le\theta\le\pi$ from the positive axis, $c=0.7$, $d^3=c^3+3V/[2\pi(1+\cos\alpha)]$, $V=0.027$. This shell sector contracts to a point. Its complement has no trapped component. For the acute cuts tested, $c\sin\alpha>h=0.35$ keeps the polar passage open. The offset wall is a single closed surface of genus zero. The passage connects the hollow center to the rest of the cavity inside this wall.

The offset joins spheres of radii $a=c-h$, $R=d+h$ with two quarter circles of radius $h$ around the radial cut endpoints and a straight connecting strip. Replace the inner radius by $a-\delta\max(0,-\cos\theta)^2$ for $\delta\le0.05$. The moving part remains at least $h$ away by radial separation and the lip stays fixed. The two spherical parts have area at most $2\pi(1+\cos\alpha)(R^2+a\sqrt{a^2+\delta^2})$. Integrating $2\pi\rho\,ds$ on the lip adds

$$
2\pi[(c+d)\sin\alpha\,\pi h/2-2h^2\cos\alpha
+(d-c)((c+d)\sin\alpha/2-h\cos\alpha)] .
$$

Together these fit the area budget for 36°, 50° and 70°. [Faceted meshes](../../src/casimir_search/em/convexity.py) pad for polygon sag and bound distance along each chord using the 1-Lipschitz distance function. [Source collocation](../../src/casimir_search/em/bowl_sources.py) uses the continuous meridian and its normals.

The two methods agree on the **direction** of the change at 50° and 70°. At 70° the 0.001 secants are −0.09644 and −0.10231. Absolute means differ by more than the paired gain. A rigorous proof would need bounds on the boundary residual propagated into the target over all frequencies, including the tail. These tests suggest that a cavity inside the target and disconnected conductors are unnecessary for failure. Neither concavity alone nor a topological count predicts the sign. A threshold based on curvature alone remains unestablished.
