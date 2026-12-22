# Why an inner perfect conductor can raise the energy

[Data and comparison](../../results/electromagnetic/convex-01/README.md) · [Earlier small-shell proof](HOLLOW.md) · [Convexity](CONVEXITY.md)

Use the neutral zero-temperature [PEC convention](OFFSET.md). There is no imposed capacitor field. Distances are in $L$, densities in $\hbar c/L^4$. Take a fixed layer $c\le r\le d$ of volume $V$. Put $h=0.35$, $V=0.027$, $d=(c^3+3V/(4\pi))^{1/3}$, $R=d+h$, $a_0=c-h$. Compare the same outer wall with any inner radius $0\le a\le a_0$. Zero denotes removal.

**Result within this model.** For every $c>h$ for which the offset has area at most 18, $U(a)$ increases strictly for $0<a\le a_0$. This includes $c=0.75$. The argument uses real and complex ball arithmetic and analytic tail bounds. Independent formal verification is outstanding.

## Maxwell derivation and sign audit

For $m=\ell(\ell+1)$, $\ell\ge1$, expand in unit-normalized transverse spherical harmonics $X_{\ell j}$. The toroidal electric field $y(\kappa r)X_{\ell j}/r$ has tangential trace proportional to $y$. Its curl has tangential trace proportional to $\kappa y'$ and radial magnitude proportional to $\sqrt m\,y/r^2$. The dual polarization uses this curl as its electric field up to normalization. Vanishing tangential electric field selects value (TE) or argument derivative (TM) at both conductors. The neutral source-free sector excludes a static monopole. In $x=\kappa r$ the reduced Green operator is $-\partial_x^2+1+m/x^2$ with free solutions $s,e$ and $s'e-se'=1$ as in [the filled-ball calculation](OFFSET.md).

For $j=0,1$ let $\alpha=s^{(j)}(\kappa a)/e^{(j)}(\kappa a)$, $\beta=e^{(j)}(\kappa R)/s^{(j)}(\kappa R)$, $v=s-\alpha e$, $w=e-\beta s$. The derivative jump must be $-1$. The ordered dimensionless kernel is $v(x_<)w(x_>)/(1-\alpha\beta)$. After subtracting $s(x_<)e(x_>)$, expanding in either order gives

$$
-\beta\,s\otimes s-\frac{\alpha}{1-\alpha\beta}w\otimes w
= -\alpha\,e\otimes e-\frac{\beta}{1-\alpha\beta}v\otimes v .
$$

At coincidence the three stress operators applied to $y\otimes y$ are

$$
F_\rho=y'^2+(m/x^2-1)y^2,\qquad
F_t=m y^2/x^2,\qquad F_r=F_\rho-2F_t.
$$

These follow by summing the curl products and the Wick-rotated electric term, with roles exchanged for the dual wave. Multiply each by $(2\ell+1)\kappa\,d\kappa/(8\pi^2r^2)$ including radial $1/\kappa$, angular addition theorem and vacuum normalization. Use both polarizations. The code [evaluates both subtractions](../../src/casimir_search/em/radial_stress.py) with dimensionless logarithmic derivatives.

### What differs in the displayed formulas

The comparison concerns [Saharian, arXiv:0708.1187, pp. 59–65](https://arxiv.org/pdf/0708.1187#page=59). It does not identify an editorial cause, establish an erratum or assess unpublished calculations. With (14.37)–(14.38) as written, $G(a\kappa,x)=e^{(j)}(a\kappa)v(x)$, $G(R\kappa,x)=-s^{(j)}(R\kappa)w(x)$. The sign on the latter drops out of every quadratic stress. Factoring the printed determinant gives $e^{(j)}(a\kappa)s^{(j)}(R\kappa)(1-\alpha\beta)$. Thus the finite second term in [(14.36)](https://arxiv.org/pdf/0708.1187#page=62) after removal of the cutoff and the term in [(14.48)](https://arxiv.org/pdf/0708.1187#page=64) both give $+\beta F[v]/(1-\alpha\beta)$. Equation (14.50) gives $+\alpha F[w]/(1-\alpha\beta)$. The jump requires a minus on each of those **additions**. The first, regulated single-boundary integral in (14.36) is unchanged. The earlier [report, (9.14), (9.17)–(9.19)](https://arxiv.org/pdf/hep-th/0002239#page=32) also uses a plus with this orientation and quadratic functional.

| Test at fixed probe | (14.36) second term and (14.48), with exterior baseline | (14.50), with interior baseline |
| --- | --- | --- |
| $a\to0$ | Printed total tends to minus the interior result in (14.20) | Addition vanishes. Passes with either sign. |
| $R\to\infty$ | Addition vanishes. Passes with either sign. | Printed total tends to minus the exterior result in (14.42) |
| Gap 1, radii tending to infinity | Printed total approaches $+\pi^2/720$ | Same |
| Trace and conservation | Linear identities hold for either sign | Same |

For the planar check take $k_\parallel=(\ell+1/2)/r$ fixed as the radii grow. The local radial inverse then has decay $\gamma=\sqrt{\kappa^2+k_\parallel^2}$ and round-trip factor $e^{-2\gamma g}$ for gap $g$. Single reflections cancel between TE and TM. The two polarizations give normal pressure $-2\pi^{-2}\int_0^\infty \gamma^3/(e^{2\gamma g}-1)\,d\gamma=-\pi^2/(240g^4)$. Planar symmetry and tracelessness give $\rho=p_r/3$ and $p_t=-\rho$. The isolated single-wall totals tend to zero. Reversing the sign on either finite addition reverses this limit. This local asymptotic check is separate from the finite-radius proof. The attractive pressures reported below [(14.55)–(14.56)](https://arxiv.org/pdf/0708.1187#page=65) are consistent with the jump sign.

In [the numerical checks](../../results/electromagnetic/convex-01/limits.csv), at $r=0.752$ the corrected and printed (14.48) totals at $a=0.0004$ are −0.1384604223 and +0.1384604223. At $R=16$, $a=0.4$, the corrected and printed (14.50) totals are +0.04791174 and −0.04791291. At radii 128 and 129 the corrected midpoint triple is (−0.01370830, −0.04112241, +0.01370705) versus $\rho_{\rm plate}=-0.01370778$. The two corrected representations agree to $5\times10^{-16}$ in absolute terms.

For fixed $\kappa$, $F_r'=2m y^2/x^3$ follows from the radial equation. Including $r^{-2}$ gives $p_r'+2(p_r-p_t)/r=0$. Linear combinations of either sign satisfy this and $\rho=p_r+2p_t$. The centered finite-difference residual was below $4\times10^{-10}$. In particular

$$
U=\frac{4\pi}{V}[r^3p_r]_{c}^{d}.
$$

## Small inner conductor

For fixed $0<c<d<R$, $\alpha_D(z)=z^3/3+O(z^5)$ and $\alpha_N(z)=-2z^3/3+O(z^5)$ for $\ell=1$, with $z=\kappa a$. Higher modes start at $z^{2\ell+1}$. Write $q=R/r$, $t=xs'/s$, $u=-xe'/e$, $b=\beta_D s(x)/e(x)$, $y=b\,u(qx)/t(qx)$, $H(Y)=(u+Yt)^2+(m-x^2)(1-Y)^2$. In the following integral all waves have $\ell=1$.

$$
\begin{aligned}
J(q)&=\int_0^\infty (1+x)^2e^{-2x}\,[2H(-y)-H(b)]\,dx,\\
C_3(c,d,h)&=\frac1{2\pi V}\int_c^d r^{-5}J((d+h)/r)\,dr,\\
U(a)&=U(0)+C_3 a^3+O(a^5).
\end{aligned}
$$

The pointwise coefficient is $J(q)/(8\pi^2r^7)$. Scaling all lengths multiplies $C_3$ by the inverse seventh power. The absence of a fourth-order term comes from regularization of the dipole waves at zero. The first extra reflection contributes at order six. For a uniform remainder use $p=a/r\le1/8$ and the weight estimate in [HOLLOW](HOLLOW.md). At $\ell=1$, $t(px)-2$ and $u(px)-1$ are $O((px)^2)$ by the continued fractions, and $e^{2px}/(1+px)^2-1=O((px)^2e^{2px})$. Reflection denominators differ from one by $O(p^3)$ uniformly for $q\ge1$. After division by $p^3$ these errors are bounded by $p^2$ times a polynomial in $x$ times $e^{-7x/4}$. Mode 2 has the same bound from its explicit polynomial. For $\ell\ge3$ use the geometric and exponential majorants with powers $4/5,1/5$. The remaining power $p^{(2\ell-2)4/5-3/5}$ has exponent exceeding two, with a summable geometric factor. This justifies integration of the expansion.

### The sign changes exactly once

$J$ increases strictly for $q\ge1$. Set $z=qx$, $K=(2+z^2)/t(z)^2<1$, $v=u(z)/t(z)<1$, $A=ut-2+x^2\ge x^2$, $B=t^2+2-x^2>0$. The Wronskian gives $\partial_q b<0$ and $\partial_q y=K\partial_q b$. Dividing the derivative of $2H(-y)-H(b)$ by $-2\partial_q b$ leaves

$$
(1+2K)A+(1-2Kv)bB .
$$

For $x^2\ge2$, $y\le u/t$ and $A-(u/t)B=(x^2-2)(1+u/t)\ge0$. Both terms in the derivative before expansion have the required sign. For $0<x^2<2$, $t\le 2+x^2/5$ gives $B\le6$, and $b\le(x/z)^3$. It suffices that $6(2Kv-1)/(1+2K)<z^2$. The left side increases with each of $K,v$. Use $u(z)=1+z^2/(1+z)$.

| $z^2$ | Upper bounds for $K,v$ | Upper bound on the left |
| --- | --- | --- |
| $[0,0.75]$ | $0.6875,0.702$ | negative |
| $[0.75,1]$ | $0.75,0.75$ | $0.30$ |
| $[1,2]$ | $4/2.19^2,1.83/2.19$ using $t\ge2+z^2/(5+z^2/7)$ | $0.90$ |
| $[2,\infty)$ | both strictly below 1 | strictly below 2 |

The [two rigorous evaluations](../../results/electromagnetic/convex-01/crossing.csv) put the unique zero in $(1.356896909,1.356896910)$. The code integrates to 52, with absolute remainder bounded by $24\cdot54^4 e^{-104}$ using $|H|\le8(2+x)^2$ and logarithmic decay faster than one. As $q\to\infty$, $J\to4$ by direct polynomial integration, consistent with the exterior far field.

Consequently $C_3>0$ if $R/d$ exceeds this transition and $C_3<0$ if $R/c$ is below it. Across a straddling layer use the weighted integral. At fixed $c,d$ it increases strictly with clearance, so there is at most one zero in $h$. A sign for the dipole alone does not determine the effect of a finite radius.

## Certified means at c = 0.75

The [pressure checker](../../scripts/campaigns/electromagnetic/controls/pressure_proof.py) uses 112-bit Arb arithmetic, evaluates $d$ from the exact volume, and carries its interval into both endpoint integrals. The supplied decimals for $d$ and $R$ are rounded. The stored [617 mode enclosures](../../results/electromagnetic/convex-01/pressure.csv) include the factor $1/(2\pi V)$ and endpoint subtraction. The [final intervals](../../results/electromagnetic/convex-01/certified.csv) include absolute tail bounds.

For $n=2\ell+1$ use scaled waves
$S=(2\ell+1)!!\,s/x^{\ell+1}$, $D=(2\ell+1)!!\,s'/x^\ell$, $E=x^\ell e/(2\ell-1)!!$, $F=-x^{\ell+1}e'/(2\ell-1)!!$. The regular wave is $\,{}_0F_1(\ell+3/2,x^2/4)$ after scaling. The decaying wave is $E=e^{-x}P(x)$ with positive polynomial $P(0)=1$. All four are entire. The integration routine uses complex ball enclosures for meromorphic quotients, rejecting nonfinite results. The removable singularity at zero is canceled algebraically. Differentiating the ratios uses $(s/e)'=1/e^2$, $(s'/e')'=-(1+m/x^2)/(e')^2$.

Let $M=\ell+1+x$, $p=a/r$. A common absolute bound on each dimensionless pressure integrand (multiply pressure by $8\pi^2 r^4$) for the outer term, inner increment and derivative at $a=0.4$ is

$$
2048 M^3 \min(0.69^{2\ell+1}, e^{-0.9x}).
$$

Indeed $p<0.54$, $1/q<0.69$, $q>1.45$. For either propagation interval the ratio of regular to decaying waves across it is suppressed by the exponential of minus the integral of $(t+u)/x$, with $t+u\ge\max(n,2x)$. All dimensionless pressure quadratics are bounded by $8M^2$ for the reflected outer solution and $2M^2$ for a single wave when written in logarithmic derivatives. The increment has prefactor $n/(t+u)\le1$ times the propagation ratio, polarization factors bounded by 1 and 3, and inverse reflection denominators below 2. The derivative adds $(t(px)+u(px))/a\le5M$ with factors $1,(m+(px)^2)/u(px)^2\le3$ and squared inverse denominators below 2. For the cubic coefficient only the dipole occurs. Its integrand is bounded by $24(1+x)^2 M^2e^{-2x}/r^3$, below the common majorant for $r\ge0.75$.

For $\ell\le88$ integrate the exponential bound from 96 to infinity. For $\ell\ge89$ split at $x=\ell+1$, use the power bound on the left and the exponential on the right. Each resulting majorant shrinks by a factor below $1/2$ per mode. The code integrates cubic times exponential exactly and uses the factor $2/(2\pi V c)$ for the endpoints. Total tail below $4.82\times10^{-16}$ per mean component. The separate [FP64 volume check](../../results/electromagnetic/convex-01/direct.csv) uses real continued fractions, no boundary reduction, and includes the opposite subtraction order.

## Continuous family certificate

The area test excludes $c\ge0.771$ since $4\pi[(0.771+0.35)^2+(0.771-0.35)^2]>18$. Thus $d<0.775$, $p\le0.55$, $q\ge1.45$. Use [the normalized radius derivative](HOLLOW.md) $J_\ell$ there, distinct from the dipole function $J(q)$ above. Write $H(Y)=H_0+2AY+BY^2$ with $A=ut-m+x^2\ge0$, $B=t^2+m-x^2>0$, $H_0=u^2+m-x^2>0$. Define

$$
g=\frac{m+(px)^2}{u(px)^2}-1>0,\quad
z_0=\alpha_D\beta_D,\quad z=b p^{2\ell+1}\ge z_0.
$$

Both reflection denominators are positive, at least $1-z$ and $1-3z$. Discard the positive quadratic $By^2$ in the TM correction and use the exact common $H_0$ to obtain

$$
J_\ell\ \ge\ W\left[
H_0g-\frac{2Ab+Bb^2+H_0(2z-z^2)}{(1-z)^2}
-\frac{2Ay(1+g)}{(1-3z)^2}
\right].
$$

For any $q\ge1.45$, $b,y$ decrease in $q$ by the Wronskian. At $q=1.45$, $b$ decreases in $x$ by monotonicity of $t+u$. Bound $y$ on each frequency bin by the left value of $b$ times the right $u(qx)$ divided by the left $t(qx)$. The [checker](../../scripts/campaigns/electromagnetic/controls/family_proof.py) uses interval polynomials for the numerators of $g,H_0$. For $W=n p^{n-3}(E(x)/E(px))^2$ use that $E$ decreases because $u\ge\ell$. It encloses 55 closed $p$ bins of width 0.01 and modes 1 through 32 using 96-bit balls. The lower endpoints of the integrals on $[0,96]$ are [stored by mode](../../results/electromagnetic/convex-01/family.csv).

Use the earlier absolute bound $256 M^3\min(p^{2\ell-2},p^{-3}e^{-0.9x})$. Squared reflection factors are below 2 even at $3(0.55/1.45)^3$. For $\ell\ge2$ interpolation with weight $2/5$ on the exponential gives a nonnegative power of $p$ and $e^{-0.36x}$. For $\ell\ge33$ split at $3\ell$ and sum the two decreasing bounds by twice their first terms. For $2\le\ell\le32$ integrate the exponential from 96. For the dipole at $x\ge96$ use $256(x+2)^5 e^{-0.9x}$ with decay rate above $1/2$. Combined remainder below $0.00005512$.

The smallest lower sum before tail subtraction is greater than 1.78902. Therefore $8\pi^2r^4 a\,\partial_a\rho/p^3>1.78896$ throughout the stated rectangle. Integration gives the strict fixed-target comparison, including the limit $a=0$. This proves optimal removal **among concentric inner radii with the outer wall fixed**. General free boundaries are outside this theorem.
