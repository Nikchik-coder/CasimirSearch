# A hollow target defeats the uniform-offset rule

[Extended spherical theorem](RADIAL.md) · [Connected walls](CONVEXITY.md)

[Conjecture and notation](OFFSET.md) · [Run evidence](../../results/electromagnetic/gradient-01/README.md) · [Exact-integer interval checker](../../scripts/campaigns/electromagnetic/controls/certificate.py)

## Counterexample

Take $h=0.35$ and $V=\{x:c\le |x|\le d\}$ with

$$
c=0.4,\qquad d=(c^3+3(0.027)/(4\pi))^{1/3}\simeq0.413001520777.
$$

This is a **connected** target of volume $0.027$. Its offset is the closed layer from $a_0=c-h=0.05$ to $R=d+h$. Consider vacuum $a<r<R$ with perfectly conducting walls at both radii. At $a=0$ omit the inner conductor. For all $0\le a\le a_0$ clearance is at least $h$ and area is at most $4\pi(R^2+a_0^2)<7.35<18$. The outer wall is unchanged. No shape comparison changes the target.

**Computer-assisted sign result within the ideal PEC partial-wave model.** At every target radius the density increases strictly with $a$ on $(0,0.05]$. Thus the offset fails both global and one-sided local minimality. Taking $a$ just below $0.05$ preserves both wall components. Removing the inner wall altogether is optimal among these inner radii at fixed $R$. This leaves the convex-target and single-wall questions open.

![Concentric target and inner-wall penalty](../../results/electromagnetic/gradient-01/hollow.svg)

## Derivation and a sign check

Write $s,e,F,m$ as in the [filled-ball derivation](OFFSET.md). For polarizations $D,N$, use value and argument derivative, respectively, in
$\alpha=s^{(j)}(\kappa a)/e^{(j)}(\kappa a)$ and
$\beta=e^{(j)}(\kappa R)/s^{(j)}(\kappa R)$, $j=0,1$. Put $w=e-\beta s$. The reduced radial operator in the variable $z=\kappa r$ is $-\partial_z^2+1+m/z^2$. The inner and outer solutions are $s-\alpha e$ and $w$. The unit jump gives the kernel
$(s-\alpha e)(z_<)w(z_>)/(1-\alpha\beta)$. Subtracting the regular-center kernel $s(z_<)w(z_>)$ gives exactly

$$
-\frac{\alpha}{1-\alpha\beta}w(z)w(z').
$$

For clarity, the electromagnetic reduction uses unit-normalized transverse spherical harmonics $X_{\ell m}$ and toroidal fields $y(\kappa r)X_{\ell m}/r$. The radial Green function carries $1/\kappa$. Summing squared harmonics at a fixed point gives $(2\ell+1)/(4\pi)$. Two curls acting at distinct arguments give the derivative product and the radial term $m y^2/z^2$, times $\kappa^2$. The electric term for a toroidal electric field contributes $-y^2$ in the free-subtracted signed combination. The other polarization interchanges electric and magnetic fields by duality, leaving the sum unchanged and replacing the value boundary condition by the derivative one. Equivalently polarize the quadratic operator in [Saharian (14.15), (14.20)](https://arxiv.org/pdf/0708.1187#page=60) and apply it to the smooth kernel difference. There is no propagating electromagnetic monopole. We use the neutral ground state with no classical radial capacitor field.

Consequently the **increment** over the outer-only density is

$$
\delta\rho(a,R;r)=
-\sum_{\ell=1}^\infty\frac{2\ell+1}{8\pi^2 r^2}
\int_0^\infty \kappa\sum_{j=0,1}\frac{\alpha_j}{1-\alpha_j\beta_j}
 F[e-\beta_j s]\left(\kappa r\right)\,d\kappa .
$$

**Source discrepancy.** In the [arXiv PDF, p. 64, (14.49)–(14.50)](https://arxiv.org/pdf/0708.1187#page=64), direct substitution of (14.38) into the displayed (14.50) appears to give the opposite overall sign. We chose the jump above. As $R\to\infty$ it reduces to the **minus** sign of [(14.42)](https://arxiv.org/pdf/0708.1187#page=63) outside a single conductor. The opposite sign fails that limit. The two independent Maxwell solvers also give the sign above. We have not established the editorial history of the discrepancy.

## Sign certificate

The following reduction specifies precisely what the checker bounds. Fix $r$, put $x=\kappa r$, $p=a/r$, $q=R/r$. The geometry gives $0<p\le1/8$ and $1.84\le q\le1.91$ (already $0.413<d<0.414$ suffices). Use
$t(z)=zs'/s$, $u(z)=-ze'/e$, and subscripts $p,q$ for evaluation at $px,qx$. Default evaluation is at $x$. Then $se=z/(t+u)$. Let

$$
b=\beta_D\,s(x)/e(x),\qquad z_0=\alpha_D\beta_D,\qquad
A=1-z_0,\qquad C=1-z_0 t_p u_q/(u_p t_q).
$$

$$
H(y)=(u+yt)^2+(m-x^2)(1-y)^2,\quad
D_*=H(b),\qquad N_*=H(-b u_q/t_q).
$$

Write $e(x)=e^{-x}x^{-\ell}P_\ell(x)$ and define

$$
W=(2\ell+1)p^{2\ell-2}\left(\frac{P_\ell(x)}{P_\ell(px)}\right)^2 e^{-2(1-p)x}.
$$

The normalized quantities $8\pi^2r^4\delta\rho/p^3$ and $8\pi^2 r^4 a\partial_a\delta\rho/p^3$ are the respective sums of integrals over $dx$ of

$$
I_\ell=\frac{W}{t_p+u_p}\left(\frac{N_* t_p}{u_p C}-\frac{D_*}{A}\right),\qquad
J_\ell=W\left(\frac{N_*(m+(px)^2)}{u_p^2 C^2}-\frac{D_*}{A^2}\right).
$$

In particular the derivative refers to the unnormalized density. The Wronskian gives $\partial_z(s/e)=1/e^2$ and $\partial_z(s'/e')=-Q/(e')^2$. These fix both powers of the denominators. The functions have finite scaled limits as $p$ or $x$ tend to zero.

### Finite boxes

The [checker](../../scripts/campaigns/electromagnetic/controls/certificate.py) uses unbounded signed integers with denominator $2^{96}$ and outward rounding for multiplication and division. It encloses the *entire* $q$ interval, four closed bins of width $1/32$ in $p$, $\ell=1,\ldots,7$, and $x$ intervals of width $1/128,1/32,1/8$ on $[0,5],[5,10],[10,32]$. Integrals use range times interval width. No Gauss rule enters this proof.

* $P_0=1$, $P_1=1+x$, $P_j=(2j-1)P_{j-1}+x^2P_{j-2}$. The Wronskian gives $b=(e(qx)/e(x))^2(t_q+u_q)/(q(t+u))$ and $z_0=(p/q)(e(qx)/e(px))^2(t_q+u_q)/(t_p+u_p)$.
* $u_0=x$, $u_j=j+x^2/(j+u_{j-1})$. Induction gives $0\le xu_j'\le 2u_j$, so endpoint bounds apply. Similarly $t_{j-1}=j+x^2/(j+t_j)$. Use 48 downward steps initialized by $j+1\le t_j\le j+1+x$. The regular positive power series for $s$ gives the lower bound and makes $t$ increasing, since its logarithmic derivative with respect to $\log x$ is a weighted mean of powers whose derivative is their variance. The upper bound follows from the recurrence and $t_{j+1}>x$.
* For $0\le z\le128$ take the degree-24 Taylor polynomial for $\exp(z/128)$ with positive remainder bounded by $2/25!$ by the geometric series. Invert and square seven times. Every denominator used by the checker must have strictly positive lower endpoint.

### Infinite tails and differentiation

Here are details allowing the tails in the code to be checked independently. The wave comparison gives $t>u$, $t>x$, and $u\ge x$ follows from the decaying polynomial with positive coefficients in $1/x$. Also $\ell\le u\le\ell+x$, $\ell+1\le t\le\ell+1+x$. Thus $t/u\le3$, $(m+x^2)/u^2\le3$, $b\le q^{-(2\ell+1)}$ and $z_0\le(p/q)^{2\ell+1}$ by integrating $(t+u)/x$. Both $A^{-2}$ and $C^{-2}$ are below 2. For $M=\ell+1+x$ the two values of $|H|$ are at most $8M^2$. Since

$$
\frac W{t_p+u_p}=\frac{2\ell+1}{p^3(t+u)}
\exp\left(-\int_{px}^x(t(z)+u(z))\,\frac{dz}z\right)
\le \min(p^{2\ell-2},p^{-3}e^{-7x/4}),
$$

both $|I_\ell|,|J_\ell|$ are bounded by $256M^3$ times this minimum. This dominates the differentiated series on every compact positive radius interval.

* For $\ell\ge8$, interpolate the two bounds with powers $3/4,1/4$. The resulting exponent of $p$ at 8 is $9.75$, increasing by $1.5$ per mode. Bound the first by $8^{-9}$ and the sum by twice its first majorant, since $(10/9)^3/8^{1.5}<1/2$. Integrate $(9+x)^3e^{-7x/16}$ exactly.
* For $1\le\ell\le7$, $x\ge32$, the recurrence implies $P_\ell(x)/P_\ell(0)\le(1+x)^\ell$ by induction. Hence $W\le(2\ell+1)8^{2-2\ell}(1+x)^{2\ell}e^{-7x/4}$. The same $256 M^3$ prefactor suffices after absorbing $2\ell+1\le2M$. The logarithmic slope of the polynomial factor is at most $17/33$, so its product with the exponential decays at least as fast as $e^{-(x-32)}$. Use $e^{-56}<2^{-80}$.

The combined absolute remainder for either normalized quantity is below **0.014285**. The [integer table](../../results/electromagnetic/gradient-01/proof.csv) gives these conservative lower bounds after tail subtraction, rounded down.

| $32p$ | Normalized increment | Normalized radius derivative |
| --- | ---: | ---: |
| 0–1 | 2.682 | 8.054 |
| 1–2 | 2.672 | 7.990 |
| 2–3 | 2.670 | 7.967 |
| 3–4 | 2.677 | 7.997 |

Therefore $\delta\rho>0$ and $\partial_a\delta\rho>0$ throughout the target for positive $a$ in the stated interval. Average with any positive target weight. The shape derivative for unit outward motion of the inner boundary is $-\partial_a U<0$. By rotational symmetry $G_{\rm inner}=-\partial_a U/(4\pi a^2)$ for the spherical layer. The certificate concerns the **sign** within this model. It is an executable interval calculation, without independent formal verification. The tabulated physical densities in the [report](../../results/electromagnetic/gradient-01/README.md) use separate FP64 calculations.

## Narrow necks and disconnected targets

**Analytic extension.** Only the two extreme target radii and the ratio ranges matter. Let $d'=0.414$ and put complete spherical skins of thickness $\epsilon$ at the inner and outer margins of $[0.4,d']$. Their offsets overlap. Their union already generates exactly the annular offset $[0.05,d'+h]$, by radial projection. The full layer has volume greater than 0.027. Choose $\epsilon$ by continuity to give the skins volume 0.027. Alternatively join them by a narrow polar sector of solid angle $0.001$ sr across the intervening radial gap, reducing $\epsilon$ to keep that volume. At zero thickness the sector alone has volume below 0.027 and at half thickness the union fills the layer. The bridge can be arbitrarily narrow. In each case $1.84\le(d'+h)/r\le1.91$, so the pointwise proof applies even without a rotation-invariant target. This tests a disconnected volume and a connected volume with a narrow neck while the offset still has a sealed internal void.

The separate [36 disconnected examples](../../results/electromagnetic/gradient-01/layers.csv) sample a wider parameter range numerically. The certificate is limited to the specified ratio rectangle. It gives no sign theorem for a through-hole, a torus, or a convex body.
