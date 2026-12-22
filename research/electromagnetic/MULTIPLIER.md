# Linking electric and magnetic PEC responses

[Field convention](OFFSET.md) · [Earlier operator bound](ENCLOSURES.md) · [Implementation](../../src/casimir_search/em/multiplier.py) · [Evidence](../../results/electromagnetic/gradient-01/README.md)

## Result and assumptions

**Analytic comparison in the positive Maxwell form.** Fix a probe $x$, a set of stationary PEC sheets $S$ outside the open ball of radius $d$ about $x$, and a positive imaginary wavenumber $k$. Let $E_S,B_S$ be the **nonnegative** sums of the three electric and magnetic inverse losses defined in [the derivative note](OFFSET.md), before the $dk/(2\pi)$ integration. Then

$$
 B_S(k,x)\le C(kd)^2 E_S(k,x),\qquad
 C(v)=\frac{1+v}{1+v+v^2}\frac{1+\sqrt{9+4v^2}}2 .
$$

This follows by constructing a trial magnetic field with the correct boundary data from the minimizing electric field. We require well-defined tangential traces, the positive vacuum curl form, compatible PEC conditions on both sides, and no occupied classical static sector. The geometry is the same at every frequency. This comparison uses ideal PEC constraints. It need not survive dispersive, active or nonreciprocal material changes.

### Minimum-norm formulation

Equip the full space $H(\mathrm{curl})$ with squared norm $\|u\|_k^2=\int(|\mathrm{curl}\,u|^2+k^2|u|^2)$. The constrained solution is the orthogonal projection of the free solution onto fields with zero tangential trace on $S$. Pythagoras shows that $\langle f,(R_0-R_S) f\rangle$ equals the squared norm of the **minimum-norm field with the free tangential trace**. This follows first for smeared $f$. At nonzero clearance the free trace converges smoothly near the sheets. For point data use a smooth cutoff of the incident field away from the pole as a lifting. These liftings converge in the form norm. The minimum-norm extension is itself a projection of that lifting. The argument applies columnwise to all three Cartesian probes.

### Match the incident data

Let $r=|y-x|$, $u=(y-x)/r$, $v=\lambda r$, $k=c\lambda$, $0<c\le1$, and $[u]_\times z=u\times z$. Write $g_k=e^{-kr}/(4\pi r)$. For the three columns of the electric incident field at $k$ use $(k^2 I-\nabla\nabla)g_k/k$. The magnetic incident field at $\lambda$ is $[\nabla g_\lambda]_\times$. Since the transverse eigenvalue of the electric matrix is $e^{-kr}(1+kr+k^2r^2)/(4\pi k r^3)$, right multiplication by

$$
\Phi=-cv T_c(v)[u]_\times,\qquad
T_c(v)=\frac{(1+v)e^{-(1-c)v}}{1+cv+c^2v^2}
$$

takes the first field exactly to the second. Inside $r<d$ freeze $T_c$ at $\lambda d$, making $\Phi$ linear in $y-x$ there. This is a bounded Lipschitz multiplier. It mixes the three source columns, hence commutes with the spatial tangential trace. If $F$ minimizes the electric norm, $F\Phi$ is feasible for the magnetic minimization.

### Operator norm proof

At each point choose axes with $u=e_3$. Use Frobenius norms over all columns. Set $Z=\mathrm{curl}\,F$ columnwise, $Y=kF$, $t=T_c(v)$, $s=t+vT_c'(v)$, using $s=t$ inside. The output pair consists of $Z\Phi$ plus the product-rule term from $Y$, and $\lambda F\Phi$. Their undifferentiated factors have sizes $cvt$ and $vt$ on columns 1 and 2, and annihilate column 3. Up to signs the product term is

$$
P_{ia}=\sum_{jkb}\epsilon_{ijk}\epsilon_{bja}d_jY_{kb},
\qquad (d_1,d_2,d_3)=(t,t,s).
$$

For diagonal $Y$, ignoring an overall sign, this gives $(sY_{22}+tY_{33},sY_{11}+tY_{33},t(Y_{11}+Y_{22}))$. An off-diagonal entry couples only to its transpose with the remaining $d_j$. Replace both undifferentiated factors by $f=vt$ in norm and put $a=\max(t,|s|)$. The largest possible block is bounded by

$$
\begin{pmatrix}
 f & a & \sqrt2\,t\\
 0 & \sqrt2\,t & 0\\
 0 & f & 0
\end{pmatrix}.
$$

Indeed the middle input combines the first two diagonal entries in unit normalization, the last input is $Y_{33}$ and the first is the corresponding rotated curl component. The difference of the first two diagonal entries decouples. Each off-diagonal block has at most one product coefficient of size $a$, with one or both factors $f$. Their norms are no greater. Combining the two parallel columns of the first row and the two parallel lower rows reduces the block to an upper triangular two-by-two matrix with diagonal $\sqrt{f^2+2t^2}$ and off-diagonal $a$. Its norm is

$$
N(v)=\tfrac12\left(a+\sqrt{a^2+4(f^2+2t^2)}\right).
$$

For $c=1$, $s=(1+2v)/(1+v+v^2)^2$ outside and $0\le s\le t$. Thus $N=C$ there. Inside the ball $t$ is constant and $N$ attains its maximum at the edge. Outside, $C$ decreases from 2 to 1. Logarithmic differentiation reduces the sign to
$(v+2)(9+4v^2+\sqrt{9+4v^2})>4(1+v)(1+v+v^2)$, true even on dropping the square root term. Integrating the squared pointwise inequality proves the stated comparison. The [tests](../../tests/test_multiplier.py) additionally check the full 18-dimensional map and the two incident tensors numerically.

### A stronger relaxation

Nesting gives $B_S\le B_D$ when $D=\operatorname{int}(V\oplus\overline B_h)$. Use $d(x)=\operatorname{dist}(x,D^c)$. For a cube of side $b$ this equals $h+b/2-\|x\|_\infty$. Hence

$$
U_S\ge-\frac1{2\pi|V|}\int_V\int_0^\infty
(1-C(kd(x))^{-2})B_D(k,x)\,dk\,dx .
$$

A weaker immediate corollary replaces the weight by $3/4$ at every point. It improves any magnetic-only comparison without recomputing a spectrum.

Keep cross-point correlations using the earlier positive Gram operator $0\preceq G_S\preceq G_D$. At each frequency subtract the nonnegative fraction $(1-\tau)(E_S-C^{-2} B_S)$ from the objective for $0\le\tau\le1$. This changes the signed probe matrix to diagonal blocks $\tau I_3$ and $(-1+(1-\tau) C^{-2})I_3$. The sum of the negative eigenvalues of $G_D^{1/2}J_\tau G_D^{1/2}$ bounds the result below by the same spectral variational principle. Take the largest bound at each frequency among $\tau=0,0.05,0.25,0.5,1$. This optimization uses reciprocity and all spatial correlations at the chosen positive quadrature nodes. With exact trace-class kernels it has the corresponding continuous interpretation by spectral decomposition. A positive cubature alone gives a statement for its sampled objective.

### Cross-frequency check

With $c<1$ the same argument gives $B_S(\lambda)\le C_c(\lambda d)^2 E_S(c\lambda)$ with $C_c$ an upper envelope of $N$ on $v\ge\lambda d$, including the frozen value at the edge. Changing integration variables gives the lower integrand
$\min(0,c/C_c^2-1)B_D(\lambda)$. This uses the Jacobian $c$. The comparisons use one constant $c$ over the whole frequency integral. Selecting the best $c$ independently at every node would double-count electric response.

For the numeric enclosure, $s/t=1+v/(1+v)-(1-c)v-H(cv)$ where $H(z)=z(1+2z)/(1+z+z^2)$ is increasing. Bound each factor over intervals of width 0.04 and take a reverse cumulative maximum, starting one interval early at exact grid points. Beyond $v_*=\max(90,30/(1-c))$, $t\le2e^{-(1-c)v}/(c^2v)$ and $|s|/t\le3+(1-c)v$, so $12e^{-(1-c)v_*}/c^2$ suffices for the tail. This part uses FP64 arithmetic.

**Numerical evidence.** The cube estimate improves from −1.65631 to −1.05024 using the analytic-surface solution, with the independent faceted result −1.04200. Fixed frequency ratios 0.95, 0.85 and 0.70 all gave weaker estimates. The large improvement comes from enforcing the simultaneous cost of the same conducting trace in the two polarizations. No physical design attaining the relaxed response has been constructed. The signed inequality is analytical under the hypotheses above. Its numerical value has no certified continuum remainder.

**Open.** Optimize the extension of $\Phi$ inside the empty set, or use general frequency transports with their Jacobians. Retain the joint Gram constraint across probe points. The hollow counterexample rules out making the offset itself a universal sharp lower bound.
