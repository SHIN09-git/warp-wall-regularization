# The sharp weak-penalty constant and the two polar transition layers

This note answers the first mathematical question in
[§10 of the original note](../../warp_wall_note.md).
It concerns an anisotropic Dirichlet minimization problem, not the
existence or physical realizability of a warp drive.

## 1. Result

Keep the dimensionless inner radius 1 and **fix** the outer radius
$k>1$. Write $x\in\mathbb R$, $y\in\mathbb R^2$, $s=|y|$,
$d=\sqrt{k^2-1}$ and $D_r=\{y:|y|<r\}$. Take $H^1$ functions on
$\mathbb R^3$ equal to 1 on the inner ball and 0 outside the outer ball.
One may impose $0\le f\le1$ by clipping. Write

$$
T(f)=\frac{1}{32\pi}\int |\nabla_y f|^2,\qquad
B(f)=\frac{1}{32\pi}\int |f_x|^2,\qquad
C_\eta=\min_f\{T(f)+\eta B(f)\}\quad(\eta>0).
$$

Let $C_0=\inf_f T(f)$ and let $u_\eta$ be the unique minimizer
for $\eta>0$. Define

$$
I_0(z)=\sum_{j\ge0}\frac{(z^2/4)^j}{(j!)^2},\quad
\mathcal I=\int_0^\infty\frac{1-I_0(v)^{-2}}{v^2}\,dv,\qquad
A(k)=\frac{2d}{\pi}\mathcal I .
\tag{1}
$$

The integrand has value $1/2$ at zero by continuity, and is positive
and at most $v^{-2}$ for positive $v$.

**Theorem.** As $\eta\downarrow0$, with $L=\log(1/\eta)$,

$$
\boxed{\displaystyle
C_\eta-C_0\sim A(k)\frac{\sqrt\eta}{L^2},\qquad
T(u_\eta)-C_0\sim\eta B(u_\eta)\sim
\frac{A(k)}2\frac{\sqrt\eta}{L^2}.}
\tag{2}
$$

Moreover, for $V(D)=\inf_{B(f)\le D}T(f)$,

$$
\boxed{\displaystyle V(D)-C_0\sim
\frac{A(k)^2}{64D\log^4 D}\qquad(D\to\infty).}
\tag{3}
$$

At **each** polar plane, in $L^2(\mathbb R^2)$,

$$
L\,u_\eta(\pm1,y)\longrightarrow 2[\log(d/|y|)]_+.
\tag{4}
$$

This is a trace limit, not pointwise control at the axis.
The complete rescaled profile is given in (10) below.
For $k=2$ the rational enclosure in §7 gives

$$
1.34275350000524638795266<A(2)<1.34275350000524638795267.
$$

The transverse observable uses $T$, **not** $C_\eta$. Its leading
loss from $C_0$ is half the leading excess of the penalized objective.
The asymptotics here do not provide a finite-$\eta$ relative-error
bound, and are not uniform in a simultaneous thin-wall limit.

## 2. Subtraction before rescaling

For $|x|<1$ set
$a(x)=\sqrt{1-x^2}$, $b(x)=\sqrt{k^2-x^2}$,
$\ell(x)=\log(b(x)/a(x))$. For $1\le |x|<k$ use the same $b(x)$.
The transverse minimizer is

$$
u_0(x,y)=\min(1,[\log(b(x)/s)]_+/\ell(x))\quad(|x|<1)
$$

and zero on the remaining slices. It need not belong to three-dimensional
$H^1$. On each annulus its gradient is orthogonal to that of any
zero-boundary perturbation, by harmonicity. Integration gives

$$
32\pi[T(f)-C_0]=\int |\nabla_y(f-u_0)|^2 .
\tag{5}
$$

Here $C_0=T(u_0)$ in the transverse energy space. The recovery
construction below also shows directly that this value is the infimum
over admissible $H^1$ functions.

Set $w=\sqrt\eta$, so $L=2\log(1/w)$. In the two half-spaces use

$$
x=\pm(1+wt),\quad -1/w<t<\infty,\quad
U_w^\pm(t,y)=L f(\pm(1+wt),y),\quad
Z_w(t,y)=L u_0(1+wt,y).
$$

Define $V_w^\pm=U_w^\pm-Z_w$, $Q_w^\pm=\partial_t U_w^\pm$.
Extend **these two fields** by zero to $t\le-1/w$;
we do not differentiate a zero extension of $U_w^\pm$ at that endpoint.
Then (5) gives exactly

$$
\frac{32\pi L^2}{w}\,[T(f)+\eta B(f)-C_0]
=\sum_{\pm}\big(\|\nabla_y V_w^\pm\|_2^2+\|Q_w^\pm\|_2^2\big).
\tag{6}
$$

For every fixed bounded $t$ interval, in $L^2(dt\,dy)$,

$$
Z_w\to Z(t,y)={\bf1}_{t<0}F(y),\qquad
F(y)=4[\log(d/|y|)]_+ .
\tag{7}
$$

Indeed at fixed $t<0$, $a^2=-2wt-w^2t^2$,
$b\to d$ and $\ell(1+wt)/L\to1/4$. On a bounded interval with
$t<0$, $\ell(1+wt)\ge L/4-O(1)$. This gives a majorant
$C[\log(k/s)]_+$ even in the inner disk, since the minimum in the
formula for $u_0$ can only decrease that bound. This majorant is in
$L^2(dy)$. Notice that $F$ itself has infinite transverse Dirichlet
energy; differentiating it in the transverse energy without subtracting
it first would give the wrong limit.

## 3. Compactness and the limit problem

Use the admissible class

$$
V=U-Z\in L^2(\mathbb R;H_0^1(D_d)),\qquad
\partial_t U\in L^2(\mathbb R\times D_d).
$$

The derivative is distributional across $t=0$, so $U$ has a common
$L^2$ trace there from both sides. Denote by $E_*$ the minimum of

$$
\mathcal E(U)=\|\nabla_y(U-Z)\|_2^2+\|\partial_tU\|_2^2 .
\tag{8}
$$

The class is nonempty by the explicit reference profile in §5, or the
spectral construction in §4.

For any sequence with bounded left side in (6), $V_w^\pm$ are bounded
in $L^2_t H_0^1(D_k)$ by Poincaré, and $Q_w^\pm$ in $L^2$.
Pass to weak limits $V^\pm,Q^\pm$ there. On compact $t$ intervals (7)
identifies $Q^\pm=\partial_t(V^\pm+Z)$. For any $\varepsilon>0$,
on such intervals the support in $y$ stays inside $D_{d+\varepsilon}$
for all small enough $w$. Hence $V^\pm$ vanish outside
$\overline D_d$ and their restrictions belong to $L^2_t H_0^1(D_d)$
by the zero-extension characterization on disks. The same support
property holds for $Q^\pm$. Lower semicontinuity proves that the
liminf in (6) is at least $2E_*$. No constraint at $y=0$ was needed
in this lower bound. In §5 we prove that imposing the original
shrinking inner disks costs no additional leading term.

## 4. Two half-cylinders and a computable constant

Let $e_j$ be an orthonormal real Dirichlet eigenbasis of $D_d$,
with eigenvalues $\beta_j^2>0$, and write $F_j=(F,e_j)$.
For each scalar mode $u_j=(U,e_j)$ let $z_j=u_j(0)$. On the negative
half-line the energy is at least $\beta_j|z_j-F_j|^2$, and on the
positive half-line it is at least $\beta_j|z_j|^2$. This follows by
completing the square in $v'^2+\beta_j^2v^2$, applied to $v=u_j-F_j$
on the left and $v=u_j$ on the right. Each $v$ belongs to $H^1$ on its
half-line and tends to zero at its infinite end. Equality requires
the decaying exponential. Minimizing the sum over the common trace
gives $z_j=F_j/2$, hence

$$
E_*=\tfrac12\sum_j\beta_j |F_j|^2,\qquad
\|\partial_t U_*\|_2^2=\|\nabla_y(U_*-Z)\|_2^2=E_*/2 .
\tag{9}
$$

Writing $P_t=\exp(-t\sqrt{-\Delta_{D_d}})$ for the Dirichlet
Poisson semigroup, the unique optimum is

$$
U_*(t)=
\begin{cases}
F-\frac12 P_{-t}F,&t<0,\\
\frac12 P_tF,&t\ge0.
\end{cases}
\tag{10}
$$

The next computation proves finiteness of (9). Then these formulas
indeed define an admissible profile by spectral summation: the
residual gradients and time derivatives converge in $L^2$, and the
traces match in $L^2(D_d)$, so there is no interface delta term.

**Evaluation without a zero table.** On $D_1$ let
$g(r)=\log(1/r)$ with $r=|y|$, and use normalized eigenfunctions
$\phi_j$ with eigenvalues $\alpha_j^2$, coefficients $g_j=(g,\phi_j)$.
For $\tau>0$ put

$$
u_\tau(r)=I_0(\tau r)\int_r^1\frac{ds}{s I_0(\tau s)^2}.
$$

The series in (1) satisfies the modified Bessel equation, so
$(r u_\tau')'=\tau^2 r u_\tau$ for $r>0$ by differentiation.
Also $u_\tau(1)=0$, $r u_\tau'(r)\to-1$ at zero and
$u_\tau=g+O_\tau(1)$. Integration by parts on a punctured disk,
letting the inner radius tend to zero, gives

$$
(\alpha_j^2+\tau^2)(u_\tau,\phi_j)
=2\pi\phi_j(0)=\alpha_j^2 g_j .
$$

Here the finite value $2\pi\phi_j(0)$ comes from the inner
normal derivative; the other inner boundary term is
$O(r|\log r|)$. The difference $g-u_\tau$ at zero equals

$$
D(\tau)=\int_0^\tau\frac{1-I_0(v)^{-2}}{v}\,dv .
$$

This follows directly from the formula for $u_\tau$ and
$I_0(\tau r)=1+O_\tau(r^2)$. Alternatively integrate the radial
equation for $g-u_\tau$, using $r(g-u_\tau)'\to0$ at zero and the
zero value at 1, to find
$D(\tau)=\tau^2\int_0^1 r g(r)u_\tau(r)\,dr$. Thus Parseval in
ordinary $L^2$ gives

$$
\sum_j\frac{\alpha_j^2 |g_j|^2}{\alpha_j^2+\tau^2}
=\frac{2\pi D(\tau)}{\tau^2}.
$$

Integrate over $\tau>0$. Both interchanges are by nonnegativity:
$\int_0^\infty D(\tau)\tau^{-2}\,d\tau=\mathcal I$, hence
$\sum_j\alpha_j|g_j|^2=4\mathcal I$. Scaling gives
$\beta_j=\alpha_j/d$, $F_j=4d\,g_j$ in corresponding bases. Therefore

$$
E_*=32d\,\mathcal I,\qquad \frac{2E_*}{32\pi}=A(k).
\tag{11}
$$

In particular the factors of two in (1) account for **both** poles.

## 5. Recovery: the inner freeze must be shorter than the outer layer

We first construct a reference sequence. On $x\ge0$ choose

$$
b_*=w/L,\qquad x_0=1-b_*,\qquad \ell_0=\ell(x_0)=L/4+O(\log L).
$$

Here $b_*$ is an axial thickness, not the slice radius $b(x)$.
Take the reference wall $f_w^0$ to be $u_0$ for $0\le x\le x_0$.
For $x_0<x<1$ freeze in the transverse coordinate $p=y/b(x)$:

$$
f_w^0=\min(1,[\log(1/|p|)]_+/\ell_0).
$$

Since $a(x)/b(x)$ decreases, this still equals 1 on the inner ball.
For $1\le x<1+w$ use the cap

$$
f_w^0=\min(1,[\log(1/\sqrt{|p|^2+t^2})]_+/\ell_0),\qquad
t=(x-1)/w ,
$$

and set it equal to zero for $x\ge1+w$. Take $w$ small enough that
$1+w<k$. Reflect to the other half. The piecewise profiles match at
the interfaces; for fixed $w$ they give an admissible $H^1$ function.

We show strong convergence of the two energy fields of this sequence
in (6) to those of the reference profile

$$
U^0(t,y)=
\begin{cases}
F(y),&t<0,\\
4[\log(1/\sqrt{|y|^2/d^2+t^2})]_+,& t>0 .
\end{cases}
$$

The traces match in $L^2$ at $t=0$, by domination by a constant
times $[\log(k/s)]_+$.

* **Kept region.** The transverse residual is zero. On an inner
  slice at distance $z=1-x$ from the positive polar plane the squared
  $L^2(dy)$ norm of $(u_0)_x$ is $O(1/(z^2\log^4(1/z)))$ near zero:
  differentiate $\log(b/s)/\ell$ on the annulus, using
  $b'/b=O(1)$, $\ell'=O(1/z)$, $\ell\asymp\log(1/z)$ and
  $\int_{D_b}\log^2(b/s)\,dy=O(1)$. There are no jump terms because
  the values match. Integration up to $x_0$ bounds the rescaled
  squared time derivative by
  $O(wL^2)+O(wL^2/(b_*\log^4(1/b_*)))=o(1)$.
  The integral estimate follows, for example, by differentiating
  $1/(z\log^4(1/z))$.
* **Frozen strip.** The unscaled transverse excess in (5) on this
  half is $2\pi\int_0^{b_*}(1/\ell_0-1/\ell(1-z))\,dz$.
  Since $0\le\ell(1-z)-\ell_0\le\tfrac12\log(b_*/z)$
  (use $z+d^2/(2-z)$ increasing), it is at most
  $\pi b_*/\ell_0^2$. Multiplication by $L^2/w$ now gives $o(1)$.
  Freezing throughout a strip of length $w$ would not give this
  conclusion from that estimate. The ordinary axial derivative on
  this strip is bounded by $C/\ell_0$, so its rescaled cost is
  $O(wL^2 b_*/\ell_0^2)=o(1)$.
* **Outer cap.** The left field in (6) is now the gradient of the
  rescaled cap itself. At almost every point with $t>0$ both the
  transverse and time derivatives converge to those of $U^0$:
  $b(1+wt)\to d$, $\partial_t b(1+wt)=O(w)$ and $L/\ell_0\to4$.
  The clipping core shrinks to the origin. All these derivatives
  are bounded in modulus by
  $C/(|y|+t)$ on $0<t<1$, $|y|<k$ and vanish elsewhere.
  This bound is square integrable in three variables. Dominated
  convergence proves the claimed strong convergence.

It remains to replace this reference profile by the optimum, including
its behavior on the inner side. The difference $h_*=U_*-U^0$
belongs to $L^2_t H_0^1(D_d)$ and has time derivative in $L^2$.
It belongs to $H_0^1(\mathbb R\times D_d)$, by time cutoff and the
usual zero-trace density theorem. Functions in
$C_c^\infty(\mathbb R\times(D_d\setminus\{0\}))$ are dense here too.
Indeed, after smooth compact approximation, multiply by a radial
cutoff zero on $s\le\epsilon^2$, one on $s\ge\epsilon$ and linear
in $\log s$ between them. Its squared transverse gradient integrates
to $2\pi/\log(1/\epsilon)$ on a slice. This tends to zero, and the
remaining errors vanish by dominated convergence. Smooth once more
away from the axis.

For such a fixed smooth $h$, add $h((|x|-1)/w,y)/L$ to $f_w^0$.
For small $w$ the support avoids the inner ball, the outer boundary
and the plane $x=0$, by compactness and positive distance from the
axis and from $\partial D_d$. The corrected wall respects both
Dirichlet data. Clip to $[0,1]$ if needed: this only lowers the
original objective. Before clipping, strong convergence of the
reference energy fields shows that the right side of (6) tends to
$2\mathcal E(U^0+h)$. Now approximate $h_*$ as above. This proves
the matching limsup $2E_*$ without ever requiring $F\in H^1(D_d)$.

## 6. Consequences for profiles and for hard budgets

The lower and upper limits, (6) and (11) give the first equivalence
in (2). For minimizers, or any admissible walls within $o(w/L^2)$
of the infimum, every weak limit in §3 must give the unique optimum
$U_*$ on each side. The norm of the combined pair of energy fields
converges to the norm of the limiting pair. Hence the convergence
of $\nabla_y V_w^\pm$ and $Q_w^\pm$ is strong in $L^2$ globally.
By (9) the two costs split equally, proving all of (2).
Poincaré and (7) give strong convergence of $U_w^\pm$ to $U_*$
in $L^2$ on bounded time strips, with strong convergence of time
derivatives there. The trace at any fixed time, in particular at
zero, converges in $L^2(dy)$ by the one-dimensional vector-valued
$H^1$ estimate. Formula (10) proves (4).

For (3) put $A=A(k)$ and choose $w_D=A/(8D\log^2 D)$.
For every fixed $c>0$ take $\eta=c^2 w_D^2$, so
$\log(1/\eta)\sim2\log D$. Formula (2) gives

$$
B(u_\eta)\sim D/c,\qquad
T(u_\eta)-C_0\sim\frac{c A^2}{64D\log^4 D}.
$$

Use $c=1$ for the lower bound $V(D)\ge C_\eta-\eta D$,
and any $c>1$ for the feasible upper test $u_\eta$, then let
$c\downarrow1$. This proves (3). The same infima for the penalized
problem and leading budget asymptotics hold in the smooth matching
class: for fixed parameters first tighten the two spherical interfaces
slightly by a radial change of variables tending to the identity in
$W^{1,\infty}$ together with its inverse, then mollify on a smaller
scale. This approximates each extended wall in $H^1$ with the exact
ball constraints. In the budget upper bound $c>1$ leaves strict slack.
See also [the original regularization note, §3](../../warp_wall_note.md).

## 7. Exact-arithmetic enclosure of (1)

[bound_constant.py](bound_constant.py) uses only integer operations
and rational numbers. This section explains its error bounds. The
primary grid has $m=16$ cells per unit length, closed Newton–Cotes
degree $n=24$ on each cell, and cutoff $T=40$. A different grid
$(m,n,T)=(32,18,32)$ checks overlap but shares the method.
The weights include signs; no positivity of this quadrature is used.

**Analytic error.** For a cell center $c\ge0$ and complex
$|z-c|\le1/2$, the integral representation
$I_0(z)=\pi^{-1}\int_0^\pi e^{z\cos\theta}\,d\theta$
gives

$$
|I_0(z)-I_0(c)|\le(e^{1/2}-1)I_0(c)<(2/3)I_0(c).
$$

The last strict bound follows from the exponential series (sum through
degree two and bound the remaining terms by a geometric series).
Writing $Q(z)=(I_0(z)-1)/z^2$ with the removable value at zero,
the series gives $|Q(z)|\le I_0(c+1/2)/4\le(5/12)I_0(c)$.
Thus the integrand $Q(z)(1+I_0(z))/I_0(z)^2$ is holomorphic on
this disk and its modulus is at most
$(5/12)(8/3)9=10$. By Cauchy's estimate, on the cell of radius
$1/(2m)$ its degree-$n$ Taylor remainder is at most
$10/(m^n(m-1))$. The normalized quadrature weights $w_i$ integrate
polynomials through degree $n$ exactly, verified by rational moments.
The total error over $[0,T]$ is at most

$$
T\left(1+\sum_i|w_i|\right)\frac{10}{m^n(m-1)}.
$$

For the tail use monotonicity of $I_0$ to enclose the integral between
$(1-I_0(T)^{-2})/T$ and $1/T$.

**Node values.** At $x=u/v\ge0$, enclose each series term for $I_0$
in units of $10^{-60}$ using the recurrence multiplier
$u^2/(4v^2j^2)$, rounding downward and upward separately.
After term $K=110$ the remaining sum is at most the last upper
term times $r/(1-r)$, $r=u^2/(4v^2(K+1)^2)<1$. For $x>0$,
$(1-I_0(x)^{-2})/x^2$ increases with its $I_0$ argument; use the
exact value $1/2$ when $x=0$. Apply the signed rational weights
with the endpoint selected by sign. For $\pi$ use the alternating
series in Machin's identity
$\pi=16\arctan(1/5)-4\arctan(1/239)$; enclose $\sqrt3$ by integer
square root. [constant.json](constant.json) displays outward-rounded
intervals. The analytic argument, not a fit at finite $\eta$, gives
the coefficient being enclosed.

## References and limitations

* [Baseline note and normalization, fixed commit](https://github.com/SHIN09-git/warp-wall-regularization/blob/98375bdc54989fd33a36343a3f4a602bcf04d2f3/warp_wall_note.md).
  The inner freeze and outer cap here adapt its §§4–5. The shorter
  freeze, two-sided variational limit and optimized cap are needed
  to identify the leading constant.
* X. Cabré and J. Tan, [Positive solutions of nonlinear problems
  involving the square root of the Laplacian](https://arxiv.org/abs/0905.1257),
  especially the Dirichlet cylinder construction in §§1–2.
  The harmonic-extension principle itself is standard.
* NIST DLMF, [modified Bessel series](https://dlmf.nist.gov/10.25#E2)
  and [integral representation](https://dlmf.nist.gov/10.32#E1).

This is a proof draft and reproducible scalar enclosure, not a
formalization or a priority claim. It does not control stresses,
curvature, quantum inequalities or construction cost. No claim about
these follows just from the selected slice integral.
