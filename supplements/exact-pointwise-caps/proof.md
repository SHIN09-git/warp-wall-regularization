# Exact pointwise gradient caps on a fixed spherical shell

This complements [§§6–7 of the original note](../../warp_wall_note.md).
The question is mathematical: what is the *minimum transverse energy*
for a given absolute derivative bound? No physical value for a derivative
bound, curvature limit, stress or matter model is asserted.

## 1. The two problems

Fix $k>1$. In coordinates $(x,y)\in\mathbb R\times\mathbb R^2$, write
$s=|y|$, $r=\sqrt{x^2+s^2}$. Take $f\in H^1(\mathbb R^3)$ equal to 1 for
$r\le1$ and to 0 for $r\ge k$. Clipping to $[0,1]$ is harmless. Put

$$
T(f)=\frac{1}{32\pi}\int|\nabla_y f|^2,\qquad
P_x(M)=\inf_{|f_x|\le M} T(f),\qquad
P_\nabla(M)=\inf_{|\nabla f|\le M} T(f).
$$

Inequalities on derivatives hold almost everywhere. Denote the
uncapped infimum by $C_0$, and the uncapped **radial** minimum by
$T_{\rm rad}=k/[12(k-1)]$. In the radial class the minimizing profile
is $(k/r-1)/(k-1)$ on the shell, by Cauchy–Schwarz with weight $r^2$.

**Theorem.** For every $M\ge M_0=1/(k-1)$, both minima exist and are
unique. Their shapes and energies are given exactly by (1)–(6) below:
one scalar tangency per active slice and one integral, with no coupled
PDE to solve. Both functions of $M$ are continuous, strictly decreasing
and strictly convex on $[M_0,\infty)$, and for every finite such $M$,

$$
C_0<P_x(M)<P_\nabla(M).
$$

The full cap has a unique crossover $P_\nabla(M_*)=T_{\rm rad}$, with
$M_0<M_*<k/(k-1)$. The axial cap need not have a crossover. For example,
at $k=11/10$, already $P_x(M_0)<T_{\rm rad}$, whereas at $k=2$ the two
crossovers exist and lie in the following certified intervals:

| Constraint at $k=2$ | Crossover against the uncapped radial minimum |
|---|---:|
| Axial | $(1.178,1.179)$ |
| Full gradient | $(1.339,1.340)$ |

At $k=2$, $M=100$, the full-cap excess lies in
$(0.0000938,0.0000941)$ and **both** caps retain more than $99.58\%$
of $T_{\rm rad}-C_0$. The inequalities are certified in §6. They are
not estimates of physical feasibility.

The reduction from a gradient constraint to an obstacle has classical
precedents, for example [Brezis–Sibony, 1971, §I](https://sites.math.rutgers.edu/~brezis/PUBlications/21-journal.pdf).
Here the objective contains **no axial derivative**, and only the axial
derivative is capped in one of the two problems. The needed equivalence
and the explicit profiles are proved directly.

## 2. The slice formulas

Reflection permits us to write the candidate for $x\ge0$. Let
$h=1/M$, $R=1+h\le k$. For $x\ge R$ take zero. For $0\le x<R$, put

$$
a=\sqrt{(1-x^2)_+},\qquad b=\sqrt{k^2-x^2},\qquad L(s)=\log(b/s).
$$

Set the profile equal to 1 on the inner ball and 0 outside the outer
ball. In the shell, define the following **lower** obstacle $g$ and flux
$H=-s g_s$ (the axial obstacle is only imposed for $s<1$):

$$
\begin{array}{c|c|c|c}
 & v(s)&g(s)&H(s)\\ \hline
\text{full} & \sqrt{x^2+s^2}& M(h+1-v(s))&Ms^2/v(s)\\
\text{axial}& \sqrt{1-s^2}& M(h+v(s)-x)&Ms^2/v(s)
\end{array}
\tag{1}
$$

Every admissible competitor lies above the appropriate obstacle. For
the full cap this follows from the Lipschitz representative and the
distance to the inner ball. For the axial cap use the one-dimensional
Lipschitz representative on almost every line parallel to the axis
that intersects the inner ball.

**No contact beyond the inner ball.** If $x<1$ and

$$
M a^2 L(a)\ \ge\
\begin{cases}1 &\text{full},\\ x &\text{axial},\end{cases}
\tag{2}
$$

use $u=L(s)/L(a)$ on $a<s<b$. The slice energy
$E(x)=\int_a^b u_s^2 s\,ds$ is $1/L(a)$. In particular this is the rule
at $x=0$ for the axial cap.

**Contact.** Otherwise let $c$ be the unique solution of

$$
g(c)=H(c)L(c),\qquad a<c\le b,\qquad
c<1\ \text{in the axial case}.
\tag{3}
$$

Use

$$
u=\begin{cases}
g(s),&a<s\le c,\\
H(c)L(s),&c<s<b .
\end{cases}
\tag{4}
$$

The case $c=b$ occurs precisely for the full cap at $M=M_0$: here the
profile in the shell is simply $(k-r)/(k-1)$. Values at the axis are
filled in by continuity. On a contact slice,

$$
E(x)=H(c)^2 L(c)+\frac{M^2}{2}
\begin{cases}
c^2-a^2-x^2\log((x^2+c^2)/(x^2+a^2)),&\text{full},\\
a^2-c^2+\log((1-a^2)/(1-c^2)),&\text{axial}.
\end{cases}
\tag{5}
$$

In both problems the answer is

$$
\boxed{P(M)=\frac18\int_0^R E(x)\,dx}.
\tag{6}
$$

The factor includes two polar halves and the azimuthal integral.
The free value $C_0$ is obtained by integrating the no-contact energy
on $[0,1)$ and setting it to zero thereafter.

To verify the rules, $H$ is increasing for positive $s$ in its stated
domain. Thus $G=g-HL$ has derivative $-H'L<0$ for $s<b$.
When $a>0$, $G(a)\le0$ is exactly (2), by the one-sided limit in the
axial case $x=0$. If $a=0$, $G(0+)=M(R-x)>0$. At the right endpoint,
the full obstacle gives $G(b)=M(R-k)\le0$. For the axial obstacle
when $b<1$,

$$
x-\sqrt{1-b^2}=\sqrt{k^2-b^2}-\sqrt{1-b^2}> k-1\ge h.
$$

When $b=1$ the limiting value of $G$ is $M(h-x)<0$, since
$x=\sqrt{k^2-1}>k-1$. When $b>1$, $G(1-)=-\infty$. This proves existence
and uniqueness in (3). The derivative of $g/L$ has the sign of $G$;
hence the chosen logarithmic tail dominates the obstacle, including
in the no-contact case. It is nonnegative even where there is no axial
obstacle. Contact and tail have equal transverse derivatives at $c$.

On the contact region $-\Delta_y u=H'(s)/s\ge0$ and outside it the
tail is harmonic. There is no jump in flux at $c$, and $H(0)=0$ when
the core reaches the axis. For any competitor $w$ with the same
inner/outer data and the lower obstacle on this slice, integration by
parts gives

$$
\int \nabla_y u\cdot\nabla_y(w-u)\ge0.
\tag{7}
$$

This holds without radial symmetry of $w$. Expanding the square proves
slice minimality and uniqueness. Formula (5) integrates
$M^2s^3/v(s)^2$ on the contact region and $H(c)^2/s$ on the tail.
Only one question remains: are the independent slice minimizers
jointly admissible?

## 3. The endpoint check that makes slicing exact

On a harmonic tail write $u=A(x)L(s)$. With $s$ fixed,

$$
u_x=A'(x)L(s)-A(x)x/b^2,\qquad u_s=-A(x)/s .
\tag{8}
$$

As a function of $L$, $u_x$ is affine and $u_s^2=A^2 e^{2L}/b^2$
is convex. Thus the maximum of either $|u_x|$ or $|\nabla u|^2$
on the tail occurs at one of its two ends.

At the inner end of a no-contact tail, the axial magnitude is
$x/(a^2L(a))$ and the full magnitude is $1/(a^2L(a))$, bounded by
(2) in the relevant norm. At $b$ the corresponding values are
$x/(b^2L(a))$ and $k/(b^2L(a))$, no larger since $b^2\ge k a^2$.
On a contact tail, differentiation of $u(x,c(x))=g(x,c(x))$ cancels
the moving-boundary terms by tangency. At $c$ the gradient therefore
agrees with the obstacle gradient and the required bound is attained,
just as in the core.

For the full cap the outer magnitude is $H(c)k/b^2\le M$, by
monotonicity of $s^2/\sqrt{x^2+s^2}$ up to $s=b$. For the axial cap
put $z=\sqrt{1-c^2}$, so $x\ge z>0$, and use (3):

$$
h=x-z+(c^2/z)L(c).
$$

If $x c^2/(zb^2)\ge1$, then $x>0$ and, since $b>c$,

$$
h>x-z+\frac{b^2-c^2}{2x}\ \ge\ k-1 .
$$

Indeed $L(c)>(b^2-c^2)/(2b^2)$, and the second comparison follows from

$$
1-z+\frac{b^2-c^2}{2x}
=\frac{c^2}{1+z}+\frac{b^2-c^2}{2x}
\ge \frac{b^2}{k+x}=k-x.
$$

This contradicts feasibility. Thus $|u_x(b-)|=H(c)x/b^2<M$.
The check would be missing if one only verified the obstacle and the
tangency conditions.

For clarity about gluing, $a^2L(a)=\tfrac12 a^2\log(1+(k^2-1)/a^2)$
is strictly decreasing in $x$ on $[0,1)$. The contact slices form a
terminal interval. At the switch $c\to a$, and (4) matches the
no-contact profile. Away from the switch and endpoints the implicit
function theorem applies since $G'(c)<0$ on a proper contact tail.
As $x\uparrow R$, the maximum value on the slice tends to zero.
In the axial problem $z$ stays bounded away from zero for fixed
$k,M$: otherwise $c\to1$, and a limiting $b>1$ contradicts (3)
while $b=1$ forces $x\to\sqrt{k^2-1}>h$ and $g(c)<0$. Hence even
the uncapped transverse slope is bounded, by $Mc/z$ on a contact
slice, and by $1/(aL(a))$ on the compact no-contact range.
Consequently the continuous pieces glue to a Lipschitz profile.
Equivalently, one can first glue on compact subslabs separated from
the finitely many switch and endpoint planes, then pass to those
planes using the uniform derivative bounds and continuity. Reflection
at $x=0$ causes no jump in value. This proves feasibility and (6).

## 4. Strict comparisons and function classes

No admissible function exists below $M_0$: along almost every axial
line with $s<1$ the available transition length is
$\sqrt{k^2-s^2}-\sqrt{1-s^2}$, tending to $k-1$ as $s\to0$.
The radial linear ramp attains the endpoint. A globally smooth function
cannot attain it, by the axial line through the origin and the need for
zero derivative at the inner and outer ends.

For $M>M_0$ these minima are also the infima over smooth walls with
the exact cap. First mix the Lipschitz minimizer with a small amount
of the linear ramp for strict slack. Precompose with a radial map
taking radii $1+\epsilon,k-\epsilon$ to $1,k$, linear between the two
and extended by constant scaling towards 0 and infinity. Its derivative
differs from the identity by $O_k(\epsilon)$ almost everywhere, so even
for the axial-only cap, the bounded transverse slope permits this with
the available slack. Convolve with a positive smooth kernel supported
in a ball of radius less than $\epsilon$. This retains both plateaus
and the cap. The near-identity maps and mollification give convergence
in $H^1$ (by smooth density and uniformly bounded Jacobians and inverse
Jacobians). Finally let the mixing fraction vanish.

The extra positive energy on $1<x<R$ proves $P_x>C_0$. The two
minimizers differ: on a common contact core for $1<x<R$ and sufficiently
small $s>0$, the full obstacle is strictly higher, since
$\sqrt{x^2+s^2}-1 < x-\sqrt{1-s^2}$. Uniqueness then gives
$P_x<P_\nabla$. For two distinct caps of the same type, the regions
of positive support differ, proving strict decrease by uniqueness.
Mixing their minimizers gives strict convexity, because transverse
energy is strictly convex with the fixed outer trace. Interior
continuity follows, and right continuity at $M_0$ follows by weak
$H^1$ compactness: transverse energy is bounded, the axial derivative
is uniformly bounded on a fixed ball, and the weak limit obeys the
endpoint constraint.

At $M_0$, the full minimizer is the linear ramp, not the uncapped
radial minimizer. At $M=k/(k-1)$ the latter is feasible but not optimal:
a harmonic tail exists on a nonempty open set, whereas
$\Delta_y(1/r)=(s^2-2x^2)/r^5$ cannot vanish on an open set. This
proves the unique full crossover. There is no general guarantee of
a corresponding axial crossing, as §6 illustrates.

## 5. Monotonicity needed for the certificates

The energy $E(x)$ is nonincreasing. Rescale the slice to the unit disk
by $s=b(x)p$, $0\le p\le1$: **in two transverse dimensions this does
not change Dirichlet energy**. The rescaled profile decreases pointwise
in $x$. This is immediate on a no-contact tail, and in a full-cap core
from $r^2=x^2(1-p^2)+k^2p^2$. In an axial core the derivative is
$M(xp^2/\sqrt{1-b^2p^2}-1)\le0$ by the outer-end check of §3 at
$p=c/b$, then monotonicity in $p$. On a contact tail the derivative
is $A'(x)\log(1/p)$; at $p=c/b$ it agrees with that in the core by
tangency, so is nonpositive everywhere on that tail. The constant
pieces cause no exceptions; continuity and the Lipschitz bounds
extend the conclusion across switches.

For $x_1<x_2$ the earlier rescaled profile therefore dominates the
later one. It equals 1 on the later inner disk, if any, and so is a
valid competitor for the later **slice obstacle** problem. Apply (7)
there to obtain $E(x_1)\ge E(x_2)$. The free energy density is also
decreasing directly.

## 6. Reproducible finite claims

The code in this folder uses 128-bit Arb balls. At every grid point
it checks either (2) or a two-sided bracket for the root in (3).
A floating-point bisection merely proposes the bracket; Arb must verify
both signs. In terms of the trial radius $c$, the right hand side
of (5) has derivative $2H(c)H'(c)L(c)>0$, including the derivative
of its first term. Hence the two ends of the bracket give rigorous
slice enclosures. Right and left rectangle sums enclose (6) by §5.
No high-order quadrature accuracy is assumed.

For the two crossovers at $k=2$ use 32,768 equal panels on each full
integration interval; the additional axial example at $k=11/10$
uses 4,096. For $k=2$, $M=100$, (2) holds throughout $[0,0.99]$ for
both caps. To bound $P_\nabla-C_0$, subtract only the integrals from
$0.99$ onwards: 16,384 panels to $1.01$ for the full cap and 8,192
to 1 for the free energy. A separate 16,384-panel bound gives
$C_0<0.14391$. Substitution into $1-(P-C_0)/(T_{\rm rad}-C_0)$ gives
the reported retained fraction; the axial cap can only improve it.
The calculations certify these finite inequalities, not a formal
verification of the analytic derivation.
