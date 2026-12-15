# When does the axial crossover exist?

The [pointwise-cap solution](../exact-pointwise-caps/proof.md)
shows that in the full-gradient problem the crossover always exists,
but for the cap on **only the axial derivative** it need not. Here
we classify all shell ratios and give the onset slope. The comparison
is with the **uncapped radial** optimum, not the capped radial problem.

## 1. The classification

In $\mathbb R\times\mathbb R^2$ take the minimum
$P_x(M;k)$ of $(32\pi)^{-1}\int|\nabla_y f|^2$ with $f=1$ on the
unit ball, $f=0$ outside the concentric ball of radius $k>1$,
$|f_x|\le M$ almost everywhere and $f\in H^1$.
Let $M_0=1/(k-1)$ and $T_{\rm rad}=k/[12(k-1)]$.

**Theorem.** There is a unique $k_*$ in

$$
\boxed{1.308135<k_*<1.308136}
$$

with the following behavior.

* If $1<k<k_*$, the axial minimum is strictly below $T_{\rm rad}$
  for **every** feasible cap, even $M=M_0$.
* At $k=k_*$ equality holds exactly at $M=M_0$.
* For $k>k_*$ there is one $M_*(k)>M_0$ giving equality, with
  $P_x>T_{\rm rad}$ below this cap in the feasible range and
  $P_x<T_{\rm rad}$ above it.

Moreover as $k\downarrow k_*$ from above,

$$
M_*(k)-\frac1{k-1}=c_*(k-k_*)+o(k-k_*),\qquad
\boxed{0.80<c_*<0.82}.
\tag{1}
$$

This is an analytic argument with finite interval arithmetic in the
middle range. Neither the pointwise cap nor the threshold is being
proposed as a physical stress or feasibility condition.

## 2. The scaled endpoint functional is convex

Write $b=k-1$, $h=1/M$, $0<h\le b$, and

$$
F(b,h)=h^2P_x(1/h;1+b),\qquad
G(b)=F(b,b),\qquad Q(b)=G(b)-b(1+b)/12.
$$

By strict decrease of the cap cost in $M$, the sign of $Q$ is what
matters. The cost is continuous and is strictly below $T_{\rm rad}$
for at least one finite cap, since the full-cap crossover exists
and $P_x<P_\nabla$ at equal finite cap.

We recall the relevant exact slice formulas, using $x\ge0$ and $s=|y|$.
Set $a^2=(1-x^2)_+$, $D=k^2-x^2$, $L(t)=\log(\sqrt D/t)$.
Let $Z$ denote the slice energy multiplied by $h^2$ and $A$ the
positive tail flux multiplied by $h$. Both are zero for $x\ge1+h$.
Then

$$
F(b,h)=\frac18\int_0^{1+h} Z\,dx.
$$

If $x<1$ and $a^2 L(a)\ge hx$, the slice has no contact beyond the
inner ball and $A=h/L(a)$, $Z=hA$; set $c=a$ in this case. Otherwise
take the contact radius $a<c<\min(1,\sqrt D)$ from

$$
A=\frac{c^2}{\sqrt{1-c^2}},\qquad h+\sqrt{1-c^2}-x=A L(c).
$$

On a contact slice,

$$
Z=\frac12\left(a^2-c^2+\log\frac{1-a^2}{1-c^2}\right)+A^2 L(c).
\tag{2}
$$

For differentiation of the contact energy one can use the tail
$(h+\sqrt{1-c^2}-x)^2/L(c)$ instead: its $c$ derivative cancels
that of the core at tangency. In the contact relation the derivatives
of $\sqrt{1-c^2}$ and $A L(c)$ coming from $c$ at fixed $A$ likewise
cancel. On the diagonal $h=b$ this gives, at fixed $x$ in the support,

$$
\frac{dA}{db}=\frac{1-kA/D}{L(c)},\qquad
\frac{dZ}{db}=2A-\frac{kA^2}{D}.
\tag{3}
$$

The same formulas follow directly on a no-contact slice and match
at the switch. For clarity, for $0<x<1$ the switch function
$a^2L(a)-bx$ is strictly concave in $b$ with value zero and positive
derivative at zero, so there is at most one positive switch. At $x=0$
there is none. At $x\ge1$ the support begins at $b=x-1$ with $A=Z=0$
by (2), $c^2\le D$ and the contact relation.

In fact $A<D/k$ on every positive slice of the diagonal.
When $x<1$, as $b\downarrow0$ both sides tend to $1-x^2$;
for $x\ge1$ they start together at zero. The right side $k-x^2/k$
is strictly increasing, while (3) makes $A$ nonincreasing wherever
$A\ge D/k$. An interval of positive difference is impossible, and
at an interior equality the strictly negative derivative of the
difference would force earlier positivity. Thus $A$ increases with $b$
from the start of its support. Differentiating (3) again gives

$$
\frac{d^2Z}{db^2}
=\frac{2(1-kA/D)^2}{L(c)}+\frac{k^2+x^2}{D^2}A^2>0 .
\tag{4}
$$

The first derivative tends to zero at a moving outer support edge.
Extend $Z$ by zero before its support begins: it is convex in $b$.
Integration proves convexity of $G$. It is $C^1$ for $b>0$ by (3),
the endpoint limit, and the bound $0\le dZ/db\le 2A\le2k$ on each
bounded parameter range. The same monotonicity gives that
$J(b)=\frac18\int_0^{1+b} A(x;b,b)\,dx$ increases in $b$.

## 3. Analytic ends of the range

**Thin shells, $0<b\le1/20$.** Use the linear ramp with an angular
correction. Let $R=\sqrt{x^2+s^2}$, $z=x/R$, $t=(R-1)/b$ and
$P(z)=(1-z^2)(4/5+8z^4)$. Inside the shell put

$$
f=1-t-bt(1-t)P(z)
$$

with the required constant extensions. Then

$$
b|f_x|\le |z|+(1-z^2)\left(\tfrac{44}5 b+\tfrac{62}5 b^2\right)\le1,
$$

since $|P'|\le248/5$, $t(1-t)\le1/4$, $R\ge1$ and the parenthesis
is at most $1/2$. The energy is

$$
\frac1{8b}\int_0^1\int_0^1(1-z^2)
  \big[-(1+bt)f_t+bz f_z\big]^2\,dt\,dz.
$$

Integrating the polynomial gives the explicit comparison

$$
T(f)-T_{\rm rad}
=\frac{b(224544 b^2-26204 b-31209)}{13513500}<0 .
$$

Thus $Q<0$. [competitor.py](competitor.py) independently expands
the displayed integral with rational arithmetic.

**Thick shells, $b\ge11$.** At $s=1$, $0<x<b$, the axial obstacle
gives $f\ge1-x/b$ by the limit from $s<1$ for the continuous minimizer.
The transverse Dirichlet energy needed from there to $\sqrt D\le k$
is at least $(1-x/b)^2/\log k$ by Cauchy–Schwarz. Hence
$G(b)\ge b^3/[24\log(1+b)]$. The radial linear ramp gives
$0\le G(b)\le b(1+b)/12+b^3/36$, so the convex extension has
$G(0)=0$. Consequently

$$
G'(b)\ge G(b)/b\ge\frac{b^2}{24\log(1+b)}>\frac{1+2b}{12}.
$$

For the strict inequality, $b^2/(1+2b)>2\log(1+b)$ at 11
(use $\log12<5/2$, e.g. by the exponential series), and the derivative
of the left side is larger for $b\ge11$. Thus $Q'>0$ here.

## 4. A quadrature bound that tolerates a moving contact radius

On the diagonal the flux $A$ decreases in $x$. On free slices this
follows from $L(a)$ increasing; on contact slices
$A_x=(-1+xA/D)/L(c)<0$ by the bound in §2. Let $x_0$ be the switch
from the free to the contact region and put $A_0=b/\log k$,
$A_s=A(x_0)$. The switch is unique because $a^2 L(a)$ decreases
from $\log k$ to zero while $bx$ increases, and
$A_s=(1-x_0^2)/x_0$. Differentiation at fixed $b$ gives

$$
Z_x=\begin{cases}
-V A^2,\quad V=x(1/a^2-1/D), &x<x_0,\\
a^2/x-2A+(x/D)A^2,&x>x_0 .
\end{cases}
\tag{5}
$$

The formulas agree at $x_0$, and the second one continues through
$x=1$ since $a^2$ vanishes there. At the outer edge $Z_x\to0$.

Here $V$ increases, $VA\le xA/a^2\le1$ on the free interval;
$\phi=x/D$ increases with $\phi A<1$ on the contact interval.
For any such increasing weight $v$,

$$
\operatorname{Var}(vA^2)\le
\int A^2\,dv+\int v\,(-dA^2)
=[vA^2]_{\rm ends}+2\int v\,(-dA^2).
$$

The last term is at most four times the drop in $A$.
Taking limits at $k$ is legitimate since $\phi A^2\le A\to0$.
Thus (5) has variation at most
$A_s+4(A_0-A_s)$ on the first interval and
$A_s+2A_s+4A_s$ on the second. In particular
$\operatorname{Var}(Z_x)\le8A_0$.

For a uniform composite trapezoid rule of mesh $\delta=k/n$ the
error in the unscaled integral of $Z$ is therefore at most
$\delta^2 A_0$. Indeed on each panel $[l,r]$ the error is an integral
of $(x-l)(r-x)/2$ against the derivative measure $dZ_x$, up to sign.
Its kernel is bounded by $\delta^2/8$. Divide the final error by 8
for $G$. For $J$ use monotonicity of $A$; the unscaled trapezoid
error is at most $\delta A_0/2$.

## 5. What the finite certificate verifies

[curve.py](curve.py) uses 128-bit Arb balls. All grid locations
are rational. Floating point only proposes a bracket for $c^2$;
the bracket, sign change and endpoint inequalities are checked
again by interval arithmetic. In (2) both $A$ and the right side
for $Z$, viewed as functions of a trial radius, increase: the latter
derivative is $2A A_c L(c)$. Thus the two bracket ends give bounds
on the exact slice values. The rule of §4 then encloses $G,J$.

1. On $[1/20,3/10]$ use 51 equally spaced nodes, step $d=1/200$,
   512 quadrature panels each. For an interval $[a,a+d]$ convexity
   bounds $G$ by its chord. Subtracting $b(1+b)/12$ bounds $Q$
   by the chord of its endpoint values plus at most $d^2/48$.
   The program checks strict negativity with this allowance at
   every node.
2. On $[3/10,11]$ use 174 consecutive cells with the steps and
   panel counts in **increasing** in the script. On $[a,a+d]$ check

   $$
   \frac{G(a)-G(a-d)}{d}>\frac{1+2(a+d)}{12}.
   $$

   The left side bounds $G'$ from below throughout the cell, so
   $Q'>0$ on the entire covered interval. The code checks the
   endpoints of each consecutive grid.
3. Direct tests with 65,536 panels give opposite signs of $Q$ at
   $b_-=0.308135$ and $b_+=0.308136$.

The results in §§2–5 show there is exactly one zero $b_*$ of $Q$,
give the stated bracket for $k_*=1+b_*$ and prove the classification.

## 6. What happens just above the critical ratio

Put $R(b,h)=F(b,h)-h^2(1+b)/(12b)$. For fixed $b$ and $0<h\le b$,
the same tangency cancellation gives $Z_h=2A$, now with $k$ fixed,
and $A_h=1/L(c)>0$ on positive slices. Thus off-diagonal $A$ is
bounded by the diagonal value. The zero extensions across $x=1+h$
are continuous, and the slice formulas and dominated convergence
give a continuous one-sided derivative $R_h$ near $(b_*,b_*)$.
In particular

$$
w_*=R_h(b_*,b_*)=2J(b_*)-(1+b_*)/6>0.
$$

For a direct reason for the sign, at equality with the radial
benchmark $R_h=(4h)^{-1}\int(hA-Z)\,dx$. On free slices this
integrand vanishes. In a contact core the flux $s^2/\sqrt{1-s^2}$
strictly increases to $A$; hence the core energy is strictly less
than $A(\sqrt{1-a^2}-\sqrt{1-c^2})\le A(x-\sqrt{1-c^2})$.
Add the tail $A(h+\sqrt{1-c^2}-x)$ to get $Z<hA$ there.

For $b\downarrow b_*$ let $h_*(b)=1/M_*(1+b)$. Then $h_*(b)\to b_*$:
at any fixed $0<h<b_*$ the strict negative sign of $R(b_*,h)$
persists by continuity, so $h<h_*(b)\le b$ for sufficiently close $b$.
Subtracting $R(b,h_*(b))=0$ from $R(b,b)=Q(b)$ and using the mean
value theorem proves (1) with

$$
c_*=\frac{Q'(b_*)}{b_*^2 w_*}.
$$

For the numerical enclosure, the backward secant of $G$ at $b_-$
and forward secant at $b_+$, each of length $1/25000$, bound
$G'(b_*)$ by convexity. Monotonicity of $J$ gives its bounds at the
same two bracketing points. The final routine uses these inequalities
with outward rounding and 65,536 panels, giving the slope bracket in
(1). No finite-difference approximation is used as an equality.
