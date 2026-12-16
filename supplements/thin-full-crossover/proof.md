# Full gradient cap: a universal response and its thin-shell crossover

Use the [exact pointwise solution](../exact-pointwise-caps/proof.md).
For $k>1$ let $\delta=k-1$, $M_0=1/\delta$. Write

$$
 P(M;k)=\inf\frac1{32\pi}\int_{\mathbb R\times\mathbb R^2}
   |\nabla_y f|^2\,dx\,dy,\qquad |\nabla f|\le M
$$

over $H^1$ functions equal to 1 on the unit ball and 0 outside
the ball of radius $k$. Let $M_*(k)$ be the unique crossover
$P(M_*;k)=k/(12\delta)$ against the **uncapped radial** minimum.
This concerns the **full gradient**, not the cap on $f_x$ alone.

## Result

The thin-shell crossover satisfies

$$
 \boxed{M_*(1+\delta)=\frac1\delta+
 u_0+A_1\delta+A_2\delta^2+
 \delta^3\left(A_L\log(1/\delta)+A_3\right)
 +O\big(\delta^4\log(1/\delta)\big).}                        \tag{1}
$$

Here and below logarithms are natural. Rounded values are

| $u_0$ | $A_1$ | $A_2$ | $A_L$ | $A_3$ |
|---:|---:|---:|---:|---:|
|0.397216500870|−0.091370501738|0.064667128978|−0.008120310372|−0.052997390784|

Exact definitions appear in §§3–5. The correction after $1/\delta$
extends to a real-analytic function of **two** variables
$\delta,\delta^3\log(1/\delta)$ near $(0,0)$. It is twice, but
not three times, continuously differentiable at the thin end
as a function of $\delta\ge0$. The logarithm is forced, not fitted.

There is also a consequence for **each fixed $k>1$**. Put
$I=\int_0^1\sqrt{1-z^4}\,dz$. As $v=M-M_0\downarrow0$,

$$
 P(M_0+v;k)=\frac{k^3-1}{36\delta^2}
 -\frac{\delta(2k+1)}{18}v
 +\frac{\sqrt2 I\,k^{3/2}\delta}{6}v^{3/2}+O_k(v^2).
                                                               \tag{2}
$$

In particular $P''(M_0+v;k)\sim\sqrt2 I\,k^{3/2}\delta/(8\sqrt v)$.
This is the limit of **tight** full caps; it differs from
[the loose-cap asymptotics](../cap-splitting/proof.md).

## 1. An exact regime at every shell ratio

Put $h=1/M$, $R=1+h$. For

$$
                   \log k\le h\le\delta
$$

all slices $0\le x<R$ have contact with the full-cap obstacle,
allowing a switch exactly at the inner radius. Indeed for $x<1$
the no-contact test in the exact solution compares
$a^2\log(1+(k^2-1)/a^2)/2$ to $h$, with $a^2=1-x^2$.
The expression increases in $a^2$ up to $\log k$ by
$\log(1+v)>v/(1+v)$.

Use spherical distance $r$ along a slice at fixed $x$ and put
$W_x(r)=(r^2-x^2)/r$. Its reciprocal integrates to the logarithm
in the exact solution. If $d$ denotes the contact radius in this
coordinate, put $L=\int_d^k dr/W_x(r)$. Tangency and the slice
energy multiplied by $h^2$ are

$$
 R-d=W_x(d)L,\qquad
 Z=\int_{\max(1,x)}^d W_x(r)\,dr+\frac{(R-d)^2}{L}.
$$

At $h=\delta$ take the continuous limit $d=k$. In the interior
the derivative of $Z$ with respect to $d$ vanishes by tangency,
so $\partial_h Z=2W_x(d)$. The switch at $x=R$ contributes
nothing, since the slice energy tends to zero there. For example,
extend each $Z$ by zero past $x=R$; its $h$-derivative is bounded
by $2k$ on either side, giving differentiation under the integral
by domination.

Scale $z=x/k$, $c=d/k$, $e=(k-R)/k=(\delta-h)/k$.
With $w_z(r)=r-z^2/r$, define $c=c(z,e)$ by

$$
  1-e-c=w_z(c)\int_c^1\frac{dt}{w_z(t)},\qquad z<c\le1
       \quad(0\le z<1-e).                                   \tag{3}
$$

The equation has a unique solution: the right side subtracted
from $1-c$ falls strictly from $1-z$ to 0 as $c$ runs from $z$
to 1. Define $F(0)=0$ and

$$
       4F'(e)=\int_0^{1-e} w_z(c(z,e))\,dz .
$$

At $h=\delta$ the optimizer is radial and linear in the shell,
so integration of the preceding derivative gives the exact formula

$$
 \boxed{h^2 P(1/h;k)=\frac{k^3-1}{36}-k^3 F(e).}             \tag{4}
$$

Only the explicit scaling and the argument of $F$ depend on the
two radii. We next analyze this single response near $e=0$.

## 2. Why half-powers and logarithms occur

Write $\alpha=1-z$, $c=1-\alpha y$. Set

$$
 W_\alpha(y)=(1-y)\frac{2-\alpha(1+y)}{1-\alpha y},
 \quad J_\alpha(y)=y-W_\alpha(y)\int_0^y\frac{du}{W_\alpha(u)} .
$$

At $\alpha=1$ the first formula means $1-y$. Here
$w_z(c)=\alpha W_\alpha(y)$ and (3) becomes $J_\alpha(y)=e/\alpha$.
For $0\le t\le1$ define
$H(\alpha,t)=W_\alpha(J_\alpha^{-1}(t^2))$ with continuous endpoint
values. Thus

$$
               4F'(e)=\int_e^1\alpha\,H(\alpha,\sqrt{e/\alpha})\,d\alpha .
                                                               \tag{5}
$$

For small $t$, $H$ is analytic jointly in $\alpha,t$ in a
neighborhood of $[0,1]\times\{0\}$: invert
$y\sqrt{J_\alpha(y)/y^2}=t$ at zero, using
$J_\alpha(y)/y^2\to(1+(1-\alpha)^2)/(2(2-\alpha))>0$.
Analyticity in $\alpha$ near zero is also uniform for $t$
bounded **away** from zero, all the way up to 1. To check this
last fact, put $v=1-y$,

$$
 L_\alpha(v)=2-\frac{\alpha v}{1-\alpha+\alpha v},\qquad
 B_\alpha(v)=\int_v^1
       \frac{1/L_\alpha(\xi)-1/2}{\xi}\,d\xi .
$$

These are analytic near $\alpha=0$, $0\le v\le1$ (the singularity
at $\xi=0$ is removable) and $W_\alpha(y)=vL_\alpha(v)$.
For $t\ge t_0>0$, $t<1$, let $v_0$ be the solution at $\alpha=0$,
so $1-t^2=v_0(1-\log v_0)$. Put
$\lambda=1/(1-\log v_0)$ and $v=v_0 u$. Then

$$
 1=u\left[\lambda+(1-\lambda)L_\alpha(v)/2
          +\lambda L_\alpha(v)(B_\alpha(v)-\tfrac12\log u)\right].
$$

At $\alpha=0,u=1$ the derivative of the right side in $u$ is
$1-\lambda$ uniformly positive. The parameters $(v_0,\lambda)$
range in a compact subset of $[0,1)^2$ after adjoining $(0,0)$
at $t=1$. The analytic implicit function theorem and compactness
give a uniform Taylor radius in $\alpha$ with bounded coefficients
on smaller disks, also at $t=1$ where $H=0$.

Split (5) at $e/t_0^2$ and a small fixed $\alpha_0$. On the lowest
interval substitute $t=\sqrt{e/\alpha}$: the integral becomes
$2e^2\int_{t_0}^1 H(e/t^2,t)t^{-5}\,dt$, analytic in $e$.
On the highest interval it is analytic in $\sqrt e$.
In the middle use the joint power series
$H=\sum h_{ij}\alpha^i t^j$ at $(0,0)$. Each integrand term is
$h_{ij}e^{j/2}\alpha^{1+i-j/2}$. A logarithm appears precisely
for $j=2i+4$, and is multiplied by $e^{i+2}$. These series
converge: take both fixed cutoffs inside a smaller bidisk of
absolute convergence. Nonzero integrated denominators
$2+i-j/2$ have absolute value at least $1/2$. Each endpoint
series is then majorized by a constant times the absolutely
convergent series there, and likewise for the diagonal log series
after factoring out $\log(1/e)$.

Integrating once, we obtain for small positive $e$

$$
                F(e)=e\,U(\sqrt e)+e^3 V(e)\log(1/e)           \tag{6}
$$

with real-analytic $U,V$ near zero.

## 3. Low-order coefficients

It is convenient now to rescale by $A=1-z^2=\alpha(2-\alpha)$
and write $c=1-Ay$ instead. Define

$$
 W(y)=\frac{1-2y+Ay^2}{1-Ay},\qquad
 J(y)=y-W(y)\int_0^y\frac{dv}{W(v)},\qquad
 K(A,t)=W(J^{-1}(t^2)).
$$

Take $K=0$ after the support ends at
$t^2=1/(1+\sqrt{1-A})$. Write $K(A,t)=\sum h_j(A)t^j$ near
zero, uniformly for $0\le A\le1$ by the same inversion as in §2.
For $B=2-A$, series reversion gives

$$
\begin{aligned}
 h_0&=1,\quad h_1=-\sqrt{2B},\quad h_2=\frac{3A^2-6A+4}{3B},\\
 h_3&=\frac{\sqrt2(16-60A^2+54A^3-9A^4)}{36 B^{5/2}},\\
 h_4&=\frac{2(135A^4-270A^3+216A^2-144A+64)}{135B^4}.
\end{aligned}
$$

For example the coefficient formula for $j\ge1$ is
$j^{-1}[y^{j-1}]W'(y)(y^2/J(y))^{j/2}$, by substituting
$t=\sqrt{J(y)}$ in the coefficient residue and integrating by parts.
The finite algebra is checked in [algebra.py](algebra.py).

Since the integrand of $4F'$ is $A K(A,\sqrt{e/A})$, its terms
through $e^{3/2}$ integrate on $0\le z\le1$ to

$$
 \frac23-\sqrt2 I\sqrt e+\frac{\pi-2}{3}e+J_3 e^{3/2},\qquad
 J_3=\int_0^1\frac{h_3(1-z^2)}{\sqrt{1-z^2}}\,dz
    =\frac{\sqrt2}{36}\left(23I-\frac{14\pi}{3I}\right).
$$

To see the last identity, put $T=z^2$ and
$Q(T)=(-43/3-22T+3T^2)/(1+T)^2$. Subtract the derivative of
$z\sqrt{1-z^4}\,Q(z^2)$ from $36/\sqrt2$ times the integrand for
$J_3$. The result is $(46/3-28z^2)/\sqrt{1-z^4}$.
The integrals of $1,z^2$ against $dz/\sqrt{1-z^4}$ are
$3I/2,\pi/(6I)$, by the beta integral.

## 4. Matching the polar edge

The next term is not integrable down to $A=0$ without a cutoff.
We give the finite part too. Write $g(A)=1/(2\sqrt{1-A})$.
The term $j=4$, kept only at $A\ge e$, contributes to $4F'$

$$
 e^2\left(\frac4{135}\log(1/e)+C_{\rm out}+o(1)\right),\qquad
 C_{\rm out}=\int_0^1\frac{g(A)h_4(A)-4/135}{A}\,dA
 =\frac{152}{405}-\frac{23\pi}{180}+\frac{8\log2}{135}.
$$

This is an elementary rational integral after $A=1-z^2$.
Subtract the terms through $j=3$ everywhere and this truncated
fourth term from the exact integral. In the residual divide by
$e^2$ and put $Y=A/e$. The limit is

$$
 C_{\rm in}=\frac12\int_0^\infty Y\left(
 K(0,Y^{-1/2})-\sum_{j=0}^3 h_j(0)Y^{-j/2}
 -\mathbf1_{Y\ge1}h_4(0)Y^{-2}\right)dY .
$$

Indeed $A\ge1/2$ costs only $O(\sqrt e)$ after subtraction and
division. Elsewhere $g$ is bounded; the rescaled integrand is
$O(Y^{-1/2})$ near zero and $O(Y^{-3/2})$ at infinity by the
uniform expansion. This also justifies integration over the
whole interval in §3.

Put $L(x)=x+(1-x)\log(1-x)$, $L(1)=1$, and

$$
 G(x)=\frac2{L(x)^2}-\frac8{x^4}+\frac{16}{3x^3}+\frac{16}{135x}.
$$

The singularity of $G$ at zero is removable. To evaluate $C_{\rm in}$
note $K(0,Y^{-1/2})=0$ for $Y\le2$; for $Y>2$ it is $1-x$ where
$Y=2/L(x)$. Integration by parts up to $Y$ gives the primitive
of $Y K(0,Y^{-1/2})$ starting from zero as
$Y^2(1-x)/2-\int_x^1 2/L(v)^2\,dv$.
After removing the explicit terms one gets

$$
 2C_{\rm in}=\lim_{x\downarrow0}\left\{
 -xY^2/2+4Y^{3/2}/3-2Y/3-2\sqrt Y/9
 -8\log Y/135-\int_x^1 2/L(v)^2\,dv\right\}
 =\frac8{81}-\frac{16\log2}{135}-\int_0^1 G(x)\,dx .
$$

Here the expression before the integral expands as
$8/(3x^3)-8/(3x^2)+(16/135)\log x+8/81-(16/135)\log2+O(x)$,
and the three singular terms exactly equal the integral of
$2/L^2-G$ from $x$ to 1.

Thus with $C=C_{\rm out}+C_{\rm in}$ we have

$$
 C=\frac{172}{405}-\frac{23\pi}{180}-\frac12\int_0^1 G(x)\,dx,
 \qquad E=\frac1{1215}+\frac C{12}.
$$

Integration of $F'$ and (6) now give

$$
 F(e)=\frac e6-\frac{\sqrt2 I}{6}e^{3/2}+
 \frac{\pi-2}{24}e^2+\frac{J_3}{10}e^{5/2}
 +e^3\left(\frac{\log(1/e)}{405}+E\right)+O(e^{7/2}).          \tag{7}
$$

The remainder order follows because the next possible logarithm
is at $e^4$. Equations (4), (6) and (7) imply (2), including the
differentiated asymptotic.

## 5. Inverting at the thin-shell crossover

Put $s=\delta/k$ and $u=e/s^2=k(\delta-h)/\delta^2$. For $u$ in
any compact subinterval of $(0,1/2)$ and small positive $\delta$,
one has $h=\delta-\delta^2u/k>\log k$. Thus (4) applies. It gives

$$
\begin{aligned}
\frac{h^2}{\delta^3}
 \left(P(1/h;k)-\frac{k}{12\delta}\right)
&= \frac1{36}+\frac{k^2 e}{6\delta^3}
   -\frac{k^3 e^2}{12\delta^4}-\frac{F(e)}{s^3}\\
&= f(u)+b s u^2-\frac{J_3}{10}s^2u^{5/2}\\
&\quad+s^3u^3\left[\frac{\log u-2\log(1/s)}{405}-E\right]+O(s^4),\\
 f(u)&=\frac1{36}-\frac u6+\frac{\sqrt2 I}{6}u^{3/2}
                 -\frac{u^2}{12},\qquad b=\frac{4-\pi}{24}.
\end{aligned}                                                   \tag{8}
$$

There is a unique $u_0\in(0,1/2)$ with $f(u_0)=0$.
Indeed $f(0)>0$ and $f(1/2)=I/12-11/144<0$ since
$I\le\int_0^1(1-z^4/2)\,dz=9/10$. Also $f'<0$ there since
$(1+u)/\sqrt u\ge3/\sqrt2$ and $I<1$. The exact expression in
(8) extends near $u_0$ to a real-analytic function of
$(u,s,s^3\log(1/s))$ with the last two arguments independent:
use (6), cancellation of the linear $e$ term, and
$\sqrt e=s\sqrt u$ for $s>0$. The implicit function theorem
gives a root $u$ analytic in these two variables, with value
$u_0$ at zero. By the established uniqueness this is the desired
crossover. Writing $d_j=f^{(j)}(u_0)$, we find

$$
\begin{aligned}
 u&=u_0+a_1s+a_2s^2+s^3(a_L\log(1/s)+a_3)+O(s^4\log(1/s)),\\
 d_1a_1&=-bu_0^2,\\
 d_1a_2&=J_3u_0^{5/2}/10-d_2a_1^2/2-2bu_0a_1,\\
 d_1a_L&=2u_0^3/405,\\
 d_1a_3&=-d_2a_1a_2-d_3a_1^3/6-b(2u_0a_2+a_1^2)
    +J_3u_0^{3/2}a_1/4-u_0^3(\log u_0/405-E).
\end{aligned}
$$

Now $M_*-1/\delta=u(1-s)/(1-us)$ and $s=\delta/(1+\delta)$.
In particular, (1) holds with

$$
\begin{aligned}
 D_1&=a_1+u_0(u_0-1),\\
 D_2&=a_2+(2u_0-1)a_1+u_0^2(u_0-1),\\
 D_3&=a_3+(2u_0-1)a_2+a_1^2+(3u_0^2-2u_0)a_1+u_0^4-u_0^3,\\
 A_1&=D_1,\qquad A_2=D_2-D_1,\qquad
 A_L=a_L<0,\qquad A_3=D_3-2D_2+D_1 .
\end{aligned}
$$

The analytic representation permits termwise differentiation for
positive $\delta$. Since $s^3\log(1/s)=(\delta^3\log(1/\delta)+
\delta^3\log(1+\delta))/(1+\delta)^3$, it gives the claimed
regularity and divergence of the third derivative of the correction.

## 6. Numerical certificates

[constants.py](constants.py) gives interval enclosures for the
coefficients, including $E$. It uses the beta integral
$I=B(1/4,3/2)/4$, 100 steps of sign-certified bisection for $u_0$,
and the following two-part evaluation of $\int_0^1 G$:

* On $0\le x\le1/4$ write $L(x)=x^2(1+v(x))/2$,
  $v(x)=\sum_{n\ge1}2x^n/((n+1)(n+2))$. The series of
  $8/(1+v)^2$ through degree $N=92$ is computed over the rationals.
  Subtract its first four terms and divide by $x^4$ to get $G$ to
  this order. On $|x|=1/2$ we have $|v|\le1/3$, so the Taylor
  coefficients before division are bounded by $18\cdot2^n$.
  The omitted integral is bounded by
  $\sum_{n>N}18\cdot2^n4^{3-n}/(n-3)\le144\cdot2^{-N}$.
* On the rest put $x=1-\exp(-t)$, hence
  $L=1-(1+t)\exp(-t)$. Integrate from $\log(4/3)$ to 60 with
  complex ball arithmetic. The callback uses only meromorphic
  operations, with any denominator ball containing zero causing
  nonfinite enclosure, so no branch decision is needed.
  What remains has absolute integral at most $300e^{-60}$ since
  $|G|\le300$ on $[1/2,1]$ by $L\ge(1-\log2)/2>0.15$.

These are enclosures of the coefficients, **not** bounds on the
error of truncating (1) at an arbitrary shell thickness. The separate
[profiles.py](profiles.py) evaluates the original contact equation
and compares finite residuals with $E$; it is a numerical cross-check
and is not used to prove any limit.
