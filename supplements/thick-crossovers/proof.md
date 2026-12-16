# Thick shells: two logarithmic crossover laws

In the [exact pointwise-cap problem](../exact-pointwise-caps/proof.md),
let $k>1$ and take $H^1$ functions on $\mathbb R\times\mathbb R^2$
equal to 1 on the unit ball, zero outside the ball of radius $k$.
Write $P_\nabla(M;k), P_x(M;k)$ for the minima of
$(32\pi)^{-1}\int |\nabla_y f|^2$ under respectively
$|\nabla f|\le M$ and $|f_x|\le M$ almost everywhere.
For each cap compare its minimum to the **uncapped radial** optimum
$T_{\rm rad}=k/(12(k-1))$. Let $h_\nabla,h_x$ denote the
**reciprocals** of the crossover caps: $P_i(1/h_i;k)=T_{\rm rad}$.
We use the exact minimizers and uniqueness on this branch, not any
numerical conjecture. Both crossovers exist for all sufficiently
large $k$; the axial crossover need not exist for all small $k$.

Set $\ell=\log k$; all logarithms are natural. Our result is

$$
\begin{aligned}
 h_\nabla&=2\ell-\log\ell+\frac23-2\log2
 +\frac{\pi^2/6-61/18}{\ell}
 +O\left(\frac{(\log\ell)^3}{\ell^2}\right),\\
 h_x&=2\ell+b+\frac{c}{\ell}+O(\ell^{-2}),
\end{aligned}                                                     \tag{1}
$$

where $b=-1.61708313017166\ldots$, $c=-0.44990974794425\ldots$
are specified in §4. Thus both actual caps are asymptotic to
$1/(2\log k)$, but the first splitting is

$$
 \frac1{h_\nabla}-\frac1{h_x}\ \sim\
         \frac{\log\log k}{4(\log k)^2}.
$$

The full-cap calculation has a narrow region near the central slice
that contributes at order $1/\ell$ in (1). Ignoring it would lose a
logarithmic cancellation.

## 1. Full cap: derivative of the cone energy

Write $h=1/M$, $R=1+h$, and let $3\ell/2\le h\le5\ell/2$. For
large $\ell$ one has $\log k<h<k-1$. At every slice $0\le x<R$
the full obstacle has contact. Indeed the free-slice test for
$x<1$ compares $h$ to
$(1-x^2)\log(1+(k^2-1)/(1-x^2))/2\le\log k$.

Use spherical distance along each slice, scaled by $k$. Put $t=R/k$,
$z=x/k$, $w_z(r)=r-z^2/r$. Define for **all** $0<t<1$,

$$
 q(t)=\frac18\int_0^t\left[
       \int_z^d w_z(r)\,dr +\frac{(t-d)^2}{L}\right] dz,\qquad
 L=\int_d^1\frac{dr}{w_z(r)},\quad t=d+w_z(d)L .
$$

Here $z<d<1$ is the scaled contact radius, unique because the
right side increases from $z$ to 1 with derivative $w_z'(d)L$.
The integral extends the contact core down to the center of each
transverse disk. Removing the fictitious core in the unit ball gives

$$
 h^2 P_\nabla(1/h;k)=k^3 q(t)-\frac1{36},\qquad
 q'(t)=\frac14\int_0^t w_z(d)\,dz,\quad q(0)=0.                \tag{2}
$$

For the subtracted term integrate $(r-x^2/r)$ on
$0\le x\le r\le1$ and divide by 8. For the derivative, the two
terms from moving $d$ cancel at tangency. The integrand tends to
zero as $z\uparrow t$ (write the tail as $(t-d)w_z(d)$).
After zero extension in $z$, the slice derivative is bounded by 2;
this justifies differentiation and the zero limit at $t=0$.

Set $\lambda=\log(1/t)$ and $w=z/t$, $g=1-w$. Write $d=t r$,
$A=(r^2-w^2)/r$, $D=g/A$. For $0<w<1$ the equations are

$$
 r=(A+\sqrt{A^2+4w^2})/2,\quad
 D=\frac r{r+w}+\lambda-\tfrac12\log(rA)+\varepsilon,\quad
 \varepsilon=\tfrac12\log(1-t^2w^2).
$$

In particular $D\ge\lambda$ since $r<1$. With
$\eta=\operatorname{arsinh}(A/(2w))$ one has $r=w\exp\eta$.
Thus

$$
\begin{aligned}
 D&=\lambda+p+\tfrac12\log(D/\lambda)+B(g/(2wD))+\varepsilon,\\
 p&=\tfrac12(1+\log\lambda-\log(wg)),\\
 B(s)&=\tfrac12(\tanh(\eta/2)-\eta),\qquad \eta=\operatorname{arsinh}s,\\
 q'(t)&=\frac{t^2}{4}\int_0^1 g/D\,dw .
\end{aligned}                                                     \tag{3}
$$

## 2. Central-slice correction

Let $B_0=B(g/(2w\lambda))$ and write $B_D=B(g/(2wD))$.
Here $B\le0$, $|B(s)|\le C\log(1+s)$ and
$|sB'(s)|\le C\min(s,1)$. By (3) and $\log x\le x-1$,
$0\le D-\lambda\le2p$ for large $\lambda$.
In what follows $L_1=\log\lambda$. We use

$$
 \int_0^1 p|B_D|\,dw=O(L_1^2/\lambda),\qquad
 \int_0^1|B_D-B_0|\,dw=O(L_1^2/\lambda^2).
$$

For the first bound, split at $1/\lambda$: below it substitute
$w=u/\lambda$ and integrate
$C(L_1+|\log u|)(1+|\log u|)$ against $du/\lambda$; above it
bound $|B_D|$ by $C g/(\lambda w)$. For the second, the derivative
bound and $0\le\log(D/\lambda)\le 2p/\lambda$ give
$C (p/\lambda)\min(1,g/(\lambda w))$, with the same split.

Expanding (3) and the reciprocal, using
$\int_0^1 p^j\,dw=O(L_1^j)$ for each fixed positive integer $j$,
now gives

$$
 \int_0^1\frac gD\,dw=
 \int_0^1g\left(\frac1\lambda-\frac p{\lambda^2}
 +\frac{p^2-p/2}{\lambda^3}-\frac{B_0}{\lambda^2}\right)dw
 +O(L_1^3/\lambda^4).                                          \tag{4}
$$

Explicitly, if $v=D-\lambda$, then
$v=p+B_D+\varepsilon+p/(2\lambda)+
 O(p^2/\lambda^2+(|B_D|+|\varepsilon|)/\lambda)$.
Use this in $1/D=1/\lambda-v/\lambda^2+v^2/\lambda^3+
 O(v^3/\lambda^4)$; the quadratic replacement by $p^2$ costs
$O(p^2/\lambda+p(|B_D|+|\varepsilon|))$ before division.
These bounds hold even if $p$ is large; $\varepsilon=O(t^2)$.

To get the contribution of $B_0$, set $y=\lambda w/g$ and
$U(y)=B(1/(2y))$. Then

$$
 \lambda\int_0^1 g B_0\,dw=\int_0^\infty (1+y/\lambda)^{-3}U(y)\,dy
      =-\frac18\log(4\lambda)+O(1/\lambda).                    \tag{5}
$$

Indeed $U(y)=-1/(8y)+O(y^{-3})$ at infinity. After adding
$\mathbf1_{y\ge1}/(8y)$ the result has integrable absolute first
moment, so dropping the weight in this adjusted integral costs
$O(1/\lambda)$. Its unweighted integral is

$$
 \lim_{Y\to\infty}\left(\int_0^Y U(y)\,dy+\frac18\log Y\right)
           =-\frac3{16}-\frac18\log4 .
$$

To see this, integrate by parts and set
$x=\tanh(\operatorname{arsinh}(1/(2y))/2)$. The integral up to $Y$
is $YU(Y)-(\log(1/x_Y)+(1-x_Y^2)/2)/8$ with
$x_Y\sim1/(4Y)$. Finally
$\int_1^\infty(1+y/\lambda)^{-3}dy/y=\log\lambda-3/2+O(1/\lambda)$,
which gives (5).

Since $p$ is symmetric in $w,g$, the integrals of $gp^j$ equal
half those of $p^j$. Use $\int_0^1\log(wg)\,dw=-2$ and
$\int_0^1\log^2(wg)\,dw=8-\pi^2/3$ (expand $\log(1-w)$ and
sum $\sum_{m\ge1}1/(m(m+1)^2)=2-\pi^2/6$). Thus (4) gives

$$
 q'(t)=\frac{t^2}8\left(\frac1\lambda-\frac{L_1+3}{2\lambda^2}
 +\frac{L_1^2+6L_1+10+\log4-\pi^2/3}{4\lambda^3}
 +O(L_1^3/\lambda^4)\right).                                  \tag{6}
$$

## 3. Inverting the full-cap law

Write $q(t)=t^3/(24V)$. Integrating (6) gives

$$
\begin{aligned}
 \frac1V&=\frac1\lambda-\frac{L_1/2+11/6}{\lambda^2}
 +\frac{L_1^2/4+11L_1/6+32/9+(\log2)/2-\pi^2/12}{\lambda^3}
 +O(L_1^3/\lambda^4),\\
 V&=\lambda+L_1/2+11/6+C/\lambda+O(L_1^3/\lambda^2),\qquad
 C=\frac{\pi^2}{12}-\frac{\log2}{2}-\frac7{36}.
\end{aligned}
$$

In fact with integration variable $t\exp(-v)$ we must average the
parenthesis in (6) at $\lambda+v$ with density $3\exp(-3v)$ on
$v\ge0$. Apply the Taylor formula to the three explicit terms with
moments $1/3,2/9$ of orders one and two. Their summed third
derivative at all arguments $\ge\lambda$ is $O(1/\lambda^4)$ and
the error in (6) stays $O(L_1^3/\lambda^4)$, justifying the expansion.

For $h=\rho\ell$ with $3/2\le\rho\le5/2$, (2) gives
$P_\nabla(1/h;k)=\rho/24+o(1)$ uniformly. Hence the crossover
is in that range and $h_\nabla/\ell\to2$. At it, (2) reads

$$
 2V=\frac{(1+h)^3}{h^2 k/(k-1)+1/3}
     =h+3+\frac{8}{3h}+O(h^{-2}).
$$

Use $\lambda=\ell-\log(1+h)$, first to deduce
$h=2\ell+O(\log\ell)$, then
$h=2\ell-\log\ell+2/3-2\log2+O(\log\ell/\ell)$. Now

$$
 \log(1+h)=\log(2\ell)+
 \frac{-\log\ell-2\log2+5/3}{2\ell}
 +O((\log\ell)^2/\ell^2).
$$

Substituting once more cancels the $(\log\ell)/\ell$ terms and
gives the first formula of (1); its $1/\ell$ coefficient is
$\log2-3+2C$.

## 4. Axial cap: the interior and the end slices

Use the same $h=\rho\ell$ range. For $u\ge0$ define

$$
\begin{aligned}
 a(u)&=(\sqrt{u^2+4}-u)/2,\quad c(u)=\sqrt{u a(u)},\\
 R_0(u)&=a(u)+u\log c(u),\\
 \Phi(u)&=\tfrac32a(u)u-\log a(u)+u^2\log c(u),\\
 I(\rho)&=\int_0^\rho\Phi(u)\,du,\\
 J(\rho)&=\int_0^\rho R_0(u)^2\,du+\frac{2a(\rho)^3}{3}
 +\rho^2(\operatorname{atanh}(a(\rho))-a(\rho))-\frac23.
\end{aligned}
$$

Take continuous limits at zero. We claim

$$
 8h^2 P_x(1/h;k)=\frac{h^3}{3\ell}+\ell I(\rho)+J(\rho)
                  +O(1/\ell).                                 \tag{7}
$$

Here $c(u)$ is a transverse radius, not the coefficient $c$ in (1).
For $0<x<1+h$ put $u=(h-x)/\ell$,
$\varepsilon=\tfrac12\log(1-x^2/k^2)=O(\ell^2/k^2)$,
$z_0=\sqrt{(1-x^2)_+}$. For $0<z<1$ put

$$
 \alpha=\sqrt{1-z^2},\quad A=z^2/\alpha,\quad
 L=\ell-\log z+\varepsilon,\quad C_0(z)=-z^2/2-\log\alpha .
$$

The exact slice cost $Z$, integrated over $x$ to obtain the
left side of (7), is

$$
 Z=C_0(z)-C_0(z_0)+(\ell u+\alpha)^2/L,\qquad
 z=\max(z_0,\gamma),
$$

where $\gamma$ solves $AL=\ell u+\alpha$ and $C_0(0)=0$.
The root is unique by differentiation: $d(AL-\alpha)/dA=L$.
At $z=z_0$ for $x<1$ this gives precisely the free-slice
formula, since $\alpha=x$.

For $0\le x\le h$ consider first the untruncated root $z=\gamma$.
The inverse of $z\mapsto A$ is $c(A)$ and $\alpha=a(A)$.
At this root

$$
 A-u=(R_0(A)-A\varepsilon)/\ell,\qquad
 a(A)/2\le R_0(A)\le a(A).
$$

Indeed $\log(1-a^2)\ge-a^2/(1-a^2)$ and $1-a^2=Aa$.
Also $A\le(h+1)/(\ell+\varepsilon)$, so $u\le A\le u+O(1/\ell)$.
Define
$$
 F_u(z)=C_0(z)+2u\alpha+u^2\log z .
$$
Exact division gives
$$
 Z+C_0(z_0)=\ell u^2+F_u(z)-u^2\varepsilon+
          \frac{(\alpha+u\log z-u\varepsilon)^2}{L}.           \tag{8}
$$

For the interior calculation apply the right side at $z=\gamma$.
Since $F'_u(z)=(A-u)^2/z$ and
$0<(\log c(s))'\le1/(2s)$ for $s>0$,

$$
 0\le F_u(\gamma)-F_u(c(u))
      =\int_u^A(s-u)^2\,d\log c(s)=O(1/\ell^2).
$$

The value $F_u(c(u))$ is exactly $\Phi(u)$. Similarly
$(a(s)+u\log c(s))'=(u-s)(\log c(s))'$ has modulus at most
$1/2$ for $s\ge u$, so replacing the numerator in the last term
of (8) by $R_0(u)^2$ costs $O(1/\ell)$ before division.
Replacing $1/L$ by $1/\ell$ costs
$O((1+|\log u|)/\ell^2)$ for $u>0$ since $\gamma\ge c(u)$.
After integration in $dx=-\ell\,du$, these errors cost $O(1/\ell)$.
The interior thus contributes $h^3/(3\ell)+\ell I(\rho)+
\int_0^\rho R_0(u)^2du$ to the stated accuracy.

There are two end corrections.

* At $h<x<1+h$ the root has $A=O(1/\ell)$,
  $C_0(\gamma)=O(A^2)$ and $A^2 L=A(h-x+\alpha)=O(1/\ell)$.
  The integrated contribution is $O(1/\ell)$.
* At $0<x<1$ subtract $\int_0^1 C_0(z_0)dx=2/3$. In addition
  we must truncate the root upward to $z_0$ if necessary. By
  monotonicity of $F_u$ the resulting change from that term is
  $(F_u(z_0)-F_u(\gamma))_+$. In this difference we may replace
  $F_u(\gamma)$ by $\Phi(u)$ and $u$ by $\rho$ at cost
  $O(1/\ell)$: any nonzero positive part requires $z_0$ bounded
  away from zero and the derivative in $u$ is then uniformly
  bounded. The last term of (8) also changes by only $O(1/\ell)$
  there. Thus the extra integral, up to $O(1/\ell)$, is
  $$
  \begin{aligned}
   \int_0^{a(\rho)}(F_\rho(\sqrt{1-x^2})-\Phi(\rho))\,dx
   &=\int_0^{a(\rho)}
      \left(\frac{1-y^2}{y}-\rho\right)^2\frac{y^2}{1-y^2}\,dy\\
   &=\frac{2a(\rho)^3}{3}
        +\rho^2(\operatorname{atanh}(a(\rho))-a(\rho)).
  \end{aligned}
  $$
  For the first equality integrate $F_\rho'$ beginning at $c(\rho)$,
  substitute $z=\sqrt{1-y^2}$, and reverse the two integrations.

This proves (7). Again the leading cost is $\rho/24+o(1)$,
so $\rho\to2$ at the crossover, which is bracketed by this range.
Subtracting $8h^2T_{\rm rad}$ from (7) gives

$$
 0=\rho^2(\rho-2)\ell^2/3+\ell I(\rho)+J(\rho)+O(1/\ell).
$$

First $\rho-2=O(1/\ell)$. Taylor expansion at 2 then gives
$h=2\ell+b+O(1/\ell)$ and by another substitution the second
formula of (1), with

$$
 b=-3I(2)/4=-\tfrac76 a(2)+\tfrac12\log a(2)-\log2,\qquad
 c=-b^2-\tfrac34(b\Phi(2)+J(2)).
$$

For the closed form use $u=1/a-a$ in the integral of $\Phi$.
Integrate the $u^2\log c(u)$ term by parts: the boundary term is
$(4/3)\log(2a(2))$ and the remaining integrand in the full
integral, over $a(2)\le a\le1$, has antiderivative
$-11a^3/18+5a/3+(1/a-a)\log a-1/(6a)$.

## 5. Checks

[constants.py](constants.py) encloses the constants by ball
arithmetic. For $\int_0^2 R_0(u)^2du$ substitute $u=2e^{-t}$,
integrate $0\le t\le65$ and use $0\le R_0\le1$ to bound the tail
by $2e^{-65}$. The callback passes the analyticity flag through
both the square root and logarithm.

[profiles.py](profiles.py) evaluates the exact slice energies
at the predicted $h$ values (without the error terms) for four
values of $\ell$ and two quadrature orders. The reported residuals
are $8h^2(P_i(1/h;k)-T_{\rm rad})$. The numerical check is not
used as a proof of the asymptotics or as a bound for finite shells.
