# Resolving the gap between the two gradient caps

Fix $k>1$, put $r=1/(k^2-1)$, and let $h=1/M\downarrow0$. Use the
normalization and exact solutions of
[Exact pointwise gradient caps, §§1–3](../exact-pointwise-caps/proof.md).
In brief, $P_x$ and $P_\nabla$ minimize
$(32\pi)^{-1}\int|\nabla_y f|^2$ in $\mathbb R\times\mathbb R^2$,
with $f=1$ in the unit ball and $f=0$ outside the concentric ball of
radius $k$, subject respectively to $|f_x|\le M$ or $|\nabla f|\le M$.
Write $C_0$ for the uncapped infimum. Here $r$ is a parameter,
**not** a spatial radius. All logarithms are natural.

## Result

The cap costs and their difference have **different scales**:

$$
P_x-C_0\sim P_\nabla-C_0\sim\frac1{12M\log M},
\qquad
P_\nabla-P_x\sim\frac1{48M^2\log^2 M}.
\tag{1}
$$

In fact we resolve the entire second scale and the first
geometry-dependent correction beyond it. Let $D=1/(2rh)$ and take
the **large** solution $\Lambda>1$ of
$\Lambda-\log\Lambda=\log D$. Put $\ell=1/\Lambda$. Then

$$
\boxed{P_\nabla-P_x=h^2 Q+h^3 S+O_k(h^4\ell^2),}
\tag{2}
$$

$$
\begin{aligned}
Q&=\frac{\ell^2}{48}-\frac{7\ell^3}{288}+\frac{\ell^4}{128},\\
S&=-\frac{\ell^2}{240}+\frac{240r+137}{7200}\ell^3
 -\frac{1520r+531}{16000}\ell^4+\frac{70r+21}{1250}\ell^5 .
\end{aligned}
$$

Thus, after using the shell-dependent $\Lambda$ in place of $\log M$,
the whole $h^2$ coefficient is universal. Expanding each minimum in
only finitely many powers of $1/\log M$ before subtraction would leave
a remainder too large to see the gap. The estimates here are for
**fixed $k$**, not a joint thin-shell limit.

For completeness the individual minima follow from (2) and

$$
P_x-C_0=\frac{hF+h^2G+h^3H}{8}+O_k(h^4\ell^2).
\tag{3}
$$

Define $U(t)=e^t E_1(t)=\int_0^\infty e^{-v}/(v+t)\,dv$. The coefficients are

$$
\begin{aligned}
F&=\frac23\ell+\frac79\ell^2-\frac2{27}\ell^3-2\ell U(\Lambda),\\
A&=\frac1{12}\ell^2-\frac{19}{72}\ell^3-\frac3{32}\ell^4,\\
B&=\frac16\ell^3+\frac18\ell^4,\qquad
C=\ell^2(\ell-2U(2\Lambda)),\\
G&=4rA-B+(1+4r)C,\\
V_2&=\ell-3U(3\Lambda),\qquad V_3=(\ell^2-3V_2)/2,\\
H&=\frac{2r^2+r}{15}\ell^2-\frac{94r^2+107r}{450}\ell^3
   +\frac{-278r^2+241r}{1000}\ell^4\\
 &\quad+\frac{6736r^2+2808r+125}{2500}\ell^5
 +\ell^3\left[(1/4-2r-4r^2)V_2-2(2r+1/2)^2 V_3\right].
\end{aligned}
$$

For example $L=\log M$, $Z=\log L+\log((k^2-1)/2)$ give, for either cap,

$$
P_j-C_0=\frac1{12ML}\left[
1-\frac{Z+11/6}{L}
+\frac{Z^2+(8/3)Z+26/9}{L^2}
+O_k\left(\frac{(1+\log L)^3}{L^3}\right)\right].
\tag{4}
$$

This follows by expanding $\Lambda=L+Z+Z/L+
O_k((1+\log L)^2/L^2)$ and
$U(\Lambda)=\ell-\ell^2+O(\ell^3)$ in (3). No numerical
integration is used for the theorem.

## 1. Polar rescaling and an auxiliary parameter

By reflection use $x\ge0$. Scale $s=|y|$ and $x$ by

$$
w=\frac{s^2}{2h},\qquad x=1+h(1-u),\qquad
\eta=1-u,\qquad z=(u-1)_+ .
$$

Only $0\le u\le 1+2\ell$ matters for the **excess**. Indeed
$x\ge1+h$ is zero, and at $x=1-2h\ell$,
$M(1-x^2)\log\sqrt{(k^2-x^2)/(1-x^2)}\to2$. The no-contact criterion
and its monotonicity in the [exact solution](../exact-pointwise-caps/proof.md)
therefore apply from this plane back to the equator.

Now vary $\tau\in[0,h]$ while **keeping $h$ fixed in the logarithm**:

$$
\begin{aligned}
b_\tau&=1/r-2\tau\eta-\tau^2\eta^2,
& a_\tau&=z-\tau z^2/2,\\
\lambda_\tau(w)&=\log\frac{b_\tau}{2hw},
& g_\tau(w)&=u-\int_0^w\phi_\tau(t)\,dt,\\
\phi_{\tau,x}(w)&=(1-2\tau w)^{-1/2},
&
\phi_{\tau,\nabla}(w)&=((1+\tau\eta)^2+2\tau w)^{-1/2}.
\end{aligned}
\tag{5}
$$

Here $a_\tau$ is a scaled **squared** inner radius, not the radius
itself. For $z>0$ both choices give $g_\tau(a_\tau)=1$.
At $\tau=h$ these are precisely the scaled lower obstacles,
with flux $2w\phi_h(w)$ and tail logarithm $\lambda_h(w)/2$.

For $u>0$ define $W_\tau$ by

$$
g_\tau(W_\tau)=W_\tau\phi_\tau(W_\tau)\lambda_\tau(W_\tau).
\tag{6}
$$

For all sufficiently small $h$, the root is unique in $(0,4\ell)$:
on that interval $\lambda_\tau\ge\Lambda-O_k(1)$ and
$\phi_\tau+w\partial_w\phi_\tau=1+O_k(h)$. The left minus right
side of (6) decreases with derivative
$-(\phi_\tau+w\partial_w\phi_\tau)\lambda_\tau$;
it starts at $u$ and is negative at $4\ell$. Differentiating at a
fixed $w$ costs $O_k(w\lambda_\tau(w))$ in this equation since
$\partial_\tau g_\tau=O_k(w)$, so $|\partial_\tau W_\tau|=O_k(W_\tau)$,
uniformly even as $u\downarrow0$.

Suppress the index $j=x,\nabla$. Define

$$
\mathcal E(\tau,w)=2\int_{a_\tau}^w t\phi_\tau(t)^2\,dt
+\frac{2g_\tau(w)^2}{\lambda_\tau(w)}
-{\bf1}_{z>0}\frac2{\lambda_\tau(a_\tau)} .
\tag{7}
$$

Terms involving $\lambda_\tau(a_\tau)$ are simply absent when $z=0$.
Set $E_\tau(u)=\mathcal E(\tau,W_\tau)$ on
$W_\tau>a_\tau$, and zero otherwise and at $u=0$. The exact solution gives

$$
P_j-C_0=\frac h8\int_0^{1+2\ell} E_h(u)\,du .
\tag{8}
$$

In (7) the first two terms are core and tail energies; the subtracted
term is the free energy on the same slice.

## 2. A uniform expansion, including the moving switch

A useful degeneracy at the tangency is

$$
\partial_w\mathcal E=
2w\left(\phi_\tau(w)-\frac{g_\tau(w)}{w\lambda_\tau(w)}\right)^2 .
\tag{9}
$$

Consequently $\mathcal E_w,\mathcal E_{ww},\mathcal E_{\tau w}$
all vanish at $W_\tau$. The first **and second** derivatives of the
composed contact energy in $\tau$ can therefore be calculated keeping
$W_\tau$ fixed. At a switch $W_\tau=a_\tau>0$, the identity
$\mathcal E(\tau,a_\tau)=0$ gives zero value and zero first and second
derivatives by the same cancellation. In particular no term to second
order can be lost by extending a non-contact slice by zero.

Here are uniform bounds for the remainder. At a contact root,

$$
|\mathcal E_{\tau\tau\tau}|\ll_k \ell^2,\qquad
|\mathcal E_{\tau\tau w}|\ll_k W_\tau.
\tag{10}
$$

For the first bound all fixed-$w$ derivatives through order three of
$\phi_\tau$ and $\log b_\tau$ are bounded; positive-order derivatives
of $g_\tau$ are $O_k(w)$. The integral in (7) costs $O_k(\ell^2)$
including the moving end, since $a_\tau=O(\ell)$,
$a'_\tau=-z^2/2$, $a''_\tau=0$. For its tail use
$g_\tau(W_\tau)=O(W_\tau\lambda_\tau(W_\tau))$:
each positive-order derivative of $1/\lambda_\tau$ is
$O_k(\lambda_\tau^{-2})$, and differentiating $g_\tau^2$ alone leaves
at most one undifferentiated factor. For the free term,
$\log a_\tau=\log z+\log(1-\tau z/2)$ when $z>0$, with all needed
positive-order derivatives bounded uniformly. The second estimate in
(10) follows by differentiating (9) twice: at the root only
$4W_\tau$ times the squared partial $\tau$ derivative of the bracket
remains, and that derivative is bounded.

Hence the total derivative of $\mathcal E_{\tau\tau}(\tau,W_\tau)$
is $O_k(\ell^2)$ by (10) and the estimate on $W'_\tau$.
The second derivative of $E_\tau$ is Lipschitz with this same bound:
on each contact interval apply the estimate; at either switching end
its value is zero and it is zero throughout every inactive interval.
Thus, uniformly in $u$, $E_h$ is given by its Taylor polynomial at
zero to order two with error $O_k(h^3\ell^2)$. Integration in (8)
gives the required $O_k(h^4\ell^2)$ error. This argument does not
differentiate an assumed fixed contact domain.

## 3. Computing the coefficients

Write $W=W_0$, $\lambda=\log(D/W)$, and, when $z>0$,
$\lambda_z=\log(D/z)$. Then $u=W(\lambda+1)$. At $\tau=0$ contact
is precisely $0<u<1+\ell$, since the switch $z\lambda_z=1$ occurs
at $z=\ell$ and $z\log(D/z)$ increases on $(0,2\ell]$. In the formulas
below terms with $\lambda_z$ vanish for $z=0$. The constant and
linear coefficients of (7) are

$$
\begin{aligned}
E_0&=W^2(2\lambda+1)-z^2-{\bf1}_{z>0}\,2/\lambda_z,\\
E'_x&=4r\eta W^2-\tfrac23 W^3-\tfrac13 z^3+(1+4r)z/\lambda_z^2,\\
E'_\nabla&=(2+4r)\eta W^2+\tfrac23 W^3+\tfrac13 z^3+(1+4r)z/\lambda_z^2.
\end{aligned}
\tag{11}
$$

For the quadratic coefficient write
$\phi_\tau(v)=1+\tau p(v)+\tau^2 q(v)+O_k(\tau^3)$,
$\lambda_\tau(W)=\lambda+\tau e_1+\tau^2 e_2+O_k(\tau^3)$, where

$$
\begin{array}{c|cc}
& p(v)&q(v)\\ \hline
x & v&3v^2/2\\
\nabla&-\eta-v &\eta^2+3\eta v+3v^2/2
\end{array}
\quad
e_1=-2r\eta,\quad e_2=-r(1+2r)\eta^2 .
$$

With $P=\int_0^W p(v)\,dv$, $T=\int_0^W q(v)\,dv$,
the coefficient of $\tau^2$ is

$$
\begin{aligned}
&2\int_z^W v(2q(v)+p(v)^2)\,dv-z^4/4+2z^3p(z)\\
&\quad +2\left[(P+We_1)^2/\lambda-2WT-W^2 e_2\right]\\
&\quad +2(e_2+z^2/8)/\lambda_z^2-2(e_1+z/2)^2/\lambda_z^3 .
\end{aligned}
\tag{12}
$$

Indeed, the first line expands the core with lower end $z-\tau z^2/2$;
the second expands the tail at the fixed $W$ using (6). The final line
expands the negative free energy. Where $z>0$, use $\eta=-z$ for
lower-end and free terms.

For explicit integration set
$W=\ell e^{\Lambda-\lambda}$, $du=-W\lambda\,d\lambda$.
For any nonnegative integer $m$ and $n>0$ use

$$
\int_\Lambda^\infty W^n \lambda^m\,d\lambda
=\ell^n\sum_{j=0}^{m}\binom mj\Lambda^{m-j}\frac{j!}{n^{j+1}}.
\tag{13}
$$

Also, for $b\ge0$,

$$
\int_0^\ell \frac{z^b}{\lambda_z^m}\,dz
=\ell^{b+1}\int_\Lambda^\infty
  \frac{e^{-(b+1)(t-\Lambda)}}{t^m}\,dt .
\tag{14}
$$

At $m=1$ the last integral is $U((b+1)\Lambda)$; for $m\ge2$
integrate by parts. Equation (11) gives respectively $F$, $G$ and
$G+8Q$, since $A,B,C$ integrate $\eta W^2,(2W^3+z^3)/3,z/\lambda_z^2$
over the contact interval. In (12) the last line is common to the two
caps, giving the $V_2,V_3$ terms in $H$ by (14). In the first line
the terms from $z$ alone reduce to $-z^4/4$ and $z^4/12$ respectively.
Apply (13) with $\eta=1-(1+\lambda)W$ to the remaining upper-end
polynomials, after multiplication by $W\lambda$. The resulting
quadratic coefficients integrate to $H$ and $H+8S$.
This proves (2)–(3). The leading terms give (1).

[Exact symbolic checks](coefficients.py) reproduce the arithmetic of
(11)–(14). A separate [quadrature check](numerical.py) uses the
unexpanded exact solution. Neither script replaces the switch and
remainder analysis, and no claim of physical realizability or priority
is made.
