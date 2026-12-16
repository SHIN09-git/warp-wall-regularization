"""Finite algebra checks for the contact expansion. No floating point."""
import sympy as s

A, y, z, x = s.symbols("A y z x", positive=True)
B = 2-A
W = (1-2*y+A*y*y)/(1-A*y)
I = s.integrate(s.series(1/W, y, 0, 6).removeO(), y)
J = s.series(y-W*I, y, 0, 6).removeO()


def require_zero(q, tag):
    if s.simplify(q) != 0:
        raise ArithmeticError((tag, q))
    print(tag, "OK")


def revert(j):
    # Extract [y^(j-1)] W' (J/y^2)^(-j/2) / j, expanding
    # the nonconstant factor as a binomial series of length j.
    poly = sum(s.factor(J.coeff(y, i+2))*y**i for i in range(j))
    lead = poly.subs(y, 0)
    v = s.cancel((poly-lead)/lead)
    nums = s.series(s.diff(W, y), y, 0, j).removeO()
    term = s.expand(nums*sum(s.binomial(-s.Rational(j, 2), k)*v**k
                              for k in range(j))).coeff(y, j-1)
    return s.factor(s.cancel(term)/j)*lead**(-s.Rational(j, 2))


h = [s.S.One, -s.sqrt(2*B), (3*A**2-6*A+4)/(3*B),
     s.sqrt(2)*(16-60*A**2+54*A**3-9*A**4)/(36*B**s.Rational(5, 2)),
     2*(135*A**4-270*A**3+216*A**2-144*A+64)/(135*B**4)]
for j in range(1, 5):
    require_zero(revert(j)-h[j], "coefficient "+str(j))

t = z**2
Q = (-s.Rational(43, 3)-22*t+3*t**2)/(1+t)**2
# First multiply the h3 identity by sqrt(1-z^4) to stay rational.
R = (h[3]*36*B**s.Rational(5, 2)/s.sqrt(2)).subs(A, 1-t)/(1+t)**2
derivative = (1-z**4)*s.diff(z*Q, z)-2*z**4*Q
require_zero(R-derivative-s.Rational(46, 3)+28*t, "elliptic reduction")
require_zero(s.integrate(h[2].subs(A, 1-t), (z, 0, 1))
             -(s.pi-2)/3, "regular quadratic term")
outer = s.cancel((h[4].subs(A, 1-t)-8*z/135)/(1-z**2))
require_zero(s.integrate(outer, (z, 0, 1))-s.Rational(152, 405)
             +23*s.pi/180-8*s.log(2)/135, "outer finite part")
L = x+(1-x)*s.log(1-x)
Y = 2/L
G = 2/L**2-8/x**4+16/(3*x**3)+16/(135*x)
require_zero(s.series(G, x, 0, 0).removeO(), "removable pole")
expr = -x*Y**2/2+4*Y**s.Rational(3, 2)/3-2*Y/3-2*s.sqrt(Y)/9-8*s.log(Y)/135
lim = 8/(3*x**3)-8/(3*x**2)+16*s.log(x)/135+s.Rational(8, 81)-16*s.log(2)/135
require_zero(s.series(expr, x, 0, 1).removeO()-lim, "inner finite part")
