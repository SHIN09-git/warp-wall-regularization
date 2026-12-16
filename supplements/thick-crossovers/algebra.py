"""Exact checks for the one-dimensional reductions of proof §§2-4."""
import sympy as s


def check(expr, label):
    if s.simplify(expr) != 0:
        raise ArithmeticError(label, expr)
    print(label, "OK")


a, x, z, ell, t = s.symbols("a x z ell t", positive=True)
u, r = s.symbols("u r", positive=True)
log, R = s.log, s.Rational

# x=tanh(asinh(1/(2y))/2), 0<x<1.
y = (1-x*x)/(4*x)
U = x/2-s.atanh(x)
antiderivative = y*U+(log(x)-(1-x*x)/2)/8
check(s.diff(antiderivative, x)-U*s.diff(y, x), "central layer")
B = (log(ell)+3)/2
D = (log(ell)**2+6*log(ell)+10+log(4)-s.pi**2/3)/4
q = 1/ell-B/ell**2+D/ell**3
C = s.pi**2/12-log(2)/2-R(7, 36)
avg = q+s.diff(q, ell)/3+s.diff(q, ell, 2)/9
# Check log-dependent terms after the exponential average.
residue = s.expand((avg*(ell+log(ell)/2+R(11, 6)+C/ell)-1).subs(ell, 1/t))
residue = residue.subs(log(t), z)
check(s.series(residue, t, 0, 3).removeO(), "averaged reciprocal")
check(log(2)-3+2*C-(s.pi**2/6-R(61, 18)), "full coefficient")

A = z*z/s.sqrt(1-z*z)
F = -z**2/2-log(1-z*z)/2+2*u*s.sqrt(1-z*z)+u*u*log(z)
check(s.diff(F, z)-(A-u)**2/z, "axial slice identity")
primitive = a-a**3/3-r*a**2+r**2*(s.atanh(a)-a)
check(s.diff(primitive, a)-((1-a*a)/a-r)**2*a*a/(1-a*a),
      "inner end")
v = 1/a-a
check((primitive-2*a**3/3-r**2*(s.atanh(a)-a)).subs(r, v),
      "inner simplification")
G = -11*a**3/18+5*a/3+v*log(a)-1/(6*a)
check(s.diff(G, a)-((3*a*v/2-log(a))*(1+1/a**2)-v**2/3),
      "integrated axial constant")
alpha = s.sqrt(2)-1
I = G.subs(a, 1)-G.subs(a, alpha)+R(4, 3)*log(2*alpha)
check(s.expand_log(-3*I/4+7*alpha/6-log(alpha)/2+log(2), force=True),
      "closed form")
