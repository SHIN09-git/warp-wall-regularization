"""Expand the thin-shell competitor directly, with exact rational coefficients."""
import sympy as sp

h,t,z = sp.symbols("h t z")
r = 1+h*t
P = (1-z*z)*(sp.Rational(4,5)+8*z**4)
f = 1-t-h*t*(1-t)*P
W = -r*sp.diff(f,t)+h*z*sp.diff(f,z)
weighted = sp.expand((1-z*z)*W**2)
energy = sp.integrate(weighted,(t,0,1),(z,0,1))/(8*h)
difference = sp.factor(energy-(1+h)/(12*h))
claim = h*(224544*h**2-26204*h-31209)/13513500
if sp.simplify(difference-claim) != 0:
    raise ArithmeticError("competitor integral")
print("T(trial) - T_rad =",difference)
