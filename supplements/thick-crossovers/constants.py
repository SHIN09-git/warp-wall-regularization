"""Arb enclosures of the coefficients (proof §§2–4)."""
from flint import arb, acb, ctx

ctx.prec = 192
two = arb(2)
a = two.sqrt()-1
b = -7*a/6+a.log()/2-two.log()
phi2 = 3*a-a.log()+2*(2*a).log()


def integrand(t, analytic):
    u = 2*(-t).exp()
    v = 2/((4+u*u).sqrt(analytic)+u)
    logc = (u*v).log(analytic)/2
    return u*(v+u*logc)**2


tol = two**-95
ball = acb.integral(integrand, 0, 65, rel_tol=tol, abs_tol=tol)
if not ball.is_finite() or not ball.imag.contains(0):
    raise ArithmeticError("integral")
r2 = ball.real+arb(0, 2*arb(-65).exp())
J = r2+2*a**3/3+4*(a.atanh()-a)-two/3
c = -b*b-3*(b*phi2+J)/4


def enclose(x):
    scale = 10**16
    n = (x*scale).floor().unique_fmpz()
    if n is None or not (x*scale > n and x*scale < n+1):
        raise ArithmeticError("decimal enclosure")

    def fmt(j):
        k, r = divmod(abs(int(j)), scale)
        return ("-" if j < 0 else "")+f"{k}.{r:016d}"
    return f"({fmt(n)}, {fmt(n+1)})"


for name, value in [("full constant", two/3-2*two.log()),
                    ("full 1/ell", arb.pi()**2/6-arb(61)/18),
                    ("integral of R^2", r2), ("J(2)", J),
                    ("axial constant", b), ("axial 1/ell", c)]:
    print(name, enclose(value))
