"""Finite numerical test of the two thick-shell asymptotics, not a proof.

The inputs are log(k), not k.  Evaluate the exact slice costs at
the predicted reciprocal crossovers. The scaled cost residual should
tend to zero in both columns, independently of the order of quadrature.
"""
import mpmath as m

m.mp.dps = 65
M, log, sqrt = m.mpf, m.log, m.sqrt
a = sqrt(2)-1
b = -7*a/6 + log(a)/2 - log(2)
c = M('-0.4499097479442587372412546038137223218456')


def panels(rules, f, grid):
    total = M(0)
    for x, y in zip(grid, grid[1:]):
        if not x < y:
            raise ArithmeticError("partition")
        for t, w in rules:
            z = ((1-t)*x+(1+t)*y)/2
            total += (y-x)*w*f(z)/2
    return total


def full(ell, rule):
    h = 2*ell-log(ell)+M(2)/3-2*log(2)+(m.pi**2/6-M(61)/18)/ell
    r = 1+h
    lam = ell-log(r)
    square = m.exp(-2*lam)

    def cost(w):
        # Spherical contact radius r*z, w=x/r. Unknown A=W/r.
        u = 1-w
        A = u/lam
        for _ in range(20):
            z = (A+sqrt(A*A+4*w*w))/2
            L = lam+(m.log1p(-w*w*square)-log(z*A))/2
            step = (z-1+A*L)/L
            if abs(step) < M('1e-36')*A:
                return z*A/2-w*w*log(z/w)+A*(1-z)
            A -= step
            if not A > 0:
                raise ArithmeticError("full sign")
        raise ArithmeticError("full Newton")

    # Geometric cuts near w=0 (width of order 1/ell) and w=1.
    grid = [M(0)] + [M(2)**(-j) for j in range(38, 0, -2)]
    grid += [M('0.5')] + [1-M(2)**(-j) for j in range(2, 39, 2)] + [M(1)]
    z = r**3*panels(rule, cost, grid)-M(2)/9
    return z-2*h*h/(3*(1-m.exp(-ell)))


def axial(ell, rule):
    h = 2*ell+b+c/ell
    square = m.exp(-2*ell)

    def eps(x):
        return m.log1p(-x*x*square)/2

    def free(x):
        return h*h/(ell+eps(x)-m.log1p(-x*x)/2)

    def contact(x):
        A = (1+h-x)/ell
        for _ in range(20):
            v = 2/(sqrt(4+A*A)+A)
            L = ell+eps(x)-log(v*A)/2
            step = (A*L-v-(h-x))/L
            if abs(step) < M("1e-35")*A:
                return (-v*A/2-log(v)+A*A*L
                        + ((1-x*x)/2+log(x) if x < 1 else 0))
            A -= step
            if not A > 0:
                raise ArithmeticError("axial sign")
        raise ArithmeticError("axial Newton")

    w = m.findroot(lambda x:(1-x*x)*(ell+eps(x)-m.log1p(-x*x)/2)-h*x,
                   (M('0.35'), M('0.6')))
    # Split both nonsmooth points; use geometric cuts at the outer support.
    grid = [M(0)] + [M(2)**(-j) for j in range(36, 0, -2)] + [M(1)]
    z = panels(rule, free, [M(0), w]) + panels(rule, contact, [w, M(1)])
    z += h*panels(rule, lambda u:contact(1+h-h*u), grid)
    return z-2*h*h/(3*(1-m.exp(-ell)))


if __name__ == "__main__":
    print("ell  full  axial    [quadrature order]")
    for n in (14, 22):
        rule = list(zip(*m.gauss_quadrature(n, "legendre")))
        for ell in (20, 100, 500, 2500):
            print(ell, m.nstr(full(M(ell), rule), 10),
                  m.nstr(axial(M(ell), rule), 10), n, flush=True)
