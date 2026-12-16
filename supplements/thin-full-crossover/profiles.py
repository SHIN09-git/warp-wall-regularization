"""Optional finite test by independent polar quadrature; not an enclosure."""
import mpmath as mp

mp.mp.dps = 54
M = mp.mpf
I = mp.beta(M(1)/4, M(3)/2)/4
J = mp.quad(lambda z: mp.sqrt(2)*(16-60*mp.cos(z)**4+
            54*mp.cos(z)**6-9*mp.cos(z)**8)/(36*(2-mp.cos(z)**2)**M("2.5")),
            [0, mp.pi/2])


def saved(z, e):
    A = 1-z*z
    s = min(mp.sqrt(2*e*A/(1+z*z)), (1-z)*(1-M("1e-34")))
    for _ in range(60):
        c = 1-s
        W = (c*c-z*z)/c
        L = mp.log(A/(c*c-z*z))/2
        d = (s-W*L-e)/((1+z*z/(c*c))*L)
        if abs(d) < M("1e-40"):
            return s-s*s/2+z*z*mp.log(c)-W*(s-e)
        s -= d
        if not 0 < s < 1-z:
            raise ArithmeticError("contact radius")
    raise ArithmeticError("Newton limit")


def response(e, nodes):
    R = 1-e
    # z=R(1-v^2). Near the outer edge the crossover thickness
    # in v is of order sqrt(e); resolve that region separately.
    breaks = [M(0), mp.sqrt(e)/4]
    while breaks[-1] < 1:
        breaks.append(min(1, 2*breaks[-1]))
    total = M(2)/9-R/2+5*R**3/18-R**3*mp.log(R)/3
    for a, b in zip(breaks, breaks[1:]):
        for t, w in nodes:
            v = ((1-t)*a+(1+t)*b)/2
            total += (b-a)*w*R*v*saved(R*(1-v*v), e)
    return total/8


def constants(e, nodes):
    f = response(e, nodes)
    poly = (e/6-mp.sqrt(2)*I*e*mp.sqrt(e)/6+(mp.pi-2)*e**2/24
            +J*e**2*mp.sqrt(e)/10)
    return (f-poly)/e**3-mp.log(1/e)/405


if __name__ == "__main__":
    print("epsilon  response residual at orders 20 and 32")
    rules = [list(zip(*mp.gauss_quadrature(n, "legendre"))) for n in (20, 32)]
    for d in (4, 6, 8):
        print(f"1e-{d}", *(mp.nstr(constants(M(10)**(-d), rule), 11) for rule in rules))
