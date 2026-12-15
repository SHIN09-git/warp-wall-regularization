"""High-precision sanity checks only; the analytic proof uses no quadrature."""
from mpmath import mp

mp.dps = 78
log, sqrt, exp = mp.log, mp.sqrt, mp.exp


def large_root(d):
    t = log(d) + log(log(d))
    for _ in range(12):
        t -= (t - log(t) - log(d))/(1-1/t)
    assert t > 1 and abs(t-log(t)-log(d)) < mp.mpf("1e-68")
    return t


def prediction(k, M):
    h = 1/M
    delta = k*k-1
    L = large_root(delta/(2*h))
    A = 1/(12*L**2)-19/(72*L**3)-3/(32*L**4)
    B = 1/(6*L**3)+1/(8*L**4)
    C = (1/L-2*exp(2*L)*mp.e1(2*L))/L**2
    F = 2/(3*L)+7/(9*L**2)-2/(27*L**3)-2*exp(L)*mp.e1(L)/L
    X = 4*A/delta-B+(1+4/delta)*C
    Y = (2+4/delta)*A+B+(1+4/delta)*C
    gap = h*h*(1/(48*L**2)-7/(288*L**3)+1/(128*L**4))
    assert abs(gap-h*h*(Y-X)/8) < mp.mpf("1e-68")*abs(gap)
    r = 1/delta
    V1 = exp(3*L)*mp.e1(3*L)
    V2 = 1/L-3*V1
    V3 = (1/L**2-3*V2)/2
    D = ((mp.mpf(1)/4-2*r-4*r*r)*V2-2*(2*r+mp.mpf(1)/2)**2*V3)/L**3
    Hx = ((2*r*r+r)/(15*L**2)
          -(94*r*r+107*r)/(450*L**3)
          +(-278*r*r+241*r)/(1000*L**4)
          +(6736*r*r+2808*r+125)/(2500*L**5)+D)
    gap3 = (-1/(240*L**2)+(240*r+137)/(7200*L**3)
            -(1520*r+531)/(16000*L**4)+(70*r+21)/(1250*L**5))
    return L, h*(F+h*(X+h*Hx))/8, h*(F+h*(Y+h*(Hx+8*gap3)))/8, gap, h**3*gap3


def excess(k, M, full, L, grid):
    """Evaluate the exact cap via its slice core and harmonic-tail energies."""
    h = 1/M
    b = 2*h if full else -2*h

    def switch(z):
        x = 1-h*z
        a = z*(1-h*z/2)
        return a*log((k*k-x*x)/(2*h*a))/(1 if full else x)-1

    lo, hi = mp.zero, 2/L
    assert switch(hi) > 0
    for _ in range(230):
        z = (lo+hi)/2
        if switch(z) < 0:
            lo = z
        else:
            hi = z
    stop = (lo+hi)/2

    def value(u, z):
        x = 1+h*(1-u)
        ratio = (k*k-x*x)/(2*h)
        root_a = x if full else mp.one
        A = root_a**2
        a = z*(1-h*z/2)
        w = u/(L-log(u)+1)
        # Newton on g-H*log(b_outer/s), w=s^2/(2h).
        for _ in range(14):
            v = sqrt(A+b*w)
            y = log(ratio/w)
            res = u-2*w/(v+root_a)-w*y/v
            if abs(res) < mp.mpf("1e-64")*u:
                break
            w += res*v/((1-b*w/(2*v*v))*y)
        else:
            raise ArithmeticError("tangency did not converge")
        assert a <= w and 0 < 2*h*w < k*k-x*x
        core = 2*(b*(w-a)-A*mp.log1p(b*(w-a)/(A+b*a)))/(b*b)
        tail = 2*w*w*y/(v*v)
        return core+tail-(2/log(ratio/a) if a else 0)

    total = mp.zero
    for t, weight in grid:
        u = t**8
        z = stop*t**16
        total += weight*(8*u*value(u, 0)+16*z*value(1+z, z))/t
    return h*total/8


def nodes(n):
    x, w = mp.gauss_quadrature(n, "legendre")
    return [((a+1)/2, b/2) for a,b in zip(x,w)]


def main():
    coarse = nodes(76)
    fine = nodes(104)
    print("Numerical check only (not interval arithmetic)")
    print("k M Px_minus_C0 gap gap_corr_past_second scaled_Rx scaled_Rfull")
    for ks in ("1.5", "2", "3"):
        k = mp.mpf(ks)
        for m in (100, 10000, 100000000):
            M = mp.mpf(m)
            L, X, Y, gap, corr = prediction(k, M)
            scale = M**4*L**2
            x,y = [excess(k,M,full,L,fine) for full in (False, True)]
            for full,ans in enumerate((x,y)):
                small = excess(k,M,full,L,coarse)
                assert abs(ans-small)*scale < mp.mpf("1e-9")
            assert 0 < x < y
            row = (x,y-x,(y-x-gap)/corr,(x-X)*scale,(y-Y)*scale)
            print(ks, m, *(mp.nstr(v, 11) for v in row))


if __name__ == "__main__":
    main()
