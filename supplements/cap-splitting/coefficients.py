"""Reproduce (11)-(14) exactly, with U(j*Lambda) left as three symbols."""
import sympy as s

r, w, v, z, l, x, y, eta = s.symbols("r w v z ell lambda lambda_z eta")
U = s.symbols("dummy U1 U2 U3")


def integral(f, end):
    return s.integrate(s.expand(f), (v, 0, end))


def upper(f):
    """Integral over all active u; x=lambda, l=1/Lambda, du=-w*x*dx."""
    terms = s.Poly(s.expand((f*w*x).subs(eta, 1-(x+1)*w)), w, x).terms()
    ans = 0
    for (n, m), coeff in terms:
        assert n > 0
        ans += coeff*l**n*sum(
            s.binomial(m, j)*s.factorial(j)*l**(j-m)/n**(j+1)
            for j in range(m+1))
    return s.expand(ans)


def lower(f):
    """Integral over z>0; write y**(-1) as v for polynomial extraction."""
    terms = s.Poly(s.expand(f.subs({eta: -z, y: 1/v})), z, v).terms()
    ans = 0
    for (b, m), coeff in terms:
        n = b+1
        if m == 0:
            I = s.Rational(1, n)
        else:
            I = U[n]
            for j in range(2, m+1):
                I = (l**(j-1)-n*I)/(j-1)
        ans += coeff*l**n*I
    return s.expand(ans)


def equal(a, b):
    difference = s.expand(a-b)
    if difference != 0:
        raise ArithmeticError(difference)


def check(full):
    p = -eta-v if full else v
    q = eta**2+3*eta*v+3*v**2/2 if full else 3*v**2/2
    e1, e2 = -2*r*eta, -r*(1+2*r)*eta**2
    P, T = integral(p,w), integral(q,w)
    core2 = 2*v*(p**2+2*q)
    a1 = 4*integral(v*p,w)-4*w*P-2*w**2*e1
    b1 = (z**3-4*integral(v*p,z)+2*(e1+z/2)/y**2).subs(eta,-z)
    sign = 1 if full else -1
    equal(a1, (2*int(full)+4*r)*eta*w**2+sign*2*w**3/3)
    equal(b1, sign*z**3/3+(1+4*r)*z/y**2)
    a2 = integral(core2,w)+2*((P+w*e1)**2/x-2*w*T-w**2*e2)
    b2 = (-integral(core2,z)-z**4/4+2*z**3*p.subs(v,z)).subs(eta,-z)
    equal(b2, z**4/12 if full else -z**4/4)
    b2 += 2*(e2+z**2/8)/y**2-2*(e1+z/2)**2/y**3
    return upper(a1)+lower(b1), upper(a2)+lower(b2)


def main():
    F = 2*l/3+7*l**2/9-2*l**3/27-2*l*U[1]
    A = l**2/12-19*l**3/72-3*l**4/32
    B = l**3/6+l**4/8
    C = l**2*(l-2*U[2])
    G = 4*r*A-B+(1+4*r)*C
    V2 = l-3*U[3]
    V3 = (l**2-3*V2)/2
    H = ((2*r**2+r)*l**2/15-(94*r**2+107*r)*l**3/450
         +(-278*r**2+241*r)*l**4/1000
         +(6736*r**2+2808*r+125)*l**5/2500
         +l**3*((s.Rational(1,4)-2*r-4*r**2)*V2
                -2*(2*r+s.Rational(1,2))**2*V3))
    Q = l**2/48-7*l**3/288+l**4/128
    S = (-l**2/240+(240*r+137)*l**3/7200
         -(1520*r+531)*l**4/16000+(70*r+21)*l**5/1250)
    equal(upper(w**2*(2*x+1))+lower(-z**2-2/y), F)
    equal(upper(eta*w**2), A)
    equal(upper(2*w**3/3)+lower(z**3/3), B)
    equal(lower(z/y**2), C)
    x1,x2 = check(False)
    y1,y2 = check(True)
    equal(x1,G)
    equal(x2,H)
    equal((y1-x1)/8,Q)
    equal((y2-x2)/8,S)
    print("Exact symbolic identities verified: F A B C G H Q S")


if __name__ == "__main__":
    main()
