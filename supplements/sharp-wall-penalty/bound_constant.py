#!/usr/bin/env python3
"""Rational enclosure of the sharp coefficient. Python 3, stdlib only.

No quadrature-library values, floating-point logarithms or Bessel zeros
are used for the enclosure. See proof.md, especially section 7.
"""
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial, isqrt, lcm

S = 10**60
K = 110
DIGITS = 23


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ceildiv(a,b):
    return -((-a)//b)


def atan_reciprocal(p):
    k = 56
    v = sum(F((-1)**j,(2*j+1)*p**(2*j+1)) for j in range(k))
    return v, v+F(1,(2*k+1)*p**(2*k+1))


def pi_bounds():
    a,b = atan_reciprocal(5)
    c,d = atan_reciprocal(239)
    return 16*a-4*d, 16*b-4*c


def outward(low, high, digits=DIGITS):
    require(0 < low <= high, "endpoint order")
    t = 10**digits
    def show(n):
        return f"{n//t}.{n%t:0{digits}d}"
    return [show((t*low.numerator)//low.denominator),
            show(ceildiv(t*high.numerator,high.denominator))]


def bessel(u,v):
    """Integers L,U with L <= S*I_0(u/v) <= U, u >= 0 and v > 0."""
    a,b = u*u,4*v*v
    lo = hi = x = y = S
    for k in range(1,K+1):
        den = b*k*k
        x = (x*a)//den
        y = ceildiv(y*a,den)
        lo += x
        hi += y
    den = b*(K+1)**2
    require(a < den,"series tail ratio")
    hi += ceildiv(y*a,den-a)
    return lo,hi


def integrand(u,v):
    """Scale by S; f(0)=1/2."""
    if u==0:
        return S//2, S//2
    lo,hi = bessel(u,v)
    a,b = lo*lo,hi*hi
    return (S*v*v*(a-S*S))//(u*u*a), ceildiv(S*v*v*(b-S*S),u*u*b)


def weights(n):
    """Closed Newton-Cotes weights for the average on one cell."""
    w = []
    for i in range(n+1):
        poly = [1]
        for j in range(n+1):
            if j==i:
                continue
            new = [0]*(len(poly)+1)
            for k,c in enumerate(poly):
                new[k] -= j*c
                new[k+1] += c
            poly = new
        integral = sum(F(c*n**k,k+1) for k,c in enumerate(poly))
        w.append(integral*((-1)**(n-i))/(factorial(i)*factorial(n-i)))
    for k in range(n+1):
        require(sum(w[i]*F(i,n)**k for i in range(n+1))==F(1,k+1),
                "quadrature moments")
    return w


def integrate(n,m,T):
    # m cells per unit length; Taylor disk of radius 1/2, cell radius 1/(2m).
    w = weights(n)
    l1 = sum(map(abs,w))
    d = lcm(*(z.denominator for z in w))
    c = [int(z*d) for z in w]
    lower = upper = 0
    evaluate = lru_cache(maxsize=4)(integrand)
    for cell in range(T*m):
        for i,a in enumerate(c):
            left,right = evaluate(cell*n+i,m*n)
            lower += a*(left if a>=0 else right)
            upper += a*(right if a>=0 else left)
    err = T*(1+l1)*F(10,m**n*(m-1))
    b,_ = bessel(T,1)
    low = F(lower,S*m*d)-err+F(b*b-S*S,T*b*b)
    high = F(upper,S*m*d)+err+F(1,T)
    return low,high,{"degree":n,"cells_per_unit":m,"cutoff":T,
                    "nodes":T*m*n+1,
                    "absolute_weight_sum":outward(l1,l1,6),
                    "integral":outward(low,high,28)}


def main():
    a,b,first = integrate(24,16,40)
    c,d,second = integrate(18,32,32)
    require(max(a,c)<=min(b,d), "overlap")
    require(b-a<F(1,10**23),"first width")
    p,q = pi_bounds()
    z = isqrt(3*S*S)
    unit = 2*a/q, 2*b/p
    lo,hi = unit[0]*z/S, unit[1]*(z+1)/S
    require(hi-lo<F(1,10**23), "aspect-two width")
    return {"scale_digits":60, "bessel_terms_including_zero":K+1,
            "primary":first, "cross_check":second,
            "A_over_sqrt_k2_minus_1":outward(*unit),
            "A_at_k_2":outward(lo,hi),
            "budget_coefficient_at_k_2":outward(lo*lo/64,hi*hi/64)}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
