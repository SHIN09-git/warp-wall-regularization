#!/usr/bin/env python3
"""Rigorous shell crossover checks; no stored samples needed."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
from flint import arb, ctx, fmpq

# Import only the untrusted initial guess from the neighboring supplement.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"exact-pointwise-caps"))
from certify import propose, S

ctx.prec = 128
ZERO = arb(0)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


def at(z, k, h):
    """Bounds on Z and A on x=z, with k and h Arb balls."""
    x = ball(z)
    a = 1-x*x if z < 1 else ZERO
    b = k*k-x*x
    if z < 1:
        loga = (b/a).log()/2
        sign = a*loga-h*x
        if sign > 0:
            A = h/loga
            return h*A,h*A,A,A
        require(sign < 0, "indeterminate switch")
    guess = propose(False,float(x),float(h),float(a),float(b))

    def value(t,side):
        require(a < t and t < b and t < 1, "bad squared radius")
        v = (1-t).sqrt()
        L = (b/t).log()/2
        require(side*(v*(h+v-x)-t*L) > 0, "unbracketed tangency")
        A = t/v
        Z = (a-t+((1-a)/(1-t)).log())/2+A*A*L
        return Z,A

    z0,a0 = value(arb(guess-4)/S,1)
    z1,a1 = value(arb(guess+4)/S,-1)
    return z0,z1,a0,a1


@lru_cache(None)
def bounds(h, n):
    """F=integral Z/8 by BV trapezoids; J=integral A/8 by monotonicity."""
    require(type(h)==F and h>0 and n>1,"bad parameters")
    H = ball(h)
    k = 1+H
    dh = (1+h)/n
    step = ball(dh)
    A0 = H/k.log()
    u0 = u1 = H*A0/2
    v0 = v1 = A0/2
    for i in range(1,n):
        z0,z1,a0,a1 = at(i*dh,k,H)
        u0 += z0
        u1 += z1
        v0 += a0
        v1 += a1
    err1 = step**2*A0
    err2 = step*A0/2
    return ((step*u0-err1)/8,(step*u1+err1)/8,
            (step*v0-err2)/8,(step*v1+err2)/8)


def q(h,n):
    lo,hi,_,_ = bounds(h,n)
    t = ball(h*(1+h)/12)
    return lo-t,hi-t


def negative():
    d = F(1,200)
    end = F(3,10)
    count = 0
    h = F(1,20)
    while h <= end:
        require(q(h,512)[1] + ball(d*d/48)<0, f"negative bound at {h}")
        h += d
        count += 1
    require(h==end+d,"negative interval coverage")
    print("Q<0 on [1/20,3/10]:",count,"convex interpolation nodes")


def increasing():
    h = F(3,10)
    count = 0
    for stop,step,n in [
        (350,1,2048), (400,2,1536), (500,4,1024),
        (700,10,512), (1000,25,512), (1500,50,256),
        (2500,100,256), (5000,250,128), (11000,500,128)
    ]:
        end,d = F(stop,1000), F(step,1000)
        while h < end:
            slope = (bounds(h,n)[0]-bounds(h-d,n)[1])/ball(d)
            require(slope > ball((1+2*(h+d))/12), f"increasing bound at {h}")
            h += d
            count += 1
        require(h==end,"monotonicity interval coverage")
    require(h==11,"last interval")
    print("Q'>0 on [3/10,11]:",count,"one-sided secant cells")


def root():
    left,right,d,n = F(308135,10**6), F(308136,10**6), F(1,25000), 65536
    require(q(left,n)[1]<0<q(right,n)[0],"root bracket")
    print("critical k: 1.308135 < k* < 1.308136")
    # The derivative at every point of [left,right] lies between these slopes.
    f0,_,j0,_ = bounds(left,n)
    g0,_,_,j1 = bounds(right,n)
    v0 = (f0-bounds(left-d,n)[1])/ball(d)-ball((1+2*right)/12)
    v1 = (bounds(right+d,n)[1]-g0)/ball(d)-ball((1+2*left)/12)
    w0 = 2*j0-ball((1+right)/6)
    w1 = 2*j1-ball((1+left)/6)
    require(w1>w0>0 and v1>v0>0,"positive derivatives")
    c0 = v0/(w1*ball(right**2))
    c1 = v1/(w0*ball(left**2))
    require(c0>ball(F(4,5)) and c1<ball(F(82,100)),"slope bounds")
    print("linear onset slope: 0.80 < c* < 0.82")


if __name__=="__main__":
    negative()
    increasing()
    root()
