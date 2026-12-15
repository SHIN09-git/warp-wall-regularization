#!/usr/bin/env python3
"""Finite-cap certificates. Requires python-flint 0.9.0; see proof.md.

The only floats are guesses for squared contact radii. Their brackets,
contact signs, endpoint formulas, sums and final strict comparisons
are all checked with Arb. No PDE mesh, SciPy or stored root files.
"""
from fractions import Fraction as F
import math

from flint import arb, ctx, fmpq

ctx.prec = 128
S = 2**44


def require(ok, msg="certification failed"):
    if not ok:
        raise ArithmeticError(msg)


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


def propose(full, x, h, a, b):
    # a and b are SQUARED radii. The result is untrusted.
    left, right = a, b if full else min(b, 1.0)
    xx = x*x
    for _ in range(53):
        t = (left+right)/2
        v = math.sqrt(xx+t if full else 1-t)
        g = v*((h+1-v) if full else (h+v-x))-0.5*t*math.log(b/t)
        if g > 0:
            left = t
        else:
            right = t
    return round((left+right)*S/2)


def values(j, z, m, k):
    # Returns lower and upper bounds for the slice energy, without 1/8.
    if j == 'free' and z >= 1 or j != 'free' and z >= 1+1/m:
        return arb(0), arb(0)
    x, M, K = ball(z), ball(m), ball(k)
    X = x*x
    a, b = (1-X if z < 1 else arb(0)), K*K-X
    if z < 1:
        L = (b/a).log()/2
        if j == 'free':
            return 1/L, 1/L
        test = M*a*L-(1 if j == 'full' else x)
        if test > 0:
            return 1/L, 1/L
        require(test < 0, "unresolved contact condition")
    full = j == 'full'
    require(not full or m*(k-1) > 1)
    n = propose(full, float(x), 1/float(M), float(a), float(b))

    def bound(t, side):
        require(a < t and t < b and (full or t < 1))
        V = X+t if full else 1-t
        v, logq = V.sqrt(), (b/t).log()
        g = v*((1/M+1-v) if full else (1/M+v-x))-t*logq/2
        require(side*g > 0, "unverified contact bracket")
        core = (t-a-X*(V/(X+a)).log() if full
                else a-t+((1-a)/V).log())
        # This expression increases with t on [a,b].
        return M*M*(core+t*t*logq/V)/2

    return bound(arb(n-4)/S, 1), bound(arb(n+4)/S, -1)


def enclose(j, m, k, start, stop, N):
    # Decreasing slice energy: right sum <= integral <= left sum.
    require(j in ('free', 'full', 'axial') and 0 <= start < stop)
    require(m*(k-1) >= 1 and N > 0)
    dt = (stop-start)/N
    require(isinstance(dt, F))
    lo, hi = arb(0), arb(0)
    for i in range(N+1):
        u, v = values(j, start+i*dt, m, k)
        if i:
            lo += u
        if i < N:
            hi += v
    return lo*ball(dt)/8, hi*ball(dt)/8


def trial(j, m, k, sign, N=32768):
    target = ball(k/(12*(k-1)))
    lo, hi = enclose(j, m, k, F(0), 1+1/m, N)
    require((lo > target) if sign == '>' else (hi < target))
    print(f"k={k}, {j}, M={m}, N={N}: P {sign} T_rad")


def main():
    two, m = F(2), F(100)
    trial('axial', F(1178,1000), two, '>')
    trial('axial', F(1179,1000), two, '<')
    trial('full',  F(1339,1000), two, '>')
    trial('full',  F(1340,1000), two, '<')
    trial('axial', F(10), F(11,10), '<', 4096)
    x0 = F(99,100)
    a = 1-ball(x0)**2
    require(100*a*((a+3)/a).log()/2 > 1)
    c0lo, c0hi = enclose('free',m,two,F(0),F(1),16384)
    require(c0hi < ball(F(14391,100000)))
    f0, f1 = enclose('free',m,two,x0,F(1),8192)
    p0, p1 = enclose('full',m,two,x0,1+1/m,16384)
    require(p0-f1 > ball(F(938,10**7)) and p1-f0 < ball(F(941,10**7)))
    require((p1-f0) < ball(F(42,10000))*(ball(F(1,6))-c0hi))
    print("k=2, N=16384: C0 < 0.14391")
    print("k=2, full, M=100, N=8192+16384: 0.0000938 < P-C0 < 0.0000941")
    print("k=2, both caps, M=100: retained fraction > 99.58%")


if __name__ == '__main__':
    main()
