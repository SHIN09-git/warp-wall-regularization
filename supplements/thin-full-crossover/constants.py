"""Arb enclosures at 192 bits, with the two explicit tails of proof §6."""
from flint import arb,acb,ctx,fmpq
ctx.prec=192
from fractions import Fraction as Q
one=arb(1)
pi=arb.pi()
rt=arb(2).sqrt()
I=(one/4).gamma()*(3*one/2).gamma()/(4*(7*one/4).gamma())
J=rt/36*(23*I-14*pi/(3*I))
N=92
v=[Q(2,(j+1)*(j+2)) for j in range(N+1)]
d=[sum(v[j]*v[k-j] for j in range(k+1)) for k in range(N+1)]
coeff=[Q(8)]
for k in range(1,N+1):
    coeff.append(-sum(d[j]*coeff[k-j] for j in range(1,k+1)))
if coeff[:4]!=[Q(8),Q(-16,3),Q(0),Q(-16,135)]:raise ArithmeticError('series')
left=sum(coeff[k]/((k-3)*4**(k-3)) for k in range(4,N+1))
head=arb(fmpq(left.numerator,left.denominator))+arb(0,arb(144)*arb(2)**(-N))
def gap(t,analytic):
    e=(-t).exp()
    z=1-e
    L=1-(1+t)*e
    return e*(2/(L**2)-8/(z**4)+16/(3*z**3)+16/(135*z))
q=acb.integral(gap,(4*one/3).log(),60,rel_tol=arb(2)**(-90),abs_tol=arb(2)**(-90))
if not q.is_finite() or not q.imag.contains(0):
    raise ArithmeticError('integral')
g=head+q.real+arb(0,300*arb(-60).exp())
C=arb(172)/405-23*pi/180-g/2
E=one/1215+C/12
K=(4-pi)/24
def f(u):
    return one/36-u/6+rt*I*u*u.sqrt()/6-u*u/12
lo,hi=arb(3)/8,arb(7)/16
if not f(lo)>0>f(hi):
    raise ArithmeticError('bracket')
for i in range(100):
    mid=(lo+hi)/2
    if f(mid)>0:lo=mid
    elif f(mid)<0:hi=mid
    else:raise ArithmeticError("ambiguous bracket")
u=(lo+hi)/2+arb(0,(hi-lo)/2)
f1=-(1+u)/6+rt*I*u.sqrt()/4
f2=-one/6+rt*I/(8*u.sqrt())
f3=-rt*I/(16*u*u.sqrt())
a1=-K*u*u/f1
a2=(J*u*u*u.sqrt()/10-f2*a1*a1/2-2*K*u*a1)/f1
alog=2*u**3/(405*f1)
a3=-(f2*a1*a2+f3*a1**3/6+K*(2*u*a2+a1*a1)-J*u*u.sqrt()*a1/4+
     u**3*(u.log()/405-E))/f1
A=a1+u*(u-1)
B=a2+(2*u-1)*a1+u*u*(u-1)
D=a3+(2*u-1)*a2+a1*a1+(3*u*u-2*u)*a1+u**4-u**3
results=dict(I=I,J=J,g_integral=g,C=C,E=E,u=u,f_prime=f1,
         a1=a1,a2=a2,a_log=alog,a3=a3,
         correction_1=A,correction_2=B-A,correction_3=D-2*B+A)

def out(x):
    scale=10**16
    n=(x*scale).floor().unique_fmpz()
    if n is None or not (x*scale>n and x*scale<n+1):
        raise ArithmeticError("decimal enclosure")
    def fmt(n):
        a,b=divmod(abs(int(n)),scale)
        return ('-' if n<0 else '')+f"{a}.{b:016d}"
    return f"({fmt(n)}, {fmt(n+1)})"


if not alog<0:
    raise ArithmeticError("log sign")
for name,value in results.items():
    print(name,out(value))
