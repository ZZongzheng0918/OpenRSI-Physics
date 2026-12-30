"""Finite exact checks for PC-91374. Requires Python 3.10+, no other packages."""
from fractions import Fraction as F
from itertools import product
from math import prod
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def powers(t,d):
    # At every step up to the first crossing, the sign of the real part
    # keeps d*arctan(t) in the required component.
    a,b=1,0
    for _ in range(d):
        a,b=t.denominator*a-t.numerator*b,t.numerator*a+t.denominator*b
        if a<=0: return None
    return a,b

def side(t,d):
    # sign of cos(d u)^2 - d sin(u)^2
    x=powers(t,d)
    if x is None:return -1
    a,b=x
    return a*a*(t.denominator**2+t.numerator**2)-d*t.numerator**2*(a*a+b*b)

def bracket(d):
    l,r=F(0),F(2,d)
    assert side(l,d)>0 and side(r,d)<0
    for _ in range(92):
        m=(l+r)/2
        if side(m,d)>0:l=m
        else:r=m
    assert side(l,d)>0 and side(r,d)<=0 and l>0
    a,b=powers(l,d); c,e=powers(r,d)
    assert a>0 and c>0 and 0<F(b,a)<F(e,c)
    lo=2/(1/l+F(e,c)); hi=2/(1/r+F(b,a))
    assert 0<lo<hi<=1+F(1,10**24) and hi-lo<F(1,10**24)
    return lo,hi

for d in (1,2,3,4,5,10,15,30,64):
    lo,hi=bracket(d)
    if d==1: assert lo<1<hi
    if d==2:
        # 4/phi^5 with phi^5=(11+5 sqrt(5))/2
        assert (8/lo**2-11)**2>125>(8/hi**2-11)**2>0
        assert 8/hi**2>11
    if d==3: assert lo>F("0.45019") and hi<F("0.45020")
    u=10**18
    print("d",d,"kappa * 10^18 enclosed by",lo*u//1,-((-hi*u)//1))

def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c

def power(x,n):
    a=(1,0)
    for j in range(n):a=mul(a,x)
    return a

def norm(x):
    return x[0]**2+x[1]**2

def determinant(v,w):
    return v[0]*w[1]-v[1]*w[0]

def cauchy(d,t):
    # Generic u with tan u=t. Check the product of the Cayley ratios
    # at height one, equaling exp(i pi d). The proof fixes the branch.
    a,b=powers(t,d)
    B=[F(b,a)]+[1/t]*d
    c=(1,0)
    for q in B:
        z=((1-q*q)/(1+q*q),2*q/(1+q*q))
        assert norm(z)==1 and z[1]>0
        c=mul(c,z)
    assert c==((-1)**d,0)
    s=sum(2*q/(1+q*q) for q in B)
    rates=[2*q/(s*(1+q*q)) for q in B]
    assert sum(rates)==1 and min(rates)>0
    assert all(4*q/(s*(1+q*q)**2)>0 for q in B)
    assert abs(sum(rates[:-1])-1)>0
    # Stationary phase sign. At shifted height I'(0) is imaginary.
    for q,rho in zip(B,rates):
        assert 2*q/(s*(1+q*q))-rho==0

for d in range(1,17):
    for t in [F(1,d),F(1,3*d),F(1,10*d),F(1,2*d)]:
        cauchy(d,t)
print("PASS 64 rational Cayley products and saddle weights")

tests=0
for n,d,q in product(range(1,5),range(1,4),range(1,6)):
    N=q*(n+d)
    used=set()
    for v in product(range(n+1),repeat=d):
        if sum(v)>n:continue
        for r in product(range(q),repeat=d):
            w=tuple(q*a+b for a,b in zip(v,r))
            assert sum(w)<=N and w not in used
            assert tuple(divmod(j,q) for j in w)==tuple(zip(v,r))
            used.add(w)
            tests+=1
print("PASS",tests,"distinct parallel occupancy encodings")

# Exact signed coefficients with square magnitudes and Pythagorean phases.
num=0
for d in range(1,5):
    N=6
    items=[k for k in product(range(N+1),repeat=d) if sum(k)<=N]
    phases=[(F(1-t*t,1+t*t),F(2*t,1+t*t)) for t in range(1,d+1)]
    W=a=b=c=e=0
    for j,k in enumerate(items):
        r=(j%11)+1
        s=(-1)**(j//3)
        W+=r*r
        phase=(1,0)
        for angle,ex in zip(phases,k):phase=mul(phase,power(angle,ex))
        assert norm(phase)==1
        a+=s*r*r*phase[0]; b+=s*r*r*phase[1]
        u,v=mul((s*r,0),mul(phase,(r,0)))
        c+=u;e+=v
        num+=1
    assert (a,b)==(c,e) and norm((a,b))<=W**2
print("PASS",num,"signed occupation amplitudes")
