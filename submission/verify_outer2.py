"""Integer and rational checks for outer2.md. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_stronger import S, exp_bounds, up

L=F(1414213562373,10**12)
U=L+F(1,10**12)
pi0=F(31415926535,10**10)
pi1=pi0+F(1,10**10)
assert L*L<2<U*U and S==10**15

def atan_partial(n,m):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(m))

assert pi0<16*atan_partial(5,10)-4*atan_partial(239,5)
assert pi1>16*atan_partial(5,11)-4*atan_partial(239,4)

def ceil(q):
    return up(q.numerator,q.denominator)

def sqrt_hi(q):
    return F(1+isqrt(q.numerator*S*S//q.denominator),S)

def exp_hi(q):
    return F(exp_bounds(q.numerator,q.denominator)[1],S)

def cos_interval(x):
    # Terms through degree 68, directed integer bounds in units 1/S.
    assert 0<x<11 and 11**69*S<factorial(69)
    a=x.numerator**2
    b=x.denominator**2
    p=q=l=h=S
    for j in range(2,69,2):
        d=b*j*(j-1)
        p,q=p*a//d,up(q*a,d)
        if j%4:
            l,h=l-q,h-p
        else:
            l,h=l+p,h+q
    return l-1,h+1

N=320     # time cells per unit
M=80      # hyperbolic parameter cells per unit
T=10
V=9

def signals(beta):
    # 0 <= phi/2 <= beta.
    plus=[]
    minus=[]
    err=ceil((F(1,2*N)+beta/2+(pi1-pi0)/8)*S)
    for i in range(T*N):
        l,h=cos_interval(F(2*i+1,2*N)+pi0/8+beta/2)
        e=exp_bounds(i,N)[1]
        plus.append(up(e*max(0,h+err),S))
        minus.append(up(e*max(0,err-l),S))
    return plus,minus

def integrate(signal,weights,q):
    # Weighted correlation of cells with positive lag and the same cell.
    z=w=a=b=c=0
    for g,p in zip(reversed(signal),reversed(weights)):
        t=g*p
        a+=t*g
        b+=t*z
        c+=t*w
        w,z=up((w+z)*q,S),g+up(z*q,S)
    return a,b,c

def moments(betas):
    vals=[signals(x) for x in betas]
    total0=[0]*len(vals)
    total1=[0]*len(vals)
    h=F(1,N)
    for i in range(V*M):
        lo,hi=exp_bounds(i,M)
        c=(F(lo,S)+F(S,hi))/2
        lo,hi=exp_bounds(i+1,M)
        C=(F(hi,S)+F(S,lo))/2
        a=L*c
        b=2*U*C*h
        ql,qh=exp_bounds(a.numerator,a.denominator*N)
        p=exp_bounds(b.numerator,b.denominator)[0]
        q0=F(ql,S)
        q1=F(qh,S)
        A=(1-q0)/a
        B=(1-(1+a*h)*q0)/a**2
        E=h/a-(1-q1)/a**2
        D=h/a**2-(2-(2+a*h)*q1)/a**3
        assert min(A,B,E,D)>0
        weights=[]
        r=S
        for _ in range(T*N):
            r=r*p//S
            weights.append(S-r)
        for j,pair in enumerate(vals):
            f=g=m=0
            for sig in pair:
                x,y,z=integrate(sig,weights,qh)
                f+=x
                g+=y
                m+=z
            val=E*f+A*A*g
            lag=D*f+2*A*B*g+h*A*A*m
            total0[j]+=ceil(val/S**2)
            total1[j]+=ceil((U*lag+val/c)/S**2)
    out=[]
    for beta,w0,w1 in zip(betas,total0,total1):
        j0=F(2*w0,M*S)+U*pi1*exp_hi(F(T))+U*exp_hi(F(V))
        j1=F(2*w1,M*S)+4*U*exp_hi(F(T))+2*U*exp_hi(F(2*V))
        x,y=ceil(j0*10**6),ceil(j1*10**6)
        print("PASS phase half-angle <=",beta,"moments in millionths <=",x,y,flush=True)
        out.append((F(x,10**6),F(y,10**6)))
    return out

def disk():
    # W plus 1/(8z), with comparison starting at 14.
    w=F(225,1000)
    assert F(22,100)*(L-F(3,14)-w/14**2)>(2+w/14)/8
    assert L-F(1,14)-w/14**2>F(133,100)
    assert F(35,1400)*25**2*exp_hi(F(133*11,100))<F(5,1000)
    assert U/(1-U/25)<2 and 1/(4*L)<F(177,1000)
    print("PASS disk bound for k >= 25",flush=True)

# K in whole units, H and b in units 1/10000, successive thresholds for k^2*d in units 1/1000.
cases=[
    (25,2900,3500,[5625]),
    (30,2650,3200,[4400,4000]),
    (40,2250,2600,[3200,2800]),
    (48,2000,2400,[2750,2400]),
    (64,1600,1900,[2300,2020,2000]),
    (96,1200,1350,[1920,1750]),
    (128,950,1100,[1660,1510]),
    (200,650,750,[1520,1400]),
    (400,370,410,[1370,1300]),
    (800,200,220,[1300,1250]),
    (4000,50,55,[1220,1200]),
    (18000,15,20,[1000]),
]

def compare(k,h,b,d,goal,beta,j0,j1,n=1):
    r=1+d
    delta=(2+d)*d
    e=delta/(1-2*r*h+h*h)
    R=1-h-sqrt_hi(3*delta/2)
    R-=sqrt_hi(delta*sum((F(2*j**4,j*j-1) for j in range(2,n+1)),F(0))) if n>1 else 0
    assert 0<h<1/(2*r) and 0<b<R and k*b>2 and k*h>2
    assert 2*U*pi1/(2*(1-1/L))<16
    f=U*r/k+2*U*(r/k)**2
    assert 0<f<1 and f/(1-f)<2*beta<=F(7,100)
    assert exp_hi(pi0-2*beta)<F(5,100)
    ang=sqrt_hi(1/(1-(b/(2*R))**2))/(pi0*R)
    a=F((n+1)**2,(n+1)**2-1)*delta
    a+=sum(2*j*j for j in range(1,n+1))*(h*e)**2
    width=2*sqrt_hi(a/d)/(pi0*R)
    A=4*U*j0*width
    B=(F(107,100)*delta+e/20+4*U*j0*(e+e*e))/d
    C=4*U*j1*ang+F(177,1000)*(1+F(2,k))+F(45,100*k)
    C+=k*(18*r*k+U+e)*exp_hi(L*k*h)
    C+=4*U*k*(1+e)**2*sqrt_hi(pi1/(2*k*b))*exp_hi(k*b)
    test=(L-B/k)*goal-C
    assert test>0 and test**2>A*A*goal,("gap",k,goal)

def main():
    disk()
    betas=[F(33,1000),F(6,1000),F(1,2000)]
    certified=moments(betas)
    limits=[(203,139),(197,134),(194,132)]
    for (x,y),(u,v) in zip(certified,limits):
        assert 1000*x<=u and 1000*y<=v
    assert cases[0][0]*225==cases[0][3][-1]
    for k,h,b,goals in cases:
        i=0 if k<128 else 1 if k<4000 else 2
        x,y=limits[i]
        d=F(225,1000*k)
        modes=1
        if k==18000:
            assert (4000,50,55,[1220,1200]) in cases
            d=F(1200,1000*k**2)
            modes=10
        for n in goals:
            target=F(n,1000)
            compare(k,F(h,10000),F(b,10000),d,target,betas[i],F(x,1000),F(y,1000),modes)
            d=min(d,target/k**2)
        print("PASS k >=",k,"successive k^2*d bounds in thousandths",*goals,flush=True)
    assert 500000000>=18000**2 and 500000000*F(2,10**9)==1
    print("PASS universal threshold omega >= 500000000",flush=True)

if __name__=="__main__":
    main()
