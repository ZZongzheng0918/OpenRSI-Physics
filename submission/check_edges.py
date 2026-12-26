"""Rigorous finite-width test using the bounds in section 10.
Python 3.10+, standard library only. No floating-point sign decisions.
"""
from fractions import Fraction as F
from math import isqrt


def atan_bounds(q):
    # Alternating series for arctan(1/q). Even number of terms is a lower bound.
    lo=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(24))
    return lo, lo+F(1,49*q**49)


def pi_interval():
    # Machin's formula.
    x,y=atan_bounds(5)
    u,v=atan_bounds(239)
    h=10**20
    lo=F(314159265358979323846,h)
    hi=lo+F(1,h)
    assert lo < 16*x-4*v < 16*y-4*u < hi
    return lo,hi


def floor_scaled(x,scale):
    return x.numerator*scale//x.denominator


def sums(a,gamma,eta,d,nterms):
    assert a>0 and gamma>0 and eta>0 and d>=1
    lo_pi,hi_pi=pi_interval()
    lo_z=(lo_pi/(2*a))**2
    hi_z=(hi_pi/(2*a))**2
    # Rounding every summand prevents denominator growth.
    scale=10**22
    low=[0,0,0]
    high=[0,0,0]
    def U(z):
        return 2+gamma/(2+d*z)+eta/z
    for n in range(nterms):
        j=(2*n+1)**2
        x,y=j*lo_z,j*hi_z   # z=k^2
        l,u=U(y),U(x)       # U decreases
        p=1/(y+u)
        q=1/(x+l)
        for i,(v,w) in enumerate(((l*p,u*q),(p,q),(p/y,q/x))):
            low[i]+=floor_scaled(v,scale)
            high[i]+=floor_scaled(w,scale)+1

    # For T=sum_{n>=N} 1/k_n^2 use the integral test and the first term.
    N=nterms
    zmin=lo_z*(2*N+1)**2
    Tlo=(a/hi_pi)**2/F(2*N+1,2)
    Thi=(a/lo_pi)**2/F(2*N+1,2)+1/zmin
    # U<=umax, and 1/(k^2+U) >= (1/k^2)/(1+umax/zmin).
    umax=U(zmin)
    Plow=Tlo/(1+umax/zmin)
    for i,(v,w) in enumerate(((2*Plow,umax*Thi),(Plow,Thi),(0,Thi/zmin))):
        low[i]+=floor_scaled(F(v),scale)
        high[i]+=floor_scaled(w,scale)+1
    return [(2*F(l,scale)/a,2*F(h,scale)/a) for l,h in zip(low,high)]


def score(a,gamma,eta,nu,d,nterms):
    (r,R),(p,P),(q,Q)=sums(a,gamma,eta,d,nterms)
    assert 0<r<R and 0<p<P and 0<q<Q
    # S = nu*(P/R + sqrt((Q_0+P^2/R)/R)).
    scale=10**16
    def sq_down(x):
        return F(isqrt(floor_scaled(x,scale**2)),scale)
    l=nu*(p/R+sq_down((q+p*p/R)/R))
    h=nu*(P/r+sq_down((Q+P*P/r)/r)+F(1,scale))
    # Report an outward-rounded enclosure of S in millionths.
    return floor_scaled(l,10**6),floor_scaled(h,10**6)+1


def certify(N):
    gamma,eta,nu=F(1,10),F(1,50),F(1,2)
    for a,d in [(F(8183,1000),F(3,2)),(F(8207,1000),F(1))]:
        lo,hi=score(a,gamma,eta,nu,d,N)
        if d==1:
            assert lo>10**6
            result="guided"
        else:
            assert hi<10**6
            result="absent"
        print(f"PASS N={N} a={a} d={d} comparison S*10^6 in [{lo},{hi}], {result}")
    print("PASS p=10 nu=1/2 eta=1/50: 8.183 < onset half-width < 8.207")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    certify(4096)
