"""Exact Dicke swap integrals and full detector likelihood at finite N."""
import sys
from pathlib import Path
from functools import lru_cache
sys.path.insert(0, str(Path(__file__).resolve().parent))
from readout import R, Q, factorial, comb, detector, sincos, dot, close, fisher

def purities(n):
    # State holds the counts still to occur in the four groups of time labels.
    def rate(k):
        return k*(n+1-k)
    @lru_cache(None)
    def tail(A,B,C,D):
        if not A+B+C+D:
            return Q(1)
        denom=rate(A+C)+rate(A+D)+rate(B+C)+rate(B+D)
        total=Q(0)
        counts=(A,B,C,D)
        for i,r in enumerate(counts):
            if r:
                smaller=counts[:i]+(r-1,)+counts[i+1:]
                total+=r*tail(*smaller)
        return 2*total/denom
    P=[factorial(n)**2*tail(n-j,n-j,j,j) for j in range(n+1)]
    assert P[0]==P[-1]==1 and P==P[::-1] and all(0<x<=1 for x in P)
    assert P[1]>=Q(n+1,27*n)
    if n==2:
        assert P[1]==Q(11,12)
    return P

def dec(q):
    return R(q.numerator)/q.denominator

def distribution(n,P):
    s,c=sincos(R(1)/(2*n))
    h=s*s/4
    dh=s*c/2
    p=[R(0)]*(2*n+1)
    dp=p.copy()
    f=R(0)
    for j in range(n+1):
        B=sum(P[l]*comb(n,l)**2*comb(n-l,j-l) for l in range(j+1))
        if j==1: assert B==n+n*n*P[1]
        a=dec(B)*h**j
        da=a*j*dh/h
        f+=a*(-4)**j
        for k in range(2*j+1):
            g=(-1)**k*comb(2*j,k)
            p[n-j+k]+=g*a
            dp[n-j+k]+=g*da
    close(sum(p),R(1),"Dicke input probability")
    close(sum(dp),R(0),"Dicke slope")
    close(sum(p[j]*(-1)**(j+n) for j in range(2*n+1)),f,"parity")
    assert min(p)>0
    return p,dp

def main():
    if not __debug__: raise SystemExit("Run without -O")
    print("Dicke pulses, theta=1/N, eta=1-1/(4N), d=1/(20M)")
    print("N M tau QFI full-FI fraction")
    for n in (1,2,3,4,5,6,8):
        N=2*n
        P=purities(n)
        p,dp=distribution(n,P)
        law,weights,bound=detector(N)
        obs=[dot(row,p) for row in zip(*law)]
        slopes=[dot(row,dp) for row in zip(*law)]
        close(sum(obs),R(1),"probability")
        close(sum(slopes),R(0),"slope")
        close(dot(slopes,weights),sum(x*(-1)**j for j,x in enumerate(dp)),"detector slope")
        info=fisher(obs,slopes)
        qfi=N+2*n*n*dec(P[1])
        deriv=abs(dot(slopes,weights))
        assert deriv>=R(7)/11*qfi/N
        assert info>=deriv**2/bound**2 and info<=qfi
        print(N,len(weights)-1,*(format(x,".9f") for x in (dec(P[1]),qfi,info,info/qfi)))
    print("Finite array: 64 bins, eta=3/4, d=1/20000")
    for n in (2,4,6,8):
        N=2*n
        P=purities(n)
        p,dp=distribution(n,P)
        law,weights,bound=detector(N,(64,20000,3,4))
        obs=[dot(row,p) for row in zip(*law)]
        slopes=[dot(row,dp) for row in zip(*law)]
        info=fisher(obs,slopes)
        close(sum(obs),R(1),"prototype probability")
        close(sum(slopes),R(0),"prototype slope")
        qfi=N+2*n*n*dec(P[1])
        assert info<qfi
        print(N,*(format(x,".9f") for x in (qfi,info,info/qfi)))
    print("PASS: exact swap moments, number distribution and full likelihood.")

if __name__=="__main__":
    main()
