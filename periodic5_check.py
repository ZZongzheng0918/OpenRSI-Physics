"""Exact integer rank comparisons and a numerical check of the flux integral."""
from math import exp, sqrt, pi, log, log1p

b=log(2.0)


def check(b):
    if not b:
        raise ArithmeticError("check failed")


def binoms(m):
    x=[1]
    for i in range(1,m+1):
        x.append(x[-1]*(m-i+1)//i)
    return x


def gaussian(z,var):
    return exp(-z*z/(2*var))/sqrt(2*pi*var)


def limit(p,q,j,H,D,k,l,z,s):
    x=b*q/j
    y=x*p/q
    a=.5*exp(x)/(1+exp(x))**2
    d=.5*exp(y)/(1+exp(y))**2
    lam=x*(l*H/q-D)
    def f(v):
        u=(z-y*v)/x
        return gaussian(u,a)*gaussian(v,d)
    # Split at every jump. On each interval fix which integer is the floor.
    pts=[-5.,5.]
    mass=0.
    for r in range(-6*abs(H)-3,6*abs(H)+4):
        t=(s-r)/H
        mass+=f(t)
        if -5<t<5:
            pts.append(t)
    pts.sort()
    total=0.
    for i in range(1,len(pts)):
        left,right=pts[i-1],pts[i]
        r=(s-H*(left+right)/2)//1
        def integrand(v):
            u=(z-y*v)/x
            return (f(v)*(k*u/a+l*v/d-lam)
                    *exp(-(x/q)*(s-H*v-r))/(1-exp(-x/q))/q)
        n=1024
        step=(right-left)/n
        val=integrand(left)+integrand(right)
        for zidx in range(1,n):
            val+=(4 if zidx%2 else 2)*integrand(left+step*zidx)
        total+=val*step/3
    return total,mass


def row(L,p,q,j,H,D,k,l):
    check(q*k+p*l==j)
    n=L*L
    m=n//2
    # All energies are integer multiples of b/(jL+qD).
    X,Y,B=q*L,p*L+H,j*L+q*D
    x,y=b*X/B,b*Y/B
    meanK,meanJ=m/(1+exp(x)),m/(1+exp(y))
    K,J=round(meanK+.25*L),round(meanJ-.125*L)
    c=K*X+J*Y
    z=(x*(K-meanK)+y*(J-meanJ))/L
    s=(H*(J-meanJ)/L)%1
    logfactor=log(n/2)-b*c/B-m*(log1p(exp(-x))+log1p(exp(-y)))
    bins=binoms(m)
    partial=[]
    cur=0
    for val in bins:
        cur+=val
        partial.append(cur)
    def count(t):
        out=0
        for a,val in enumerate(bins):
            maxK=(t-a*Y)//X
            if maxK<0:break
            out+=val*partial[min(maxK,m)]
        return out
    def scaled(r):
        return 0. if r==0 else (1 if r>0 else -1)*exp(logfactor+log(abs(r)))
    shift=k*X+l*Y
    lo=2*count(c-1)
    hi=2*count(c)
    check(lo<hi<=2**n)
    # Compute strict and weak normalized flux from actual integer ranks.
    strict=scaled(lo-count(c+shift-1))
    weak=scaled(hi-count(c+shift))
    def offset(rank):
        lower,upper=-c-B,(X+Y)*m-c-B
        while lower<upper:
            mid=(lower+upper)//2
            if count(c+B+mid)>=rank:upper=mid
            else:lower=mid+1
        return lower
    low,high=offset(lo+1),offset(hi)
    check(low<=high)
    pred,mass=limit(p,q,j,H,D,k,l,z,s)
    adj,_=limit(p,q,j,H,D,k-p,l+q,z,s)
    check(abs(adj-pred+(1 if H>0 else -1)*mass)<1e-8)
    print("%5d  % .6f  % .6f  % .6f   [%d,%d]"%(n,strict,weak,pred,low,high))
    return max(abs(strict-pred),abs(weak-pred))


if __name__=="__main__":
    print("n    strict     inclusive   limit at phase    integer offsets")
    for args in [(1,2,2,1,1,1,0),(2,3,2,-1,0,0,1),(0,1,1,2,1,1,0)]:
        print("p q j H D k l",*args)
        errors=[row(L,*args) for L in (16,32,64,96)]
        check(errors[-1]<errors[0])
    print("PASS")
