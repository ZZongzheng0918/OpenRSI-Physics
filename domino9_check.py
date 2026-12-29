"""Integer Bernstein certificates for domino9.md. Python 3.9+, no dependencies."""
from math import comb, factorial
from fractions import Fraction as R

def need(c):
    if not c:
        raise ArithmeticError("certificate failed")

class Poly:
    def __init__(self,n):
        self.c=n if isinstance(n,dict) else {(0,0):n}
    def __add__(self,b):
        d=self.c.copy()
        for e,k in aspoly(b).c.items():d[e]=d.get(e,0)+k
        return Poly({e:k for e,k in d.items() if k})
    __radd__=__add__
    def __neg__(self):
        return Poly({e:-k for e,k in self.c.items()})
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        d={}
        for (i,j),k in self.c.items():
            for (u,v),h in aspoly(b).c.items():
                e=(i+u,j+v)
                d[e]=d.get(e,0)+k*h
        return Poly({e:k for e,k in d.items() if k})
    __rmul__=__mul__
    def __pow__(self,n):
        r=Poly(1)
        for _ in range(n):r=r*self
        return r
def aspoly(v):
    return v if isinstance(v,Poly) else Poly(v)
def bernstein(p):
    m=max(i for i,j in p.c)
    n=max(j for i,j in p.c)
    d=[[0]*(n+1) for _ in range(m+1)]
    f=factorial(m)*factorial(n)
    for (i,j),a in p.c.items():d[i][j]=a*(f//(comb(m,i)*comb(n,j)))
    # Transform each dimension by the binomial transform.
    for h in range(2):
        d=list(zip(*d))
        d=[[sum(comb(k,i)*a[i] for i in range(k+1)) for k in range(len(a))] for a in d]
    return d
def split(d):
    # The subpatches are scaled by 2^degree.
    n=len(d[0])-1
    L,R=[],[]
    for row in d:
        u=[row[0]<<n];v=[row[-1]<<n]
        for j in range(n-1,-1,-1):
            row=[a+b for a,b in zip(row,row[1:])]
            u.append(row[0]<<j);v.append(row[-1]<<j)
        L.append(u);R.append(v[::-1])
    return list(zip(*L)),list(zip(*R))
def verify(p):
    d=bernstein(p)
    stack=[(0,d)]
    depth=leaves=0
    while stack:
        k,b=stack.pop()
        if min(map(min,b))>0:
            depth=max(k,depth)
            leaves+=1
        else:
            need(k<32 and min(b[0][0],b[-1][0],b[0][-1],b[-1][-1])>0)
            stack.extend((k+1,v) for v in split(b))
    return f"degree ({len(d)-1},{len(d[0])-1}), leaves {leaves}, depth {depth}"

def run(Q,c,d,threshold,penalty,linear=0):
    n=len(c)-1
    need(len(c)==len(d))
    K=Q*2**n
    u,t=Poly({(1,0):1}),Poly({(0,1):1})
    w=1-t
    a=(1-u)*w
    m=1-u**2*t**2
    low=(1+u+(1-u)*(2*t+u*t**2),6*t**2-3*u**2*t**4+4*t*(m*w+u*w**2)+m*w**2+2*u*w**3)
    high=(3-3*a+a**2-u**2,6-8*a+3*a**2-3*u**2)
    for name,(j,b) in (("low",low),("high",high)):
        X=3*u*(3-j)-2
        power=[X**i*2**(n-i) for i in range(n+1)]
        H=sum(C*T for C,T in zip(c,power))
        F=sum(C*T for C,T in zip(d,power))
        Hp=sum(3*i*c[i]*power[i-1] for i in range(1,n+1))
        B=2*H*b-j*u*Hp*(b-3)
        Z=6*2**n*u*threshold+3*(1-u)*j*H+2*u*F*(b-3)
        Z+=3*2**n*u*(3*u-2)*linear
        if penalty:
            # cost correction averaged in z is penalty/Q times L^2 (L-1)^2.
            Z+=3*2**(n-1)*u*(3*u-2)**2*penalty
        print("PASS",name,"effective weight",verify(B))
        print("PASS",name,"cost threshold",verify(18*K*K*j*B-Z**3))
    print("PASS",threshold,linear,penalty,"units",Q)

def barrier():
    # Exact bisection brackets for the equal-A witnesses.
    A=R('0.3301')
    L1,L2=R('0.8132'),R('1.239')
    J1,J2=L1-A,L2-A
    u=2*L1/3
    t=R('0.24580063')
    h=R(1,10**8)
    def small(t):
        return (1+u+(1-u)*(2*t+u*t*t))*L1/3
    need(small(t)<J1<small(t+h))
    # Positive factors form lower and upper bounds even without monotonicity.
    def sb(x,y):
        w=1-y
        m=1-u*u*y*y
        return (6*x*x-3*u*u*y**4+4*x*(m*w+u*w*w)+m*w*w+2*u*w**3)*L1**2/3
    b1lo,b1hi=sb(t,t+h),sb(t+h,t)
    u=2*L2/3
    t=R('0.77287466')
    def big(t):
        a=(1-u)*(1-t)
        return (3-3*a+a*a-u*u)*L2/3
    def bb(t):
        a=(1-u)*(1-t)
        return (6-8*a+3*a*a-3*u*u)*L2**2/3
    need(big(t)<J2<big(t+h))
    b2lo,b2hi=bb(t),bb(t+h)
    rlo,rhi=b2lo-L2**2,b2hi-L2**2
    slo,shi=L1**2-b1hi,L1**2-b1lo
    need(0<rlo<rhi and 0<slo<shi and 0<b1lo and 0<b2lo)
    Ylo=(rlo*(3-2*L1)*J1+slo*(3-2*L2)*J2)/(rhi*b1hi/J1+shi*b2hi/J2)
    upper=(rhi*J1+shi*J2)**2/(Ylo*(rlo*L1**2+slo*L2**2)**2)
    need(upper<R('0.9954')**2)
    print("PASS relaxed two-state upper obstruction below 0.9954")

if __name__=="__main__":
    run(10**6,[987472,36570,-220,29950],[447157,74487,-58144,109909],995300,0)
    run(10**6,[992917,118729,38411,-3603],[362752,-49887,31509,32186],982200,150000)
    run(10**6,[859341,40021,-26609,246289],[459225,216814,-1113073,545220],992500,0,-150000)
    run(10**6,[1154502,176317,-23451,11925],[306430,109360,-3217,82065],984880,0,175000)
    barrier()
