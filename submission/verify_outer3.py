"""Rational certificate for outer3.md. Python 3.10+, standard library."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, comb, factorial
import json
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_stronger import S, up, exp_bounds
assert S==10**15
Q=10**11
A=2**34

V=F(2829,1000)
L=F(1414213562373,10**12)
U=L+F(1,10**12)
assert L*L<2<U*U<V*V/4
assert sum(F(64**i, factorial(i)) for i in range(100))>S*64**6
assert S%Q==0 and F(112837915,10**8)**2*F(3141592654,10**9)<4

def ceil(q):
    return up(q.numerator,q.denominator)

def exp_hi(q):
    return F(exp_bounds(q.numerator,q.denominator)[1],S)

def collect(terms):
    # Lower polynomial in each exponential. All coefficients in units 1/S.
    table={}
    for t,p,a,w in terms:
        assert 0<=t<=5 and 10<=p<=2000 and w>0
        v=w*(S//Q)
        h=table.setdefault(p,[0,0,0])
        if t<=4:
            assert a==0
            u=((2,0,0),(0,1,-2),(2,2,0),(2,2,-4),(0,0,-4))[t]
            for j in range(3):
                h[j]+=v*u[j]//2
        else:
            assert 10<=a<p
            g=table.setdefault(a,[0,0,0])
            g[1]+=v*p//a
            h[1]+=(-v*a)//p
            h[2]+=(-2*v*(p-a))//p
    return [(p,*h) for p,h in table.items()]

@lru_cache(maxsize=400000)
def exp_pair(p,n):
    return exp_bounds(p*p*n,10000*A)

def spectral(row,high):
    _,_,alpha,c,terms=row
    assert 0<=alpha<=Q//2 and c>0 and len(terms)>0
    n0=578*A*10000//(high*high)
    assert 0<n0<A
    kernels=collect(terms)
    C=c*(S//Q)
    total=sum(abs(x)+abs(y)+abs(z) for p,x,y,z in kernels)
    assert (C*S-total)*2**20>S**2
    v=10000*A
    # Absolute fourth derivative on the octave starting at b/A.
    def curvature(b):
        out=up(27*S*A**5,max(A**5,b**5))
        for p,x,y,z in kernels:
            u=b*p*p
            X,Y,Z=abs(x-4*y+12*z),abs(y-8*z),abs(z)
            if u>=64*v:
                out+=up((X+Y+Z)*A**4,S*b**4)
            else:
                m=X*v*v+Y*2*u*v+Z*4*u*u
                out+=up(p**8*m*exp_pair(p,b)[1],10**16*S*v*v)
        return out
    def values(n):
        d=A*A+n*n
        val=C-up(S*A*(Q*A+alpha*n),Q*d)
        g=-S*A*A*(alpha*(A*A-n*n)-2*Q*A*n)
        lo=g//(Q*d*d)
        hi=up(g,Q*d*d)
        for p,x,y,z in kernels:
            u=p*p*n
            if u>=64*v:
                val-=up(abs(x)+abs(y)+abs(z),S)
                err=up(p*p*(abs(y-x)+abs(2*z-y)+abs(z)),10000*S)
                lo-=err
                hi+=err
                continue
            l,h=exp_pair(p,n)
            f=x*v*v+y*u*v+z*u*u
            val+=f*(l if f>=0 else h)//(S*v*v)
            g=p*p*((y-x)*v*v+(2*z-y)*u*v-z*u*u)
            lo+=g*(l if g>=0 else h)//(10000*S*v*v)
            hi+=up(g*(h if g>=0 else l),10000*S*v*v)
        return val,lo,hi
    def verify(a,b,l,h,m):
        w=b-a
        coef=min(3*A*l[0]+min(0,w*l[1]),3*A*h[0]-max(0,w*h[2]))
        if 128*A**3*coef>=m*w**4:
            return 1
        assert min(l[0],h[0])>=0 and w>1,("scalar",high,alpha,a,l,b,h)
        mid=(a+b)//2
        z=values(mid)
        return verify(a,mid,l,z,m)+verify(mid,b,z,h,m)
    count=0
    a=n0
    l=values(a)
    while a<A*2**20:
        b=min(2*a,A*2**20)
        h=values(b)
        count+=verify(a,b,l,h,curvature(a))
        a,l=b,h
    return count

def sqrt_hi(q):
    return F(isqrt((q*S*S).__floor__())+1,S)

@lru_cache(maxsize=300000)
def tail(p,left,r):
    z=F(10*p,left)*r
    e=exp_hi(1/z**2)
    return (ceil(1129*S*e*z*(1+z*z)/(1000*(2+z*z))),
            ceil(847*S*e*z**3/1000))

@lru_cache(maxsize=300000)
def extinction(p,left,r):
    # Radius bound is rounded down, angular and moment constants outwards.
    z=F(10*p,left)*r
    rho=r-sqrt_hi(r*r-1)
    a=(F(95*left,1000*p)*rho)**2
    assert rho>0
    e=F(1,S) if a>=64 else (1+a)*exp_hi(a)
    return ceil(12*S*z*e)

def coefficients(row):
    _,_,alpha,c,terms=row
    C=F(c,Q)
    B=E=G=F(0)
    for j,p,a,w in terms:
        if j==1:
            E-=F(w*p*p,Q*20000)
        elif j!=5:
            if j!=4:
                C+=F(w,Q)
            B-=F(w*p*112837915*(1 if j in (2,4) else 2),10**10*Q)
            if j==0:
                G+=F(1387*w*p*p,10**7*Q)
    return C,B,E,G,F(alpha,Q)

def tails(terms,left,r):
    m=0
    for j,p,a,w in terms:
        if j==1:
            m+=w*(tail(2*p,left,r)[0]+tail(p,left,r)[1])
        elif j in (2,3):
            m+=2*w*tail(p if j==2 else 2*p,left,r)[0]
        elif j>=4:
            m+=2*w*extinction(p,left,r)
    return F(m,2*Q*S)

def square(poly):
    ret=[F(0)]*13
    for i,a in enumerate(poly):
        for j,b in enumerate(poly):
            ret[i+j]+=a*b
    return ret

def frequency(row,left,right,d,stage):
    C,B,E,G,alpha=coefficients(row)
    l=F(1000,left)
    R=1+(F(225,left) if stage==0 else F(1500000 if stage==1 else 2000000,left*left))
    t=R*l
    jm=U*t+V*t*t
    g=C+B*t+E*l*l-alpha*jm
    assert 0<L-2*V*t and g>0 and -B-2*G*t>0
    assert g*(-B-2*G*t)>jm*(U+2*V*t),("monotonicity",left,row[:3])
    W=square([1,-U,1,F(-45,100)] if left<25000 else
             [1,-U,1,F(-177,1000),F(-804,1000)])
    def prove(a,b):
        h=F(1000,a)
        l=F(1000,b)
        start=C+tails(row[-1],a,R)
        for v in (F(row[0],1000),F(row[1],1000)):
            J=square([0,U,v,U*d,2*d*v,0,d*d*v])
            X=B-alpha*L
            Y=G-alpha*v
            T=square([start,X,Y+E,X*d,2*d*Y,0,d*d*Y])
            gap=[x-y-z for x,y,z in zip(W,J,T)]
            # Substitute q=l+(h-l)s, 0<=s<=1.
            low=gap[0]
            for j in range(13):
                term=sum(gap[i]*comb(i,j)*l**(i-j) for i in range(j,13))*(h-l)**j
                if j==0:
                    low=term
                else:
                    low+=min(0,term)
            if low<=0:
                assert b>a+1,("frequency",a,b,row[:3],low)
                mid=(a+b)//2
                return prove(a,mid)+prove(mid,b)
        return 1
    return prove(left,right)

def check(bands,stage):
    def integers(x):
        return type(x) is int or (type(x) is list and all(map(integers,x)))
    assert integers(bands)
    k=(7500,55000,78000)[stage]
    end=(78000,78000,90000)[stage]
    for a,b,d,rows in bands:
        assert k==a<b<=end and 0<d<=2000
        if stage==0:
            for bottom,top,cap in [(7500,13000,1350),(13000,40000,1100),
                                   (40000,55000,1300),(55000,78000,1500)]:
                if a<top and b>bottom:
                    assert d<=cap
        else:
            if a<67500:
                assert d<=1125
            if b>67500:
                assert 4000000*d<=a*a
        v=-2829
        nodes=leaves=0
        for row in rows:
            assert v==row[0]<row[1]<=2829
            nodes+=spectral(row,b)
            leaves+=frequency(row,a,b,F(d,1000),stage)
            v=row[1]
        assert v==2829
        k=b
        print("PASS thousandths k",a,b,"D",d,"rows",len(rows),"scalar leaves",nodes,
              "frequency leaves",leaves,flush=True)
    assert k==end

if __name__=="__main__":
    for stage,file in enumerate(("outer3.json","outer3_high.json","outer3_join.json")):
        print("Certificate",file,flush=True)
        check(json.loads((HERE/file).read_text(encoding="ascii")),stage)
    assert 182*7500==1365*1000 and 64**2<4500 and 4500*1000==1125*4000 and 90**2>8000
    print("PASS k^2 d >= 1.365 or omega >= 4500 using the cited comparisons",flush=True)
