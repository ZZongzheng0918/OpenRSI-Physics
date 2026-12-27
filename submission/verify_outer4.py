"""Rational certificate for outer4.md. Python 3.10+, standard library."""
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
    assert -Q<=alpha<=99*Q//100 and c>0 and len(terms)>0
    n0=578*A*10000//(high*high)
    assert 0<n0<A
    kernels=collect([x for x in terms if x[0] not in (6,7)])
    real=[]
    for t,p,a,w in terms:
        if t in (6,7):
            assert 1<=p<=500 and a==0 and w>0
            real.append((p,(w if t==6 else -w)*(S//Q)))
    C=c*(S//Q)
    total=sum(abs(x)+abs(y)+abs(z) for p,x,y,z in kernels)
    assert (C*S-total)*2**20>S*(S+sum(up(abs(w)*p,100) for p,w in real))
    v=10000*A
    # Absolute fourth derivative on the octave starting at b/A.
    def curvature(b):
        out=up(34*S*A**5,max(A**5,b**5))
        for p,w in real:
            out+=up(24*abs(w)*p*100**4*A**5,(p*A+100*b)**5)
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
        for p,w in real:
            den=p*A+100*n
            val-=up(w*p*A,den)
            lo+=100*w*p*A*A//(den*den)
            hi+=up(100*w*p*A*A,den*den)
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


T=10**28
@lru_cache(maxsize=50000)
def series(x,disk):
    # Enclose sum (weights), sum n*w and sum n/(n+1)*w.
    a=b=z=Z=T
    n=N=w=W=0
    def ratio(i):
        d=i*i
        if disk:
            d*=2*i*(2*i-1)
        return x.numerator,x.denominator*d
    for i in range(1,151):
        c,d=ratio(i)
        a=a*c//d
        b=up(b*c,d)
        z+=a
        Z+=b
        n+=i*a
        N+=i*b
        w+=i*a//(i+1)
        W+=up(i*b,i+1)
        if b==1 and c*2<d:
            return z,Z+1,n,N+i+2,w,W+1
    raise ArithmeticError((x,disk))
def hi(x): return F(ceil(x*S),S)
def lo(x): return -hi(-x)

@lru_cache(maxsize=50000)
def tangent(k):
    z,Z,n,N,w,W=series(k**4/16,True)
    # Covariance j with j/(j+1) = E j - W - W E j
    small=F(w,Z); large=F(W,z)
    c0=F(n,Z)*(1-large)-large
    c1=F(N,z)*(1-small)-small
    assert c1>c0>0
    return [lo(small+c0),0,0,0,lo(-c1*k**4)]+[0]*8

@lru_cache(maxsize=50000)
def trial(k,p):
    x=F(p,400)*k**2
    z,Z,n,N,_,_=series(x,False)
    m2=F(n,Z)**2/x
    M2=F(N,z)**2/x
    h=1-F(N,z)/x
    A=M2-h
    B=1-m2-F(T,Z)**2
    assert A>0 and B>0 and h>0
    return hi(-m2),hi(k**2*(A-B)),hi(k**2*B)
    # Keep the same upper B in both entries since t^2-q^2 is nonnegative.
@lru_cache(maxsize=50000)
def upper_point(q,p):
    x=F(p,400)/q**2
    z,Z,n,N,_,_=series(x,False)
    return hi(1-F(n,Z)/x)

def coefficients(row,k,h,l):
    _,_,alpha,c,terms=row
    C=F(c,Q)
    B=E=G=F(0)
    for j,p,a,w in terms:
        if j==7:
            u=upper_point(l,p)
            v=upper_point(h,p)
            rate=(v-u)/(h*h-l*l)
            C+=F(w,Q)*hi(u-l*l*rate)
            E+=F(w,Q)*hi(rate)
        elif j==6:
            u,v,y=trial(k,p)
            C+=F(w,Q)*u
            E+=F(w,Q)*v
            G+=F(w,Q)*y
        elif j==1:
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
        elif j in (4,5):
            m+=2*w*extinction(p,left,r)
    return F(m,2*Q*S)

def square(poly):
    ret=[F(0)]*13
    for i,a in enumerate(poly):
        for j,b in enumerate(poly):
            ret[i+j]+=a*b
    return ret


def positive(gap,h,l):
    low=sum(c*l**i for i,c in enumerate(gap))
    for j in range(1,13):
        term=sum(gap[i]*comb(i,j)*l**(i-j) for i in range(j,13))*(h-l)**j
        low+=min(0,term)
    return low>0
def frequency(row,left,right,d,stage):
    R=1+min(F(1,25),F(1100000 if stage and left>=25500 else 1020000 if stage else 1365000,left*left))
    def prove(a,b):
        # Exact dyadic subcells in k scaled by 1000, including endpoints.
        h=F(1000,a)
        l=F(1000,b)
        k0=F(a+b,2000)
        C,B,E,G,alpha=coefficients(row,k0,h,l)
        assert L>V*h*R
        W=tangent(k0)
        start=C+tails(row[-1],a,R)
        def checkcell():
            for v in (F(row[0],1000),F(row[1],1000)):
                X=B-alpha*(L if alpha>=0 else U)
                Y=G-alpha*v
                for m,n in ((0,0),(0,1),(1,1)):
                    c,e=(F(1),d) if m==0 else (R,F(0))
                    g,f=(F(1),d) if n==0 else (R,F(0))
                    t=(c+g)/2
                    j=(e+f)/2
                    s=c*g
                    z=c*f+g*e
                    w=e*f
                    I=square([0,U*t,v*s,U*j,v*z,0,v*w])
                    Z=square([start,X*t,Y*s+E,X*j,Y*z,0,Y*w])
                    if not positive([x-y-z for x,y,z in zip(W,I,Z)],h,l):
                        return False
            return True
        if checkcell():
            return 1
        assert b>a+1,("frequency",a,b,row[:3])
        mid=(a+b)//2
        return prove(a,mid)+prove(mid,b)
    return prove(left,right)
def check(bands,stage=0,domain=(5090,25500,-2829,2829),key_for_pad=None):
    def integers(x):
        return type(x) is int or (type(x) is list and all(map(integers,x)))
    assert integers(bands)
    k,end,vmin,vmax=domain
    for a,b,d,rows in bands:
        assert k==a<b<=33500 and 0<=d<=1365
        v=vmin
        nodes=leaves=0
        for row in rows:
            assert v==row[0]<row[1]<=2829
            row=row[:]
            if key_for_pad in ('left','right'):
                row[3]+=up(2500*Q,a*a)
            elif key_for_pad in ('low','high','end'):
                row[3]+=up(120*Q,a*a)
            nodes+=spectral(row,b)
            leaves+=frequency(row,a,b,F(d,1000),stage)
            v=row[1]
        assert v==vmax
        k=b
        print("PASS thousandths k",a,b,"D",d,"rows",len(rows),"scalar leaves",nodes,
              "frequency leaves",leaves,flush=True)
    assert k==end
def disk_check():
    # Enclose W(5.09) by summing I_0(z) and z I_1(z), the latter with factor 2j.
    k=F(509,100)
    d0=F(28,100)
    a=b=c=d=F(0)
    t=F(1)
    for j in range(26):
        if j%2:
            b+=t
            d+=2*j*t
            t=-t
        else:
            a+=t
            c+=2*j*t
        t*=k*k/(4*(j+1)**2)
    # Tail ratios for the larger sequence are <1/2.
    e=104*abs(t)
    assert k*k/(4*26*27)<F(1,2)
    assert a*a+b*b>1
    c+=a/2-(a-b)*k*L/2
    d+=b/2-(a+b)*k*L/2
    error=(2+k)*e+(abs(a)+abs(b))*k*(U-L)/2
    assert (abs(c)+error)**2+(abs(d)+error)**2<(d0/k)**2*(a*a+b*b-2*e*(abs(a)+abs(b)))
    assert (L-2/k-d0/k**2)*d0>F(1,4)

    t=1/k
    D=F(9,10)
    # A uniform phase test. Real disk part exceeds .717.
    assert 1-U*t-2*d0*t**3>F(717,1000)
    assert U*D*t<F(7,10)
    assert (F(38,100)+2*d0*t)*t*t < F(237,10000)
    assert (F(30,100)+(U*D+2*d0)*t-F(14,10)*D*t*t)*t*t<F(237,10000)
    assert L*D+2*d0>F(28,10)*D*t
    assert F(717,1000)**2-2*U*t*F(237,10000)>F(7,10)**2
    assert F(237,10000)/F(7,10)<F(34,1000)
    print("PASS Riccati barrier and conditional phase difference < 0.034")

DOMAINS={"end":(25500,33500,-2829,2829),"left":(5090,25500,-2829,-1380),"right":(5090,25500,-700,2829),
         "low":(5090,12000,-1380,-700),"high":(12000,25500,-1380,-700)}
CAPS=[(5090,900),(5140,870),(5300,840),(5400,810),(5500,780),(5650,750),(5850,720),
      (5925,690),(6050,660),(6600,680),(9400,710),(10000,680),(12000,570),(16000,510),
      (21000,465),(25500,575),(33500,0)]
def run(key):
    file="outer4"+("_"+key if key else "")+".json"
    data=json.loads((HERE/file).read_text(encoding="ascii"))
    print("Certificate",file,flush=True)
    if key:
        for a,b,d,rows in data:
            if key in ("left","right"):
                assert d==0
            else:
                for (l,z),(h,_) in zip(CAPS,CAPS[1:]):
                    if a<h and b>l:
                        assert d<=z
        check(data,1,DOMAINS[key],key)
    else:
        assert all(d<=1020 for a,b,d,rows in data)
        check(data)
if __name__=="__main__":
    disk_check()
    for key in (sys.argv[1:] or ["",*DOMAINS]):
        run(key)
    assert 509**2 < 26*10000 and 22**2>465 and 255**2>57500 and 335**2>110000
    if not sys.argv[1:]:
        print("PASS listed frequency-perimeter and conditional phase tests")
