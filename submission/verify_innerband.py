"""Rational certificate for innerband.md. Python 3.10+, standard library."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, factorial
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
d0=F(225,1000)
R=F(103,100)
V=F(2829,1000)
L=F(1414213562373,10**12)
U=L+F(1,10**12)
assert L*L<2<U*U<V*V/4
pi=F(31416,10000)    # upper bound

def disk_check():
    # Enclose W(7.5) by summing I_0(z) and z I_1(z), the latter with factor 2j.
    k=F(15,2)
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
    assert (abs(c)+error)**2+(abs(d)+error)**2<(F(225,1000)/k)**2*(a*a+b*b-2*e*(abs(a)+abs(b)))
    assert (L-2/k-d0/k**2)*d0>F(1,4)
    print("PASS Riccati barrier for k >= 7.5",flush=True)

def exphi(t):
    return F(exp_bounds(t.numerator,t.denominator)[1],S)

def geometry():
    k=165
    r=1+F(64,10000)
    f=U*r/k+2*U*(r/k)**2
    assert f/(1-f)<F(2,100)
    assert (1-F(2,100)-F(2,100)**2/2)/U>F(692,1000)
    assert (1+F(2,100))/L<F(724,1000)
    # Lower bound on the subtracted reflection integral.
    lower=0
    for j in range(1,41):
        ell=F(j,10)
        ch=(1/sum(ell**i/factorial(i) for i in range(17))+
            1/F(exp_bounds(j,10)[0],S))/2
        # cosh(ell) < c. Round upward to shorten the fractions.
        c=F(up(ch.numerator*10**8,ch.denominator),10**8)
        a=2+2*U*c
        lower+=(1/(2*a)+(692*a-1448)/(2000*(a*a+4)))/(10*c)
    assert 1-8*lower/pi<F(61,100)
    print("PASS reflection integral",flush=True)
    # k>=165, d<=d_max, k^2*d>=D.  Check the three residual coefficients.
    for n,P,C,D in [(155,F(11,10),F(521,100),38),(640,F(18,10),F(6),50)]:
        d=F(n,100000)
        r=1+d
        delta=d*(2+d)
        eps=delta/(1-r/8)
        xi=F(isqrt((3*delta*10**12/2).__floor__())+1,10**6)
        assert xi*xi>3*delta/2
        m=1-xi-F(1,16)-F(8,100)
        gap=m*(P/8-P**3/384)-F(2,100)
        assert gap>0 and gap**2>2*pi*delta/(3*P)
        assert 2*m*(F(1,8)-P**2/384)*C>1
        radial=F(49,100)
        b=F(k,25)
        assert radial**2>pi/(2*b)
        a2=(F(305,1000)*C)**2*F(32,3)*(2+d)
        a1=(2+d)/(1-U*r/k)+(U+F(305,1000)*pi)*eps/d
        a0=U*r/(1-U*r/k)+F(45,100)+2*C/F(31415,10000)
        a0+=((2+U*pi)*r*k+U)*k*exphi(L*k/16)
        a0+=(1+eps)*k*(b+1)*radial*exphi(b)
        test=(L-a1/k)*D-a0
        assert test>0 and test*test>a2*D
        print("PASS k >= 165, d in hundred-thousandths <=",n,"k^2*d >=",D,flush=True)
    assert d0*165<38 and d0/165<F(155,100000)
    assert d0*200>38 and F(5,4*200)<F(640,100000) and F(155,100000)*200**2>50

# Twice the three coefficients of each heat polynomial, constant first.
poly=((2,0,0),(0,1,-2),(2,2,0),(2,2,-4))

@lru_cache(maxsize=350000)
def col(p,n):
    u,v=p*p*n,10000*A
    if u>=64*v:
        return (0,-1,0,-1)
    l,h=exp_bounds(u,v)
    t=u*(v-2*u)
    j=t*(l if t>=0 else h)//(2*v*v)
    t=(v-u)*(v+2*u)
    return l,j,(u+v)*l//v,t*(l if t>=0 else h)//(v*v)

def spectral(row,high):
    _,_,alpha,c,terms=row
    assert 0<=alpha<=Q//2 and c>0 and len(terms)>0
    assert all(0<=j<=3 and 10<=p<=400 and w>0 for j,p,w in terms)
    n0=578*A*10000//(high*high)
    assert 0<n0<A
    assert (c*S-sum(w for j,p,w in terms))*2**20>Q*S
    # |D''| on an octave, in units 1/(S Q), for the target gap.
    def curvature(b):
        out=up(3*Q*S*A*A*A,max(A**3,b**3))
        for j,p,w in terms:
            a,h,g=poly[j]
            u,v=b*p*p,A*10000
            if u>=64*v:
                # u^2 exp(-u) decreases here; use its value at 64.
                m=abs(a-2*h+2*g)+abs(h-4*g)*64+abs(g)*4096
                out+=up(w*p**4*m,2*10**8)
            else:
                m=abs(a-2*h+2*g)*v*v+abs(h-4*g)*2*u*v+abs(g)*4*u*u
                out+=up(w*p**4*m*exp_bounds(u,v)[1],2*10**8*v*v)
        return out
    def gap(n):
        d=c*S-up(S*A*(Q*A+alpha*n),A*A+n*n)
        return d+sum(w*col(p,n)[j] for j,p,w in terms)
    def verify(a,b,l,h,m):
        if 8*A*A*min(l,h)>=m*(b-a)**2:
            return 1
        assert min(l,h)>=0 and b-a>1,("scalar",high,alpha,a,l,b,h)
        mid=(a+b)//2
        z=gap(mid)
        return verify(a,mid,l,z,m)+verify(mid,b,z,h,m)
    count=0
    a=n0
    l=gap(a)
    while a<A*2**20:
        b=min(2*a,A*2**20)
        h=gap(b)
        count+=verify(a,b,l,h,curvature(a))
        a,l=b,h
    return count

@lru_cache(maxsize=120000)
def tail(p,left):
    n,d=p*103,10*left
    e=exp_bounds(d*d,n*n)[1]
    return (up(1129*e*n*(d*d+n*n),1000*d*(2*d*d+n*n)),
            up(847*e*n**3,1000*d**3))

def coefficients(row):
    _,_,alpha,c,terms=row
    C=F(c,Q)
    B=E=G=F(0)
    for j,p,w in terms:
        if j==1:
            E-=F(w*p*p,Q*20000)
        else:
            C+=F(w,Q)
            B-=F(w*p*9027*(1 if j==2 else 2),800000*Q)
            if j==0:
                G+=F(1387*w*p*p,10**7*Q)
    return C,B,E,G,F(alpha,Q)

def tails(terms,left):
    m=0
    for j,p,w in terms:
        if j==1:
            m+=w*(tail(2*p,left)[0]+tail(p,left)[1])
        elif j:
            m+=2*w*tail(p if j==2 else 2*p,left)[0]
    return F(m,2*Q*S)

def square(poly):
    ret=[F(0)]*9
    for i,a in enumerate(poly):
        for j,b in enumerate(poly):
            ret[i+j]+=a*b
    return ret

def frequency(row,left,right):
    C,B,E,G,alpha=coefficients(row)
    l=F(1000,left)
    t=R*l
    jm=U*t+V*t*t
    g=C+B*t+E*l*l-alpha*jm
    assert 0<L-2*V*t and g>0 and -B-2*G*t>0
    assert g*(-B-2*G*t)>jm*(U+2*V*t)
    # Compare polynomials in q=1/k at the minimum permitted perimeter.
    W=square([1,-U,1,F(-45,100)])
    def prove(a,b):
        h=F(1000,a)
        l=F(1000,b)
        start=C+tails(row[-1],a)
        for v in (F(row[0],1000),F(row[1],1000)):
            J=square([0,U,U*d0+v,2*d0*v,d0*d0*v])
            X=B-alpha*L
            Y=G-alpha*v
            T=square([start,X,X*d0+Y+E,2*d0*Y,d0*d0*Y])
            gap=[x-y-z for x,y,z in zip(W,J,T)]
            if sum(x*(l if x>=0 else h)**j for j,x in enumerate(gap))<=0:
                assert b>a+1,("frequency",a,b,row[:3])
                mid=(a+b)//2
                return prove(a,mid)+prove(mid,b)
        return 1
    return prove(left,right)

def check(bands):
    def integers(x):
        return type(x) is int or (type(x) is list and all(map(integers,x)))
    assert integers(bands)
    k=7500
    for a,b,rows in bands:
        assert k==a<b<=200000
        v=-2829
        nodes=leaves=0
        for row in rows:
            assert v==row[0]<row[1]<=2829
            nodes+=spectral(row,b)
            leaves+=frequency(row,a,b)
            v=row[1]
        assert v==2829
        k=b
        print("PASS k in thousandths",a,b,"rows",len(rows),"scalar leaves",nodes,
              "frequency leaves",leaves,flush=True)
    assert k==200000
if __name__=="__main__":
    disk_check()
    geometry()
    check(json.loads((HERE/"innerband.json").read_text(encoding="ascii")))
