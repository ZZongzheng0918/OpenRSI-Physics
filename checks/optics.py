"""Independent rational tests with two fixed reflecting planes."""
from fractions import Fraction as Q
from math import comb
from random import Random
rng = Random(13209)

def mul(c,x): return tuple(c*t for t in x)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return add(x,mul(-1,y))
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def sq(x): return dot(x,x)
def vec(d): return tuple(Q(rng.randrange(-8,9),rng.randrange(1,5)) for _ in range(d))
def direction(d):
    z=vec(d-1)
    return mul(1/(1+sq(z)), (1-sq(z),)+mul(2,z))
def tangent(u):
    b=vec(len(u))
    return sub(b,mul(dot(b,u),u))
def reflect(x,n): return sub(x,mul(2*dot(x,n)/sq(n),n))

def test(d,j):
    u,v,w=(direction(d) for _ in range(3))
    if j%5==0: w=u
    if j%5==1: w=mul(-1,u)
    if u==v or v==w: return False
    assert sq(u)==sq(v)==sq(w)==1
    q=tangent(u)
    t=Q(j-37,9)
    length=Q((j%11+1)*(-1)**j,3)
    X=add(q,mul(t,u))
    Z=add(X,mul(length,v))
    s=dot(Z,w)
    p=sub(Z,mul(s,w))
    F=t+length-s
    n1,n2=sub(u,v),sub(v,w)
    assert reflect(u,n1)==v and reflect(v,n2)==w
    E=sub(sub(p,q),mul(F,w))
    n=sub(u,w)
    a=1-dot(u,w)
    N=sub(E,mul(t,n))
    M=-dot(w,N)
    C=a*sq(E)+2*dot(w,E)*dot(u,E)
    assert M*length>0 and sq(N)/(2*M)==length
    assert add(w,mul(1/length,N))==v
    assert C>0 and C==sq(N)*(1-dot(u,v))
    R0=add(mul(sq(E),n),mul(2*dot(w,E),E))
    R1=add(mul(-2*dot(n,E)-2*dot(w,E),n),mul(2*a,E))
    R=add(R0,mul(t,R1))
    assert R==mul(sq(N),n1)
    # Vary the incoming line while holding both planes fixed.
    du=tangent(u)
    dq=sub(tangent(u),mul(dot(q,du),u))
    A=add(dq,mul(t,du))
    dt=-dot(n1,A)/dot(n1,u)
    assert dt==-dot(R,A)/C
    dX=add(A,mul(dt,u))
    dv=reflect(du,n1)
    dw=reflect(dv,n2)
    B=add(dX,mul(length,dv))
    dl=-dot(B,n2)/dot(v,n2)
    dZ=add(B,mul(dl,v))
    assert dot(n1,dX)==dot(n2,dZ)==0
    ds=dot(dZ,w)+dot(Z,dw)
    assert dt+dl-ds==dot(q,du)-dot(p,dw)
    return True

if __name__=="__main__":
    if not __debug__: raise SystemExit("Run without -O")
    counts=[sum(test(d,j) for j in range(80)) for d in range(2,6)]
    assert min(counts)>50
    print("Two-impact checks by dimension 2,3,4,5:", *counts)
    for m in (1,2,3,4):
        for k in (1,2,5,10,20):
            def excess(r):
                return comb(2*m+r+1,2*m)-comb(2*m+2,2*m)-k*comb(m+r+1,m)
            r=next(i for i in range(1,201) if excess(i)>0)
            if (m,k)==(1,2): assert r==4 and excess(r)==3
            print("m",m,"k",k,"first order with excess",r)
    print("Passed vector, differential and jet arithmetic checks.")
