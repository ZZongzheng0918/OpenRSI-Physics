"""Radial multiplier enclosure. Exact integer polynomial matrix tests."""
from fractions import Fraction as R
from math import gcd,factorial
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v
import endpoint_check as ep
from pure_check import Z

p,q=Z({(1,0):1}),Z({(0,1):1})
U,V=p+q,p-q
def ap(x):return x-R(1,3)*x**3+R(1,5)*x**5
z=[ap(p)+ap(q),ap(p)-ap(q)]
k=R(34,25)
L=[[1,R(-3,5)],[R(3,5),1]]
D0=[R(1,3),R(5,81)]
eps=R(1,100000)
g0,N0=v.interp()
ag,P,Q=ep.connection()
v.require(v.scale(2,g0)==v.scale(3,ag.terms))
g=Z(g0)
g2=g*g
A=[[R(3,2)*Z((a+(-1)**j*b).terms) for j in range(2)] for a,b in zip(P,Q)]
D=[[Z(e) for e in row] for row in N0]
def mat(f):return [[f(i,j) for j in range(2)] for i in range(2)]
def mm(X,Y):return mat(lambda i,j:sum(X[i][l]*Y[l][j] for l in range(2)))
def gradnum(X,j):return g*X.grad(j)-X*g.grad(j)
F=[gradnum(r[1],0)-gradnum(r[0],1) for r in A]
F[0]+=A[1][0]*A[2][1]-A[2][0]*A[1][1]
F[1]+=A[2][0]*A[0][1]-A[0][0]*A[2][1]
def euler(X,h1,h2):return Z({(i,j):n*int(50*(i*h1+j*h2)) for (i,j),n in X.t.items()},50*X.d)
def radial(h1,h2):
    dg=euler(g,h1,h2)
    return mat(lambda i,j:g*euler(D[i][j],h1,h2)-dg*D[i][j])
def form(coeffs):
    n=len(coeffs)-1
    return sum(R(c,1000)*U**i*V**(n-i) for i,c in enumerate(coeffs))
@lru_cache(None)
def potential(sig,lam):
    if sig==1:
        f4=[42,174,120,1151,17]
        f3=[20,0,80,-203]
        f2=[-19,-75,-75]
    else:
        f4=[1,833,1,793,0]
        f3=[-3,-1169,-8,-298]
        f2=[3,39,8]
    ell=(1-sig)*R(26935,10000)
    c1=(-R(4,9)+R(10,81)*R(27,32))*ell
    c2=R(10,81)*(R(27,32)-R(1,2))*sig*lam
    return (form(f4)+c2*U*V+2*form(f2),form(f3)+ell*R(1,3)*U,c1*U*V-2*form(f2))

def test_polys(sig,lam,h1,h2,sn,cs,y):
    B=radial(h1,h2)
    DB=mm(D,B); DD=mm(D,D)
    Q0=mat(lambda i,j:g*(1/k)*(g*DD[i][j]+R(sig,2)*(DB[i][j]+DB[j][i])))
    C=mm(mat(lambda i,j:g*D[i][j]+R(sig,2)*B[i][j]),L)
    C=mat(lambda i,j:(C[i][j]-(g2*D0[i] if i==j else 0))*(1/k))
    f=(cs*F[0]-sn*F[1]+y*F[2])*sig*lam*R(1,4)
    C[0][1]-=f
    C[1][0]+=f
    Q=mat(lambda i,j:Q0[i][j]-eps*sum(C[i][l]*C[j][l] for l in range(2)))
    ell=(1-sig)*R(26935,10000)
    base,sine,cosine=potential(sig,lam)
    psi=base+sn*sine+cs*cosine
    H=[g2*(sum(C[i][l]*z[l] for l in range(2))+
           g*R(1,2)*(ell*(cs*A[0][i]-sn*A[1][i])-g*psi.grad(i)-
                       A[2][i]*(cs*sine-sn*cosine))) for i in range(2)]
    first=(1-3*eps)*g2*g2*(z[0]*z[0]+z[1]*z[1])
    return [first,*H,Q[0][0],Q[0][1],Q[1][1]]

@lru_cache(None)
def weights(n):
    return [[factorial(n-i)*factorial(k)//factorial(k-i) for k in range(i,n+1)] for i in range(n+1)]

def convert(polys,swap,sign,sense):
    N=max(i+j-order for p,order in zip(polys,[2,1,1,0,0,0]) for i,j in p.t)
    M=max(max(i,j) for p in polys for i,j in p.t)
    ls=1
    for p in polys:ls=ls//gcd(ls,p.d)*p.d
    out=[]
    for p,order in zip(polys,[2,1,1,0,0,0]):
        t=[[0]*(M+1) for _ in range(N+1)]
        for ij,c in p.t.items():
            k=sum(ij);j=ij[swap]
            v.require(k>=order)
            t[k-order][j]=c*(ls//p.d)*(3*sense)**k*20**(N+2-k)*sign**j
        for degree in [N,M]:
            T=[[0]*len(t[0]) for _ in range(len(t))]
            for i,row in enumerate(t):
                if not any(row):continue
                for k,h in enumerate(weights(degree)[i],i):
                    for j,value in enumerate(row):
                        if value:T[k][j]+=h*value
            t=list(zip(*T))
        out.append(t)
    return out

def pd(t):
    a,b,c,d,e,f=t
    return a>0 and a*d>b*b and a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d)>0

def walk(T,sign,box,depth):
    u,w=box[0][0],box[1][0]
    if 15*u*(1+w)>(11 if sign==1 else 25):return 0
    if all(pd(t) for rows in zip(*T) for t in zip(*rows)):return 1
    if depth>16:raise ValueError(("failed",box))
    lo,hi=box[depth%2]
    mid=(lo+hi)/2
    halves=[]
    for m in T:
        if depth%2==0:m=list(zip(*m))
        a,b=zip(*(v.halves(row) for row in m))
        if depth%2==0:a,b=list(zip(*a)),list(zip(*b))
        halves.append((a,b))
    subbox=[box[:depth%2]+[(l,h)]+box[depth%2+1:] for l,h in [(lo,mid),(mid,hi)]]
    return sum(walk(t,sign,b,depth+1) for t,b in zip(zip(*halves),subbox))

def run(sig,lam):
    total=0
    for h1,h2,cs,y in product([R(1),R(51,50)],[R(1),R(51,50)],[R(96,100),R(1)],[R(-11,100),R(11,100)]):
        idx=(sig,lam,h1,h2,cs,y)
        polys=test_polys(sig,lam,h1,h2,R(28,100),cs,y)
        for swap,sign,sense in product([0,1],[-1,1],[-1,1]):
            try:
                T=convert(polys,swap,sign,sense)
                total+=walk(T,sign,[(R(0),R(1)),(R(0),R(1))],0)
            except Exception:
                print("failed at",idx,swap,sign,sense,flush=True)
                raise
    print("sign",sig,"lambda",lam,"leaves",total,flush=True)
if __name__=="__main__":
    run(1,R(245,100))
    run(-1,R(3))
    print("PASS")
