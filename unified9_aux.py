"""Small rational inequalities used by energy.md. Python 3.12, no dependencies."""
from fractions import Fraction as R
from math import comb, lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from unified9_check import edges,w,t,G,f,positive,need
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def tr(A):
    return list(zip(*A))
def mul(A,B):
    return [[dot(row,col) for col in tr(B)] for row in A]
def apply(A,v):
    return [dot(row,v) for row in A]
def diag(v):
    return [[a if i==j else 0 for j in range(len(v))] for i,a in enumerate(v)]
def scale(A,c):
    return [[c*x for x in row] for row in A]
def add(*args):
    return [[sum(v) for v in zip(*rows)] for rows in zip(*args)]
def inv(A):
    n=len(A)
    A=[list(r)+s for r,s in zip(A,diag([R(1)]*n))]
    for j in range(n):
        x=A[j][j]
        A[j]=[R(v,x) for v in A[j]]
        for i in range(n):
            if i==j:continue
            x=A[i][j]
            A[i]=[a-x*b for a,b in zip(A[i],A[j])]
    return [r[n:] for r in A]
def spd(A):
    need(all(list(row)==list(col) for row,col in zip(A,tr(A))),"symmetric")
    l=lcm(*(x.denominator for r in A for x in r))
    positive([[int(l*x) for x in row] for row in A])
def near():
    n=range(6)
    v=[(-1)**i for i in n]
    fv=[x*y for x,y in zip(v,f)]
    F=diag(f)
    D=[[R(int(l==j)-int(l==i),j-i) for l in n] for i,j in edges]
    W=[R(m,1000*(j-i)) for m,(i,j) in zip(w,edges)]
    T=[[R(int(i<=l<j),j-i) for l in range(5)] for i,j in edges]
    def form(s):
        return mul(mul(tr(D),diag([x*y for x,y in zip(W,s)])),D)
    L=form([1]*15)
    C=add(G,scale(L,-1))
    need(apply(C,v)==[0]*6,"alternating kernel")
    spd(add(C,scale(F,-R(23,100)),[[x*y for x in fv] for y in fv]))
    spd(add(G,scale(F,-R(37,10))))
    spd(add(scale(F,R(42,10)),scale(L,-1)))
    need(min(f)>R(3,50) and sum(f)==1,"site allocation")
    need(max(sum(a*a/b for a,b in zip(r,f)) for r in D)<23,"edge norm")
    Wt=mul(tr(T),diag(W))
    proj=mul(mul(T,inv(mul(Wt,T))),Wt)
    H=add(scale(diag([1]*15),R(33,100)),scale(proj,-R(58,100)))
    h=[a*a for a in apply(D,v)]
    M=form(apply(H,h))
    spd(add(M,scale(F,R(".999"))))
    def cross(A):
        b=apply(A,v)
        k=dot(b,v)
        return k,sum((x-k*y)**2/u for x,y,u in zip(b,fv,f))
    k,cross2=cross(M)
    need(R(".841")<k<R(".999") and cross2<R(".249")**2,"relaxed moment")
    k,s=cross(form([int(j-i==1) for i,j in edges]))
    need(k==4 and s<R(".25")**2,"nearest coupling")
    # Small Q. Compactness permits the displayed slack, including in the reference distances.
    need(R(".995")-R(".015")>=R(".98"),"quadratic")
    need(R(".375")**2>R(".333")**2*(R("1.0041")**2+R(".0345"))**5,"Taylor")
    need((R("3.1")*R(".0041"))**2<4*R(".015")*R(".003"),"cross")
    need(R("2.25")<4*R(".98")*R(".58"),"projection")
    eps=R(".0015")
    need(R(".115")*R(".57")**2/eps-R(".25")*23*R("4.2")>R(".13"),"large deviation")
    need(R("8.2")**2>16*R("4.2") and R("9.84")**2>23*R("4.2") and R("4.02")**2>R("16.1"),"edge bounds")
    need(R("8.2")+R(".57")*(R("9.84")+R("4.02"))<R("16.2"),"difference")
    need(R(".115")/eps-4-R(".25")*R("16.2")**2>7,"remainder")
    # Larger Q, including the limit Q -> infinity by monotonicity.
    need((1/(1-R(".001"))**3-1)/2<R(".00152"),"linear term")
    for q in [eps,R(55,130)]:
        for i in range(1000):
            x,y=R(i,1000),R(i+1,1000)
            h=max(0,R("3.99")-4*y*y-y/2)
            need(R(".115")*x*x-R(".00152")*R("4.2")+R(".37")*h*h*q/(1+R("4.2")*q)>R(".13")*q,"large Q")
    print("PASS local matrix margins, Taylor expansion, 2000 large-Q comparisons")
def fourier():
    # x = (1+cos(theta))/2. Compare truncated power series with polynomial.
    a=4*sum(R(2,(2*i+1)*3**(2*i+1)) for i in range(20))
    p=[R(0),a]
    for k in range(1,110):
        p.append((k*k*p[-1]-R(1,k))/(k+1)/R(2*k+1,2))
    need(min(p[1:])>0,"positive coefficients")
    # T_k(1-2x) = cos(k*u).
    b,c=[1],[1,-2]
    for k in range(1,6):
        m=R((-1)**(k+1),k**3)-{1:R(".007"),5:R(".0045")}.get(k,0)
        for i in range(1,k+1):p[i]+=2*m*c[i]
        e=[0]*(k+2)
        for i,v in enumerate(c):
            e[i]+=2*v
            e[i+1]-=4*v
        for i,v in enumerate(b):e[i]-=v
        b,c=c,e
    H=bern(p[1:],7)
    print("PASS Fourier polynomial of degree 110, positive lower bound divided by x in millionths",H*10**6//1)
def bern(p,depth):
    n=len(p)-1
    return split([sum(p[j]*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)],depth)
def split(b,depth):
    if min(b)>0:return min(b)
    need(depth>0,"Bernstein")
    l=[];r=[]
    while b:
        l.append(b[0]);r.append(b[-1])
        b=[R(u+v,2) for u,v in zip(b,b[1:])]
    return min(split(l,depth-1),split(r[::-1],depth-1))
def rest():
    # Minimize Phi+1.5 s^2 first in z. At z=0 use u=sqrt(s).
    bern([1,-2,0,R(1,2),0,R(3,2)],5)
    # Stationary point z=r^3, s=r^2-r^6. Divide r*(Phi+1.5 s^2) by (1-r)^2.
    p=[R(0)]*14
    for i,v in [(0,1),(1,-2),(4,1),(3,R(1,2)),(7,-R(1,2)),(5,R(3,2)),(9,-3),(13,R(3,2))]:
        p[i]+=v
    for _ in range(2):
        p=[sum(p[:i+1]) for i in range(len(p))]
        need(p.pop()==0,"vanishing double root")
    # Local minima have r^4 >= 1/3, hence r >= 3/4.
    bern([sum(p[j]*comb(j,k)*R(3,4)**(j-k)*R(1,4)**k for j in range(k,len(p))) for k in range(len(p))],6)
    need(4*R("1.21")*R(".21")>1,"split loss")
    def tail(k):
        return sum(R(1,j**k) for j in range(6,101))+R(1,(k-1)*100**(k-1))
    need(R("1.21")*4*R(37,54)*tail(3)<R(".0546"),"tail linear")
    need(R("1.21")*16*R(3,2)*tail(5)<R(".00776"),"tail quadratic")
    need(R(".00776")/R(".06")<R(".13"),"averaging")
    # Supporting lines: consecutive crossings and the change of target.
    need(R(".3")/R("1.2")**2>R(".13"),"crossings")
    need(R(".07")*R(55,130)-R(".9")*R(".07")**2>R(".055")*R(55,130),"top slope")
    print("PASS global edge, tail, averaging and supporting-line margins")
if __name__=='__main__':
    near()
    fourier()
    rest()
