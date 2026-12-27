"""Check contact.json with integer and rational arithmetic. Python 3.10+, stdlib."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt
import json
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_heat_extra import grid, S, N, columns, disk, up
from verify_angles import tail

Q = 10**9
A = 2**20
V = 10**7
K = 10**6
H = 2**28
R_MAX = F(1055,1000)
# Left and right endpoints in tenths of k, lower perimeter ratio in thousandths.
BANDS = [(37,55,1040),(55,63,1030),(63,70,1020),(70,75,1015)]
START = 255+4*256
Y = grid[START:]
assert (S,N,len(Y)) == (10**15,256,6145)
assert Y[0][0]*16==Y[0][1] and Y[-1]==(2**20,1)

def ceil(q):
    return up(q.numerator,q.denominator)

@lru_cache(None)
def shifted(p):
    return [-(100*d*S)//(100*n+p*d) for n,d in Y]

def spectral(row):
    first,q,c,terms=row
    assert 0<=first<len(Y)-1 and 0<=q<=A and c>0
    C,D,T=A*A-q*q,2*A*q,A*A+q*q
    mat=[]
    curvature=F(2*Q)
    back=negative=0
    for term in terms:
        t,p,w=term[:3]
        assert w>0
        if t==4:
            assert 0<=p<=200 and len(term)==4 and len(term[3])==9
            mat.append((shifted(p),w))
            if p:
                curvature+=F(800*w,27*p)
            back+=w
        else:
            assert 0<=t<=3 and 10<=p<=400 and len(term)==3
            mat.append((columns(p)[t][START:],w))
            curvature+=(2,20,3,36)[t]*w
            if t in (1,3):
                negative+=w
    assert (c*S-negative)*2**20>(Q+back)*S
    margin=ceil(S*curvature/(8*N*N))
    slack=10**60
    for idx in range(first,len(Y)):
        n,d=Y[idx]
        rhs=up(Q*S*d*(C*d+D*n),T*(n*n+d*d))
        gap=c*S+sum(w*col[idx] for col,w in mat)-rhs-margin
        slack=min(slack,gap)
    assert slack>=0,("spectral",q,slack)
    return slack

@lru_cache(None)
def web(p,vector):
    """Coefficients of the polynomial trial bound on the negative resolvent."""
    L=M=D=E=F(0)
    for i,x in enumerate(vector,1):
        L+=F(x*i,i+1)
        for j,y in enumerate(vector,1):
            M+=x*y*(1-F(1,i+1)-F(1,j+1)+F(1,i+j+1))
            D+=F(i*j*x*y,i+j)
            E+=F(i*j*x*y,i+j-1)
    return (F(p,100)*M/V**2-2*L/V,4*D/V**2,4*E/V**2)

def compress(row):
    first,q,c,terms=row
    s=F(c)
    linear=regular=angular=F(0)
    tails=[]
    for term in terms:
        t,p,w=term[:3]
        if t==4:
            z,b,a=web(p,tuple(term[3]))
            s+=w*z
            regular+=w*(b-a)
            angular+=w*a
        elif t==1:
            regular-=F(w*p*p,20000)
            tails.append((t,p,w))
        else:
            s+=w
            linear-=F(w*p*9027*(1 if t==2 else 2),800000)
            if t==0:
                angular+=F(1387*w*p*p,10**7)
            else:
                tails.append((t,p,w))
    # Web angular coefficient multiplies r^2-1; L coefficient multiplies r^2.
    assert linear<=0 and angular>=0
    coeff=tuple(ceil(S*t) for t in (linear,regular,angular))
    return Y[first],q*(H//A),ceil(s*S),coeff,tails

def cover(l,h,rows,floor,depth=0):
    B=Q*disk(F(l,K))
    arcs=[]
    add={}
    lo=min(floor,1+F(182*K,1000*h))
    ratios=[(t.numerator,t.denominator) for t in (lo,R_MAX)]
    for (n,d),center,constant,(b,d0,d1),weights in rows:
        if 100*n*h*h>578*K*K*d:
            continue
        val=constant+max(up(b*r*z*K*j+(d0*z*z+d1*r*r)*K*K,z*z*j*j)
                         for r,z in ratios for j in (l,h))
        for t,p,w in weights:
            if (t,p) not in add:
                z=p*1055*(K//100000)
                if t==1:
                    add[t,p]=up(tail(2*z,l)[0]+tail(z,l)[1],2)
                else:
                    add[t,p]=tail(z if t==2 else 2*z,l)[0]
            val+=w*add[t,p]
        if val<B:
            radius=isqrt(((B-val)*H*H-1)//(2*B))
            arcs.append((center-radius,center+radius))
    end=0
    for a,b in sorted(arcs):
        if a>end:
            break
        end=max(end,b)
        if end>=H:
            return 1
    assert depth<22 and h-l>1,("angular gap",l,h,end,H)
    mid=(l+h)//2
    return cover(l,mid,rows,floor,depth+1)+cover(mid,h,rows,floor,depth+1)

def check(rows):
    def integers(t):
        return type(t) is int or (type(t) is list and all(map(integers,t)))
    assert integers(rows)
    slack=min(spectral(row) for row in rows)
    print("PASS spectral majorants for",len(rows),"directions",flush=True)
    print("minimum nodal surplus after interpolation allowance >=",slack,"/",Q*S,flush=True)
    compact=[compress(row) for row in rows]
    for left,right,floor in BANDS:
        leaves=cover(left*K//10,right*K//10,compact,F(floor,1000))
        print("PASS k/0.1 in",left,right,"r/0.001 >=",floor,"or k(r-1) >= 0.182, r <= 1.055, leaves",leaves)

if __name__=="__main__":
    check(json.loads((HERE/"contact.json").read_text(encoding="ascii")))
