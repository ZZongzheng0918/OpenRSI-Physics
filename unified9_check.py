"""Independent integer verification of the six-site pressure comparison with the exact alternating kernel."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from hashlib import sha256
import gzip, json

edges=list(combinations(range(6),2))
w=[110,232,230,500,1000,239,268,540,500,302,268,230,239,232,110]
Q=1<<38
B=1<<25
corners=list(product(range(2),repeat=5))

def need(ok,s):
    if not ok:
        raise ArithmeticError(s)

def positive(A):
    # Symmetric elimination. Each pivot is the next leading principal minor.
    last=1
    while A:
        p=A[0][0]
        need(p>0,"positive pivot")
        C=[]
        for i in range(1,len(A)):
            r=[]
            for j in range(1,len(A)):
                z,u=divmod(p*A[i][j]-A[i][0]*A[0][j],last)
                need(u==0,"fraction-free division")
                r.append(z)
            C.append(r)
        last=p
        A=C

from math import lcm
from functools import lru_cache
N=range(6)
def matrix():
    t=[sum(F(2*m,1000*(j-i)**3) for (i,j),m in zip(edges,w) if (j-i)%2 and u in (i,j)) for u in N]
    A=[260,260,78,0,0,-48,-260,-156,0,-424,-260,78,-48,260,260]
    G=[[t[i] if i==j else F(0) for j in N] for i in N]
    for (i,j),p in zip(edges,A):
        k=j-i
        p-=14 if k==1 else (45 if k==5 else 0)
        a=F(p,10000)
        G[i][i]+=a
        G[j][j]+=a
        b=a if k%2 else -a
        G[i][j]+=b
        G[j][i]+=b
    for k in range(1,6):
        need(sum(a for (i,j),a in zip(edges,A) if j-i==k)==0,"telescoping")
    return t,G
t,G=matrix()
f=[a/sum(t) for a in t]
@lru_cache(None)
def base(level):
    u=F(7,100*3**level)
    A=[[G[i][j]-(2*u*f[i] if i==j else 0) for j in N] for i in N]
    l=lcm(*(v.denominator for line in A for v in line))
    return [[int(v*l)*1000*Q**3 for v in line] for line in A],l

def spectral(v,level):
    M,l=base(level)
    A=[r[:] for r in M]
    for (i,j),m,b in zip(edges,w,v):
        z=l*m*b**3
        A[i][i]-=z
        A[j][j]-=z
        A[i][j]+=z
        A[j][i]+=z
    positive(A)

def leaf(x,h,coef,level):
    need(type(coef) is list and len(coef)==15,"fifteen tangents")
    need(all(type(u) is int and u>0 for u in coef),"positive tangents")
    spectral(coef,level)
    # The scale for the pressure value is 2000 * 3600 * Q^3 * B^2.
    c=0
    pairs=[]
    for (i,j),m,u in zip(edges,w,coef):
        d=j-i
        c+=m*(10800*u*Q**2-14400*Q**3//d)*B**2
        pairs.append((i,j,m*(7200//(d*d))*Q**3*B,-m*3600*u**3))
    minimum=None
    for corner in corners:
        v=c
        pos=[0]
        for a,b,e in zip(x,h,corner):pos.append(pos[-1]+a+b*e)
        for i,j,L,H in pairs:
            X=pos[j]-pos[i]
            v+=(L+H*X)*X
        if minimum is None or v<minimum:minimum=v
    return minimum

def run():
    need(all(sum(u for (i,j),u in zip(edges,w) if j-i==d)==1000 for d in range(1,6)),"edge partition")
    data=gzip.decompress(Path(__file__).with_name("unified9_cover.gz").read_bytes())
    tree=json.loads(data)
    nodes=iter(tree)
    active=[(0,)*5]
    levels=tests=small=split=0
    count=0
    units=2000*3600*Q**3*B**2
    exact=units
    while active:
        a=levels%5
        h=[(8*B)>>(levels//5+int(i<a)) for i in range(5)]
        need(h[a]%2==0 and h[a]>0,"integral midpoint")
        left=[]
        right=[]
        for x in active:
            v=next(nodes)
            if v==-1:
                split+=1
                left.append(x)
                y=list(x)
                y[a]+=h[a]//2
                right.append(tuple(y))
            elif v==0:
                need(1024*min(x)>=1023*B,"nearby gaps")
                small+=1
            else:
                need(type(v)==list and 1<=len(v)<=12,"positive list")
                tests+=1
                for j,coef in enumerate(v):
                    z=leaf(x,h,coef,j)
                    penalty=F(9,10)*F(7,100*3**j)**2 if j+1<len(v) else F(0)
                    margin=z+units*penalty
                    count+=1
                    if margin<exact:exact=margin
                    need(margin*10**13>units,"vertex pressure")
        active=left+right
        levels+=1
    need(tests+small+split==len(tree)==2*split+1,"full tree")
    print("PASS cover, uncompressed SHA256",sha256(data).hexdigest())
    print("nodes",len(tree),"weighted",tests,"near",small,"splits",split,"depth",levels-1)
    units=2000*3600*Q**3*B**2
    print("smallest weighted margin in units of 1e-15 exceeds",exact*10**15//units)
    need(exact*10**12>24*units,"finite cutoff margin")
    print("PASS all",count,"matrix tangents and",32*count,"vertices")
if __name__=="__main__":
    run()
