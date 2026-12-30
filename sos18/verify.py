"""Exact checker for both finite-torus certificates. No numerical SDP libraries."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from torus import Grid
from target import target
if not __debug__:raise RuntimeError("Do not disable assertions")

def check_lower(B,D):
    # Prove 10^5 B - D I positive definite. As in Zhang's Gram checker,
    # reconstruct an integer factor and check the residual itself.
    scale=10**18
    n=len(B)
    R=[]
    for i,row in enumerate(B):
        assert len(row)==i+1 and all(type(v)==int for v in row)
        R.append([scale*10**5*v for v in row])
        R[i][i]-=scale*D
    for i in range(n):
        v=isqrt(R[i][i]-scale*D)
        assert v>0
        a=[(R[j][i]+v//2)//v for j in range(i,n)]
        a[0]=v
        for j in range(i,n):
            r=R[j];z=a[j-i]
            for k in range(i,j+1):r[k]-=z*a[k-i]
    for i in range(n):
        assert R[i][i]>sum(abs(R[max(i,j)][min(i,j)]) for j in range(n) if j!=i)

def differences(paths,phase):
    ref={}
    out=[]
    for x,r in zip(paths,phase,strict=True):
        j=r%2
        if j not in ref:ref[j]=(x,r)
        else:
            y,s=ref[j]
            out.append(((x,1),(y,-1 if r==s else 1)))
    return out

def add(g,total,base,i,j,num):
    assert 0<=j<=i<len(base)
    num*=1 if i==j else 2
    for x,s in base[i]:
        for y,t in base[j]:
            k=g.orbit(x-y)
            if k:total[k]+=s*t*num

def check_extra(g,row):
    paths=[int(x) for x in row]
    for x in paths:
        edges=list(g.unpack(x))
        assert sum(abs(v) for i,a,v in edges)<=9
        assert x==sum(v<<(12*i+6*a) for i,a,v in edges)
        div=Counter()
        for i,a,v in edges:
            div[i]-=v;div[g.jump[i][a][0]]+=v
        div[0]+=1
        assert sum(abs(n) for n in div.values())==1
        if x==paths[0]:dest=div
        assert div==dest
    return differences(paths,[g.phase(x) for x in paths])

def check(L):
    g=Grid(L)
    data=json.loads(Path(__file__).with_name(f"side{L}.json").read_text())
    D=data["denominator"]
    assert type(D)==int and D>0
    bases=[differences(d,r) for d,r in g.blocks(7 if L==8 else 8)]
    bases.extend(check_extra(g,b) for b in data['extra'])
    total=Counter()
    for b,B in zip(bases,data['blocks'],strict=True):
        assert len(b)==len(B)
        check_lower(B,D)
        for i,row in enumerate(B):
            for j,v in enumerate(row):add(g,total,b,i,j,v)
    print('L',L,'Gram blocks',len(bases),'orders',[len(b) for b in bases],flush=True)
    coeff,keys=target(L)
    for (k,j),x in coeff.items():
        if not x:continue
        assert D%x.denominator==0
        for a,v in g.kt(k,j).items():
            if a:total[a]-=int(x*D)*v
    assert not any(total.values())
    print('central identity passed, minimum eigenvalue > 1/100000',flush=True)
    err=F(0)
    for key,(id_,den,terms) in zip(keys,data['directions'],strict=True):
        assert tuple(id_)==key and type(den)==int and den>0
        delta=Counter()
        for r,i,j,n in terms:
            assert type(n)==int and 0<=r<len(bases)
            add(g,delta,bases[r],i,j,n)
            err+=F(abs(n),den*10**22)
        for a,v in g.kt(*key).items():
            if a:delta[a]-=den*v
        assert not any(delta.values())
    assert err<F(1,10**5)
    assert len(g.labels)=={8:776,12:2770}[L]
    print('exact directions',len(keys),'norm cost <=',err,'nonconstant orbits',len(g.labels)-1)
    print('PASS',L,flush=True)
if __name__=='__main__':
    for L in (list(map(int,sys.argv[1:])) or [8,12]):check(L)
