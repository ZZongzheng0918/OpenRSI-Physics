"""Second standalone check. Direct order families, finite matrix inverse series."""
from fractions import Fraction as F
from pathlib import Path
import json

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mv(M,v):
    return [dot(row,v) for row in M]

def mm(A,B):
    return [[dot(a,b) for b in zip(*B)] for a in A]

def add(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]

def diag(entries):
    return [[x*int(i==j) for j in range(len(entries))] for i,x in enumerate(entries)]

def scale(a,M):
    return [[a*x for x in row] for row in M]

def prod(*vectors):
    v=list(vectors[0])
    for w in vectors[1:]:
        v=[x*y for x,y in zip(v,w)]
    return v

def check(s,r):
    data=json.loads((Path(__file__).parent/f"submission/pair{s}{s-1}.json").read_text())
    mats=[[[F(v) for v in row] for row in data[key]] for key in ("A","At")]
    weights=[list(map(F,data[key])) for key in ("b","bt")]
    nodes=[mv(u,[1]*s) for u in mats]
    conditions=[]
    for b in weights:
        conditions.append(sum(b)-1)
        for c in nodes:
            conditions.append(dot(b,c)-F(1,2))
            for M in mats:
                conditions.append(dot(b,mv(M,c))-F(1,6))
                if s==5:
                    for N in mats:
                        conditions.append(dot(b,mv(N,mv(M,c)))-F(1,24))
                    for d in nodes:
                        conditions.append(dot(b,prod(d,mv(M,c)))-F(1,8))
        c,t=nodes
        for v in [prod(c,c),prod(c,t),prod(t,t)]:
            conditions.append(dot(b,v)-F(1,3))
            if s==5:
                for M in mats:
                    conditions.append(dot(b,mv(M,v))-F(1,12))
        if s==5:
            for v in [prod(c,c,c),prod(c,c,t),prod(c,t,t),prod(t,t,t)]:
                conditions.append(dot(b,v)-F(1,4))
    if len(conditions)!={4:20,5:72}[s] or any(conditions):
        raise ValueError("order")
    S,T=[[row+[F(0)] for row in m+[b]] for m,b in zip(mats,weights)]
    n=s+1
    I=diag([F(1)]*n)
    for shift in [0,1]:
        rho=r+F(shift,10**24)
        G=add(I,scale(rho,add(S,scale(10,T))))
        # G=diag(G) (I-L), L strictly lower triangular
        E=diag([1/G[i][i] for i in range(n)])
        L=add(I,scale(-1,mm(E,G)))
        H=E
        for _ in range(n-1):
            H=add(E,mm(L,H))
        if mm(H,G)!=I or mm(G,H)!=I:
            raise ValueError("inverse")
        values=mv(H,[1]*n)+sum(scale(rho,mm(H,S)),[])+sum(scale(10*rho,mm(H,T)),[])
        if shift==0 and (min(values)<0 or values.count(0)!={4:27,5:38}[s]):
            raise ValueError("endpoint")
        if shift==1 and min(values)>=0:
            raise ValueError("next grid point")
    print("Independent cross-check PASS",s,"stages,",len(conditions),"equations, both grid tests")

if __name__=="__main__":
    check(4,F("0.283670137956955972917686"))
    check(5,F("0.200086605759316674323554"))
