"""Standalone certificate check. All decisions use integers or fractions."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod
import hashlib, json
ROOT = Path(__file__).resolve().parent

def require(test, detail):
    if not test:
        raise ValueError(detail)

def load_pair(path, s):
    raw = path.read_bytes()
    data = json.loads(raw)
    require(data["schema_version"]=="imex-ssp-v1" and
            data["instance"]==f"IMEX-SSP-{s}-{s-1}-K01", "wrong schema/instance")
    matrices=[]
    for idx,(a,b) in enumerate([("A","b"),("At","bt")]):
        require(len(data[a])==s, "wrong stage count")
        matrix=[]
        for i,row in enumerate(data[a]+[data[b]]):
            require(len(row)==s and all(type(x) is str for x in row), "row format")
            z = list(map(Q,row))+[Q(0)]
            require(min(z)>=0 and not any(z[i+idx:]), "negative or nontriangular")
            matrix.append(z)
        matrices.append(matrix)
    return matrices,hashlib.sha256(raw).hexdigest()

def order(matrices):
    # Store each tree once. Its child tuple is a multiset of earlier tree indices.
    n=len(matrices[0])
    weights, sizes, gammas = [],[],[]
    def forests(budget,start=0):
        if budget==0:
            yield ()
            return
        for k in range(start,len(sizes)):
            if sizes[k]>budget:
                break
            for tail in forests(budget-sizes[k],k):
                yield (k,)+tail
    counts=[]
    for k in range(1,n-1):
        before=len(sizes)
        for child in list(forests(k-1)):
            g=k*prod(gammas[j] for j in child)
            inp=[prod(weights[j][i] for j in child) for i in range(n)]
            for color,mat in enumerate(matrices):
                z=[sum(a*x for a,x in zip(row,inp)) for row in mat]
                require(z[-1]==Q(1,g),("failed order",k,color,child))
                sizes.append(k)
                gammas.append(g)
                weights.append(z)
        counts.append(len(sizes)-before)
    require(counts==[2,4,14,52][:n-2],"tree count")
    return counts

def entries(matrices,r):
    # Lower triangular forward solve G [v P Q] = [1 r S 10r St].
    S,T=matrices
    n=len(S)
    ans=[]
    cert={}
    for i in range(n):
        g=[int(i==j)+r*(S[i][j]+10*T[i][j]) for j in range(n)]
        require(g[i]>0,"singular")
        rhs=[Q(1)]+[r*x for x in S[i]]+[10*r*x for x in T[i]]
        row=[(a-sum(g[j]*ans[j][k] for j in range(i)))/g[i] for k,a in enumerate(rhs)]
        require(sum(row)==1,"normalization")
        ans.append(row)
        cert[f"v[{i+1}]"]=row[0]
        for j in range(n):
            cert[f"P[{i+1},{j+1}]"]=row[1+j]
            cert[f"Q[{i+1},{j+1}]"]=row[n+1+j]
    return cert

def grid(matrices,places):
    lo,hi=0,10**places
    while hi-lo>1:
        mid=(hi+lo)//2
        if min(entries(matrices,Q(mid,10**places)).values())>=0:
            lo=mid
        else:
            hi=mid
    return lo

def verify(s, numerator,places):
    name=f"pair{s}{s-1}.json"
    mat,digest=load_pair(ROOT/"submission"/name,s)
    print(name,digest)
    counts=order(mat)
    print("Orders:",counts,"total",sum(counts),"exact residual 0")
    n=grid(mat,places) if numerator is None else numerator
    r=Q(n,10**places)
    cutoff=Q(283670 if s==4 else 200086,10**6)
    require(r>cutoff,"lower bound insufficient")
    a=entries(mat,r)
    bad=[k for k,v in a.items() if v<0]
    require(not bad,("negative at lower bound",bad))
    pos=[k for k in a if a[k]>0]
    k=min(pos,key=a.get)
    print("PASS",f"r = {n}/10^{places}", "nonnegative",len(a),
          "positive",len(pos),"exact zeros",len(a)-len(pos))
    print("Smallest positive at",k)
    up=entries(mat,Q(n+1,10**places))
    key=min(up,key=up.get)
    require(up[key]<0,"next grid point also feasible")
    print("Next grid point on this tableau:",key,"strictly negative")

if __name__=="__main__":
    import sys
    for s,num in [(4,283670137956955972917686),(5,200086605759316674323554)]:
        verify(s,None if '--search' in sys.argv else num,24)
