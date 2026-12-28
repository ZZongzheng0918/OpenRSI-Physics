"""Independent certificate verification for the six directed rays and their variants.

The solver runs in a subprocess without site packages. This verifier never imports
its matrix operations. Every check uses integers or fractions.
"""
import json
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parents[1]
original, = json.loads((base/"review.json").read_text(encoding="utf8"))
assert original == json.loads((base/"examples.json").read_text(encoding="utf8"))[13]
idx = range(3)
columns = [(0,1,0),(0,-1,0),(Q(3,5),0,Q(4,5)),(-Q(2,3),Q(1,3),Q(2,3)),
           (0,0,1),(1,0,0)]
ell = list(map(Q,["1/2","1/2","73/125","1/18","1/2","1/5"]))
axis = (2,-1,-1)
for m,n,d in zip(original["rows"],columns,ell,strict=True):
    assert [list(map(Q,item)) for item in m["probes"]]==[[1,*n]]
    assert Q(m["loss"])==d


def scalar(s):
    if s.startswith("(- "):
        return -scalar(s[3:-1])
    if s.startswith("(/ "):
        a,b=s[3:-1].split()
        return Q(a)/Q(b)
    return Q(s)


def check(job,reply,v,t):
    # A=t vv^T, b=0 is feasible. Rebuild W=D-iE(g) from rays and signed weights.
    assert reply["status"]=="unique" and reply["reason"]=="rank-two certificate"
    c=reply["weights"]
    assert len(c)==len(job["rows"]) and all(type(x) is int for x in c)
    D=[[Q(0)]*3 for _ in idx]
    g=[Q(0)]*3
    x=t*sum(r*r for r in v)
    assert 0<x<=1 and scalar(reply["fidelity"])==1-x
    total=Q(0)
    for row,a in zip(job["rows"],c,strict=True):
        predicted=weights=Q(0)
        for item in row["probes"]:
            w,*n=map(Q,item)
            assert len(n)==3 and sum(r*r for r in n)==1 and w>=0
            weights+=w
            predicted+=w*(x-t*sum(n[i]*v[i] for i in idx)**2)
            for i in idx:
                g[i]+=a*w*n[i]
                for j in idx:
                    D[i][j]+=a*w*((i==j)-n[i]*n[j])
        assert weights==1 and predicted==Q(row["loss"])
        total+=a*predicted
    assert total==0 and any(Q(r["loss"])>0 for r in job["rows"])
    assert all(sum(D[i][j]*v[j] for j in idx)==0 for i in idx)
    assert all(g[i]*v[j]==v[i]*g[j] for i in idx for j in idx)
    # W v=0. The other two eigenvalues have positive sum and product.
    trace=sum(D[i][i] for i in idx)
    e2=sum(D[i][i]*D[j][j]-D[i][j]**2 for i in idx for j in idx if i<j)-sum(y*y for y in g)
    assert trace>0 and e2>0
    return trace,e2


def variants():
    # A non-coordinate rotation follows every signed permutation. In the third
    # group replace the six rows by invertible weighted cyclic averages.
    for perm in permutations(idx):
        for signs in product([-1,1],repeat=3):
            def transform(n):
                a,b,c=[n[j]*s for j,s in zip(perm,signs)]
                return ((3*a-4*b)/Q(5),(4*a+3*b)/Q(5),Q(c))
            for scale in [Q(1,7),Q(5,3),Q(7,5)]:
                rows=[]
                for i in range(6):
                    terms=[(1,i)] if scale!=Q(7,5) else [(Q(2,3),i),(Q(1,3),(i+1)%6)]
                    probes=[[str(w),*map(str,transform(columns[j]))] for w,j in terms]
                    rows.append(dict(probes=probes,loss=str(scale*sum(w*ell[j] for w,j in terms))))
                yield rows,transform(axis),scale/10


jobs=[dict(name="original",rows=original["rows"])]
points=[(axis,Q(1,10))]
for i,(rows,v,t) in enumerate(variants()):
    jobs.append(dict(name="variation-"+str(i),rows=rows))
    points.append((v,t))
assert len(jobs)==145
with tempfile.TemporaryDirectory() as directory:
    path=Path(directory)/"cases.json"
    path.write_text(json.dumps(jobs),encoding="utf8")
    result=subprocess.run([sys.executable,"-I","-S","-B",str(base/"qubit.py"),str(path)],
                          stdout=subprocess.PIPE,check=True,timeout=60)
lines=result.stdout.decode("ascii").splitlines()
for job,(v,t),line in zip(jobs,points,lines,strict=True):
    name,js=line.split(" ",1)
    assert name==job["name"]
    reply=json.loads(js)
    tr,e2=check(job,reply,v,t)
    if name=="original":
        assert reply["weights"]==[22,78,25,414,-214,97]
        assert (tr,e2)==(844,127464)
        assert reply==json.loads((base/"records/qubit.json").read_text())[original["name"]]
        print("Six rays: certified F_e = 2/5. W has trace 844 and e2 127464.")
print("144 exact variations verified, including 48 weighted menus and 48 trace-one anchors.")
