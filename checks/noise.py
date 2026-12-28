"""Verify the two error bounds and the small-perturbation control with exact fractions."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json


def det(A):
    if not A:
        return 1
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,a in enumerate(A[0]) if a)


def check_psd(A):
    for k in range(1,len(A)+1):
        for sub in combinations(range(len(A)),k):
            assert det([[A[i][j] for j in sub] for i in sub])>=0


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


case,=json.loads((Path(__file__).resolve().parents[1]/"review.json").read_text())
rows=case["rows"]
losses=[Q(r["loss"]) for r in rows]
n=[list(map(Q,r["probes"][0][1:])) for r in rows]
v=[2,-1,-1]
# For a lower bound form m I - sum c_j M_j. For an upper bound reverse the sign.
for c,m,sign,expected,bound in [
        ([10,6,-50,-99,77,22],27,1,(149,366),Q(88,9)),
        ([18,30,-50,9,25,54],31,-1,(79,30),Q(6))]:
    assert dot(c,losses)/m==Q(3,5)
    assert Q(sum(map(abs,c)),m)==bound
    a,b,h=[sign*dot(c,t) for t in zip(*n)]
    E=[[0,h,-b],[-h,0,a],[b,-a,0]]
    D=[[sign*((m-sum(c))*(i==j)+dot(c,[p[i]*p[j] for p in n]))
        for j in range(3)] for i in range(3)]
    C=[D[i]+[-t for t in E[i]] for i in range(3)] + [E[i]+D[i] for i in range(3)]
    assert all(dot(r,v+[0,0,0])==dot(r,[0,0,0]+v)==0 for r in C)
    check_psd(C)
    t=sum(D[i][i] for i in range(3))
    e=sum(D[i][i]*D[j][j]-D[i][j]**2-E[i][j]**2 for i,j in combinations(range(3),2))
    assert (t,e)==expected
print("Two rational Loewner bounds: all 126 nonempty principal minors and both kernels passed.")
print("F_e lies between 2/5 - 6 eps and 2/5 + (88/9) eps for the six-ray data.")


def mean(A,n):
    return sum(A[i][i] for i in range(3))-dot(n,[dot(r,n) for r in A])


for k in range(3,103):
    s=Q(1,2**k)
    values=[]
    for u in (s,-s):
        A=[[u*u,0,3*u/8],[0,u*u,0],[3*u/8,0,Q(1,2)+u]]
        check_psd(A)
        val=1-sum(A[i][i] for i in range(3))
        assert val>0
        values.append(val)
        assert mean(A,[0,0,1])==2*s*s
        assert mean(A,[Q(3,5),0,Q(4,5)])==Q(9,50)+41*s*s/25
    assert values[1]-values[0]==2*s
print("100 paired examples of square-root sensitivity passed.")
