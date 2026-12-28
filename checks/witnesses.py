"""Replay rational witnesses from both decision paths using all principal minors.
No Z3 or numerical linear algebra is needed. The witnesses prove attainment,
not uniqueness or infeasibility. See the paper for the analytic certificates.
"""
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

base = Path(__file__).resolve().parents[1]


def number(s):
    if s.startswith("(- "):
        return -number(s[3:-1])
    if s.startswith("(/ "):
        a,b = s[3:-1].split()
        return Q(a)/Q(b)
    return Q(s)


def determinant(M):
    if not M:
        return 1
    return sum((-1)**j*y*determinant([r[:j]+r[j+1:] for r in M[1:]])
               for j,y in enumerate(M[0]) if y)


def psd(M):
    for k in range(1,len(M)+1):
        for S in combinations(range(len(M)),k):
            assert determinant([[M[i][j] for j in S] for i in S]) >= 0


def verify(values, fidelity, menu):
    a,d,h,e,g,j,u,v,w = map(number,values)
    F = number(fidelity)
    assert F+a+d+h == 1
    A = [[a,e,g],[e,d,j],[g,j,h]]
    E = [[0,w,-v],[-w,0,u],[v,-u,0]]
    b = [u,v,w]
    psd([[F]+b]+[[b[i]]+r for i,r in enumerate(A)])
    psd([A[i]+[-x for x in E[i]] for i in range(3)]+[E[i]+A[i] for i in range(3)])
    for row in menu:
        loss = weight = 0
        for coeff,*n in row["probes"]:
            n = list(map(Q,n))
            assert sum(t*t for t in n)==1 and Q(coeff)>=0
            weight += Q(coeff)
            survival = F+sum(2*n[i]*b[i]+sum(n[i]*n[k]*A[i][k] for k in range(3))
                             for i in range(3))
            assert 0 <= survival <= 1
            loss += Q(coeff)*(1-survival)
        assert weight == 1 and loss == Q(row["loss"])


jobs = json.loads((base/"examples.json").read_text())
data = json.loads((base/"records/qubit.json").read_text())
assert len(jobs) == len(data) == 20
count = 0
for job in jobs:
    entry = data[job["name"]]
    assert entry["status"] == job["expect"]
    if entry["status"] == "incompatible":
        continue
    verify(entry["coordinates"],entry["fidelity"],job["rows"])
    count += 1
    if entry["status"] == "variable":
        assert number(entry["other"]) != number(entry["fidelity"])
        verify(entry["other_coordinates"],entry["other"],job["rows"])
        count += 1
    else:
        assert number(entry["fidelity"]) == Q(job["forced"])

# For the two-statistic equality family, test both saturating blocks using
# 99 rational r>1. Compare against the two measured quantities.
for k in range(1,100):
    r = 1+Q(k,10)
    w = r/(2+2*r*r)
    a = h = w/r
    F = d = r*w
    Y, Zp, Zm = a+h,a+d-2*w,a+d+2*w
    assert F+a+d+h == 1 and a*d == h*F == w*w
    assert 1+(r*r-1)*Y+r*(Zp-Zm) == 0
    assert 0 < Zp < Zm < 1
assert count==25
print(count, "exact feasible witnesses over 20 jobs, all principal minors checked.")
print("99 equality-family checks passed. Feasibility replay does not certify UNSAT.")
