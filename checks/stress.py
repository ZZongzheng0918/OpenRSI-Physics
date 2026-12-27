"""Independent n=2 rational stress test for the signed readout in C."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

sweep = runpy.run_path(str(Path(__file__).with_name("sweep.py")))
state, solve = sweep["state"], sweep["solve"]
elems = [(0,1,3),(4,3,1),(1,2,4),(5,4,2),
         (3,4,6),(7,6,4),(4,5,7),(8,7,5)]
c = [Q(z,4) for z in (1,0,-1,0,0,0,-1,0,1)]


def dot(x,y):
    return sum(u*v for u,v in zip(x,y))


def gap(t,lam):
    K = [[Q(0) for _ in range(9)] for _ in range(9)]
    for k,(a,b,d) in zip(t,elems):
        for i in [b,d]:
            K[a][a]+=k/2
            K[i][i]+=k/2
            K[a][i]-=k/2
            K[i][a]-=k/2
    x = state(t)
    y = [Q(0)]+solve([r[1:] for r in K[1:]],c[1:])
    assert [dot(r,y) for r in K]==c
    delta = 0
    for k,(a,b,d) in zip(t,elems):
        X = [2*(x[i]-x[a]) for i in (b,d)]
        Y = [2*(y[i]-y[a]) for i in (b,d)]
        sign = 1 if k==1 else -1
        delta += k*max(0,lam**2*dot(X,X)-14*lam*sign*dot(X,Y)+dot(Y,Y))/(8*48*lam)
    return dot(c,x)+delta


def check():
    if not __debug__:
        raise SystemExit("Enable assertions")
    ends = list(product([Q(1),Q(4,3)],repeat=8))
    more = [[1+Q(((i+8)*(j+5)+j*j)%31,3*31) for j in range(8)] for i in range(31)]
    values = [dot(c,state(t)) for t in ends+more]
    for lam in [Q(1,4),Q(3,4),Q(2)]:
        bounds = [gap(t,lam) for t in ends]
        assert min(bounds)>=max(values)
        print("n=2 C: 256 corner bounds vs 287 feasible designs, lambda",lam,
              "max sampled readout",max(values),"min certified upper readout",min(bounds))


if __name__=="__main__":
    check()
