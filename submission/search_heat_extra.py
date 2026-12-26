"""Find trial weights only. Run verify_heat_extra.py for a rigorous check."""
from pathlib import Path
import os
import json
from functools import lru_cache
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import linprog
from scipy.special import iv

Q = 10**7
# Each interval in r uses the same weights.
REGIONS = [(1.06, 1.07), (1.07, 1.12)]
P = np.r_[np.arange(10, 151, 5), 160, 180, 200, 230, 260, 300, 350, 400]
p = P / 100.
def sample(n):
    return np.r_[np.arange(1,n)*2.**(-8)/n,
                 np.outer(2.**np.arange(-8,20),1+np.arange(n)/n).ravel(), 2.**20]
def table(y):
    u = y[:,None] * p**2
    l = np.exp(-u)
    return np.column_stack([np.ones_like(y), 1/y, l, l*u*(.5-u),
                            l*(1+u), l*(1+u-2*u*u)])

def tail(z):
    return 1.129*z*(1+z*z)/(2+z*z)*np.exp(-1/z**2)
def rhs(x,hi):
    z = p/x
    extinct = tail(2*z) + .847*z**3*np.exp(-1/z**2)
    return np.r_[1,x*x/6,1-2.25675*z+1.387*z*z,
                 -.5*np.maximum(0,(z/hi)**2-extinct),
                 1-1.128375*z+tail(z), 1-2.25675*z+tail(2*z)]
@lru_cache(None)
def disk(k):
    z = k*(1+1j)/np.sqrt(2)
    return abs(iv(2,z)/iv(0,z))

Y = sample(18)
A = table(Y)
fine = sample(256)
T = table(fine)
G = np.array([0.,0.] + [2.]*len(P)+[20.]*len(P)+[3.]*len(P)+[36.]*len(P))
def solve(l,h,j,k):
    x = np.sqrt(l*h)/1000
    t = (j+k)/2048
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    def goal(y):
        return (c+s*y)/(1+y*y)
    b = rhs(x,REGIONS[0][1])
    sol = linprog(b, -A, -goal(Y), bounds=[(3.e-6,None),(0,None)] + [(0,6)]*(4*len(P)),
                  method="highs",options={"primal_feasibility_tolerance":1e-8})
    if not sol.success:
        raise RuntimeError(sol.message)
    w = np.maximum(0,np.rint(sol.x*Q)).astype(np.int64)
    ids = np.flatnonzero(w)
    d = np.max(goal(fine)-np.sum(T[:,ids]*(w[ids]/Q),axis=1))
    w[0] += int(np.ceil(Q*(max(0.,d)+(2+G@w/Q)/(8*256**2)+.000002)))
    e = 1-.5*((k-j)/1024)**2
    def gap(x):
        return min(e*disk(lo*x)-w@rhs(x,hi)/Q for lo,hi in REGIONS)
    row = [l,h,j,k,int(w[0]),int(w[1]),
           [[int(i//len(P)),int(P[i%len(P)]),int(w[2+i])] for i in ids[ids>=2]-2]]
    return min(gap(a/1000) for a in [l,(l+h)/2,h]),gap(x),row

rows = []
def recurse(l,h,j,k):
    slack,mid,row = solve(l,h,j,k)
    if slack > .00008 and mid > .00008:
        rows.append(row)
        return
    if h-l<=2 and k-j<=2:
        raise RuntimeError([slack,mid,row])
    if h-l>2 and (k-j<=2 or (h-l)/(h+l)*.8>(k-j)/1024 or (mid>.0005 and slack<-.002)):
        m=(l+h)//2
        recurse(l,m,j,k)
        recurse(m,h,j,k)
    else:
        m=(j+k)//2
        recurse(l,h,j,m)
        recurse(l,h,m,k)

if __name__ == "__main__":
    cuts = [2400,2650,3200,3800,4200,4500,4850,5300,6000,7500,10000,14000,20000,28000,40000]
    bins = list(zip(cuts,cuts[1:]))
    for lo,hi in sorted(bins,key=lambda lh:abs(lh[0]-4500)):
        recurse(lo,hi,0,1024)
        print("covered", lo, hi, "total boxes",len(rows),flush=True)
    Path(__file__).with_name("heat_extra.json").write_text(
        "[\n"+",\n".join(json.dumps(a,separators=(",",":")) for a in sorted(rows))+"\n]\n", encoding="utf-8")
