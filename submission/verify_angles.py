"""Reapply the scalar rows of verify_heat_extra.py at new frequencies.
First run verify_heat_extra.py to prove all of the scalar majorants.
"""
import sys
import json
from pathlib import Path
from hashlib import sha256
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_heat_extra import S, Q, up, disk, exp_bounds
if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
data = (HERE/'heat_extra.json').read_bytes()
rows = json.loads(data)
assert len(rows)==80 and (S,Q)==(10**15,10**7)
A, H = 10**6, 2**24

@lru_cache(maxsize=240000)
def tail(n,d):
    # z = n/d. Return upper bounds in units of 1/S.
    e = exp_bounds(d*d,n*n)[1]
    return (up(1129*e*n*(d*d+n*n),1000*d*(2*d*d+n*n)),
            up(847*e*n**3,1000*d**3))

def cover(l,h,r,offset,depth=0):
    # x in [l/A,h/A], k >= min(r*x,x+offset), r measured in thousandths.
    k = F(r*l,1000*A)
    if offset:
        k = min(k,F(l+offset,A))
    D = Q*disk(k)
    vals = {}
    inv = up(S*h*h,6*A*A)
    arcs = []
    for _,_,j,m,c,a,terms in rows:
        u = c*S+a*inv
        for t,p,w in terms:
            if p not in vals:
                n = p*(A//100)
                e0, e1 = tail(n,l)
                e2 = tail(2*n,l)[0]
                neg = S*9027*n//(8000*h)
                v = (S*n*n*2500//(2809*h*h)-e2-e1)
                vals[p] = (S-2*neg+up(S*1387*n*n,1000*l*l),
                           -(max(0,v)//2),
                           S-neg+e0, S-2*neg+e2)
            u += w*vals[p][t]
        if u < D:
            center = (j+m)*(H//2048)
            radius = isqrt(((D-u)*H*H-1)//(2*D))
            arcs.append((center-radius,center+radius))
    end = 0
    for left,right in sorted(arcs):
        if left > end:
            break
        end = max(end,right)
        if end >= H:
            return 1
    assert depth < 17 and h-l>1,(l,h,r,offset,end)
    mid = (l+h)//2
    return cover(l,mid,r,offset,depth+1)+cover(mid,h,r,offset,depth+1)

if __name__ == "__main__":
    print("Heat rows SHA256",sha256(data).hexdigest(),flush=True)
    for a,b,r,s in [(350,700,1055,270),(700,1000,1030,270),
                    (1000,2400,1020,270),(2400,3400,1020,0),(3400,4100,1030,0)]:
        n=cover(a*10000,b*10000,r,s*1000)
        print("PASS x/0.01",a,b,"ratio/0.001",r,"offset/0.001",s,"leaves",n,flush=True)
