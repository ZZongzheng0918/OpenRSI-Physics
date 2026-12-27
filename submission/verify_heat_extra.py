"""Integer certificate for heat_extra.md. Python 3.10+, standard library only."""
from fractions import Fraction as F
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without -O")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_stronger import Q, S, N, grid, exp_bounds, up
assert (Q,S,N)==(10**7,10**15,256)
assert len(grid)==7424
REGIONS = [(F(106,100), F(107,100)), (F(107,100), F(112,100))]
CURVE = (2,20,3,36)

@lru_cache(None)
def disk(k):
    """Truncated lower bound for S times |F_B(k)|."""
    f = k.numerator**4
    h = 16*k.denominator**4
    lo = hi = den = S*S
    num = 0
    for j in range(1,65):
        div = h*j*j*(2*j)*(2*j-1)
        lo,hi = lo*f//div,up(hi*f,div)
        num += lo*j//(j+1)
        den += hi
    return isqrt(S*S*num//den)

@lru_cache(None)
def columns(p):
    """L, J, (1+u)L, (1+u-2u^2)L, rounded down in units 1/S."""
    col = ([],[],[],[])
    for n,d in grid:
        u,v = n*p*p,d*10000
        if u>=64*v:
            for a,t in zip(col,(0,-1,0,-1)):
                a.append(t)
            continue
        lo,hi = exp_bounds(u,v)
        t = u*(v-2*u)
        z = v*(v+u)-2*u*u
        col[0].append(lo)
        col[1].append(t*(lo if t>=0 else hi)//(2*v*v))
        col[2].append((v+u)*lo//v)
        col[3].append(z*(lo if z>=0 else hi)//(v*v))
    return col

def scalar(j,k,c,a,terms):
    assert c>0 and a>=0
    assert all(0<=t<=3 and 10<=p<=400 and w>0 for t,p,w in terms)
    s = j+k
    b = 2048
    C,D,T = b*b-s*s,2*b*s,b*b+s*s
    neg = sum(w for t,p,w in terms if t in (1,3))
    assert c*S-neg>up(Q*S,2**20)
    # Use the largest argument on the initial interval in each decreasing minorant.
    n,d = grid[0]
    low = c+F(a*d,n)
    for t,p,w in terms:
        u = F(n*p*p,10000*d)
        low += w*(1-u,0,1-u*u/2,1-5*u*u/2)[t]
    assert low>=F(Q*(C*d+D*n),T*d)
    M = 2*Q+sum(CURVE[t]*w for t,p,w in terms)
    margin = up(S*M,8*N*N)
    cols = [(columns(p)[t],w) for t,p,w in terms]
    worst = 10**99
    for i,(n,d) in enumerate(grid):
        val = c*S+(a*S*d)//n+sum(col[i]*w for col,w in cols)
        rhs = up(Q*S*d*(C*d+D*n),T*(n*n+d*d))
        worst = min(worst,val-rhs-margin)
    assert worst>=0, ("spectral",j,k,c,a,terms,worst)
    return worst

@lru_cache(maxsize=50000)
def tails(z):
    """Rational upper bounds for the two positive-part moments."""
    u = 1/(z*z)
    e = F(exp_bounds(u.numerator,u.denominator)[1],S)
    return F(1129,1000)*z*(1+z*z)/(2+z*z)*e, F(847,1000)*z**3*e

def frequency(l,h,j,k,c,a,terms):
    angle = F(2*1024**2-(k-j)**2,2*1024**2)
    # Keep the common constant, linear, quadratic and inverse-square
    # coefficients in the variable 1/x. Bound the remaining terms separately.
    C = c+sum(w for t,p,w in terms if t!=1)
    B = F(9027,8000)*sum(F(p,100)*w*(1 if t==2 else 2)
                          for t,p,w in terms if t!=1)
    D = F(1387,1000)*sum(F(p,100)**2*w for t,p,w in terms if t==0)
    def positive_part(x):
        return C-B/x+D/(x*x)+a*x*x/6
    def split(u,v,depth):
        upper = max(positive_part(u),positive_part(v))
        gains = [F(0) for _ in REGIONS]
        for t,p,w in terms:
            if t==0:
                continue
            z = F(p,100)/u
            if t==1:
                extinct = tails(2*z)[0]+tails(z)[1]
                for index,(_,r) in enumerate(REGIONS):
                    gains[index] += F(w,2)*max(0,(F(p,100)/(r*v))**2-extinct)
            else:
                upper += w*tails(z if t==2 else 2*z)[0]
        gap = min(angle*disk(r*u)-S*(upper-gain)/Q
                  for (r,_),gain in zip(REGIONS,gains))
        units = gap.numerator//gap.denominator
        if units>0:
            return 1,units
        assert depth<24, ("frequency",l,h,j,k,u,v,units)
        m = (u+v)/2
        n,g = split(u,m,depth+1)
        o,f = split(m,v,depth+1)
        return n+o,min(g,f)
    return split(F(l,1000),F(h,1000),0)

def check(rows):
    def integer_tree(x):
        return type(x) is int or (type(x) is list and all(map(integer_tree,x)))
    assert integer_tree(rows)
    for l,h,j,k,c,a,terms in rows:
        assert 2400<=l<h<=40000 and 0<=j<k<=1024
    cuts = sorted({2400,40000}|{z for l,h,*_ in rows for z in (l,h)})
    for u,v in zip(cuts,cuts[1:]):
        end = 0
        for j,k in sorted((j,k) for l,h,j,k,*_ in rows if l<=u and v<=h):
            assert j==end
            end = k
        assert end==1024
    leaves = 0
    margin = slack = 10**50
    for l,h,j,k,c,a,terms in rows:
        slack = min(slack,scalar(j,k,c,a,terms))
        n,m = frequency(l,h,j,k,c,a,terms)
        leaves += n
        margin = min(margin,m)
    print("PASS x in [2.4,40], r in [1.06,1.12], all phases in [0,pi/2]")
    print("boxes",len(rows),"spectral nodes per box",len(grid),"frequency leaves",leaves)
    print("minimum nodal surplus after interpolation allowance >=",slack,"/",Q*S)
    print("minimum accepted projected gap >=",margin,"/",S)

if __name__=="__main__":
    check(json.loads(Path(__file__).with_name("heat_extra.json").read_text(encoding="utf-8")))
