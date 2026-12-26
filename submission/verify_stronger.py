"""Independent integer verifier for the global comparison. Python 3.10+, no packages."""
import json
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Fr
from math import isqrt

if not __debug__:
    raise RuntimeError("run without -O")
Q=10**7
S=10**15
N=256
# y = lambda / omega, breakpoints as integer numerator and denominator.
grid=[(n,N*256) for n in range(1,N)]
for i in range(-8,20):
    grid.extend((n<<max(i,0),N<<max(-i,0)) for n in range(N,2*N))
grid.append((1<<20,1))

def up(n,d):
    return -((-n)//d)

def exp_bounds(u,v):
    if u>=64*v:
        return 0,1
    d=128*v
    lo=hi=p=q=S
    for m in range(1,17):
        p,q=p*u//(m*d),up(q*u,m*d)
        if m%2: lo,hi=lo-q,hi-p
        else: lo,hi=lo+p,hi+q
        if m==15: lower=lo
    lo=max(0,lower)
    for _ in range(7):
        lo,hi=lo*lo//S,up(hi*hi,S)
    return lo,hi

@lru_cache(None)
def tab(p):
    a=[]; b=[]
    for n,d in grid:
        u=n*p*p
        v=d*10000
        l,h=exp_bounds(u,v)
        a.append(l)
        if u>=64*v:
            # u^2 exp(-u) decreasing, 4096*S < 2^64.
            b.append(-1)
        else:
            t=u*(v-2*u)
            b.append(t*(l if t>=0 else h)//(2*v*v))
    return a,b

def scalar(j,k,row):
    c,a,pairs=row
    assert c>0 and a>=0 and all(10<=abs(p)<=400 and w>0 for p,w in pairs)
    s=j+k; t=2048
    C,D,T=t*t-s*s,2*t*s,t*t+s*s
    h=sum(w for p,w in pairs if p>0)
    g=sum(w for p,w in pairs if p<0)
    assert c*S-g>up(Q*S,2**20)
    n0,d0=grid[0]
    # 0<=y<=n0/d0: heat >=1-16y, all g nonnegative.
    assert ((c+h)*d0*n0+a*d0*d0-16*h*n0*n0)*T>=Q*(C*d0+D*n0)*n0
    cols=[(tab(abs(p))[int(p<0)],w) for p,w in pairs]
    M=2*Q+2*h+20*g
    margin=up(S*M,8*N*N)
    worst=10**99
    for i,(n,d) in enumerate(grid):
        val=c*S+(a*d*S)//n+sum(col[i]*w for col,w in cols)
        rhs=up(Q*S*d*(C*d+D*n),T*(n*n+d*d))
        worst=min(worst,val-rhs-margin)
    assert worst>=0,('spectral failure',j,k,row,worst)
    return worst

@lru_cache(None)
def disk(x):
    # Lower bound for |F_B(min(1.17 x,x+2))| in units S.
    p,q=min(117*x.numerator,100*(x.numerator+2*x.denominator)),x.denominator*100
    f=p**4; h=16*q**4
    l=u=den=S*S
    num=0
    for j in range(1,65):
        b=h*j*j*(2*j)*(2*j-1)
        l,u=l*f//b,up(u*f,b)
        num+=l*j//(j+1)
        den+=u
    return isqrt(S*S*num//den)

def verify_x(l,h,j,k,row):
    c,a,pairs=row
    c+=sum(w for p,w in pairs if p>0)
    # 4/sqrt(pi)>2.25675 and 2 log(2)<1.387
    b=sum(w*p*225675 for p,w in pairs if p>0)
    d=sum(w*p*p*1387 for p,w in pairs if p>0)
    def major(x):
        m,n=x.numerator,x.denominator
        return up(S*(6*n*n*(Q*c*m*m-b*m*n+d*n*n)+Q*a*m**4),6*n*n*m*m*Q*Q)
    E=2*1024**2
    def split(u,v,z):
        left=disk(u)*(E-(k-j)**2)//E
        gap=left-max(major(u),major(v))
        if gap>0: return 1,gap
        assert z<24,('frequency failure',l,h,j,k,u,v,gap)
        m=(u+v)/2
        n,s=split(u,m,z+1)
        o,t=split(m,v,z+1)
        return n+o,min(s,t)
    return split(Fr(l,1000),Fr(h,1000),0)

def check(rows):
    def integer_tree(z):
        return type(z) is int or (type(z) is list and all(map(integer_tree,z)))
    assert integer_tree(rows)
    for l,h,j,k,row in rows:
        assert 1000<=l<h<=36000 and 0<=j<k<=1024
    cuts=sorted({1000,36000}|{x for l,h,*_ in rows for x in (l,h)})
    for u,v in zip(cuts,cuts[1:]):
        end=0
        for j,k in sorted((j,k) for l,h,j,k,row in rows if l<=u and v<=h):
            assert j==end
            end=k
        assert end==1024
    n=0
    gap=slack=10**50
    for l,h,j,k,row in rows:
        slack=min(slack,scalar(j,k,row))
        count,m=verify_x(l,h,j,k,row)
        n+=count
        gap=min(gap,m)
    print('PASS x in [1,36], k >= min(1.17x,x+2), all phases in [0,pi/2]')
    print('boxes',len(rows),'spectral nodes per box',len(grid),'frequency leaves',n)
    print('minimum nodal surplus after interpolation allowance >=',slack,'/',Q*S)
    print('minimum accepted projected gap >=',gap,'/',S)
if __name__=='__main__':
    check(json.loads(Path(__file__).with_name('stronger.json').read_text()))
