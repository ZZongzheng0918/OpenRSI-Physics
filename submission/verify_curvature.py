"""Companion to verify_stronger.py for the sharper heat curvature bound."""
from pathlib import Path
import json, sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_stronger as base
from fractions import Fraction as Fr
from verify_stronger import Q,S,up,scalar
if not __debug__:
    raise RuntimeError("run without -O")

from functools import lru_cache
from math import isqrt
@lru_cache(None)
def disk(x):
    # Lower bound for |F_B(1.12 x)| in units S.
    p,q=x.numerator*112,x.denominator*100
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
        loss=0
        for p,w in pairs:
            if p<0:
                t=-Fr(p,100)/u
                f=1-Fr(2257,1000)*t
                if f>0:
                    m=max(0,Fr(73,100)-Fr(115,1000)/f)
                    loss+=w*m*(-Fr(p,100)/v)**2
        left+=int(loss*S/(2*Q))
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
        assert 2250<=l<h<=17000 and 0<=j<k<=1024
    cuts=sorted({2250,17000}|{x for l,h,*_ in rows for x in (l,h)})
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
    print('PASS x in [2.25,17], 1.12 <= r <= 1.17, all phases in [0,pi/2]')
    print('boxes',len(rows),'spectral nodes per box',len(base.grid),'frequency leaves',n)
    print('minimum nodal surplus after interpolation allowance >=',slack,'/',Q*S)
    print('minimum accepted projected gap >=',gap,'/',S)
if __name__=='__main__':
    check(json.loads(Path(__file__).with_name('curvature.json').read_text()))
