"""Bounds for the first response on the logarithmic cylinder."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_triples import q,modes,grid,R,C,ctx
from flint import arb_poly as P
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=176
r=P([0,1])
def poly(n,w):
    c=[C(1)]
    for i in range(1,91):
        c.append(c[-1]*C(0,w)/(4*i*(n+i)))
    assert abs(c[-1]) < R(10)**(-42)
    den=sum(c)
    assert abs(den)>q(990)
    co=[z/den for z in c]
    return tuple(P([0]*n+[e for z in co for e in [getattr(z,part),0]]) for part in ('real','imag'))
def rn(A):
    z=(r*(A[0]**2+A[1]**2)).integral()(1)
    return abs(z).sqrt()+R(10)**(-20)
def cell(l,h):
    lo=q(l);hi=q(h)
    w=(lo**2+hi**2)/2
    eps=(hi**2-lo**2)/(2*w)
    N=(4*h+999)//1000
    ds,db,L,U,W,A=modes(lo,hi,N)
    phase=C(0,(A.imag/A.real).atan()).exp()
    assert (C(0,1)*w/ds[0][0]).real>q(6)*100*hi
    assert 1+db[1].real>q(650)*hi
    p=[r*b for b in poly(1,w)]
    def cost(i):
        return eps*ds[i][0].imag.sqrt()/(1-eps)
    for n in range(2,N+1):
        g=L[n]
        b=(phase*g).real.lower().sqrt()
        f=poly(n,w)
        T=[y-x for x,y in zip(f,p)]
        E=(cost(n)+cost(1))
        Y=(n*rn([P(list(z)[1:]) for z in f])+cost(n)/R(2).sqrt())/b
        V=(rn([z.derivative() for z in T])+E/R(2).sqrt())/b
        Z=(hi*rn(T)+E*hi/w.sqrt())/b
        M=hi*db[0].imag.sqrt()/(abs(db[0])*lo*b)
        yield (n,Y,V,Z,M)
def m(x):
    return int((x*1000).upper().ceil().unique_fmpz())
if __name__=='__main__':
    for a,b in [(4690,6000),(6000,10000),(10000,16000),(16000,22000)]:
        rows=[[0]*4 for _ in range(5)]
        for l,h in grid(a,b):
            for n,*v in cell(l,h):
                j=0 if n==2 else 1 if n==3 else 2 if n<=6 else 3 if 1000*n<=h else 4
                rows[j]=[max(m(x),y) for x,y in zip(v,rows[j])]
        print(a,b,rows,flush=True)
