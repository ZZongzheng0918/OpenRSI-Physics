"""Produce exact outward ceilings for the spectrum needed in inner4.md."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_profiles import r,poly,rn,m
from verify_triples import C,R,q,grid,modes,ctx
ctx.prec=220
if not __debug__: raise RuntimeError("Assertions required")
def cell(l,h):
    lo=q(l);hi=q(h)
    w=(lo**2+hi**2)/2
    eps=(hi**2-lo**2)/(2*w)
    N=(4*h+999)//1000
    ds,db,L,U,W,A=modes(lo,hi,N)
    phase=C(0,(A.imag/A.real).atan()).exp()
    assert A.real>0 and 1+db[1].real>q(650)*hi
    p=[r*b for b in poly(1,w)]
    def cost(i):
        return eps*ds[i][0].imag.sqrt()/(1-eps)
    def row(n):
        g=L[n]
        b=(phase*g).real.lower()
        assert b>0
        costL=abs(g)**2/(n*b)
        f=poly(n,w)
        T=[y-x for x,y in zip(f,p)]
        E=cost(n)+cost(1)
        Y=(n*rn([type(z)(list(z)[1:]) for z in f])+cost(n)/R(2).sqrt())/b.sqrt()
        V=(rn([z.derivative() for z in T])+E/R(2).sqrt())/b.sqrt()
        Z=(hi*rn(T)+E*hi/w.sqrt())/b.sqrt()
        M=hi*db[0].imag.sqrt()/(abs(db[0])*lo*b.sqrt())
        return [m(y) for y in (Y,V,Z,M,costL)]
    return [l,h,[row(n) for n in range(2,N+1)]]
if __name__=="__main__":
    data=[]
    for a,b in [(4690,6000),(6000,10000),(10000,16000),(16000,22000),(22000,30000),(30000,33200)]:
        for l,h in grid(a,b):
            data.append(cell(l,h))
        print("PASS profiles",a,b,len(data),flush=True)
        Path(__file__).with_name("inner4_profiles.json").write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
