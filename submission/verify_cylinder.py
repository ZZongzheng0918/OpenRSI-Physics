"""Additional Hessian bound for PC-90962. Python 3.10+, integers only."""
from pathlib import Path
import sys
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_hessian as H
H.N=256
H.LAST=135
S=H.S
assert H.STEPS==4
def verify(i):
    v=H.enclose(i)
    x,y,r=v[1]
    a,b,t=v[2]
    X,Y=x+S,y
    U,V=a+2*S,b
    assert min(X,Y,U,V)>0
    e=r*(U+V)+t*(X+Y)+r*t
    lo=U*X+V*Y-e
    hi=abs(V*X-U*Y)+e
    assert lo>0
    rhs=273*S*((X+r)**2+(Y+r)**2)
    k=isqrt(2500*i)
    for m in range(2,H.LAST+1):
        if 1600*m*m>441*(i+1): break
        f,g,h=v[m]
        a1=f-x-h-r
        a2=abs(g-y)+h+r
        assert a1>0 and 10*k*(lo*a1-hi*a2)>rhs*(m*m-1),(i,m)
if __name__=='__main__':
    for a,b in [(28,48),(48,80),(80,104),(104,128)]:
        for i in range(4*a*a,4*b*b):
            verify(i)
        print("PASS k in",a,b,"closed cells",4*(b*b-a*a),flush=True)
    print("PASS 62400 cells, 2 <= m <= 1.05 k, projected coefficient >= 0.273 (m^2-1)/k")
