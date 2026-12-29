"""Redundant exact arithmetic tests for the geometric formulas and the initial net."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json
import runpy

here = Path(__file__).resolve().parent
net = runpy.run_path(str(here/'profile11_net.py'))

def check(x):
    if not x:
        raise ArithmeticError("cross-check failed")

def integral(poly, j, end):
    return sum(c*end**(j+i+1)/(j+i+1) for i,c in enumerate(poly))

def geometry(s,t):
    r = 1-s
    m = 1-t*t*s*s
    k = (m-2*t*r)/(r*r)
    lhs = [integral([1,0,-t*t],j,s) + integral([0,2*t,k],0,r)
           - (j*integral([0,2*t,k],1,r) if j else 0)
           + (integral([0,2*t,k],2,r) if j==2 else 0) for j in range(3)]
    a = (1+t+(1-t)*(2*s+t*s*s))/3
    d = (6*s*s-3*t*t*s**4+4*s*(m*r+t*r*r)+m*r*r+2*t*r**3)/12
    c = s**3/3-t*t*s**5/5+2*t*(r*r/2-2*r**3/3+r**4/4)+(m-2*t*r)*r*(F(1,3)-r/2+r*r/5)
    check(lhs==[a,d,c])
    check(4*d-2*a==(3*s-1)*a-s-s*s+t*r**3/3+t*t*s**3/3)
    check(3*a==1+2*s+t*r*r-t*t*s*s)
    a,d,c = [integral([F(1),-2*s,s*s-t*t],j,F(1)) for j in range(3)]
    check(3*a==3-3*s+s*s-t*t and 4*d-2*a==a-1+s/3)
    check(c==F(1,3)-s/2+(s*s-t*t)/5)

def direct():
    D,lo,hi = json.loads((here/'profile11_net.json').read_text())
    check(D==[6,4,3,2])
    for is_upper,(poly,bounds) in enumerate(zip(net['polys'](),(lo,hi))):
        terms=[(net['lib']['decode'](a),b) for a,b in poly.x.items()]
        # Direct tensor formula with an integer common denominator.
        from math import factorial
        q=poly.q
        for d in D:
            q*=factorial(d)
        rows=[[[comb(k,j)*factorial(j)*factorial(d-j) for j in range(d+1)]
               for k in range(d+1)] for d in D]
        check(len(bounds)==420)
        for ks,h in zip(product(*(range(d+1) for d in D)),bounds):
            v=0
            for js,b in terms:
                for axis in range(4):
                    b*=rows[axis][ks[axis]][js[axis]]
                v+=b
            error=(v<<36)-h*q
            check(0<=(-error if is_upper else error)<q)

if __name__=="__main__":
    # After integration the displayed identities have degree <=5 in
    # the shape parameter and <=2 in mu. The grid avoids s=1.
    for i,j in product(range(7),range(4)):
        geometry(F(i,7),F(j,3))
    print("PASS envelope integrals, tangency and upper graph identities")
    direct()
    print("PASS all 840 directed roundings by direct tensor summation")
