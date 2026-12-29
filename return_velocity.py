"""Pointwise implications at an axial tangent of a common optimizer."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
import verify as v
import endpoint_check as ep

def div(poly,sign):
    # divide by p + sign*q
    src=poly.terms.copy()
    vals={}
    while src:
        i,j=max(src)
        v.require(i>0)
        c=src.pop((i,j))
        vals[i-1,j]=c
        t=src.get((i-1,j+1),0)-sign*c
        if t:src[i-1,j+1]=t
        else:src.pop((i-1,j+1),None)
    return ep.Poly(vals)

def cert(poly):
    n=max(max(i,j) for i,j in poly.terms)
    return v.certify(poly.terms,n,F(".15"))

def test():
    D,P,Q=ep.connection()
    X,Y=P[0]+Q[0],P[1]+Q[1]
    U,V=div(Q[0]-P[0],1),div(div(P[1]-Q[1],1),-1)
    print('forward, lateral s',cert(14*D-100*X),cert(14*D+100*X),cert(-100*Y-31*D))
    print('d coefficients',cert(U),cert(V),cert(16*D-100*U),cert(46*D-1000*V))
    ck=v.require
    ck(F(".16")/F(".97")<F(".165"))
    ck(F(".046")/F(".97")**2<F(".049"))
    ck(F(".531")-F(".0477")/F(".24")<F(".333"))
    ck(F(".333")/(1-F(".08")**2/2)<F(".335"))
    ck(F(".31")-F(".14")*F(".081")>F(".295"))
    ck(F(".165")*F(".335")<F(".056"))
    ck(F(".013468")/F(".785")<F(".131")**2)
    ck(F(".131")**2+2*F(".131")*F("2.324")*F(".081")<F(".067"))
    ck(18**2*F("1.36")*(F(".104")**2+F(".24")**2+F(".067"))<F("7.8")**2)
    ck((1-F(".28583")*F(".056")*F(".104")*F("7.8")/F(".295"))*F(".089")>F(".085"))
    print('PASS: |d-a s_dot| > .085')

if __name__=='__main__':test()
