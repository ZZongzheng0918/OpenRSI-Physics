"""Exact root Bernstein net for the global check. Run from this folder."""
from fractions import Fraction as F
from pathlib import Path
import runpy
import json
from itertools import product
from math import comb
lib=runpy.run_path(str(Path(__file__).with_name('domino10_center.py')))
P=lib['P']
H=lib['gram']()
x=list(map(F,"0.0208924 0.0737903 -0.1727095 0.1316324 -0.2189177 0.8162816 -0.9890485 0.3853301 0.2193209 -0.2683483 -0.5041876 1.0669909 -0.7105650".split()))
S=2**36
def polys():
    s,t,r,w=[P(1,64**k) for k in range(4)]
    L=F(3,2)*s; a=(1+3*t)*F(1,4)
    B=(r-1)*F(1,2); C=(2*w-1)*F(1,8)
    b=2*a+B; c=(C+F(3,2)*b-a)*F(1,6)
    h=L-1
    m=a-L+L*L*F(1,3)
    i=B*F(1,2)+L*F(1,3)-L*L*F(1,6)
    j=C+L*L*F(1,30)
    z=[m-h*h*F(1,3),i+h*h*F(1,6),j-h*h*F(1,30)]
    ent=x[0]*(sum(H[k][l]*z[k]*z[l] for k in range(3) for l in range(3))-h*h*F(1,2))
    u=1+3*L*(a-1)
    v=F(3,2)+6*L*((1-L)*(a-1)+L*(b*F(1,4)-F(1,2)))
    ud=3*(1-b);vd=6*((1-L)*(1-b)+L*(a-5*c))
    T=F(3,4)+x[8]*v+x[9]*u+x[10]*v*v+x[11]*u*v+x[12]*u*u
    Td=(x[8]+2*x[10]*v+x[11]*u)*vd+(x[9]+x[11]*v+2*x[12]*u)*ud
    fd=(2*x[1]*v+x[2]*u+3*x[4]*v*v+2*x[5]*v*u+x[6]*u*u)*vd+(2*x[3]*u+x[2]*v+3*x[7]*u*u+2*x[6]*u*v+x[5]*v*v)*ud
    X=2*a*(b*T-L*a*Td)
    Z=F(2,3)*((3-2*L)*a*T+L*(-F(4,9)*Td+(b+1)*F(1,2)+fd-ent))
    return X,Z
def bern(P,D,up):
    a={tuple(lib['decode'](key)):F(c,P.q) for key,c in P.x.items()}
    for axis,n in enumerate(D):
        out={}
        for idx,v in a.items():
            j=idx[axis]
            for k in range(j,n+1):
                address=idx[:axis]+(k,)+idx[axis+1:]
                out[address]=out.get(address,F(0))+v*F(comb(k,j),comb(n,j))
        a=out
    return [int(-((-S*a.get(idx,0))//1) if up else S*a.get(idx,0)//1) for idx in product(*(range(i+1) for i in D))]
def main():
    X,Z=polys()
    D=[max(lib['decode'](key)[k] for p in [X,Z] for key in p.x) for k in range(4)]
    data=[D,bern(X,D,False),bern(Z,D,True)]
    path=Path(__file__).with_name("profile11_net.json")
    net=json.dumps(data,separators=(',',':'))+'\n'
    if path.exists():
        if path.read_text()!=net: raise ArithmeticError('initial net mismatch')
    else:path.write_text(net)
    print("PASS exact net",D,len(data[1]),max(abs(x) for row in data[1:] for x in row))
if __name__=='__main__':main()
