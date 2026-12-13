"""Exact tensor polynomial expansion for a frozen weak velocity certificate."""
from fractions import Fraction as F
from pathlib import Path
import sys,json,struct
p=Path(__file__).resolve().parent
def axis(T,i,d):
    # Return only the three polynomials with support on knot cell i.
    # Coordinates t are centered on the cell, with -1 <= t <= 1.
    mid,h=(T[i]+T[i+1])/2,(T[i+1]-T[i])/2
    t=[T[0]]*2+T+[T[-1]]*2
    a={i+2:[F(1)]}
    for k in (1,2):
        b={}
        for j,P in a.items():
            width=t[j+k]-t[j]
            for n,c,der in ((j,mid-t[j],h),(j-1,t[j+k]-mid,-h)):
                q=b.setdefault(n,[F(0)]*(k+1))
                for l,z in enumerate(P):
                    q[l]+=c*z/width
                    q[l+1]+=der*z/width
        a=b
    for _ in range(d):
        a={j:[(r+1)*z/h for r,z in enumerate(P[1:])] for j,P in a.items()}
    return a
def blocks(data):
    y=[F(u) for u in data['y']];z=[F(u) for u in data['z']]
    if any(T[0]!=0 or not all(a<b for a,b in zip(T,T[1:])) for T in (y,z)):raise ValueError()
    ny=len(y);nz=len(z)
    v=data['v']
    if len(v)!=ny*nz+(ny-2)*(nz-1) or any(type(a)!=int for a in v):raise ValueError()
    def val(i,j,k):
        if k==0:return v[i*nz+j] if 0<=i<ny and 0<=j<nz else 0
        return v[ny*nz+(i-1)*(nz-1)+j] if 1<=i<ny-1 and 0<=j<nz-1 else 0
    for i in range(ny-1):
        for j in range(nz-1):
            row=[(y[i]+y[i+1])/2,(y[i+1]-y[i])/2,(z[j]+z[j+1])/2,(z[j+1]-z[j])/2]
            def deriv(k,dy,dz):
                a=[F(0)]*9
                for ii,P in axis(y,i,dy).items():
                    for jj,Q in axis(z,j,dz).items():
                        c=F(val(ii,jj,k),10**12)
                        for u,b in enumerate(P):
                            for l,q in enumerate(Q):a[3*u+l]+=c*b*q
                return a
            row.extend(-a for a in deriv(1,1,1))
            row.extend(deriv(0,1,0))
            row.extend(deriv(0,0,1))
            row.extend(a-b for a,b in zip(deriv(1,0,2),deriv(1,2,0)))
            yield row
def enc(x):
    u=float(x)
    if abs(F(u)-x)>abs(x)*F(1,10**15) or (x and abs(u)<1e-60):raise ArithmeticError(x)
    return struct.pack('>d',u).hex()
def freeze(path,dest):
    import numpy as np
    src=np.load(path)
    w=src['v']/np.max(abs(src['v']))
    # All vector coefficients are exact multiples of 10^-12.
    data=dict(y=[str(F(float(a))) for a in src['T0']],z=[str(F(float(a))) for a in src['T1']],
          v=[round(float(a)*1.e12) for a in w])
    dest.write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':
    if len(sys.argv)>3:freeze(p/sys.argv[3],p/sys.argv[1])
    doc=json.loads((p/sys.argv[1]).read_text())
    s=[' '.join(map(enc,row)) for row in blocks(doc)]
    (p/sys.argv[2]).write_text(str(len(s))+'\n'+'\n'.join(s)+'\n')
    print('expanded',len(s),'rectangles')
