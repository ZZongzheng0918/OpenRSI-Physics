"""Angle and curvature checks for the stronger necessary conditions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import *
import endpoint_check as ep

def angle():
    den,P,Q=ep.connection()
    d,N=interp()
    # Schur complement test for J - c integral heading_rate^2
    k=F(34,25)
    L=const(1,-F(3,5),F(3,5),1)
    H=const(F(8,25),0,0,F(7,100))
    G=lin((1,mm(tr(L),N)),(-1,times(d,H)))
    base=lin((1,mm(N,N)),(-1/k,mm(tr(G),G)))
    u=[(P[2]+Q[2]).terms,(P[2]-Q[2]).terms]
    A=mat(lambda i,j:mul(u[i],u[j]))
    c=F(6,1000)
    M=lin((1,times((den*den).terms,base)),(-c*k,times(mul(d,d),A)))
    n=max(max(ij) for row in M for m in row for ij in m)
    pos('angle c='+str(c),M,n,F(31,100))
    require(F(2763,200000)*F(11,14)/c<4*F(68,100)**2)
    # Use a common positive rescaling for both curvature wedges.
    f=ep.normalize([den*(y.der(0)-x.der(1))-den.der(0)*y+den.der(1)*x+2*z
                    for x,y,z in zip(P,Q,ep.bracket(P,Q))])
    C=ep.bracket([x+y for x,y in zip(P,Q)],f)
    X,Y=ep.normalize([den*(f[i]*f[2].ds2()-f[2]*f[i].ds2())-2*f[2]*C[i] for i in (0,1)])
    pair=(P[1]*Q[2]-P[2]*Q[1]).terms
    print('lateral and heading determinant',certify(pair,max(max(i) for i in pair),F(31,100)))
    # On the smaller ellipse |d|<1/2, |s|<27/100.
    def tan_bound(x,y):
        require(x-x**3/6+x**5/120<y*(1-x**2/2+x**4/24-x**6/720))
    require(F(14)*F(175,10000)<F(1,2)**2)
    require(F(4)*F(175,10000)<F(27,100)**2)
    tan_bound(F(1,2),F(55,100))
    tan_bound(F(27,100),F(28,100))
    tan_bound(F(68,100),F(5,6))
    tan_bound(F(3,10),F(31,100))
    def walk(M,a,b,c,d,depth=0):
        corners=list(product([a,b],[c,d]))
        for sign in [-1,1]:
            if all(sign*100*(x-y)>55*(1+x*y) for x,y in corners):return (0,1)
            if all(sign*100*(x+y)>28*(1-x*y) for x,y in corners):return (0,1)
        if all(v>0 for row in M for v in row):return (1,0)
        require(depth<30)
        # Keep original x,y ordering on every level.
        if depth%2==0:
            A,B=zip(*(halves(row) for row in zip(*M)))
            h=(a+b)/2
            l=walk(list(zip(*A)),a,h,c,d,depth+1)
            r=walk(list(zip(*B)),h,b,c,d,depth+1)
        else:
            A,B=zip(*(halves(row) for row in M))
            h=(c+d)/2
            l=walk(A,a,b,c,h,depth+1)
            r=walk(B,a,b,h,d,depth+1)
        return l[0]+r[0],l[1]+r[1]
    for sign in [-1,1]:
        h=(6*X+sign*5*Y).terms
        n=max(max(i) for i in h)
        radius=F(31,100)
        h=transform(transform(h,n,radius,0),n,radius,1)
        M=[[h.get((i,j),0) for j in range(n+1)] for i in range(n+1)]
        print('wedge',sign,'degree',n,'(positive, excluded)',walk(M,-radius,radius,-radius,radius))

if __name__=='__main__':angle()
