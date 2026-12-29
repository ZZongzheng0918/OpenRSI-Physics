"""Interval certificate for the s-component Euler-Lagrange estimate."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v
import endpoint_check as ep
from pure_check import Z
from fractions import Fraction as R
from math import gcd
from functools import reduce

SCALE=10**12

class I:
    """Closed intervals of multiples of 1/SCALE, rounded out at each operation."""
    def __init__(self,l,h):
        self.l=l
        self.h=h
    @staticmethod
    def make(x):
        if isinstance(x,I): return x
        r=R(x)*SCALE
        return I(r//1,-(-r//1))
    def __repr__(self):
        return '[%.9g,%.9g]'%(self.l/SCALE,self.h/SCALE)
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,y):
        y=I.make(y)
        return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        y=I.make(y)
        w=(self.l*y.l,self.l*y.h,self.h*y.l,self.h*y.h)
        return I(min(w)//SCALE,-(-max(w)//SCALE))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I.make(y)
        v.require(y.l>0)
        return self*I(SCALE*SCALE//y.h,-(-SCALE*SCALE//y.l))
    def sq(self):
        l=0 if self.l<=0<=self.h else min(self.l**2,self.h**2)//SCALE
        return I(l,-(-max(self.l**2,self.h**2)//SCALE))
    def pos(self):return self.l>0
    def bound(self):return I(0,max(-self.l,self.h))

def prepare():
    g,N=v.interp()
    g=Z(g)
    n=[Z(N[0][0]),Z(N[0][1]),Z(N[1][1])]
    d,P,Q=ep.connection()
    F=[d*(y.der(0)-x.der(1))-d.der(0)*y+d.der(1)*x+2*z
       for x,y,z in zip(P,Q,ep.bracket(P,Q))]
    v.require((3*Z(d.terms)-2*g).t=={})
    polys=[g]+n
    for j in (0,1):
        polys.extend([x.grad(j)*g-x*g.grad(j) for x in n])
    # F in s,d is -2 F in original angles.
    polys.extend([-R(9,4)*Z(x.terms) for x in F])
    u,w=Z({(1,0):1}),Z({(0,1):1})
    p,q=R(1,2)*(u+w),R(1,2)*(u-w)
    opts=[]
    for poly in polys:
        converted=sum(x*p**i*q**j for (i,j),x in poly.t.items())*R(1,poly.d)
        opts.append([(i,j,I.make(R(x,converted.d))) for (i,j),x in converted.t.items()])
    return opts

def vector(xs):
    return list(map(I.make,xs.split()))

a,b,kappa=vector(".28583 .05293 1.36")
lambda_range=I(2200000000000,3300000000000)
cs=I(966200000000,1000000000000)
sn=I(-260000000000,260000000000)
yt=I(-90000000000,90000000000)

def solve(U,V,polys):
    # |s|<=.104, |d|<=.240, (s,d/2.324) inside radius .112
    scale=I(SCALE,SCALE+22500000000)
    s,d=U/scale,V/scale
    if (s.sq()+(d/I.make('2.324')).sq()-I.make('.112').sq()).pos():return True
    def powers(x):
        ans=[I.make(1)]
        for _ in range(16):ans.append(ans[-1]*x)
        return ans
    u,w=powers(U),powers(V)
    def ev(poly):return sum((u[i]*w[j]*x for i,j,x in poly),I.make(0))
    g,X,Y,Z0,Xs,Ys,Zs,Xd,Yd,Zd,Fx,Fy,Ft=map(ev,polys)
    if not g.pos():return 'den'
    X,Y,Z0=[x/g for x in [X,Y,Z0]]
    Xs,Ys,Zs,Xd,Yd,Zd,Fx,Fy,Ft=[x/g.sq() for x in [Xs,Ys,Zs,Xd,Yd,Zd,Fx,Fy,Ft]]
    A=(X.sq()+Y.sq())/kappa
    B=Y*(X+Z0)/kappa
    C=(Y.sq()+Z0.sq())/kappa
    def diff(x,y,z):
        return (2*(X*x+Y*y)/kappa, (y*(X+Z0)+Y*(x+z))/kappa,
                2*(Y*y+Z0*z)/kappa)
    As,Bs,Cs=diff(Xs,Ys,Zs)
    Ad,Bd,Cd=diff(Xd,Yd,Zd)
    for bound in vector(".96 1.13"):
        T=A-bound*a.sq()
        if not ((T*(C-bound*b.sq())-B.sq()).pos() and
                (T.pos() if bound.h<SCALE else (-T).pos())):return 'metric'
    det=A*C-B.sq()
    if not det.pos():return 'det'
    m,n=C/det,-B/det
    chi=I.make('.6')
    curl=(chi*(X+Z0)+(s-chi*d)*(Ys-Xd)+(chi*s+d)*(Zs-Yd))/kappa
    F=cs*Fx-sn*Fy+yt*Ft
    beta=curl+lambda_range*F/I.make(2)
    c1=I.make(1)/a-a*m
    c2=-a*n
    for t in [beta.l,beta.h]:
        coeff=I(t,t)
        cs0=a*n*(coeff-a)
        cd0=1+b/a-a*m*coeff
        if not (1-(cs0/I.make('.110')).sq()-(cd0/I.make('.248')).sq()).pos():
            return ('curl',beta,cs0,cd0)
    if not (I.make('.12')-c1.bound()).pos():return ('s',c1)
    if not (I.make('.85')-c2.bound()).pos():return ('r2',c2)
    g0=a*(m*As+n*(2*Bs-Ad))/2
    g1=a*(m*Ad+n*Cs)
    g2=a*(m*(2*Bd-Cs)+n*Cd)/2
    for sign in [-1,1]:
        T=I.make('.12')+sign*g0
        if not (T.pos() and (4*T*(I.make('.019')+sign*g2)-g1.sq()).pos()):
            return ('quadratic',g0,g1,g2)
    return True

def main():
    polys=prepare()
    def walk(U,V,depth=0):
        result=solve(U,V,polys)
        if result is True:return 1
        if depth>=18:raise ArithmeticError((U,V,result))
        if depth%2:
            h=(V.l+V.h)//2
            return walk(U,I(V.l,h),depth+1)+walk(U,I(h,V.h),depth+1)
        h=(U.l+U.h)//2
        return walk(I(U.l,h),V,depth+1)+walk(I(h,U.h),V,depth+1)
    print("Euler-Lagrange coefficient leaves",walk(I(-107000000000,107000000000),I(-246000000000,246000000000)))

def scalars():
    ck=v.require
    aa,bb=R('.28583'),R('.05293')
    k,l=8*aa,8*bb
    e,r=R('.000144'),R('.0135')
    pi=R(355,113)
    ck(R('.104')*R('1.0225')<R('.107') and R('.24')*R('1.0225')<R('.246'))
    ck(1-R('.26')**2/2==R('.9662'))
    vs,vd=R('.430'),R('1.011')
    ck(R('1.415')**2>2)
    for slope,scale,prefactor,limit in [(l,1,1/(2*k),vs),(k,k,R(1,2),vd)]:
        low=8*pi*(scale*R('.0795')+R('1.415')*r*prefactor)**2
        tail=256*(1+4*slope*slope)*e/(4*k*l-1)**2
        ck(low+tail<limit**2)
    # The first-mode projection diagonalizes the area, not the squared norm.
    mean=(1+k*k)*R('.0685')**2/2-(k-1/k)*R('.0795')*R('1.415')*r/2
    H=R('1.13')*(aa*aa*vs*vs+bb*bb*vd*vd)*4*106/333-mean
    kinetic=H+R('.104')**2+R('.24')**2
    ck(kinetic<R('.0835'))
    G=R('.0835')/R('.96')*((R('.12')*vs/aa)**2+(R('.019')*vd/bb)**2)
    ck(G<R('.122')**2)
    lin=(R('.248')*vd)**2+(R('.110')*vs)**2
    ck(lin<R('.256')**2)
    ck(pi/4*R('.104')**2<R('.093')**2)
    ck(e<=R('.012')**2)
    cap=r*r+e*(R('.85')+1/(2*aa))+R('.012')*(R('.256')+R('.122')+R('.12')*R('.093'))
    ck(cap<R('.073')**2)
    print('Euler-Lagrange scalar inequalities pass, bound on r2^2',float(cap))

if __name__=='__main__':
    scalars()
    main()

