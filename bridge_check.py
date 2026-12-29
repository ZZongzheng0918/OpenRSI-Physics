"""Read the manuscript tables and compare the resulting polynomial identities.

No shape sampling. Polynomials in p,q are compared coefficient by coefficient.
This consistency check is separate from the positivity verifiers.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import pure_check as pc
import trial_energy_cal as tc
import ratio96_check as rc
from pure_check import Z

def require(ok,label):
    if not ok: raise ArithmeticError(label)

def table(name):
    for line in (root/name).read_text(encoding='utf-8').splitlines():
        if line.startswith('| $') and ',' in line and r'\lambda' not in line:
            a,*b=[x.strip().replace('−','-').strip('$') for x in line.strip('|').split('|')]
            if any(',' in x for x in b):
                yield a,[[F(v.strip()) for v in row.split(',')] for row in b]

p,q=Z({(1,0):1}),Z({(0,1):1})
U,V=p+q,p-q
g,D,A=rc.g,rc.D,rc.A
K=F(34,25)
D0=(F(1,3),F(5,81))
a,b=F('.28583'),F('.05293')
def forms(rows,den):
    require([len(x) for x in rows]==[5,4,3],"table shape")
    return [sum(v*U**i*V**(len(row)-1-i) for i,v in enumerate(row))*F(1,den) for row in rows]
def column(Z0,j):
    # Derivative of a polynomial in shape coordinates, via monomials.
    r={}
    for (m,n),v in Z0.t.items():
        if m:
            for i in (m-1,m+1): r[i,n]=r.get((i,n),0)+m*v
        if n:
            for i in (n-1,n+1): r[m,i]=r.get((m,i),0)+(-1)**j*n*v
    return Z(r,2*Z0.d)
def atan_pair(deg):
    def f(x):return sum(F((-1)**i,2*i+1)*x**(2*i+1) for i in range((deg+1)//2))
    return [f(p)+f(q),f(p)-f(q)]
def DL(M,i,j):
    return M[i][j]+F(3*(-1)**j,5)*M[i][1-j]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def energy(idx,values,rows):
    lam,c,m=values
    local=idx==4
    row=(True,False,2,3)[idx] if not local else None
    actual=tc.certificate() if local else pc.certificate(row)
    P4,P3,P2=forms(rows,100000 if local else 10000)
    eps=F(1,80000)
    z=atan_pair(7)
    psi=P4-m*F(27,32)*U*V
    cos=lam*F(-49,144)*U*V
    sin=P3+lam*F(1,3)*U
    C=[[ (DL(D,i,j)-(g*D0[i] if i==j else 0))*(1/K)
        +g*[[0,c*a],[-c*b-m/2,0]][i][j] for j in range(2)] for i in range(2)]
    def B(i,j):
        e=c*[a*a,b*b][i]*g*g if i==j else 0
        return dot(D[i],D[j])*(1/K)-e-eps*dot(C[i],C[j])
    B0,B1,B2=B(0,0),B(0,1),B(1,1)
    det=B0*B2-B1*B1
    gamma=F('.12') if local else (F('.02') if idx==1 else 0)
    weight=F('5.4') if local else F(5)
    rhs=((1-c-3*eps)*dot(z,z)-gamma*(weight*z[0]**2+z[1]**2)**2)*det
    require(len(actual)==5,"quartic degree")
    for t in (-2,-1,0,1,2):
        cs,sn=F(1-t*t,1+t*t),F(2*t,1+t*t)
        pot=psi+cs*cos+sn*sin+2*(1-cs)*P2
        ang=-sn*cos+cs*sin+2*sn*P2
        h=[dot(C[i],z)+F(1,2)*(lam*(cs*A[0][i]-sn*A[1][i])
                -g*column(pot,i)-ang*A[2][i]) for i in range(2)]
        expected=(rhs-B2*h[0]**2-B0*h[1]**2+2*B1*h[0]*h[1])*(1+t*t)**2
        require(not (expected-sum(v*t**i for i,v in enumerate(actual))).t,('energy',idx,t))
    print('PASS exact quartic identity, energy row',idx+1,flush=True)

def radial(sig,rows):
    P4,P3,P2=forms(rows,1000)
    lam=F('2.45') if sig==1 else F(3)
    nu=(1-sig)*F('2.6935')
    eps=F(1,100000)
    z=atan_pair(5)
    for hp,hq,cos,y in product((F(1),F('1.02')),(F(1),F('1.02')),(F('.96'),F(1)),(F('-.11'),F('.11'))):
        sin=F('.28')
        act=rc.test_polys(sig,lam,hp,hq,sin,cos,y)
        def d(poly):
            return Z({(i,j):int(50*(hp*i+hq*j))*v for (i,j),v in poly.t.items()},50*poly.d)
        B=[[g*d(X)-X*d(g) for X in row] for row in D]
        ff=cos*rc.F[0]-sin*rc.F[1]+y*rc.F[2]
        pot=(P4+F(10,81)*F(11,32)*sig*lam*U*V+cos*F(-49,144)*nu*U*V
             +sin*(P3+nu*F(1,3)*U)+2*(1-cos)*P2)
        ang=-sin*F(-49,144)*nu*U*V+cos*(P3+nu*F(1,3)*U)+2*sin*P2
        h=[(nu*(cos*A[0][i]-sin*A[1][i])-g*column(pot,i)-ang*A[2][i])*F(1,2) for i in range(2)]
        def C(i,j):
            J=((0,-1),(1,0))
            return ((DL(D,i,j)-(g*D0[i] if i==j else 0))*g
                    +F(sig,2)*DL(B,i,j))*(1/K)+F(sig,4)*lam*ff*J[i][j]
        # Evaluate the entire form on a determining set of six velocities.
        for u,v in ((0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1)):
            vel=(u,v)
            DV=[dot(row,vel) for row in D]
            BV=[dot(row,vel) for row in B]
            Ct=[u*C(0,j)+v*C(1,j) for j in range(2)]
            expected=((1-3*eps)*dot(z,z)*g**4+2*g*g*(dot(Ct,z)+g*dot(h,vel))
                      +(g*g*dot(DV,DV)+sig*g*dot(DV,BV))*(1/K)-eps*dot(Ct,Ct))
            require(not (expected-dot(act,[1,2*u,2*v,u*u,2*u*v,v*v])).t,('radial',sig,hp,hq,cos,y,u,v))
    print('PASS multiplier',lam,'all 16 parameter vertices and six velocity tests each',flush=True)

if __name__=='__main__':
    rows=list(table('pure.md'))
    require(len(rows)==4,'energy rows')
    for i,(key,row) in enumerate(rows):
        energy(i,tuple(map(F,key.strip('()').split(','))),row)
    energy(4,(F('2.663'),F('.67'),F(0)),[v[0] for _,v in table('trial_energy_rho.md')])
    rows=list(table('ratio96.md'))
    require([x for x,_ in rows]==['1','-1'],'multiplier rows')
    for key,row in rows: radial(int(key),row)
    print('PASS: 25 energy and 192 multiplier polynomial comparisons')
