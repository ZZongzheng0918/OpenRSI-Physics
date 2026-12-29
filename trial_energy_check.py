"""Energy lower bound for common minimizers, all numbers exact rationals."""
from fractions import Fraction as R
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v
from verify import require
from pure_check import Z

a,b=R('.28583'),R('.05293')
k,l=8*a,8*b
ms,md=R('.94'),R(1)
scale=R('.15')
def kinetic():
    d,N=v.interp()
    x,y,w=Z(N[0][0]),Z(N[0][1]),Z(N[1][1])
    A=x*x+y*y-R('1.36')*ms*a*a*Z(d)**2
    B=w*w+y*y-R('1.36')*md*b*b*Z(d)**2
    tol=R('.15')
    for pol in [A,A*B-(x+w)**2*y**2]:
        n=max(max(ij)for ij in pol.t)
        h=v.transform(v.transform(pol.t,n,tol,0),n,tol,1)
        def walk(M,x,y,r,s,depth=0):
            if x+r>R('.11') or y+s<R('-.11') or x-s>R('.25') or y-r<R('-.25'):return 0
            if all(e>0 for row in M for e in row):return 1
            if depth>20:raise ArithmeticError((x,y,r,s))
            if depth%2:
                L,H=zip(*(v.halves(list(row))for row in M))
                t=(r+s)/2
                return walk(L,x,y,r,t,depth+1)+walk(H,x,y,t,s,depth+1)
            L,H=zip(*(v.halves(list(row))for row in zip(*M)))
            t=(x+y)/2
            return walk(list(zip(*L)),x,t,r,s,depth+1)+walk(list(zip(*H)),t,y,r,s,depth+1)
        print('kinetic',n,walk([[h.get((i,j),0) for j in range(n+1)]for i in range(n+1)],-tol,tol,-tol,tol))

def pos(M):
    require(all(M[i][j]==M[j][i] and isinstance(M[i][j],R) for i in range(len(M)) for j in range(len(M))))
    for i in range(len(M)):
        if M[i][i]<=0:raise ArithmeticError((i,float(M[i][i])))
        for j in range(i+1,len(M)):
            if not M[i][j]:continue
            t=M[i][j]/M[i][i]
            for h in range(j,len(M)):
                M[j][h]-=t*M[i][h]
    return len(M)

# Fourier coefficients of 1+1.04 cos2+.5 cos4+.22 cos6+.1 cos8
wt=[R(1),R('.52'),R('.25'),R('.11'),R('.05')]
nf=20
mul=R(3)
G=R('.241')
def W(n):return wt[abs(n)//2] if abs(n)<=8 and n%2==0 else R(0)
def spectral():
    # Trigonometric polynomial as a polynomial in cos(2 phi).
    t=[R(1)-2*wt[2]+2*wt[4],2*wt[1]-6*wt[3],4*wt[2]-16*wt[4],8*wt[3],16*wt[4]]
    print('positive weight',v.certify({(i,0):x for i,x in enumerate(t)},4,R(1)))
    R0=1/((nf+1)*l)
    require(mul*(1-R0)**2-3*R0**2>2)
    for start in [1,0]:
        for mode in [1,-1]:
            # Vectors (component, signed parity, harmonic). + is cos.
            V=[(c,o,n) for n in range(start,nf+9,2) for c,o in [(0,mode),(1,-mode)] if n or o==1]
            def entry(I,J):
                c,u,n=I
                d,v,j=J
                h=[k,l][c]
                if min(n,j)>nf:return h*h*n*n if I==J else R(0)
                out=R(0)
                if c==d:
                    w0=W(n-j);w1=W(n+j)
                    out=([ms,md][c]*h*h*n*j*(w0-u*w1)-(w0+u*w1))/2
                if n==j:
                    if c==d:
                        out+=mul*(1+h*h*n*n)/(2 if n else 1)
                    else:
                        out+=mul*n*(k+l)*mode/2
                if n==j==1:
                    v1=[R(1),-mode/k]
                    out+=(G if mode==1 else 50)*v1[c]*v1[d]/4
                return out
            print('parity mode size',start,mode,pos([[entry(i,j) for j in V]for i in V]))

def upper_metric():
    d,N=v.interp()
    x,y,w=Z(N[0][0]),Z(N[0][1]),Z(N[1][1])
    h=R('.36')*Z(d)
    for pol in (h-x,(h-x)*(h-w)-y*y):
        n=max(max(ij) for ij in pol.t)
        print('upper metric',n,v.certify(pol.t,n,R('.15')))

def scalars():
    S0,S2=R('.0694'),R('.0795')
    q=R('5.4')
    coeff=2*q*k*k/(q+k*k)
    budget=(R('.026934313')/2-R('.013315'))*4*106/333
    b2=R('.119976')*coeff**2
    def bound2(S):return (budget-b2*S**4)/R('.67')
    require(sum(2*x for x in wt)-1<3)
    require(2*G>12*b2*S2*S2/R('.67'))
    r=R('.01312')
    require(bound2(S0)<r*r)
    loss=G*S2*S2+3*bound2(S2)
    require(loss<R('.001785'))
    print('upper loss, squared rho bound',float(loss),float(bound2(S0)))
    h=R('1.503')
    require(h*h>max(R('1.74'),R('11.8')/(k*k)))
    require(S0-h*r>R('.04968'))
    require(G*S0**2+3*r*r<R('.68')*(S0-h*r)**2)
    require(R('1.36')*R('.32')*R('.04968')**2>R('.091')**2*R('.36')**2)
    print('PASS: e > -.001785, kinetic ratio > .32, speed > .091')

if __name__=='__main__':
    kinetic()
    upper_metric()
    spectral()
    scalars()
