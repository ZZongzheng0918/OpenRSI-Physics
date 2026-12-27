"""Uniform cubic estimate for log-radius perturbations. python-flint 0.9.0."""
from flint import arb as R, acb as C, ctx
from math import isqrt
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=140
def q(n):
    return R(n)/1000
S=10**8
def up(x):
    return int((x*S).upper().ceil().unique_fmpz())
def enclosed(z):
    x=int((z.real.mid()*S).floor().unique_fmpz())
    y=int((z.imag.mid()*S).floor().unique_fmpz())
    return x,y,up(abs(z-C(x,y)/S))
def isum(a,b):
    return (a+b-1)//b
def grid(a,b):
    # k range [a,b] in thousandths
    while a<b:
        c=min(b,a+a//120)
        yield a,c
        a=c

def modes(lo,hi,N):
    w=(lo*lo+hi*hi)/2
    s=C(0,w)
    eta=(hi*hi-lo*lo)/(2*w)
    r=R(0,eta.upper())
    def spread(z):
        return C(R(0,z.upper()),R(0,z.upper()))
    J=N+55
    t=C(J)+spread(w/(2*J+2))
    ds=[None]*(N+1)
    for j in range(J-1,-1,-1):
        t=j+s/(t+j+1)
        if j>N: continue
        a=(j*j+s-t*t)/2
        b=(s/2-(1+t)*a)/2
        c=(-(2+t)*b-a*a/2)/3
        d=(-(3+t)*c-a*b)/4
        error=t.imag*eta**5/(1-eta)
        ds[j]=(t,a,b,c,d,error)
    def evaluate(j,l):
        v=ds[j]
        if l is not None:
            y=ds[l]
            v=tuple(v[i]-y[i] for i in range(5))+(v[5]+y[5],)
        t,a,b,c,d,e=v
        val=t+r*(a+r*(b+r*(c+r*d)))+spread(e)
        der=a+r*(a+2*b+r*(2*b+3*c+r*(3*c+4*d+r*(4*d))))
        der+=spread(e*(1+eta)*(5-4*eta)/((1-eta)*eta))
        return val,der
    t,tp=evaluate(1,None)
    D0,_=evaluate(0,None)
    LL=[];RR=[];DB=[]
    for j in range(N+1):
        gap,dgap=evaluate(j,1)
        LL.append(gap)
        RR.append(gap+dgap)
        DB.append(evaluate(j,None)[0])
    t0,a,b,c,d,e=ds[1]
    W=2*a-t0-q(500)+r*(a+4*b+r*(3*b+6*c+r*(5*c+8*d+r*(7*d))))
    W+=spread(e*(1+2*(1+eta)*(5-4*eta)/((1-eta)*eta)))
    return ds,DB,LL,RR,W,1+(1+LL[2])/(1+t)

def main_step(l,h):
    lo=q(l);hi=q(h)
    N=isum(14*h,1000)
    ds,db,L,U,W,A=modes(lo,hi,N)
    assert A.real>0
    phase=C(0,(A.imag/A.real).atan()).exp()
    assert abs(A)<q(1200) and phase.real>q(973) and abs(phase.imag)<q(220),(l,'phase',phase)
    assert abs(db[1])<q(1030)*lo and q(500)*hi<db[1].real<q(740)*lo and abs(db[1].imag)<q(760)*lo
    assert abs(W)<q(1600)/hi and abs(U[0])<q(1000)/hi and abs(L[0])<q(700)/hi,(l,'W',W,U[0],L[0])
    assert abs(db[0])>q(900)*hi and db[0].imag<q(760)*lo
    M=R(0); C0=up(abs(W))
    L0=[None]*2
    B=[None]*2
    for n in range(2,N+1):
        g=L[n]
        b=(phase*g).real.lower()
        assert b>q(71)*10/lo and (phase*g).real<q(450)*n*n/hi,(l,n,'b',b)
        assert abs(g)<q(2750)*b and abs(g)**2<q(1090)*n*b,(l,n,'gap',g,b)
        assert abs(n-g)<q(1160)*min(n,lo),(l,n,'remainder',g)
        assert abs(U[n])<q(1150)*n and abs(U[n])<q(1210)*b,(l,n,'U',U[n],b)
        x,y,z=enclosed(g)
        X,Y,Z=enclosed(U[n])
        L0.append((x,y,z,X,Y,Z))
        B.append(-up(-b))
        J=q(2450)+(q(1160)*min(n,hi)+hi/7)**2/(2*N)
        M+=J*J/b
    M=M/(q(415)*N)+(q(2450)+(q(1160)*hi+hi/7)**2/(2*N))**2/(2*q(415)*q(830)*N)
    assert M<q(2320)**2,(l,'tail',M)
    largest=0
    for n in range(4,N+1):
        x,y,z,X,Y,Z=L0[n]
        total=0
        for i in range(2,n//2+1):
            j=n-i
            a,b,c,A0,B0,C1=L0[i]
            d,e,f,D,E,F=L0[j]
            u=x-a-d; v=y-b-e; r=z+c+f
            P=2*S*(X+A0+D)+u*u-v*v
            Q=2*S*(Y+B0+E)+2*u*v
            err=2*S*(Z+C1+F+C0)+r*(2*(abs(u)+abs(v))+r)
            val=isqrt(P*P+Q*Q)+1+err
            total+=isum((1 if i==j else 2)*val*val,4*S*B[i]*B[j])
        largest=max(largest,isum(total,2*n*n))
    assert largest<=538240000,(l,'convolution',largest)
    return largest,up(M)

if __name__=='__main__':
    for a,b in [(4690,6000),(6000,10000),(10000,16000),(16000,22000),
                (22000,30000),(30000,42000),(42000,54000),(54000,64000),(64000,67500)]:
        cells=list(grid(a,b))
        res=[main_step(*x) for x in cells]
        print('PASS k/0.001',a,b,'cells',len(res),'finite & tail sums times 10^8',
              *map(max,zip(*res)),flush=True)
    print('PASS k in [4.69,67.5], all cubic interactions')
