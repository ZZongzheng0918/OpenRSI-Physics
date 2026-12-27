"""PC-90962, extension to k>=22. Python 3.10+, python-flint 0.9.0."""
from flint import arb,ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128
def q(x):
    return arb(x)/1000

from pathlib import Path
import sys
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_hessian as H
H.N=160
H.LAST=30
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
    rhs=276*S*((X+r)**2+(Y+r)**2)
    k=isqrt(2500*i)
    for m in range(2,H.LAST+1):
        if 1600*m*m>441*(i+1): break
        f,g,h=v[m]
        a1=f-x-h-r
        a2=abs(g-y)+h+r
        assert a1>0 and 10*k*(lo*a1-hi*a2)>rhs*(m*m-1),(i,m)

ROWS=[(2000,1070,1120,1010),(1790,970,1150,460),(0,1760,1760,880)]
def check_mode(i,k):
    a=1/arb(2).sqrt()
    r=q(708)
    x=arb(2*i+1,1)/2000
    v=(x**4+1).sqrt()
    b=((x*x+v)/2).sqrt()
    L=max((q(998)*(b-q(1610)/k)-q(752)).lower(),
          (q(998)*x-q(752)).lower())
    if i<1050:
        L=max(L,(q(260)*(x*x-arb(1)/k**2)).lower())
    assert L>0
    R=L.sqrt()
    T=x*x/(((a+b)**2+(1/(2*r)+1/(2*b))**2)*2*a*b*(a+b)*L).sqrt()
    U=T*((r*v+b*q(1001))/(a+b)).sqrt()+q(3250)/(k*R)
    Z=T+q(4230)/(k*R)
    assert U<q(970) and Z<q(1150),(i,k,U,Z)
    if k==28:
        assert U<q(850) and Z<q(1070),(i,k,U,Z)
def check_cost():
    d=q(163)
    s=q(17)
    H=q(19)
    K=arb(2).sqrt()/(1-d)
    h=2*H*(2*H).exp()
    a,b,c,u,v,t=map(q,[92,110,500,90,75,80])
    A=1+1/a+K*(1+(1+1/b)*d*d)
    B=K*(1+b)
    C=(h+K*h*h)*(1+c)
    D=(h+K*h*h)/c+K*h*h
    m=(4*s*s*(1+1/v),(1+v)*d*d,0)
    n=(4*s*s*(1+1/u)*(1+t),(1+u)*d*d,s*s*(1+1/u)*(1+1/t))
    cost=[]
    for i,values in enumerate(ROWS):
        Y,U,Z,M=map(q,values)
        j=0 if i==0 else (2 if i==2 else 1)
        cost.append((a+B*m[j])*Y**2+A*n[j]*U**2+C*Z**2+D*M**2)
    for i,p in enumerate(cost[:-1]):
        total=p+q(9)/10*cost[-1]
        assert total<q(960),(i,total)
        print("row",i+1,"cost incl. mean, upper / 1e6:",
              (10**6*total).upper().ceil().unique_fmpz())
if __name__=='__main__':
    for i in range(4*22**2,4*28**2):
        verify(i)
    print("PASS 1200 closed cells, 22<=k<=28, coefficient > 0.276 (n^2-1)/k")
    for k in (22,28):
        for i in range(500,6000):
            check_mode(i,k)
        print("PASS 5500 closed mode intervals, k >=",k)
    check_cost()
    print("PASS cost < 0.960 for all mixtures")
