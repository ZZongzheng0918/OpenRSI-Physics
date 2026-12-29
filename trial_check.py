"""Validated Taylor integration for PC-91296. Python >=3.9, python-flint."""
from flint import arb as A,arb_series as Jet,ctx
from pathlib import Path
import json

def require(test,label):
    if not test: raise ArithmeticError(label)

def rates(t,scale,rows):
    s=d=ds=dd=Jet([0])
    for j,p,q,r,u in rows:
        freq=4*j
        st,ct=(t*freq).sin_cos()
        s=s+ct*p+st*q
        d=d+ct*r+st*u
        ds=ds+(ct*q-st*p)*freq
        dd=dd+(ct*u-st*r)*freq
    s,d,ds,dd=[z*scale for z in [s,d,ds,dd]]
    # Form R=R0+g_-^T g_- +g_+^T g_+ from integrated rod drag.
    a,b=s+d,s-d
    va,vb=ds+dd,ds-dd
    sa,ca=a.sin_cos()
    sb,cb=b.sin_cos()
    r00=3+sa*sa+sb*sb
    r11=4+ca*ca+cb*cb
    r01=sa*ca-sb*cb
    f=1+ca/2
    g=1+cb/2
    r02=-sa*f-sb*g
    r12=-ca*f+cb*g
    r22=f*f+g*g
    p=-sa*va+sb*vb
    q=-ca*va-cb*vb
    u=f*va-g*vb-dd*A(2)/3
    # Adjugate formula for the three rigid rates.
    d00=r11*r22-r12*r12
    d11=r00*r22-r02*r02
    d22=r00*r11-r01*r01
    d01=r02*r12-r01*r22
    d02=r01*r12-r02*r11
    d12=r01*r02-r00*r12
    den=r00*d00+r01*d01+r02*d02
    require(den[0]>0,'singular body solve')
    X=(d00*p+d01*q+d02*u)/den
    Y=(d01*p+d11*q+d12*u)/den
    W=(d02*p+d12*q+d22*u)/den
    # Half-sum and half-difference of the physical joint equations.
    L=sa*X+ca*Y-f*W+va
    R=-sb*X+cb*Y+g*W+vb
    bs=(L+R)/2-ds/3
    bd=(L-R)/2+(W-dd)/3
    us=s+(bs*25+bd*15)/34
    ud=d+(-bs*15+bd*25)/34
    return X,Y,W,us*us+ud*ud

def integrate(rows,scale,n=224,m=18):
    ctx.cap=m+1
    h=A.pi()/(2*n)
    rng=A(0).union(h)
    w=[h**(j+1)/(j+1) for j in range(m+1)]
    def step(a,b):
        require(a.prec>=m and b.prec>m,'jet order')
        return sum((a[j]*w[j] for j in range(m)),b[m]*w[m])
    theta=x=y=cost=A(0)
    for i in range(n):
        X,Y,W,J=rates(Jet([i*h,1]),scale,rows)
        xb,yb,wb,jb=rates(Jet([i*h+rng,1]),scale,rows)
        st,ct=(W.integral()+theta).sin_cos()
        s0,c0=(wb.integral()+theta+rng*wb[0]).sin_cos()
        x=x+step(X*ct-Y*st,xb*c0-yb*s0)
        y=y+step(X*st+Y*ct,xb*s0+yb*c0)
        cost=cost+step(J,jb)
        theta=theta+step(W,wb)
    return x,y,theta,cost

def verify(name,raw,left,right,lower,upper):
    require(name in ('free','repeat'),'unknown class')
    require(len(raw)>0 and left<right,'data shape')
    rows=[]
    for j,*rest in raw:
        require(type(j) is int and 0<=j<=100 and len(rest)==4,'row')
        require(name=='free' or not j%2,'odd mode in repeated trial')
        require(all(type(a) is int for a in rest),'noninteger coefficient')
        rows.append((j,*[A(x)/10**16 for x in rest]))
    lo=1-A(right)/10**20
    hi=1-A(left)/10**20
    XL=integrate(rows,lo,160,20)[0]
    XH=integrate(rows,hi,160,20)[0]
    X,Y,T,J=integrate(rows,lo.union(hi),160,20)
    print(name,'x(lo)',XL,'x(hi)',XH)
    print('box: x, y, final angle and J',X,Y,T,J)
    require(XH < -A(1)/100 < XL,'missed bracket')
    require(A(lower)/10**18 < J < A(upper)/10**18,'effort interval')
    print('PASS',name,'effort upper numerator at scale 1e18:',upper)

if __name__=='__main__':
    ctx.prec=160
    data=json.loads(Path(__file__).with_name('trial_coeffs.json').read_text())
    verify('repeat',data['repeat'],765960,765963,26934312149219616,26934312149219619)
    verify('free',data['free'],1420567,1420570,26934312131422845,26934312131422848)
