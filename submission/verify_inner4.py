"""Deficit-to-graph bounds, mode costs and rank test. Run after profile and cubic checks."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_triples import C,R,q,grid,modes,ctx
ctx.prec=128
if not __debug__: raise RuntimeError("Assertions required")
def cap(x):
    return int((x*100000).upper().ceil().unique_fmpz())
def geo(t):
    d=R(t)/10**6
    D=2*d+d*d
    e=d+(3*D/2).sqrt()
    M=1+e
    m=1-e-4*d
    H=-m.log()
    assert H>(M+6*d).log()
    w=(d+D/(3*d)+2*e)/(1-e)
    c=(1+w/2)/(1-e)+(d+D/(3*d))/(2*(1-e)**2)
    assert d<=q(3) and c+6*q(1174)*(1/m-1)<3,(d,c)
    v=R(0)
    while not (v**3/(6*R.pi()*M*D)+q(1370)*3*v/(8*R.pi()*M)>1):
        v+=R(1)/10000
    assert v<q(500) and 2*q(250).cos()**2-q(500)>q(1370)
    delta=(v+6*d)/m
    s=((4*D/3+18*d*d)/m**2).sqrt()
    rho=R(0)
    while not (rho-rho.atan()>R.pi()*s*s):
        rho+=R(1)/10000
    assert H<q(110) and s<q(83) and q(440).exp()/(4*q(710))<q(600)
    assert delta-delta.atan()<2*R.pi()*s*s
    return s,delta,H,rho
def test(row,params,eta):
    l,h,data=row
    s,delta,H,rho=params
    lo=q(l);hi=q(h)
    assert len(data)==(4*h+999)//1000-1
    db,ds,L,U,W,A=modes(lo,hi,3)
    phase=C(0,(A.imag/A.real).atan()).exp()
    assert phase.real>q(973) and abs(phase.imag)<q(220)
    assert ds[1].real>0 and abs(ds[0])>q(900)*hi and ds[0].imag<q(760)*lo
    assert ds[1].imag<q(760)*lo and ds[1].imag>hi/8 and A.real>0
    b0=q(600)*s*s
    p=((1+(1+eta**2).sqrt())/2)**2
    def mass(z,b):
        return 2*H*H*(2*H).exp()*(q(1670)*z*z+q(670)*b*b+4*p/eta*(z*z+b*b))
    common=3*s*s+b0*(q(700)+mass(q(1940),q(980))+p*q(1940)**2*q(600))+q(450)*s*s*30/lo
    def ratio(z,b,r,c,g,x):
        rem=1-common-s*c-(rho+(1+delta*delta)*x/2)*r-mass(z,b)
        assert rem>0,(l,z,b,rem)
        return (p*g/rem).upper()
    vals=[]
    for j,entries in enumerate(data):
        n=j+2
        y,u,z,b,r=map(q,entries)
        vals.append(ratio(z,b,r,q(2250 if 1000*n<=3*h else 1850),y*y+u*u,R(1)/n))
    tail=R(0)
    for i in range(50):
        y=R(i)/200; Y=R(i+1)/200
        c0=ds[1].real.lower()/hi
        c1=ds[1].real.upper()/lo
        c2=ds[1].imag.upper()/lo
        Z0=(hi*ds[0].imag/abs(ds[0])**2).upper()
        B=(phase.real.lower()*(1-c1*Y)-abs(phase.imag).upper()*c2*Y).lower()
        assert B>0
        Z=((q(760)+Y/2)*Y/B).sqrt()
        M=q(980)/lo*(Y/B).sqrt()
        C0=Z0-2*(c0+1/hi)
        assert C0<0
        grad=(1+Y**2/2+y*C0+(q(2240)+Y)*Y**3+q(4480)*Y**2/lo)/B
        Rn=((1-y*c0+Y**2/2)**2+(c2*Y)**2)/B
        u=ratio(Z,M,Rn,q(1850),grad,Y/lo)
        tail=max(tail,u)
    v=max(tail.upper(),R(17)/10)
    if not v*delta*delta<1: return 200000,l,cap(v)
    a=v.sqrt()
    I=(s*s-(delta-delta.atan())/(2*R.pi()))/(1-v*delta*delta)
    I+=((delta*a).atanh()/a-delta.atan())/(2*R.pi()*(v+1))
    T=2*sum(max((x-v).upper(),R(0)) for x in vals)*I
    return cap(T),l,cap(v)
def run():
    rows=json.loads(Path(__file__).with_name('inner4_profiles.json').read_text(encoding='ascii'))
    expected=[(l,h) for a,b in [(4690,6000),(6000,10000),(10000,16000),(16000,22000),(22000,30000),(30000,33200)] for l,h in grid(a,b)]
    assert [(l,h) for l,h,_ in rows]==expected
    for a,b,t,e in [(5092,6000,1750,500),(6000,10000,1900,500),(10000,16000,2050,500),
                    (16000,22000,2100,500),(22000,33200,2050,500)]:
        params=geo(t)
        vals=[test(row,params,q(e)) for row in rows if a<=row[0]<b]
        print(a,b,t,e,'graph',*[cap(z) for z in params], 'cells',len(vals),'worst',max(vals),flush=True)
        assert max(vals)[0]<100000
if __name__=='__main__':run()
