"""Joint estimate for all amplitudes and phases under the stated graph conditions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_triples import q,grid,modes,R,C
if not __debug__:raise RuntimeError("Enable assertions")
TABLE=[
[[2199,732,775,1064],[1656,344,384,568],[1390,421,358,388],[0,0,0,0],[1039,613,365,218]],
[[2079,839,891,990],[1685,427,464,568],[1558,386,362,395],[1286,419,393,208],[1104,625,406,208]],
[[1894,932,1003,903],[1674,513,557,547],[1572,334,368,394],[1431,449,422,212],[1096,632,430,129]],
[[1837,1004,1098,873],[1648,573,631,533],[1572,383,426,387],[1471,460,433,212],[1092,635,441,82]]]
def costmake(high):
    if high:
        d,s,H,rho,w=map(q,(365,57,65,320,85))
        K=R(22)
    else:
        d,s,H,rho,w=map(q,(336,51,57,297,100))
        K=q(4690)
    eta=q(420)
    p=((1+(1+eta**2).sqrt())/2)**2
    c=2*H**2*(2*H).exp()
    t=q(60)
    m=(1+1/w)*(1+1/t)*s**2
    low=(1+1/w)*(1+t)*2*s**2
    upper=(1+w)*d**2
    def price(y,u,z,M,g):
        return p*g*(y*y+u*u)+c*((q(1670)*z*z+q(670)*M*M)+4*p/eta*(z*z+M*M))
    mean=price(0,q(1940),q(1940),q(980),m)
    const=q(2320)*s+3*s*s+q(480)*s*s*(q(700)+mean)+q(450)*s*s*30/K
    def cost(n,y,u,z,M,Rn):
        return 2*rho*Rn+price(y,u,z,M,low if n==2 else upper)+const
    return cost

def test(l,h,t):
    lo=q(l); hi=q(h)
    high=t>=4
    N=(14*h+999)//1000
    ds,db,L,U,W,A=modes(lo,hi,N)
    phase=C(0,(A.imag/A.real).atan()).exp()
    cost=costmake(high)
    assert 1+db[1].real>q(650)*hi
    val=cost(100,q(750),q(760),q(400),q(60),q(1010 if high else 1050))
    best=[val.upper(),0]
    for n in range(2,N+1):
        g=L[n]
        b=(phase*g).real.lower()
        Rn=abs(g)**2/(n*b)
        if n<=3:
            assert b*lo>q(170)*n*n and Rn<q(690)
        x=R(n)/hi;X=R(n)/lo
        if n>(4*h+999)//1000:
            B=q(973)*x-q(910)
            Y=(x/(2*B)).sqrt()
            V=((x/2+q(940)-q(1300)+q(3710)/x)/B).sqrt()
            Z=(q(872)+(1/(2*x)).sqrt())/B.sqrt()
            M=q(980)/(lo*B.sqrt())
        elif not high:
            j=0 if n==2 else 1 if n==3 else 2 if n<=6 else 3 if 1000*n<=h else 4
            Y,V,Z,M=map(q,TABLE[t][j])
            assert Y>0
        else:
            Y=n*(min((q(770)/lo).upper(),(R(1)/(2*n)).upper())/b).sqrt()
            M=q(880)/(lo*b).sqrt()
            if n*2000<=l:
                V=(q(843)+q(694)*(n*n-1)/lo)/(lo*b).sqrt()
                Z=(q(850)+q(980)*(n*n-1)/lo)/(lo*b).sqrt()
            else:
                a=1/R(2).sqrt();r=q(708)
                v=(X**4+1).sqrt()
                f=((x*x+(x**4+1).sqrt())/2).sqrt()
                F=((X*X+v)/2).sqrt()
                T=X*X/(((a+f)**2+(1/(2*r)+1/(2*F))**2)*2*a*f*(a+f)*b/hi).sqrt()
                V=T*((r*v+F*q(1001))/(a+f)).sqrt()+q(3250)/(lo*b).sqrt()
                Z=T+q(4230)/(lo*b).sqrt()
        v=cost(n,Y,V,Z,M,Rn).upper()
        if v>best[0]:best=[v,n]
    return int((best[0]*10**6).ceil().unique_fmpz()),l,best[1]
def concentrated(s,v):
    si,vi=s,v
    s,v=map(q,(s,v))
    T=s*v
    t=q(450)*v*v/(q(170)*(1-v*v))
    H=q(850)*s+q(760)*T+q(360)*s*s
    eta=q(700)
    p=((1+(1+eta**2).sqrt())/2)**2
    mean=q(650)*s*s
    slope=2*s+((6*R.pi()*q(2110)*T*T).root(3) if vi else R(0))
    rho=(3*R.pi()*q(2110)*T*T).root(3) if vi else R(0)
    g=((q(1500)*s+2*T)*(q(2200)**2+q(1070)**2).sqrt()
       +slope*t.sqrt()*(q(1790)**2+q(970)**2).sqrt()
       +q(1940)*s*mean.sqrt())
    Z=q(1150)**2+q(1940)**2*mean
    M=q(1070)**2+q(980)**2*mean
    mass=2*H**2*(2*H).exp()*(q(1670)*Z+q(670)*M+4*p/eta*(Z+M))
    total=(p*g*g+mass+2*rho*(q(690)+q(400)*t)
           +q(2320)*T+3*s*s+mean*q(700)+30*q(450)*s*s/q(4690))
    assert total<q(970) and H<q(110),(H,total)
    print('PASS concentrated in thousandths',si,vi,'cost (millionths)',
          (total*10**6).upper().ceil().unique_fmpz())
if __name__=='__main__':
    for s,v in [(80,150),(90,100),(100,70),(105,50),(110,30),(120,0)]:
        concentrated(s,v)
    for t,(a,b) in enumerate([(4690,6000),(6000,10000),(10000,16000),(16000,22000),
                (22000,30000),(30000,42000),(42000,54000),(54000,64000),(64000,67500)]):
        result=max(test(l,h,t) for l,h in grid(a,b))
        print(a,b,result,flush=True)
        assert result[0]<1000000
