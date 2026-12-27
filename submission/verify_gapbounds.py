"""Extension of (U6) to a prescribed first mode. See gapbounds.md."""
from pathlib import Path
import sys
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_uniform as V
from verify_uniform import T,U,N,Q,ceil,isqrt
def mass(m):
    c,b=F(1),F(0)
    for j in range(1,301):
        c*=1-F(m-2,m*j)
        b+=c*c/(m*j+1)
    b+=c*c*F(301,300)**2/(2*(m-2))
    return ceil(U*b.numerator,b.numerator+b.denominator)
def test(data,u,p=2):
    hh,cc,gg,qs,gs,cap,shift=data
    lo=p+1
    Rlast=0
    delta={}
    # Subordination: |1+g| >= 2^(-2/p) so ||inverse|| <= 2^(2/p).
    RM=next(x for x in range(T,4*T+1,T//100) if x**p>=16*T**p)
    for n in range(lo,N+1):
        R=T
        if n>=2*p+1:
            e=1+isqrt((n+1-p)**2*u*T*T//(8*(U-u)))
            R=RM if e>=T//2 else min(RM,ceil(T**3,(T-e)**2))
        delta[n]=R-Rlast
        Rlast=R
    val=(RM-Rlast)*gg[N]
    h={}
    for n in range(N,lo-1,-1):
        loss=ceil(n*(val+Rlast*gg[n]),T)
        h[n]=hh[n]+min(0,cc[n]*u//U)+shift*U//u-ceil(loss*U,U-u)
        if h[n]<=0:return False,('mode',n)
        val+=delta[n]*gg[n]
        Rlast-=delta[n]
    j=N+1
    tail=hh[j]+min(0,cc[j]*u//U)+shift*U//u-ceil(gg[j]*U*RM,4*T*(U-u))
    if tail<=0:return False,('tail',)
    for l in range(2*p+1,N+1):
        b=0
        for m in range(lo,(l+1)//2+1):
            n=l+1-m
            q=min(qs[m,n],ceil(cap*(m*n-p*(p+1)),8*m*n))
            d=(h[m]+h[n])//2-ceil(u*q,U)-1
            if d<=0:return False,('d',m,n)
            b+=(1 if n==m else 2)*ceil(u*gs[m,n],4*U*d)
        h[l]-=b
        if h[l]<=0:return False,('budget',l)
    for (m,n),q in qs.items():
        if m<lo: continue
        q=min(q,ceil(cap*(m*n-p*(p+1)),8*m*n))
        if (h[m]+h[n])//2-ceil(u*q,U)<=1:return False,('quartic',m,n)
    ht=tail//2
    low=min(ht,min(h.values()))
    dmin=(min(ht,min(h[n] for n in range((N+2)//2,N+1)))+low)//2-ceil(u*cap,8*U)-1
    if dmin<=0:return False,('td',)
    if ht*8*U*dmin*(N+1)*(N+2)<u*cap*cap*5:return False,('D9',)
    return True,('ok',)

def prepare():
    V.INTP=V.interpolate()
    V.PMAT,V.DMAT,V.RMAT=V.matber(100,V.H),V.matber(100,N//4+V.H-1),V.matber(100,V.D)
    V.KERN,V.LINEAR=V.matrices()

def blocks():
    for start,end,steps in [(14,28,12),(28,56,12),(56,112,12),(112,224,12),
                            (224,448,12),(448,784,11)]:
        for k in range(steps):
            a=Q(start)*(Q(end)/start)**(Q(k)/steps) if k else Q(start)
            b=Q(start)*(Q(end)/start)**(Q(k+1)/steps) if k+1<steps else Q(end)
            yield a,b
CUT=[(4,17),(5,49),(6,83),(7,125),(8,177),(9,237),(10,299),
     (11,376),(12,448),(13,521),(14,607),(15,673),(16,745),(17,784)]
if __name__=='__main__':
    prepare()
    masses={p:mass(p) for p,upper in CUT}
    count=0
    for a,b in blocks():
        p=next(j for j,limit in CUT if a < limit)
        u=masses[p]
        v=int((Q(U)*21/(100*a)).upper().ceil().unique_fmpz())
        for ix,args in enumerate(V.block_inputs(a,b)):
            ds=V.radial(a,b,*args)
            for q,budget in [(2,v),(p,u)]:
                ok,why=test(ds,budget,q)
                V.check(ok,(a,b,ix,q,budget,why))
        count+=1
        print("PASS block",count,"first degree",p,"mass units",u,
              "or general case, mass units",v,flush=True)
    V.check(count==71,count)
    print("PASS all gap thresholds to 784 and omega * mu <= 0.21")
