"""PC-91296: exact inequalities in the turning frame. Standard library."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v
import endpoint_check as ep
from fractions import Fraction as F
from pure_check import Z
from itertools import product

def lower(name,h,order):
    # x = .15 t and y = +/- x w, plus exchange and simultaneous negation
    n=max(i+j for i,j in h.t)
    m=max(max(i,j) for i,j in h.t)
    v.require(all((i+j)%2==0 and i+j>=order for i,j in h.t))
    counts=[]
    for swap,sign in product((0,1),(-1,1)):
        a={(i+j-order,(i,j)[swap]):b*15**(i+j)*100**(n-i-j)*sign**((i,j)[swap])
           for (i,j),b in h.t.items()}
        # t,w in [0,1]. Scaled monomial to Bernstein.
        for ax,N in enumerate([n-order,m]):
            result={}
            for (i,j),b in a.items():
                d=(i,j)[ax]
                for k in range(d,N+1):
                    key=(k,j) if ax==0 else (i,k)
                    result[key]=result.get(key,0)+b*v.choose(N-d,k-d)*v.factorial(k)*v.factorial(N-k)
            a=result
        counts.append(v.count([[a.get((i,j),0) for j in range(m+1)] for i in range(n-order+1)]))
    print(name,n,m,counts,flush=True)

def test():
    den,P,Q=ep.connection()
    D=Z(den.terms)
    x,y,w=[[Z((a+(-1)**i*b).terms) for i in (0,1)] for a,b in zip(P,Q)]
    p,q=Z({(1,0):1}),Z({(0,1):1})
    h=F(7,27)*(p-q)
    L=1+h*h
    U=D*L
    wx=[(1-h*h)*x[i]-2*h*y[i] for i in (0,1)]
    wy=[2*h*x[i]+(1-h*h)*y[i]+U*F(1-i,3) for i in (0,1)]
    wz=[w[i]*L-D*2*h.grad(i) for i in (0,1)]
    R=F(97,100)**2*((p+q)**2+F(1,1)/F("2.324")**2*(p-q)**2)
    for name,z,c,n in [('turn',wz,'1.14',2),('lateral',wy,'.21',2),('forward',wx,'.75',1)]:
        poly=U**2*R**n*F(c)**2-z[0]**2-F("2.324")**2*z[1]**2
        lower(name,poly,2*n)
if __name__=='__main__':
    test()

def scalars():
    ck=v.require
    up,lo=F(355,113),F(333,106)
    a,b=F(".28583"),F(".05293")
    ck(F("2.323")**2<a/b<F("2.324")**2)
    ck(8**2<1/(a*b)<F("8.131")**2)
    D=F(".0176")
    ck(F(".01703")*F("8.131")/(16-F("8.131"))<D)
    ck(F(".03629")/(up*F("2.324"))-2*D**2>F(".0659")**2)
    ck(F(".04490")/(lo*F("2.323"))+D**2/4<F(".079")**2)
    ck((F(".112")-F(".079"))**2>D**2*up**2/3)
    ck((1+F("2.324")**2)*F(".112")**2<F(".284")**2)
    ck(F(".142")/(1-F(".142")**2/2)<F(".15"))
    ck(F(".000228")*F(".786")<F(".0135")**2)
    ck((F("1.05")/F("8.131")-F(".112")*F(".786"))**2*F(".11")>F(".0135")**2)
    ck(F("1.14")*F(".112")**2*F("1.05")<F(".0151"))
    r=F(14,27)
    ck(r*(1+F(".15")**2)<F(".531"))
    ck(r/(1+(r*F(".15"))**2)>F(".515"))
    ck(r*F(".15")**2/2<F(".006"))
    ck(F(".531")*F(".24")+F(".0151")/2<F(".136"))
    ck(1-(F(".531")*F(".24"))**2/2>F(".99"))
    s=(F(".136")*F(".0151")*F("1.05")/2+
       3*(F(".21")*F(".112")+F(".136")*F(".75"))*F(".112")*F("1.05"))/F(".99")
    d=(F(".0151")+F(".006")*s)/(F(".515")*F("2.323"))
    ck(s*s+d*d<F(".05")**2)
    def sine(x,j):
        return sum((-1)**i*x**(2*i+1)/v.factorial(2*i+1) for i in range(j+1))
    ck(sine(up/2,4)>1)
    ck(up*499<lo*500)
    for i in range(110,500):
        l,h=F(i,1000),F(i+1,1000)
        sn=sine(lo*l,5)
        # cos(2*pi*u)=1-2 sin(pi*u)^2. Upper bound the two contributions separately.
        cap=F(4,3)*sine(up*h,4)**2+4*(1-2*sn**2)*(h*(1-h) if 2*sn**2<1 else l*(1-l))
        t=2*F(".0659")*sn-F(".05")*h
        ck(t>0 and t*t>(D*up)**2*cap)
    # end of the exceptional arc
    ck((8*a*F(".0685")*(1-(F(".11")*up)**2/2)-F(".0898"))**2>F("11.35")*F(".01703")**2)
    ck(F(".515")*F(".0898")-F(".0151")/2>F(".531")*F(".072"))
    ck(F(".531")*F(".24")-F(".515")*F(".0898")+F(".0151")/2<F(".089"))
    ck(F(".079")**2+D**2<F(".081")**2)
    ck(F(".57")*F(".112")*F(".786")*F(".081")*F("8.131")*F(".0981")<F(".00325"))
    k,l=8*a,8*b
    freq=sum(2*(1+k*k*n*n)/(1-k*l*n*n)**2*sine(F(".11")*lo*n,5)**2 for n in (2,3,4))
    ck(freq>4)
    ck(F("3.37")**2>F("11.35"))
    ck(k*F(".0685")-F(".01703")*F("3.37")>F(".099"))
    ck(2*F(".01703")*4/F("3.37")>k*F(".0685")*2*(up*F(".11"))**2)
    ck(F(".515")*F(".099")-F(".00325")>F(".0477")>F(".531")*F(".089"))
    ck(F(".531")*F(".240")+F(".00325")<F(".131"))
    ck(F(".531")*F(".240")+F(".131")<F(".26"))
    ck(2*F(".104")/3+F(".525")*(F(".00325")/3+F(".131")*F(".75")*F(".112")+F(".21")*F(".112")**2)<F(".09"))
    ck(F(".531")*F(".24")-F(".515")*F(".099")+F(".00325")<F(".080"))
    print("PASS: 390 chord intervals, return cluster, |d| > .089 and |heading| < .080")

if __name__=='__main__':
    scalars()
