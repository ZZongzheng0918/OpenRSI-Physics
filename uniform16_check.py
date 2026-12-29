"""Additional rational verification for proof.md. Use Python 3.12."""
from pathlib import Path
import sys
from math import factorial
sys.path.insert(0,str(Path(__file__).resolve().parent))
from unified9_aux import R, dot, edges, w, f, bern

def ck(b,*args):
    if not b: raise ArithmeticError(*args)

N,H=38000,63
n=R(".00236")
delta=R(".000263")
D=R(".0183")
m=160
J=R("1.85")
def profile(x):
    return R(".1405")*((x+R(".0406"))**2+R(".00083"))

def geometry():
    ck(sum(R("10.55")**i/factorial(i) for i in range(70))>N)
    ck(sum(R("11.6")**i/factorial(i) for i in range(70))>100000)
    ck(8*R("11.18")*N/(N*N-1)<n and n*H**4<N)
    ck(R(".75")*n<R(".00178"))
    ck(1-R(".75")*(10+R(1,H))**2/H**2>R("1.008")**-3)
    drift=R("1.5")*(J+R(m+1,H**2))
    ck(profile(J)+drift*(m+1)/H**2<1-drift/R("7.6"))
    hm=sum(R(1,i) for i in range(1,m+1))-R("7.6")*m/H**2
    ck(R(".75")/hm<R(".1405"))
    ck(R(m+1,H**2)<=R(".0406") and R(m*(m+1),2*H**4)<R(".00083"))
    ck(R(".01")*H**2>20)
    print("PASS gap envelope through 1.85 H^2")

def excess(b):
    lo,hi=0,100000
    p=profile(b)
    while lo+1<hi:
        k=(lo+hi)//2
        if (1+R(k,100000))**3*(1-p)>=1:hi=k
        else:lo=k
    u=R(hi,100000)
    ck((1+u)**3*(1-p)>=1)
    return u

rows=[
# maximum excess in millionths, tent radius bound, inner radius
(30,".60",".157"),
(110,".80",".24"),
(180,".92",".286"),
(235,".99",".312"),
(280,"1.04",".329"),
(390,"1.16",".370"),
(480,"1.25",".399"),
(600,"1.36",".432"),
(780,"1.50",".472"),
(1000,"1.65",".513"),
(1240,"1.80",".551"),
(1800,"2.32",".652"),
(3000,"2.60",".868"),
(5000,"3.10","1.1")]
def tent():
    step=R(".005")
    for u,r,t in rows:
        a,t=R(r),R(t)
        total=52*R(u,10**6)/(t*(t-R(1,H**2)))
        if a>J:
            total+=2/(a-t)**2
        else:
            total+=(J-t)**-2+(J+t)**-2
            while a<J:
                total+=2*(step+R(1,H**2))*excess(a+step)*((a-t)**-3+(a+t)**-3)
                a+=step
            ck(a==J)
        print("tent",u,"upper millionths",1+int(total*10**6))
        ck(total<1,u)

def transport():
    e0=R(".00018")
    ck((1-R(".75")*n*4*R("1.42")**3)*R("1.007")**3>1)
    ck((1-R(".75")*4*80*R("1.03")**3/H**4)*(1+e0)**3>1)
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(R(v,(b-a)**2) for (a,b),v in zip(edges,w) if a<=i<b and b-a>1)
        ck(far*R("1.007")**2<R("1.428")*near)
    ck(R("1.428")*R(".35")<R(".5"))
    ell=R(1)
    for u,r,_ in rows+[(30000,"",""),(420000,"","")]:
        if u==420000:
            e=R(".007")
        else:
            end=1+R(u,10**6)
            L=R("1.01") if u<=1000 else R("1.021") if u<=5000 else R("1.06")
            n1=(2*R(r)+R(8,H**2))/H**2 if r else n
            n2=(2*R(r)+R(74,H**2))/H**2 if r else n
            ck(end**-3-36*R(".75")*n2>L**-3,u)
            e=2*n1*L**4/R("4.74")
        gain=R("1.76")*(1-ell**-3)-R("4.025")*(R("4.2")+R(".054"))*max(0,e-e0)
        if ell==1:ck(gain>=0)
        else:ck(gain>delta/2,u,1+int(e*10**6),float(gain))
        ell=1+R(u,10**6)
    ck(R("1.85")-R(32,27)*R("4.2")/R("1.42")**3>R(".054")+delta/2)
    for a,b,c,A,B in [(".2",".052","2.2",".108",".048"),(".17",".0565","2.2",".079",".053"),
                       (".2",".052",".26",".189",".048")]:
        ck((1-R("4.025")*e0)*R(a)-R("4.025")*e0*R(c)*57>R(A))
        ck((1-R("4.025")*e0)*R(b)-R("4.025")*e0*R("4.2")>R(B))
    print("PASS pressure transfer in all intervals")

def trial():
    B=R("1.892")*H
    M=R("1.908")
    pi=R(22,7)
    ck(R(1,3)+R(1,6)/B**2-2/pi**2<R(".132")<R(".364")**2)
    ck(1+R(1,2*H)<R("1.008"))
    ck(R("1.908")+7+R(24,H)<10)
    t=(pi/(2*B))**2
    loss=R(".694")*t+R("1.46")*(t*t+2*t/B)/16
    z3,z2=R("1.053"),R("1.234")
    ck(R(7,8)*(sum(R(1,k**3) for k in range(1,101))+R(1,20000))<z3)
    ck(R(3,4)*(sum(R(1,k*k) for k in range(1,101))+R(1,100))<z2)
    hm=sum(R(1,i) for i in range(1,25))
    ck(R("1.008")**4/4<R(".26"))
    A=R(".26")/hm
    C=A*24*23/2
    odd=12*(A*(R(".132")*M*M*z3+R(".728")*M*z2/H+
               (13+14*H/(3*B))/H**2)+C/H**2*(z3+2*z2/B))
    L=M+R(1,H)
    even=3*R(".26")*t*(R(13,2)*L**2+7*L+(7+R(2,H))**2/4)
    total=loss*H**2+odd+even+1/R("6.9")**2
    print("sine constant upper millionths",1+int(total*10**6))
    ck(total<R("1.04"))
    ck(R("1.04")/H**2<delta)
    ck(R("1.04")**2*R("1.21")/H**2<D**2)
    print("PASS convolution trial and layer sums")

def green():
    # P(x) = residual / x in the energy. Build the exact degree 109 lower polynomial.
    a=4*sum(R(2,(2*i+1)*3**(2*i+1)) for i in range(20))
    p=[R(0),a]
    for k in range(1,110):p.append((k*k*p[-1]-R(1,k))/(k+1)/R(2*k+1,2))
    b,c=[1],[1,-2]
    q=[R(0)]*6
    for k in range(1,6):
        m0=R((-1)**(k+1),k**3)-{1:R(".007"),5:R(".0045")}.get(k,0)
        for i in range(1,k+1):
            p[i]+=2*m0*c[i]
            q[i]-=R([0,10,6,3,1,0][k],20)*c[i]
        e=[0]*(k+2)
        for i,v in enumerate(c):
            e[i]+=2*v
            e[i+1]-=4*v
        for i,v in enumerate(b):e[i]-=v
        b,c=c,e
    p=[v/2 for v in p[1:]]
    ck(q[1:]==list(map(R,["7.7","-17.6","17.6","-6.4","0"])))
    ck(R("35.2")**2<4*R("19.2")*R("17.6"))
    ck(sum(q)>0)
    ck(sum(abs(v)*i*(i-1) for i,v in enumerate(p))<140)
    n0=4096
    base=10**18
    pc=[int(v*base//1) for v in p]
    def horner(a,b):
        v=0
        for coef in reversed(pc):v=v*a//b+coef
        return v
    total=0
    for side in [0,1]:
        B=n0*n0
        r=side*B
        prev=horner(r,B)
        for i in range(1,n0+1):
            b=n0*n0+i*i
            a=n0*n0 if side else i*i
            curr=horner(a,b)
            x=(a*B-r*b)
            lo=min(curr,prev)-((18*base*x*x)//((b*B)**2)+1)
            ck(lo>0)
            u,v=(a,b) if side else (r,B)
            y,d=(r,B) if side else (a,b)
            Q=77*v**3-176*u*v**2+176*u*u*v-64*u**3
            # upper integral over dt/(1+t^2) in units of 10^-6
            total+=1+10**6*y*Q*Q*base*n0//(100*d*v**6*lo*B)
            prev,r,B=curr,a,b
    val=R(total,10**6)*2/R("3.14")
    print("Green norm upper thousandths",1+int(1000*val))
    ck(val<170)

def peak():
    a=R(".079")
    b=R(".053")
    small=R(".0453")
    ck(a/2<b and a-R(".007")/dot(f,f)>small)
    for x in [R(".25"),R(".5"),R(50,7)]:
        cost=sum(v*min(a*v*x,b) for v in f)-min(R(".007")*x,R(".05"))
        ck((cost-delta/2)*x>D*D/(16*small))
    g=[dot(f,f)]+[dot(f[:-j],f[j:]) for j in range(1,5)]
    ck(g[0]>R(".2079"))
    K=sum(R(u,20)**2/g[j+1] for j,u in enumerate([10,6,3,1]))
    for A,p in [(R(".108"),R(".06")),(R(".189"),R(".03"))]:
        ck(A/4<R(".048"))
        alpha=A-R(".0009")/g[0]
        ck((alpha*g[0]*p+1/(170+K/(4*A*p))-delta/2)*p>D*D/(16*alpha))
    print("PASS one large site and both Green peak exclusions")

def stress():
    bs={2:R(".74"),3:R(".47"),4:R(".32")}
    A=sum(v/k for k,v in bs.items())
    ak={k:v/k*(R(".75")-R(".29")*A-R(".257")*v) for k,v in bs.items()}
    ck(min(ak.values())>0 and sum(ak.values())-R(".214")-3*R(".00178")*A>R(".035"))
    ck(16*(R(".035")-R(".75")*bs[3]/27-R(".26")*(R(".037")-R(1,32)))>R(".32"))
    cost=sum(v*(k*k-1)*64/12 for k,v in ak.items())+3*(bs[2]/2+bs[4]/4)+24*R(".035")+R(".13")
    ck(max(cost/R(".69"),4*A)<R("15.7"))
    t=R(".00299")
    ck(1-R("1.001")**-3>t)
    coeff=R("15.7")/(1-delta/(2*t))
    ck(R("1.04")**2*R("3.31")/H**2<R(".0301")**2)
    ck(coeff*R(".03")<R(".5") and coeff*(delta+R(".0301")/2)<R(".32"))
    print("PASS two-step remainder and restored spectral comparison")

if __name__=="__main__":
    geometry()
    tent()
    transport()
    trial()
    green()
    peak()
    stress()
