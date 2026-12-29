"""Additional rational checks for advance18.md, Python 3.12 standard library."""
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from unified9_aux import R, edges, w, f, dot

def check(v,*args):
    if not v:
        raise ArithmeticError(*args)

N=30000
H=R("56.5")
n=R(".00292")
eta=R(".00219")
harm=R("11.2")
delta=R(".000324")
D=R(".0198")
T=R("1.033")

def spectral():
    for a,m in [("10.31",N),("10.55",38000)]:
        check(sum(R(a)**i/factorial(i) for i in range(70))>m)
    check(8*R("10.94")*N/(N*N-1)<n and n*H**4<N)
    check(R("10.55")+R(".63")<harm)
    check(R(".75")*n<=eta)
    b=R("1.009")
    check(1-R(".75")*(10+1/H)**2/H**2>b**-3)
    check(b**4/4<R(".26"))
    check(R(1,2)/H<R(".009") and R("1.959")+7+23/H<10)
    m=23
    B=R("1.941")*H
    M=R("1.959")
    pi=R(22,7)
    check(R(1,3)+R(1,6)/B**2-2/pi**2<R(".132")<R(".364")**2)
    t=(pi/(2*B))**2
    loss=R(".694")*t+R("1.46")*(t*t+2*t/B)/16
    z3,z2=R("1.053"),R("1.234")
    A=R(".26")/sum(R(1,i) for i in range(1,m+1))
    C=A*m*(m-1)/2
    odd=12*(A*(R(".132")*M*M*z3+R(".728")*M*z2/H+
               (harm+14*H/(3*B))/H**2)+C/H**2*(z3+2*z2/B))
    L=M+1/H
    even=3*R(".26")*t*(harm/2*L**2+7*L+(7+2/H)**2/4)
    check(7-1/H>R("6.9"))
    total=loss*H**2+odd+even+1/R("6.9")**2
    print("sine upper millionths",1+int(total*10**6))
    check(total<T)
    check(T/H**2<delta)
    check(T**2*R("1.17")/H**2<D**2)
    check(T**2*R("2.79")/H**2<R(".0306")**2)
    print("PASS finite geometry and weighted sine")

rows=[
    (34,"0.58","0.15",4),
    (85,"0.69","0.2",5),
    (125,"0.76","0.23",5),
    (165,"0.81","0.25",5),
    (200,"0.85","0.27",6),
    (220,"0.88","0.28",6),
    (250,"0.91","0.29",6),
    (280,"0.94","0.305",6),
    (310,"0.96","0.315",6),
    (350,"1","0.33",7),
    (430,"1.06","0.35",7),
    (550,"1.14","0.385",8),
    (740,"1.26","0.425",9),
    (1000,"1.39","0.475",10),
    (2000,"1.77","0.61",13),
    (5600,"2.21","0.87",19),
]
J=R(2)
m=120
C=R("12.7")

def profile(x):
    return R(".154")*((x+(m+1)/H**2)**2+m*(m+1)/(2*H**4))

def excess(b):
    lo,hi=0,100000
    p=profile(b)
    while hi-lo>1:
        k=(hi+lo)//2
        if (1+R(k,100000))**3*(1-p)>=1:
            hi=k
        else:
            lo=k
    u=R(hi,100000)
    check((1+u)**3*(1-p)>=1)
    return u

def tents():
    drift=R("1.5")*(J+(m+1)/H**2)
    check(profile(J)+drift*(m+1)/H**2<1-drift/C)
    hm=sum(R(1,i) for i in range(1,m+1))-C*m/H**2
    check(1-C*m/H**2>0 and R(".75")/hm<R(".154"))
    check(R(".01")*H**2>20)
    step=R(".005")
    for u,r,t,_ in rows:
        a,t=R(r),R(t)
        Z=max(J,a)
        check(a>t>1/H**2)
        total=4*harm*R(u,10**6)/(t*(t-1/H**2))+(Z-t)**-2+(Z+t)**-2
        while a<J:
            total+=2*(step+1/H**2)*excess(a+step)*((a-t)**-3+(a+t)**-3)
            a+=step
        check(a==Z)
        print("tent",u,"upper millionths",1+int(total*10**6))
        check(total<R(".997"),u)
    print("PASS all 16 radii")

def transport():
    weights=list(map(R,["1.11",".89",".89","1.11"]))
    check(sum(weights)==4)
    for j in range(4):
        c=sum(R(2,k**3)*sum(z*max(0,k-abs(i-j)) for i,z in enumerate(weights)) for k in range(1,33))
        check(c>R("4.99"))
    e0=R(".00018")
    big=R(".0086")
    check((1-R(".75")*n*4*R("1.42")**3)*(1+big)**3>1)
    check((1-R(".75")*4*80*R("1.03")**3/H**4)*(1+e0)**3>1)
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(v*((1+big)/(b-a+big))**2 for (a,b),v in zip(edges,w) if a<=i<b and b-a>1)
        check(R(".35")*far<R(".5")*near)
    ell=R(1)
    for u,r,_,l in rows+[(30000,"","",70),(420000,"","",0)]:
        if u==420000:
            e=big
        else:
            end=1+R(u,10**6)
            L=1+R(l,1000)
            n1=(2*R(r)+8/H**2)/H**2 if r else n
            n2=(2*R(r)+74/H**2)/H**2 if r else n
            check(end**-3-36*R(".75")*n2>L**-3,u)
            e=2*n1*L**4/R("4.99")
        check(e<=big)
        gain=R("1.76")*(1-ell**-3)-R("4.025")*(R("4.2")+R(".054"))*max(0,e-e0)
        if ell==1:
            check(e<=e0)
        else:
            check(gain>delta/2,u,1+int(e*10**6),int(gain*10**6))
        ell=1+R(u,10**6)
    check(R("1.85")-R(32,27)*R("4.2")/R("1.42")**3>R(".054")+delta/2)
    print("PASS weighted cuts, sharpening of edge ratios, all inactive gains")

def peak():
    a=R(".079")
    b=R(".053")
    small=R(".0453")
    check(a/2<b and a-R(".007")/dot(f,f)>small)
    for x in [R(".25"),R(".5"),R(50,7)]:
        cost=sum(v*min(a*v*x,b) for v in f)-min(R(".007")*x,R(".05"))
        check((cost-delta/2)*x>D*D/(16*small))
    g=[dot(f,f)]+[dot(f[:-j],f[j:]) for j in range(1,5)]
    K=sum(R(u,20)**2/g[j+1] for j,u in enumerate([10,6,3,1]))
    for A,p in [(R(".108"),R(".06")),(R(".189"),R(".03"))]:
        check(A/4<R(".048"))
        alpha=A-R(".0009")/g[0]
        check((alpha*g[0]*p+1/(170+K/(4*A*p))-delta/2)*p>D*D/(16*alpha))
    print("PASS large peaks and two residual tests")

def stress():
    bs={2:R(".74"),3:R(".47"),4:R(".32")}
    A=sum(v/k for k,v in bs.items())
    ak={k:v/k*(R(".75")-R(".29")*A-R(".257")*v) for k,v in bs.items()}
    a=R(".0343")
    check(min(ak.values())>0 and sum(ak.values())-R(".214")-3*eta*A>a)
    check(16*(a-R(".75")*bs[3]/27-R(".26")*(R(".037")-R(1,32)))>R(".315"))
    cost=sum(v*(k*k-1)*64/12 for k,v in ak.items())+3*(bs[2]/2+bs[4]/4)+24*a+R(".13")
    check(max(cost/R(".69"),4*A)<R("15.6"))
    t=R(".00299")
    check(1-R("1.001")**-3>t)
    coeff=R("15.6")/(1-delta/(2*t))
    check(coeff*R(".03")<R(".5") and coeff*(delta+R(".0306")/2)<R(".315"))
    print("PASS final stress absorption for N >= 30000")

if __name__=="__main__":
    spectral()
    tents()
    transport()
    peak()
    stress()
