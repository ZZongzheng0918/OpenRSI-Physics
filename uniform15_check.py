"""Extra rational checks for stress.md, in addition to uniform14."""
import sys
from pathlib import Path
from math import factorial
sys.path.insert(0, str(Path(__file__).resolve().parent))
from unified9_aux import R, dot, edges, w, f
from uniform13_check import scalar

def ck(b):
    if not b:
        raise ArithmeticError("uniform15 bound failed")

n,H=R(".00098"),100
delta=R(".00013")
D=R(".0125")
J=R("2.05")
m=400

def profile(x):
    return R(".122")*((x+R(".0401"))**2+R(".00081"))

def geometry():
    N=100000
    ck(sum(R("11.52")**i/factorial(i) for i in range(70))>N)
    ck(8*R("12.15")*N/(N*N-1)<n and n*H**4<N)
    ck(R(".75")*n<R(".00074"))
    ck(1-R(".75")*(11+R(1,H))**2/H**2>R("1.004")**-3)
    hm=sum(R(1,i) for i in range(1,13))
    ck(R("1.004")**4*11*12/4<34)
    ck(R("1.004")**4/(4*hm)<R(".084"))
    drift=R("1.5")*(J+R(m+1,H**2))
    ck(profile(J)+drift*(m+1)/H**2<R(".69"))
    ck(drift/R(".31")<R("10.2"))
    hm=sum(R(1,i) for i in range(1,m+1))-R("10.2")*m/H**2
    ck(R(".75")/hm<R(".122"))
    ck(R(m+1,H**2)<=R(".0401") and R(m*(m+1),2*H**4)<R(".00081"))
    ck((R(".92")-R(".90"))*H**2>20 and (R("2.61")-R("2.60"))*H**2>20)
    print("PASS inverse-cube growth through 2.05 H^2")

def excess(b):
    lo,hi=0,100000
    p=profile(b)
    while hi-lo>1:
        k=(lo+hi)//2
        if (1+R(k,100000))**3*(1-p)>=1:hi=k
        else:lo=k
    u=R(hi,100000)
    ck((1+u)**3*(1-p)>=1)
    return u

def flat():
    step=R(".005")
    for eps,a0,t in [(R(".000015"),R(".45"),R(".135")),(R(".0005"),R("1.30"),R(".41"))]:
        total=64*eps/(t*(t-R(1,H**2)))+(J-t)**-2+(J+t)**-2
        a=a0
        while a<J:
            total+=2*(step+R(1,H**2))*excess(a+step)*((a-t)**-3+(a+t)**-3)
            a+=step
        print("tent cost upper thousandths",1+int(total*1000))
        ck(a==J and total<R(".92"))
    ck(64*R(".002")/(R(".9")*(R(".9")-R(1,H**2)))+2/R("1.6")**2<1)
    print("PASS all three sublevel radii")

def transport():
    ck((1-R(".75")*n*4*R("1.42")**3)*R("1.0029")**3>1)
    ck(R("1.020")**-3-36*R(".75")*n>R("1.030")**-3)
    ck(R("1.002")**-3-36*R(".75")*n>R("1.012")**-3)
    for size,L,e in [(n,R("1.030"),R(".0005")),
                     (R("5.01")/H**2,R("1.012"),R(".00023")),
                     (R("2.61")/H**2,R("1.012"),R(".00013"))]:
        ck(2*size*L**4/R("4.74")<e)
    ck((1-R(".75")*4*80*R("1.020")**3/H**4)*R("1.00013")**3>1)
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(R(m0,(b-a)**2) for (a,b),m0 in zip(edges,w) if a<=i<b and b-a>1)
        ck(far*R("1.0029")**2<R("1.42")*near)
    for ell,e in [("1.000015",".00013"),("1.0005",".00023"),("1.002",".0005"),("1.02",".0029")]:
        gain=R("1.76")*(1-R(ell)**-3)-R("4.025")*(R("4.2")+R(".054"))*(R(e)-R(".00013"))
        ck(gain>delta/2)
    ck(R("1.85")-R(32,27)*R("4.2")/R("1.42")**3>R(".054")+delta/2)
    print("PASS scale transfer and pressure gain")

def trial():
    B=R("1.795")*H
    rho=R("1.805")
    pi=R(22,7)
    ck(R(1,3)+R(1,6)/B**2-2/pi**2<R(".132")<R(".364")**2)
    t=(pi/(2*B))**2
    loss=R(".694")*t+R("1.46")*(t*t+2*t/B)/16
    z3,z2=R("1.203"),R("1.645")
    ck(sum(R(1,k**3) for k in range(1,101))+R(1,20000)<z3)
    ck(sum(R(1,k*k) for k in range(1,101))+R(1,100)<z2)
    # Actual ranks never exceed N, so H_N <= 16 throughout the finite extension.
    z3-=R(1,8)
    z2-=R(1,4)
    bound=12*(R(".084")*(R(".132")*rho**2*z3+
        2*R(".364")*rho*(13*z3+z2)/H+(13**2*z3+26*z2+16)/H**2)
        +34*z3/H**2)
    rank2=R("1.5")*t*(R(34,H**2)+R(".084")*(rho+R(15,H))**2)
    total=rank2+loss*H**2+bound+R(1,49)
    print("sine constant in millionths below",1+int(total*10**6))
    ck(total<R("1.30"))
    ck(R("1.30")/H**2<=delta)
    ck(R("1.30")**2*R(".92")/H**2<D**2)
    print("PASS second moment and spectral estimate")

def peak():
    ck(R(".104")*dot(f,f)-R(".007")>R(".014"))
    ck(R(".104")*max(f)<R(".054"))
    for x in [R(1),R(50,7)]:
        val=sum(v*min(R(".104")*v*x,R(".054")) for v in f)
        ck(val-min(R(".007")*x,R(".05"))>R(".001"))
    ck(D*D/(16*R(".014"))<R(".014")/16-delta/2)
    for A,a,p in [(R(".134"),R(".129"),R(".06")),(R(".19"),R(".185"),R(".03"))]:
        ck(A/4<R(".049"))
        ck(A-R(".0009")/R(".2079")>a)
        c=2*A*R(".18")*p
        b=R(".00047")
        ck((a*R(".2079")*p+2*b*c/(b+c)-delta/2)*p>D**2/(16*a))
    print("PASS peak exclusion in three stages")

def stress():
    scalar(R(".214"),R(".12"),R(".965"))
    bs={2:R(".74"),3:R(".47"),4:R(".32")}
    A=sum(v/k for k,v in bs.items())
    Q=sum(v/k*(R(".75")-R(".29")*A-R(".257")*v) for k,v in bs.items())
    ck(Q-R(".214")-3*R(".00074")*A>R(".036"))
    t=R(".00149")
    ck(1-R("1.0005")**-3>t)
    coeff=R("15.5")/(1-delta/(2*t))
    ck(R("1.30")**2*R("2.61")/H**2<R(".0211")**2)
    ck(coeff*R(".03")<R(".5") and coeff*(delta+R(".0211")/2)<R(".21"))
    print("PASS stress with the peak removed before Cauchy")

if __name__=="__main__":
    geometry()
    flat()
    transport()
    trial()
    peak()
    stress()
