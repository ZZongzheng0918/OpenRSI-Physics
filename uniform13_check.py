"""Rational certificate for stress.md. See also the checks of unified12."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from unified12_check import check_rect
from unified9_aux import *
from math import factorial

def ck(x):
    if not x:
        raise ArithmeticError("uniform13")

def spacing():
    N=4000000
    n=R(".000032")
    H=590
    ck(sum(R("15.3")**i/factorial(i) for i in range(70))>N)
    ck(sum(R(1,i) for i in range(1,11))<R("2.93"))
    ck(sum(R("2.3")**i/factorial(i) for i in range(30))+R("2.3")**30/factorial(30)*2<10)
    ck(8*R("15.93")*N/(N*N-1)<n and n*H**4<N)
    for L,e in [("1.011",".0000332"),("1.42",".000092")]:
        ck((1-3*n*R(L)**3)*(1+R(e))**3>1)
    ck(R(64,H**2)<R(".00019"))
    ck((1-R(".00019"))*(1+R(".0001"))**2>1)
    ck((1+R(".0001"))**3/2<R(".5002"))
    z3=sum(R(1,j**3) for j in range(1,101))+R(1,20000)
    z2=sum(R(1,j**2) for j in range(1,101))+R(1,100)
    ck(z3*7/8<R("1.053") and z2<R("1.645"))
    ck(R(1,2*H)<R(".001"))
    B=R("1.329")*H
    L=6*H
    odd=R("1.053")+5*z2/B+10*(R(L,100))/B**2+10*L/B**3+5*L**2/B**4+L**3/B**5
    even=R(22,7)**2/16/B**2*(R(L,100)+3*L/B+3*L**2/B**2+L**3/B**3)
    err=12*R(".5002")*R("1.331")**2*(R(".0854")*odd+even)
    t=(R(22,7)/(2*B))**2
    loss=R(".694")*t+R("1.46")*(t*t+2*t/B)/16
    x=loss*H**2+err+R(1,25)
    print("sine constant in millionths below",1+int(x*10**6))
    ck(x<R("2.03"))
    ck(R("2.03")**2*n*(1+R(5,N))<R(".0115")**2)
    ck(R("2.03")/H**2<R(".000006"))
    print("PASS spacing, sine and parity estimates")

def transfer():
    # The radius substitution here maps R=.8x into the verifier of unified12.
    for C,A,z in [(R("3.75"),0,R(".8")),(0,1,R(".68")),(0,-1,R(".68"))]:
        K={(0,0):1,(1,0):-2,(2,1):1,(3,0):R(1,2),(3,2):-R(1,2),
           (5,0):R("3.4"),(5,2):-R("6.8"),(5,4):R("3.4")}
        if C:
            B={(1,0):-1,(2,1):2,(3,2):-1}
            for (p,q),v in K.items():
                for i in [0,1]:B[p+i,q+i]=B.get((p+i,q+i),0)+C*v
        else:
            B={k:v*R("5.3") for k,v in K.items()}
            B[2,1]+=A
            B[0,2]=-A
        print("Bernstein leaves",check_rect({(i,j):v*(z/R(".8"))**i for (i,j),v in B.items()}))
    a=R(".68")
    # K >= A times .84 and K >= u^2 times .90 for a<=R<=1.
    ck(1-a/(4*(R("3.4")*a*a-R(".5")))>R(".84"))
    ck(R("3.4")*a*a-R(".5")-a/4>R(".90"))
    ck(((1+a)/a)**3<18*R(".84"))
    ck((1+a)/a**6<20*R(".9"))
    ck(R("3.4")*R(".8")**2-R(".5")-R(".8")>R(".87"))
    ck(20<=4*R("5.3")*R(".95"))
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(R(m,(b-a)**2) for (a,b),m in zip(edges,w) if a<=i<b and b-a>1)
        ck(far*R("1.000092")**2<R("1.42")*near)
    ck(R("1.42")*R(".95")*R("3.75")<R("5.3"))
    # Fourth order upper bound via Gram.
    D=[[R(int(j==b)-int(j==a)) for j in range(6)] for a,b in edges]
    Q=mul(mul(D,diag([1/x for x in f])),tr(D))
    T=[[u*u for u in row] for row in Q]
    spd(add(diag([R(57000*(b-a)**5,m) for (a,b),m in zip(edges,w)]),scale(T,-1)))
    for eps,a,b,A,L in [(R(".0000332"),R(".2"),R(".052"),R(".159"),R(".048")),
                         (R(".0000332"),R(".17"),R(".0565"),R(".129"),R(".053")),
                         (R(".000092"),R(".17"),R(".0565"),0,0)]:
        z=R("6.3")*eps
        ck((1-z)*a-z*R("3.4")*57>A)
        ck((1-z)*b-z*R("3.4")*R("4.2")>L)
    print("PASS pressure transfer and quartic Gram")

def scalar(E,S,r0):
    # r(Phi + E s^2) at the interior critical point.
    d={0:1,1:-2,4:1,3:R(".5"),7:-R(".5"),5:E,9:-2*E,13:E}
    a=[sum(v*(-1)**j*comb(i,j) for i,v in d.items()) for j in range(14)]
    ck(a[:2]==[0,0] and r0**2-r0**6>S and 3*r0**4>1)
    ck(S<R(".25"))
    for i in range(12):
        ck(sum(a[j+2]*(1-r0)**j*comb(i,j)/comb(11,j) for j in range(i+1))>0)

def peak():
    # Convex tangent to v^4 at v=.83.
    t=R(".83")
    c=4*t**3-4
    ck(4-3*t**4-c*c/4>2/R("1.09"))
    tail=lambda j:sum(R(1,k**j) for k in range(6,101))+R(1,(j-1)*100**(j-1))
    ck(R("1.09")*24*tail(5)<R(".007"))
    ck(R("1.09")*4*R(37,54)*tail(3)<R(".05"))
    D=R(".0115")
    delta=R(".000006")
    ck(R(".129")*dot(f,f)-R(".007")>R(".019"))
    ck(R(".129")*max(f)<R(".053") and R(".129")*min(f)-R(".007")>R(".0007"))
    ck(D*D/(16*R(".019"))<R(".0007")-delta/2)
    ck(R(".019")*R(".25")**2>R(".0007"))
    ck(R(".159")*R(".25")<R(".048"))
    ck(16*R(".203")*tail(5)<R(".0009"))
    ck(R(".159")-R(".0009")/R(".2079")>R(".154"))
    ck(dot(f,f)>R(".2079") and dot(f[1:],f[:-1])>R(".18"))
    u=R(".032")
    b=R(".00047")
    c=2*R(".159")*R(".18")*u
    ck((R(".154")*R(".2079")*u+2*b*c/(b+c)-delta/2)*u>D**2/(16*R(".154")))
    print("PASS tail majorant and peak exclusion")

def stress():
    p=R(".032")
    scalar(R(".216"),4*p,R(".963"))
    scalar(R(".203"),R(".038"),R(".99"))
    bs=[0,0,R(".74"),R(".47"),R(".32")]
    A=sum(bs[k]/k for k in range(2,5))
    ck(1-4*p*A>R(".96")**2)
    ck((1+R(".96"))**-2+R(3,16)*4*p/R(".96")<R(".29"))
    ck(R(".25")+R(3,16)*p<R(".257"))
    ck(p*R("1.095")<R(".038") and 4*p*max(bs)<R(".095"))
    ck(R(".203")**2*R("1.095")**5<R(".26")**2)
    a={k:bs[k]/k*(R(".75")-R(".29")*A-R(".257")*bs[k]) for k in range(2,5)}
    ck(min(a.values())>0)
    C=R(".036")
    ck(sum(a.values())-R(".216")-3*R(".000024")*A>C)
    ck(sum(R(1,k**5) for k in range(2,101))+R(1,4*100**4)<R(".037"))
    ck(16*(C-R(".75")*bs[3]/27-R(".26")*R(".037"))>R(".21"))
    loss=sum(y*(k*k-1)*R(64,12) for k,y in a.items())+3*(bs[2]/2+bs[4]/4)+24*C
    ck(loss<R("15.5")*R(".69") and 4*A<R("15.5"))
    ck(R("15.5")*p<R(".5") and R("15.5")*R(".0115")<R(".21"))
    print("PASS exact scalar minima and four-rank stress")

if __name__=="__main__":
    spacing()
    transfer()
    peak()
    stress()
