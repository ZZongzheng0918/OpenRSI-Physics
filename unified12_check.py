"""Exact checks for unified9_window.md. Also run the original unified9 certificate."""
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from unified9_aux import *
def check(cond):
    need(cond,"unified12 bound")
def check_rect(poly):
    # Scale R=.8x, t=y. Degree six in both variables.
    d=6
    mat=[[sum(v*R(4,5)**p*comb(i,p)*comb(j,q)/(comb(d,p)*comb(d,q))
              for (p,q),v in poly.items()) for j in range(d+1)] for i in range(d+1)]
    def certify(t,depth=0):
        if min(map(min,t))>0:return 1
        check(depth<20)
        l=[];r=[]
        for j in range(d+1):
            l.append(t[0])
            r.append(t[-1])
            t=[[(a+b)/2 for a,b in zip(row,col)] for row,col in zip(t,t[1:])]
        return certify(tr(l),depth+1)+certify(tr(r),depth+1)
    return certify(mat)

def transfer():
    K={(0,0):1,(1,0):-2,(2,1):1,(3,0):R(1,2),(3,2):R(-1,2),
       (5,0):4,(5,2):-8,(5,4):4}
    A={(1,0):-1,(2,1):2,(3,2):-1}
    for (p,q),v in K.items():
        for i in [0,1]:A[p+i,q+i]=A.get((p+i,q+i),0)+4*v
    counts=[check_rect(A)]
    for sign in [-1,1]:
        A={k:10*v for k,v in K.items()}
        A[2,1]+=sign
        A[0,2]=-sign
        counts.append(check_rect(A))
    x=R(".8")
    check(1/(2*x)+1/(2*x*x)<R("1.5"))
    check(2*(1+x)**3/x**3<32 and 2*(1+x)/x**8<64*R("2.5"))
    check(2/x**2<4*R("2.5"))
    check(3*(1+1/x**2)**2 <64*R("3.3"))
    e=R(".000016")
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(R(m,(b-a)**2) for (a,b),m in zip(edges,w) if a<=i<b and b-a>1)
        check(far*(1+e)**2<R("1.42")*near)
    check(1+2*4*R("1.42")<13 and 1+10<13)
    # Improved uniform h.
    check(R(".3")>R(".2")*R("1.2")**2)
    # Uniform h has two useful lower envelopes before transport.
    for a,b in [(R(".2"),R(".052")),(R(".17"),R(".0565"))]:
        check((R(".07")-b)*b/a>R(".9")*R(".07")**2)
        for q in [R(".0015"),b/a]:
            for i in range(1000):
                x,y=R(i,1000),R(i+1,1000)
                check(R(".115")*x*x-R(".00152")*R("4.2")+
                      R(".37")*max(0,R("3.99")-4*y*y-y/2)**2*q/(1+R("4.2")*q)>a*q)
    check(R(".115")*R(".57")**2/R(".0015")-R(".25")*23*R("4.2")>R(".2"))
    check(4*7*(R(".84")-R(".2"))>1)
    for eps,a,b,A,L in [(R(".000005"),R(".2"),R(".052"),R(".17"),R(".05")),
                         (R(".000005"),R(".17"),R(".0565"),R(".14"),R(".055")),
                         (R(".000016"),R(".17"),R(".0565"),0,0)]:
        check((1-13*eps)*a-13*eps*4*23*R("4.2")>A)
        check((1-13*eps)*b-13*eps*4*R("4.2")>L)
    check(R(".5")*R("3.7")*(1-R("1.011")**-3)>R(".055"))
    check(R("1.85")-R(32,27)*R("4.2")/R("1.42")**3>R(".055"))
    print("PASS differential pressure and strengthened envelope bounds, Bernstein leaves",counts)

def spacing():
    N=10**8
    n=R("2.401e-6")
    check(sum(R(19)**i/factorial(i) for i in range(60))>N)
    check(R(12*N*20,N*N-1)<n)
    check(n*2500**4<N)
    for L,e in [("1.011",".000005"),("1.42",".000016"),("2",".00004")]:
        check((1-6*n*R(L)**3)*(1+R(e))**3>1)
    # Spectral loss tested with B=m+1/2, m=floor(1.28 H).
    H=2500
    check(R(64,H**2)<R(".000011"))
    check((1-R(".000011"))*(1+R(".000006"))**2>1)
    check((1+R(".000006"))**3/2<R(".5001"))
    check(R("1.28")-R(1,2*H)>=R("1.2798") and R("1.28")+R(1,2*H)<=R("1.2802"))
    pi=R(22,7)
    check(pi**2/4*R(3,5)**3*R(2,5)**2<R(".0854"))
    z3=sum(R(1,j**3) for j in range(1,101))+R(1,20000)
    z2=sum(R(1,j**2) for j in range(1,101))+R(1,100)
    check(z3<R("1.203") and z2<R("1.645"))
    # Use sum_{k<=6H} 1/k <= 6H to avoid a logarithm.
    B=R("1.2798")*H
    L=6*H
    ranks=z3+5*z2/B+10*L/B**2+10*L/B**3+5*L**2/B**4+L**3/B**5
    edge=12*R(".5001")*R(".0854")*R("1.2802")**2*ranks
    # F(x) <= 4 log 2 x + (M - 4 log 2)x^2.
    check(sum(R(694,1000)**i/factorial(i) for i in range(8))>2)
    check(sum(R(2,(2*i+1)*3**(2*i+1)) for i in range(5))>R(".69"))
    check(R(7,2)*z3-4*R(".69")<R("1.46"))
    a=(pi/(2*B))**2
    spectral=R(".694")*a+R("1.46")*(a*a+2*a/B)/16
    total=spectral*H**2+edge+R(1,25)
    check(total<R("2.14"))
    check(R("2.14")**2*n*(1+R(5,N))<R(".0034")**2)
    check(R("2.14")/H**2<R("3.5e-7"))
    print("PASS spacing, weighted sine trial constant in millionths below",1+int(total*10**6))

def peak():
    D=R(".0034")
    delta=R("3.5e-7")
    check(R(".14")*R(".2079")-R(".00776")>R(".019"))
    check(R(".14")*max(f)<R(".055") and min(f)>R(".06"))
    check(R(".14")*R(".06")-R(".00776")>R(".0004"))
    check(D*D/(16*R(".019"))<R(".0004")-delta/2)
    check(R(".019")*R(".25")**2>R(".0004"))
    check(R(".17")*R(".25")<R(".05"))
    check(R(".17")-R(".00776")/R(".2079")>R(".132"))
    check(dot(f,f)>R(".2079") and dot(f[1:],f[:-1])>R(".18"))
    u=R(".009")
    b=R(".00047")
    c=2*R(".17")*R(".18")*u
    check((R(".132")*R(".2079")*u+2*b*c/(b+c)-delta/2)*u>D**2/(16*R(".132")))
    print("PASS peak localization and neighboring-site allowance")

def moment():
    v=[(-1)**i for i in range(6)]
    F=diag(f)
    D=[[R(int(l==j)-int(l==i),j-i) for l in range(6)] for i,j in edges]
    W=[R(m,1000*(j-i)) for m,(i,j) in zip(w,edges)]
    T=[[R(int(i<=l<j),j-i) for l in range(5)] for i,j in edges]
    Wt=mul(tr(T),diag(W))
    proj=mul(mul(T,inv(mul(Wt,T))),Wt)
    I=diag([1]*15)
    stress=scale(add(I,scale(proj,-1)),R("1.5"))
    for row in stress:
        for sign in [-1,1]:
            check(sum(max(0,sign*r)*R(4,(j-i)**2) for r,(i,j) in zip(row,edges))<R("4.01"))
    e=R(".00004")
    check(min(W)>R(".0766") and R(".276")**2<R(".0766"))
    check((1+e)*(R("4.01")+R("1.5")*R("7.5")*e*R("4.1")/R(".276"))<R("4.1"))
    check(R(".009")*R("4.1")<R(".04"))
    H=add(scale(I,R(".272")),scale(proj,-R(".517")))
    h=[a*a for a in apply(D,v)]
    M=mul(mul(tr(D),diag([x*y for x,y in zip(W,apply(H,h))])),D)
    b=apply(M,v)
    k=dot(b,v)
    cross2=sum((x-k*y*z)**2/z for x,y,z in zip(b,v,f))
    spd(add(M,scale(F,R(".99"))))
    check(k>R(".394") and cross2<R(".13")**2)
    check((R(".517")*5+R(".272")*5)*R("9.84")*R("4.02")<200)
    check(400*e<R(".02") and 200*e<R(".01"))
    check(4*R(".10")*R(".9")>=R(".60")**2)
    check(2*R(".38")+R(".9")+2+R(".245")*16*R("4.2")<21)
    print("PASS orthogonal stress, pointwise row bounds and quartic matrix")

def stress_bounds():
    d={0:1,1:-2,4:1,3:R(".5"),7:-R(".5"),5:R(".203"),9:-R(".406"),13:R(".203")}
    a=[sum(v*(-1)**j*comb(i,j) for i,v in d.items()) for j in range(14)]
    check(a[:2]==[0,0] and a[2]>sum(abs(v)*R(".01")**i for i,v in enumerate(a[3:],1)))
    check(R(".99")**2-R(".99")**6>R(".038"))
    check(4*R(".009")*R("1.04")<R(".038"))
    check(R(".979")**2<R(".96") and R(3,16)<R(".2")*R(".979"))
    check(R(".203")**2*R("1.04")**5<R(".245")**2)
    check(R("1.125")-R("2.25")*(R("1.979")**-2+R(".2")*4*R(".009"))>R(".517"))
    check(R(".203")*4*R("4.2")/32<R(".107"))
    check(R(5,3)*2*R(".28")<1 and R(7,16)>R(".28")+R(".107"))
    check(sum(z*(i-R("2.5"))**2 for i,z in enumerate(f))<R("1.683"))
    check((21+4*R(".28"))*R("1.683")/R(".69")+1/R("1.38")<55)
    check(R(".009")*55<R(".5") and R(".28")-R(".00776")>55*R(".0035"))
    print("PASS rescaled scalar stress and summed nonlinear margin")
if __name__=="__main__":
    transfer()
    spacing()
    peak()
    moment()
    stress_bounds()
