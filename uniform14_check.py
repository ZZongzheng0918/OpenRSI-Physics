"""Extra exact rational checks for transport.md. Uses only the standard library."""
import sys
from pathlib import Path
from math import comb, factorial
sys.path.insert(0, str(Path(__file__).resolve().parent))
from unified9_aux import R, dot, edges, w, f, tr
from uniform13_check import scalar

def ck(b):
    if not b:
        raise ArithmeticError("uniform14 bound failed")

n,H=R(".000272"),195
eps=R(".00013")
delta=R(".000033")
D=R(".0123")

def geometry():
    N=400000
    ck(sum(R("12.9")**i/factorial(i) for i in range(70))>N)
    ck(8*R("13.53")*N/(N*N-1)<n and n*H**4<N)
    ck(R(".75")*n<R(".00021"))
    ck((1-R(".75")*n*4*R("1.42")**3)*R("1.0008")**3>1)
    # All gaps within 36 steps of any gap <=1.015 are <=1.019.
    ck(R("1.015")**-3-36*R(".75")*n>R("1.019")**-3)
    cross=sum(2*sum(max(0,k-j) for j in range(4))*R(1,k**3) for k in range(1,33))
    ck(cross>R("4.74"))
    ck(2*n*R("1.019")**4/cross<eps)
    # Near centre r<=36 use the original estimate with at most 80 gaps.
    ck((1-R(".75")*4*80*R("1.015")**3/H**4)*(1+eps)**3>1)
    # Radii through 11H.  The central layers have size <=2(r+1).
    ck(1-R(".75")*(11+R(1,H))**2/H**2>R("1.002")**-3)
    hm=sum(R(1,i) for i in range(1,13))
    ck(R("1.002")**4*11*12/4<50)
    ck(R("1.002")**4/(4*hm)<R(".084"))
    ck(2/R("1.57")**2+R(4)*R(".0002")*16/(R(".3")*(R(".3")-R(1,H**2)))<1)
    ck((R("3.75")-R("3.74"))*H**2>20)
    print("PASS nested cut bounds, harmonic growth and finite active interval")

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
    bound=12*(R(".084")*(R(".132")*rho**2*z3+
        2*R(".364")*rho*(13*z3+z2)/H+(13**2*z3+26*z2+16)/H**2)
        +50*z3/H**2)
    total=loss*H**2+bound+R(1,49)
    print("sine constant in millionths below",1+int(total*10**6))
    ck(total<R("1.23"))
    ck(R("1.23")/H**2<delta)
    ck(R("1.23")**2*R("3.75")/H**2<D**2)
    print("PASS second moment and spectral estimate")

def bern(poly, small):
    # Use R=x and t=y on the unit square. Subdivide and prune boxes
    # disjoint from r<=1/2 or, for the last bound, s<=.24.
    d=6
    mat=[[sum(R(v)*comb(i,a)*comb(j,b)/(comb(d,a)*comb(d,b))
              for (a,b),v in poly.items()) for j in range(d+1)] for i in range(d+1)]
    def verify(table,lo=R(0),hi=R(1),bot=R(0),top=R(1),dep=0):
        if min(map(min,table))>0 or lo*bot>R(1,2) or (
            small and lo*lo*(1-top**2)>R(".24")):
            return 1
        if dep>=30:raise ValueError(lo,hi,bot,top)
        left=[];right=[]
        for j in range(d+1):
            left.append(table[0])
            right.append(table[-1])
            table=[[(a+b)/2 for a,b in zip(row,col)] for row,col in zip(table,table[1:])]
        # In odd depths the first coordinate is t.
        if dep%2==0:
            mid=(lo+hi)/2
            return verify(tr(left),lo,mid,bot,top,dep+1)+verify(tr(right[::-1]),mid,hi,bot,top,dep+1)
        mid=(bot+top)/2
        return verify(tr(left),lo,hi,bot,mid,dep+1)+verify(tr(right[::-1]),lo,hi,mid,top,dep+1)
    return verify(mat)

def derivative():
    for j,c,small in [(2,R("2.2"),False),(1,R(1),False),(2,R(".26"),True)]:
        # 4.025R(Phi + c s^j) - R(.5-r); then subtract 2rR(2r-3+r/R^3).
        C=R("4.025")
        poly={(0,0):C,(1,0):-2*C-R(".5"),(2,1):C+1,(3,0):C/2,(3,2):-C/2}
        for m in range(j+1):
            ij=(1+2*j,2*m)
            poly[ij]=poly.get(ij,0)+C*c*(-1)**m*comb(j,m)
        leaves=bern(poly,small)
        for ij,x in [((3,2),-4),((2,1),6),((0,2),-2)]:
            poly[ij]=poly.get(ij,0)+x
        print("Bernstein leaves",j,c,leaves,bern(poly,small))
    # Interior scalar minimum for s <= .24.
    scalar(R(".26"),R(".24"),R(".91"))
    ck((R(2,5))**2<R(".74")**6)
    ck(R(6,5)*R(".74")**2<R(".75"))
    ck(R("5.65")**2<32)
    for i in range(5):
        near=w[edges.index((i,i+1))]
        far=sum(R(m,(b-a)**2) for (a,b),m in zip(edges,w) if a<=i<b and b-a>1)
        ck(far*R("1.0008")**2<R("1.42")*near)
    ck(R("1.42")*R(".35")<R(".5"))
    print("PASS clipped derivative including the small-amplitude regime")

def pressure():
    for a,b,c,A,B in [(".2",".052","2.2",".134",".049"),(".17",".0565","2.2",".104",".054"),
                       (".2",".052",".26",".19",".049")]:
        ck((1-R('4.025')*eps)*R(a)-R('4.025')*eps*R(c)*57>R(A))
        ck((1-R('4.025')*eps)*R(b)-R('4.025')*eps*R("4.2")>R(B))
    ck((R("1.85")-R(5,3)*R(".054"))*(1-R("1.0002")**-3)>delta/2)
    ck(R("1.85")*(1-R("1.015")**-3)-R('4.025')*R(".0008")*R("4.2")>R(".054")+delta/2)
    ck(R("1.85")-R(32,27)*R("4.2")/R("1.42")**3>R(".054")+delta/2)
    print("PASS pressure pairs and restored scale gain")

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
    bs={2:R(".74"),3:R(".47"),4:R(".32")}
    A=sum(v/k for k,v in bs.items())
    Q=sum(v/k*(R(".75")-R(".29")*A-R(".257")*v) for k,v in bs.items())
    ck(Q-R(".216")-3*R(".00021")*A>R(".036"))
    t=R(".00059")
    ck(1-R("1.0002")**-3>t)
    coeff=R("15.5")/(1-delta/(2*t))
    ck(coeff*R(".03")<R(".5") and coeff*D<R(".21"))
    print("PASS stress and spectral deficit absorption")

if __name__=="__main__":
    geometry()
    trial()
    derivative()
    pressure()
    peak()
    stress()
