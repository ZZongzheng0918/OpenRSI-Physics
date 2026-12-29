"""Integer certificate for the calibrated pure-translation cost inequalities."""
from fractions import Fraction as R
from math import factorial, gcd
from functools import reduce
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v
import endpoint_check as ep


class Z:
    """Common-denominator polynomial in the two half-angle tangents."""
    def __init__(self, a=0, d=1):
        if isinstance(a, R):
            a,d=a.numerator,d*a.denominator
        if isinstance(a,int):
            a={(0,0):a} if a else {}
        g=reduce(gcd,a.values(),d)
        self.t={ij:r//g for ij,r in a.items() if r}
        self.d=d//g

    def __add__(self,b):
        if not isinstance(b,Z): b=Z(b)
        return Z(v.add(v.scale(b.d,self.t),v.scale(self.d,b.t)),self.d*b.d)

    __radd__=__add__
    def __neg__(self):return Z(v.scale(-1,self.t),self.d)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,Z):b=Z(b)
        return Z(v.mul(self.t,b.t),self.d*b.d)
    __rmul__=__mul__
    def __pow__(self,n):
        x=Z(1)
        for _ in range(n):x*=self
        return x

    def grad(self,j):
        pol=ep.Poly(self.t)
        return Z((pol.der(0)+(-1)**j*pol.der(1)).terms,2*self.d)


def certificate(positive=False):
    p,q=Z({(1,0):1}),Z({(0,1):1})
    U,V=p+q,p-q
    def approx(t):
        return t-R(1,3)*t**3+R(1,5)*t**5-R(1,7)*t**7
    s,d=approx(p)+approx(q),approx(p)-approx(q)
    g,N=v.interp()
    den,P,Q=ep.connection()
    v.require(v.scale(2,g)==v.scale(3,den.terms))
    A=[[R(3,2)*Z((x+(-1)**j*y).terms) for j in range(2)] for x,y in zip(P,Q)]
    g=Z(g)
    D=[[Z(x) for x in row] for row in N]
    area=R(0)
    if positive==3:
        lam,c,gamma,area=R(0),R(0),R(0),R(-3,10)
        coeff=[214,-683,711,-374,-172,0,0,0,0,0,0,0]
    elif positive==2:
        lam,c,gamma,area=R(4),R(0),R(0),R(18,100)
        coeff=[155,6730,574,8918,288,20,-8039,-186,-2468,111,-382,160]
    elif positive:
        lam,c,gamma=R(-3),R(0),R(0)
        coeff=[582,-2018,531,-4213,787,-108,4653,0,1387,249,429,0]
    else:
        lam,c,gamma=R(2663,1000),R(67,100),R(2,100)
        coeff=[263,3476,821,4578,440,12,-4685,-25,-1419,-44,-247,-109]
    coeff=[R(x,10000) for x in coeff]
    a,b=R(1,3),R(5,81)
    k=R(34,25)
    ra,rb=R(28583,100000),R(5293,100000)
    # C = den * ((D L^T - D0)/k + c diag(ra,rb) J^T)
    L=[[1,R(3,5)],[-R(3,5),1]]
    C=[[(sum(D[i][m]*L[j][m] for m in range(2))-g*([a,b][i] if i==j else 0))*k**-1
        +g*c*[[0,ra],[-rb,0]][i][j] for j in range(2)] for i in range(2)]
    C[1][0]-=area*g*R(1,2)
    eps=R(1,80000)
    # Absorb the atan truncation by Young's inequality.
    B=[[k**-1*sum(D[i][h]*D[h][j] for h in range(2))
        -c*g*g*([ra,rb][i]**2 if i==j else 0)
        -eps*sum(C[i][h]*C[j][h] for h in range(2)) for j in range(2)]
       for i in range(2)]
    v.require(B[0][1].t==B[1][0].t and B[0][1].d==B[1][0].d)
    determinant=B[0][0]*B[1][1]-B[0][1]**2
    for pol in [B[0][0],determinant]:
        n=max(max(x) for x in pol.t)
        print("minor",n,v.certify(pol.t,n,R(31,100)),flush=True)
    def form(i,n):
        return sum(coeff[i+j]*U**j*V**(n-j) for j in range(n+1))
    q0=-4*lam/9+lam*R(10,81)*a/(a+b)
    # Polynomial potential = base + cos(t) * cosine + sin(t) * sine.
    base=form(0,4)+2*form(9,2)-area*a/(a+b)*U*V
    cosine=q0*U*V-2*form(9,2)
    sine=lam/3*U+form(5,3)
    H=[]
    for i in range(2):
        h=C[i][0]*s+C[i][1]*d-R(1,2)*g*base.grad(i)
        l=R(1,2)*(lam*A[0][i]-g*cosine.grad(i)-A[2][i]*sine)
        m=R(1,2)*(-lam*A[1][i]-g*sine.grad(i)+A[2][i]*cosine)
        H.append([h+l,2*m,h-l])
    F=(1-c-3*eps)*(s*s+d*d)-gamma*(5*s*s+d*d)**2
    result=[]
    for n in range(5):
        expr=[1,0,2,0,1][n]*F*determinant
        for i in range(3):
            j=n-i
            if 0<=j<3:
                expr-=H[0][i]*H[0][j]*B[1][1]-2*H[0][i]*H[1][j]*B[0][1]+H[1][i]*H[1][j]*B[0][0]
        result.append(expr)
    return result


def transform(M,axis,n):
    # Power to Bernstein on [0,1], scaled by n!.
    out={}
    for ij,x in M.items():
        i=ij[axis]
        for k in range(i,n+1):
            t=list(ij)
            t[axis]=k
            t=tuple(t)
            out[t]=out.get(t,0)+x*(factorial(n-i)*factorial(k)//factorial(k-i))
    return out


def split(A,axis):
    if axis==0:
        n=len(A)
        flat=[[x for vec in row for x in vec] for row in A]
        L,R=zip(*(v.halves(list(vec)) for vec in zip(*flat)))
        z=len(A[0][0])
        def reshape(hi):
            return [[r[i:i+z] for i in range(0,len(r),z)] for r in zip(*hi)]
        return reshape(L),reshape(R)
    if axis==1:
        L,R=zip(*(zip(*(v.halves(list(row)) for row in zip(*M))) for M in A))
        return [list(zip(*m)) for m in L],[list(zip(*m)) for m in R]
    L,R=zip(*(zip(*(v.halves(list(row)) for row in M)) for M in A))
    return L,R


def run(positive):
    result=certificate(positive)
    t=reduce(lambda a,b:a//gcd(a,b)*b,(x.d for x in result))
    n=max(sum(ij) for x in result for ij in x.t)
    m=max(max(ij) for x in result for ij in x.t)
    print("total degree",n,m,flush=True)
    # p = 31/100*r and q = sign*p*w, and the two interchanged.
    # Absolute tangent of half the heading is at most 0.355.
    for swap in [0,1]:
        for sign in [-1,1]:
            for direction in [-1,1]:
                M={}
                for k,x in enumerate(result):
                    for ij,b in x.t.items():
                        i,j=ij[swap],ij[1-swap]
                        v.require(i+j>=2)
                        M[i+j-2,j,k]=b*(t//x.d)*sign**j*31**(i+j)*100**(n-i-j)*(direction*71)**k*200**(4-k)
                for a,h in enumerate([n-2,m,4]):
                    M=transform(M,a,h)
                T=[[[M.get((i,j,k),0) for k in range(5)] for j in range(m+1)] for i in range(n-1)]
                def walk(T,box,depth=0):
                    r,w=box[0][0],box[1][0]
                    if 31*r*(1+w)>(31 if sign==1 else 55):return 0
                    if all(x>0 for M in T for row in M for x in row):return 1
                    if depth>=24:
                        raise ArithmeticError((swap,sign,direction,box))
                    a=depth%3
                    lo,hi=box[a]
                    h=(lo+hi)/2
                    L,Rt=split(T,a)
                    return (walk(L,box[:a]+[(lo,h)]+box[a+1:],depth+1)
                           +walk(Rt,box[:a]+[(h,hi)]+box[a+1:],depth+1))
                print(swap,sign,direction,walk(T,[(R(0),R(1))]*3),flush=True)

if __name__=="__main__":
    run(False)
    run(True)
    run(2)
    run(3)

