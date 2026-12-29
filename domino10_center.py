"""PC-91313. Exact certificate for the center of the unrestricted problem."""
from fractions import Fraction as F
from math import gcd
from math import factorial

def comb(n,k):
    return factorial(n)//(factorial(k)*factorial(n-k)) if 0 <= k <= n else 0

def check(t):
    if not t: raise ArithmeticError("certificate failure")

def gram():
    # powers int t^j/(3-2t) dt by geometric series
    V=[[F(2,3)],[F(2,3),-1],[F(2,3),-3,F(12,5)]]
    check(2**100*10**12 < 3**100)
    check(max(sum(map(abs,row)) for row in V)<7)
    m=[]
    for j in range(5):
        p=sum(F(2**k,3**(k+1)*(j+k+1)) for k in range(100))
        m.append(F(int(p*10**12),10**12))
    z=[[sum(u*v*m[k+l] for k,u in enumerate(V[i]) for l,v in enumerate(V[j]))+F(300*int(i==j),10**12) for j in range(3)]+[int(i==j) for j in range(3)] for i in range(3)]
    for i in range(3):
        check(z[i][i]>0)
        z[i]=[t/z[i][i] for t in z[i]]
        for j in range(3):
            if i!=j:z[j]=[a-z[j][i]*b for a,b in zip(z[j],z[i])]
    return [row[3:] for row in z]

class P:
    def __init__(self,n=0,p=0):
        n=F(n)
        self.q=n.denominator;self.x={p:n.numerator} if n else {}
    def __neg__(self):return self*(-1)
    def __add__(self,b):
        if not isinstance(b,P):b=P(b)
        y=P()
        d=gcd(self.q,b.q)
        k=b.q//d
        y.x={i:a*k for i,a in self.x.items()}
        k=self.q//d;y.q=b.q*k
        for i,v in b.x.items():
            y.x[i]=y.x.get(i,0)+k*v
            if y.x[i]==0:del y.x[i]
        return y
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if not isinstance(b,P):b=P(b)
        y=P()
        y.q=self.q*b.q
        for i,u in self.x.items():
            for j,v in b.x.items():
                y.x[i+j]=y.x.get(i+j,0)+u*v
        y.x={i:v for i,v in y.x.items() if v}
        return y
    __rmul__=__mul__
    def __pow__(self,n):
        return P(1) if n==0 else self*self**(n-1)

def build(x):
    H=gram()
    h,m,i,j=[P(1,64**k) for k in range(4)]
    L=1+h
    n=(m+i)*F(1,2)
    o=(2*m+3*i+j)*F(1,6)
    J=L**2-L**3*F(1,3)+L*m
    K=L**3*F(1,3)-L**4*F(1,12)+L**2*n
    u=L*m-h**3*F(1,3)
    v=L**2*n-h*L*m+h**4*F(1,4)
    ud=L**2-4*K
    vd=-h*L**2*(3*h**2-2*h+1)*F(1,6)+L**3*(m-5*o)+4*h*L**2*n
    u=3*u;v=6*v;ud=3*ud;vd=6*vd
    T=F(3,4)+x[8]*v+x[9]*u+x[10]*v*v+x[11]*u*v+x[12]*u*u
    Td=(x[8]+2*x[10]*v+x[11]*u)*vd+(x[9]+x[11]*v+2*x[12]*u)*ud
    fd=(2*x[1]*v+x[2]*u+3*x[4]*v*v+2*x[5]*v*u+x[6]*u*u)*vd+(2*x[3]*u+x[2]*v+3*x[7]*u*u+2*x[6]*u*v+x[5]*v*v)*ud
    z=[m-h*h*F(1,3),i+h*h*F(1,6),j-h*h*F(1,30)]
    ent=x[0]*L**2*(sum(H[k][l]*z[k]*z[l] for k in range(3) for l in range(3))-h*h*F(1,2))
    X=2*J*(4*K*T-J*Td)
    Z=F(2,3)*((3-2*L)*J*T-F(4,9)*Td+2*K+L**2*F(1,2)+fd-ent)
    return X,X-Z**3

def decode(k):return [(k//64**i)%64 for i in range(4)]
def prove(X,G,debug=False):
    radii=list(map(F,'.08 .04 .03 .03'.split()))
    def mon(a):
        ans=F(1)
        for v,j in zip(radii,a):ans*=v**j
        return ans
    check(X.x[0]==X.q)
    check(X.x[0]>sum(abs(v)*mon(decode(k)) for k,v in X.x.items() if k))


    print('PASS X(0)=1 and X>0 throughout the full box')
    import itertools
    D=8
    # Divide by radial distance squared, retain up to degree 8 before division.
    polys=[{} for _ in range(D+1)]
    err=F(0)
    for k,v in G.x.items():
        a=tuple(decode(k));d=sum(a)
        check(2<=d<=39)
        p=v*mon(a)
        if d>D:err+=abs(p)
        else:polys[d][a]=p
    # convert radial power then reduce on each face
    cnt=[0,0]
    def rec(net,depth=0):
        if min(net)>0:
            cnt[0]+=1;cnt[1]=max(cnt[1],depth)
            return True
        if depth>=36 or min(net[k] for k in corners)<0:return False
        left=[];right=[]
        for i in range(stride):
            row=net[i::stride]
            for l in range(D+1):
                left.append(row[0]<<(D-l))
                right.append(row[-1]<<(D-l))
                row=[x+y for x,y in zip(row,row[1:])]
        return rec(left,depth+1) and rec(right,depth+1)
    stride=(D+1)**2
    indices=list(itertools.product(range(D+1),repeat=3))
    corners=[i for i,a in enumerate(indices) if all(j in (0,D) for j in a)]
    # 2t-1 monomial powers in the degree D Bernstein basis, scaled by D!
    basis=[[sum(comb(j,l)*comb(k,l)*2**l*(-1)**(j-l)*factorial(l)*factorial(D-l) for l in range(j+1)) for k in range(D+1)] for j in range(D+1)]
    for m0 in range(D-1):
        H={}
        for j in range(m0+1):
            for a,p in polys[2+j].items():
                H[a]=p*comb(m0,j)/comb(D-2,j)
        H[(0,0,0,0)]=-err
        den=1
        for x0 in H.values():den=den*x0.denominator//gcd(den,x0.denominator)
        for axis in range(4):
            for s in [-1,1]:
                net=[0]*len(indices)
                for a,p in H.items():
                    c=p*den
                    check(c.denominator==1)
                    u,v,w=a[:axis]+a[axis+1:]
                    net[u*stride+v*(D+1)+w]+=c.numerator*s**a[axis]
                for _ in range(3):
                    nxt=[]
                    for i in range(stride):
                        row=net[i::stride]
                        nxt += [sum(row[j]*basis[j][k] for j in range(D+1) if row[j]) for k in range(D+1)]
                    net=nxt
                if not rec(net):
                    if debug:print('failed',m0,axis,s,cnt,'err',float(err/G.q))
                    return False
    print('patches and maximum depth',cnt)
    return True


if __name__=='__main__':
    coeffs=list(map(F,"0.0208924 0.0737903 -0.1727095 0.1316324 -0.2189177 0.8162816 -0.9890485 0.3853301 0.2193209 -0.2683483 -0.5041876 1.0669909 -0.7105650".split()))
    X,G=build(coeffs)
    print("terms",len(X.x),len(G.x))
    check(prove(X,G,True))
    print("PASS X-Z^3>0 off the origin, zero at the origin")
