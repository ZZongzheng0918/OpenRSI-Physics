"""Arb checks of the one-mode comparison in phase.md. Python-flint 0.9.0."""
from flint import arb as R, acb as C, arb_mat,ctx
from math import factorial
ctx.prec=112
I=C(0,1)
N=64
D=21
h=2*D+1
W=[R(1)/factorial(i)**2 for i in range(D+1)]
MARGIN=R(1)/10**10+R(1)/16384
def bessel(j,w):
    r=C(1)
    for l in range(42,0,-1):
        r=1+I*w*r/(4*l*(l+j))
    e=R(0,R(1)/10**50)
    return r+C(e,e)

def vector():
    return [R(0)]*(3*h)
rows=[]
def kernel(n,i,j):
    return R(1)/(4*(n+i)*(n+j)*(n+1+i+j))
def pair(n,P,Q,op):
    a=vector()
    for i in range(D+1):
        for j in range(D+1):
            k=i+j
            g=sum(x*y*kernel(n,i+d,j+e) for d,x in P for e,y in Q)
            v=g*W[i]*W[j]/2
            a[k]+=v
            a[h+k]+=v*(1,0,-1,0)[(i-j)%4]
    rows.append(a)
def mixed(n,P,Q):
    a=vector()
    for i in range(D+1):
        a[2*h+i]=sum(x*y*kernel(n,i+d,e) for d,x in P for e,y in Q)*W[i]
    rows.append(a)
def poly(n,P,Q):
    return sum(x*y*kernel(n,d,e) for d,x in P for e,y in Q)
one=[(0,1)]
P=[(0,1),(1,-1)]
def build():
    B={}
    for n in [1]+list(range(3,N)):
        a=vector()
        for k in range(1,h):
            b=(R(n)/(n+k) if n!=1 else 1)-R(1)/(1+k)
            a[k-1]=sum(W[i]*W[k-i] for i in range(max(0,k-D),min(k,D)+1))*b/4
        rows.append(a)
        if n==1:continue
        pair(n,one,one,0)
        if n>6:continue
        M=[(0,-1),(n-1,n)]
        Z=[(n-1,1),(n,-1)]
        MP=[(0,-1),(1,1),(n-1,n),(n,-n)]
        pair(1,M,M,0)
        mixed(1,M,Z)
        mixed(n,one,P)
        mixed(n,one,MP)
        B[n]=[poly(1,Z,Z),poly(n,P,P),poly(n,P,MP),poly(n,MP,MP),poly(2*n-1,P,P)]
    return arb_mat(rows),B
matrix,polys=build()

def projection(w,xi,direction,d3):
    z=xi*xi
    T=[R(1)]
    for i in range(h-1):T.append(T[-1]*w/4)
    z2=[z.real,-z.imag,-z.real,z.imag]
    z1=[xi.real,-xi.imag,-xi.real,xi.imag]
    v=[T[i]*z2[i%4] for i in range(h)]
    v+=[t*abs(xi)**2 for t in T]
    v+=[T[i]*z1[i%4] for i in range(h)]
    values=iter((matrix*arb_mat([[v0] for v0 in v])).entries())
    inf=next(values)
    if not inf-1/(2*R(N))-R(1)/(2*N**3)>MARGIN:return 'infty'
    for n in range(3,N):
        L,A=next(values),next(values)
        lim=R(1)/(n**3+1)
        if n>6:
            if not L-2*n*A-lim/2>MARGIN:return n
            continue
        radial,c0,c1,c2=[next(values) for _ in range(4)]
        z0,z1,z2,z3,z4=polys[n]
        vi=sum(T[i]*W[i]*z1imag(xi,i)/((n+i)*(n+i+1)) for i in range(D+1))
        if n==3:
            d=-R(d3)/1000
        else:
            d=-R({4:13,5:9,6:6}[n])/1000
        e=w*d
        def f(mu):
            M=2*n*e*(1-mu)
            g0=radial+2*M*c0+M*M*z0
            g1=A+2*e*(c1+mu*c2)+e*e*(z1+2*mu*z2+mu*mu*z3)
            return L-mu*g0-2*n*(1-mu)*(g1+4*d*d/(n+1)-2*d*vi)-2*n*n*mu*(1-mu)**2*e*e*z4
        # Degree at most three in mu. Interpolate the four Bernstein coefficients.
        a,b,c,g=[f(lim*j/3) for j in range(4)]
        h1,h2=27*b-8*a-g,27*c-a-8*g
        if not all(t>MARGIN for t in (a,g,(2*h1-h2)/18,(2*h2-h1)/18)):
            return (n,direction,a,g)
    return None

def z1imag(xi,i):
    return (xi.imag,xi.real,-xi.imag,-xi.real)[i%4]


def response(w):
    return bessel(2,w)/bessel(0,w)/8
def piece(a,b):
    l,r=R(a)/32,R(b)/32
    mid=(l+r)/2
    th=-response(mid).arg()
    err=(r-l)/(2*l)
    low=(th-err+(l*abs(response(l))).asin())/2
    high=(th+err+R.pi()/2)/2
    d3=20 if b<=31*32 else 16 if b<=39*32 else 12
    dirs=[]
    for phi in (low,high):
        sn,cs=(phi/2).sin_cos()
        dirs.append(C(cs,sn))
    for i in range(a,b+1):
        w=R(i)/32
        h0=bessel(0,w)
        for j,rot in enumerate(dirs):
            reason=projection(w,rot/h0,j,d3)
            if reason is not None:raise ArithmeticError((w,j,reason))
    return b-a
if __name__=="__main__":
    cuts=[232]+[32*t for t in range(8,50)]
    total=sum(piece(a,b) for a,b in zip(cuts,cuts[1:]))
    print('PASS omega [29/4,49], subintervals',total,'fixed-angle blocks',len(cuts)-1)
    print('PASS n=3..6, four Bernstein coefficients, both phase directions')
    print('PASS n=7..63 and the infinite tail, both phase directions')
    print('PASS strict node bounds after 1/16384 interpolation and 1e-10 series allowances')
