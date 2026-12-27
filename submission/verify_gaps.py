"""Arb checks of the spectrum with missing low modes in gaps.md. Python-flint 0.9.0."""
from flint import arb as R, acb as C, arb_mat,ctx
from math import factorial
ctx.prec=112
I=C(0,1)
N=240
D=21
h=2*D+1
W=[R(1)/factorial(i)**2 for i in range(D+1)]
MARGIN=R(1)/10**10+R(1)/4096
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

# m, p, mu bound in thousandths, lambda in ten-thousandths, last omega.
rowspec=[(3,3,226,375,12),(4,1,87,245,17),(4,4,87,195,27),
         (5,1,43,165,31),(5,5,43,113,49),(6,1,24,115,49)]
def build():
    for n in [1]+list(range(4,N)):
        a=vector()
        for k in range(1,h):
            b=(R(n)/(n+k) if n!=1 else 1)-R(1)/(1+k)
            a[k-1]=sum(W[i]*W[k-i] for i in range(max(0,k-D),min(k,D)+1))*b/4
        rows.append(a)
        if n>1:pair(n,one,one,0)
        pair(1,one,[(n-1,n)],0)
    return arb_mat(rows)
matrix=build()

def mass(m):
    c,s=R(1),R(0)
    for j in range(1,301):
        c*=1-(1-R(2)/m)/j
        s+=c*c/(m*j+1)
    s+=c*c*(R(301)/300)**2/(2*(m-2))
    return s/(1+s)
def spec(m,p,cost,rate,last):
    mu,L=R(cost)/1000,R(rate)/10000
    if not mass(m)<mu:raise ArithmeticError(('mass',m))
    gamma=R(m+1)/8*(m if p==1 else R(1)/m)
    # A harmless enclosure of the nonnegative part.
    z=1/(16*p*L)-gamma
    extra=(z+abs(z))/2/(m+1)**2
    loss=R(1)/(8*p)+extra
    pay=[R(0)]+[L*max(0,n-(2*m if p==1 else m+1))/n for n in range(1,N)]
    return (m,p,mu,L,loss,pay,last)
specs=[spec(*r) for r in rowspec]
def projection(w,xi,direction,active):
    z=xi*xi
    T=[R(1)]
    for i in range(h-1):T.append(T[-1]*w/4)
    z2=[z.real,-z.imag,-z.real,z.imag]
    z1=[xi.real,-xi.imag,-xi.real,xi.imag]
    v=[T[i]*z2[i%4] for i in range(h)]
    v+=[t*abs(xi)**2 for t in T]
    v+=[T[i]*z1[i%4] for i in range(h)]
    values=iter((matrix*arb_mat([[v0] for v0 in v])).entries())
    inf,B0=next(values),next(values)
    for m,p,mu,L,loss,pay,last in active:
        excess=(1+mu)/2-(2*m if p==1 else m+1)*L
        if not inf-mu*(B0+loss)-L-(abs(excess)+excess)/(2*N)>MARGIN:
            raise ArithmeticError(('tail',w,direction,m,p,inf-mu*(B0+loss)-L-(abs(excess)+excess)/(2*N)))
    for n in range(4,N):
        ell,A,C0=next(values),next(values),next(values)
        v=ell-2*n*A
        y=2*n*A+2*C0-B0
        for m,p,mu,L,loss,pay,last in active:
            if n<=m or (n-1)%p: continue
            f=v-pay[n]
            if not (f>MARGIN and f+mu*(y-loss)>MARGIN):
                raise ArithmeticError(('mode',n,w,direction,m,p,f,f+mu*(y-loss)))

def response(w):
    return bessel(2,w)/bessel(0,w)/8
def piece(a,b):
    l,r=R(a)/16,R(b)/16
    mid=(l+r)/2
    th=-response(mid).arg()
    err=(r-l)/(2*l)
    low=(th-err+(l*abs(response(l))).asin())/2
    high=(th+err+R.pi()/2)/2
    active=[s for s in specs if a<16*s[-1]]
    dirs=[]
    for phi in (low,high):
        sn,cs=(phi/2).sin_cos()
        dirs.append(C(cs,sn))
    for i in range(a,b+1):
        w=R(i)/16
        h0=bessel(0,w)
        for j,rot in enumerate(dirs):
            reason=projection(w,rot/h0,j,active)
            if reason is not None:raise ArithmeticError((w,j,reason))
    return b-a
if __name__=="__main__":
    cuts=[116]+[16*t for t in range(8,50)]
    total=0
    for a,b in zip(cuts,cuts[1:]):
        total+=piece(a,b)
        if b//16 in (12,17,27,31,49):
            print('PASS through',b//16,'for cases reaching this frequency',flush=True)
    print('PASS',total,'frequency subintervals, 42 angle blocks, n=4..239 and the full tail')
    for m,p,u,l,w in rowspec:
        print('PASS m',m,'p',p,'cap',u,'/1000, rate',l,'/10000, omega through',w)
