"""Second, stand-alone verification of the dual/correction pair for the pendulum.
No Arb, NumPy, SciPy, external interval package or other solver modules.
Outward endpoints on a fixed 2^-224 grid. All acceptance arithmetic is integer.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial
import sys,json
D=1<<224

def need(condition):
    if not condition: raise ArithmeticError('inconclusive or invalid certificate')

class I:
    __slots__=('a','b')
    def __init__(self,a,b=None):
        if b is None:
            x=F(a)*D
            self.a=x.numerator//x.denominator
            self.b=-((-x.numerator)//x.denominator)
        else:
            self.a=a
            self.b=b
    def __neg__(x): return I(-x.b,-x.a)
    def __add__(x,y):
        if type(y)==int: y=I(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return -x+y
    def __mul__(x,y):
        if type(y)==int:
            return I(x.a*y,x.b*y) if y>=0 else I(x.b*y,x.a*y)
        m=(x.a*y.a,x.b*y.a,x.a*y.b,x.b*y.b)
        return I(min(m)//D,-(-max(m)//D))
    __rmul__=__mul__
    def __truediv__(x,y):
        if type(y)==int:
            need(y>0)
            return I(x.a//y,-((-x.b)//y))
        need(y.a>0)
        return x*I(D*D//y.b,-((-D*D)//y.a))
    def __lt__(x,y): return x.b < (y.a if type(y)==I else y*D)
    def __gt__(x,y): return x.a > (y.b if type(y)==I else y*D)
    def root(x):
        need(x.b>=0)
        return I(isqrt(max(x.a,0)*D),isqrt(x.b*D)+1)
    def magnitude(x): return max(x.b,-x.a)

def norm2(v): return sum(x*x for x in v)
def length(v): return norm2(v).root()
def trig(x,sin=False):
    # Taylor degree at most 99, remainder bounded by 4^100 / 100!
    need(x.magnitude()<=4*D)
    y=-x*x
    u=I(1)
    for k in range(49,0,-1):
        j=2*k+int(sin)
        u=1+y*u/(j*(j-1))
    e=(4**100*D)//factorial(100)+1
    return (x*u if sin else u)+I(-e,e)

def conv(a,b,n):
    # Accumulate products before the single outward rounding.
    lo=hi=0
    for i in range(n+1):
        l,h=a[i].a,a[i].b
        p,q=b[n-i].a,b[n-i].b
        m=l*p,l*q,h*p,h*q
        lo+=min(m)
        hi+=max(m)
    return I(lo//D,-((-hi)//D))

def path(z):
    u,v,a,b,k=z
    need(length([u,v])<6 and length([a,b])<5 and k.magnitude()<5*D)
    # Energy invariant gives |curvature| <= sqrt(25+4*6*5) < 16.
    # Taylor degree 55, 128 steps, ratio 2*16/128 = 1/4.
    e=64*D//(3*4**56)+1
    rest=I(-e,e)
    states=[u,v,I(1),I(0),I(0),I(0),I(0),I(0)]
    samples=[]
    for step in range(128):
        if step%16==0: samples.append(states[2:6])
        U,V,W,X,Y,Z,P,Q=[[x] for x in states]
        # Reconstruct curvature algebraically from the planar displacement.
        C=[k+b*P[0]-a*Q[0]]
        for n in range(55):
            j=n+1
            P.append(U[n]/j);Q.append(V[n]/j)
            C.append(b*P[j]-a*Q[j])
            U.append(-conv(V,C,n)/j)
            V.append(conv(U,C,n)/j)
            W.append((conv(U,Y,n)-conv(V,X,n))/(2*j))
            X.append((conv(V,W,n)+conv(U,Z,n))/(2*j))
            Y.append((conv(V,Z,n)-conv(U,W,n))/(2*j))
            Z.append((-conv(V,Y,n)-conv(U,X,n))/(2*j))
        states=[]
        for arr in (U,V,W,X,Y,Z,P,Q):
            s=arr[-1]
            for t in reversed(arr[:-1]): s=t+s/128
            states.append(s+rest)
    return states[6:],states[2:6],samples

def ref(d,t):
    angle=I(d['theta0'])
    return [t*trig(angle),t*trig(angle,True),t*I(d['r']),I(0),t*I(d['c0'])]
def bvec(x):
    u,v,a,b,c=x
    return [v-b,a-u,c]
def diff(a,b): return [v-w for v,w in zip(a,b)]
def relative(q,s):
    w,x,y,z=q
    a,b,c,d=s
    return [w*a+x*b+y*c+z*d,
            x*a-w*b-y*d+z*c,
            y*a-w*c-z*b+x*d,
            z*a-w*d-x*c+y*b]
def determinant(A):
    if len(A)==1: return A[0][0]
    return sum(((-1)**j)*x*determinant([r[:j]+r[j+1:] for r in A[1:]])
               for j,x in enumerate(A[0]))

def lower(d,C):
    need(C['test']=='dual')
    t=I(C['time'])
    x,y=ref(d,t),list(map(I,C['x']))
    # Bound 3.14 < pi by the alternating Machin formula.
    need(length(bvec(x))<I('6.28'))
    p,q,_=path(x)
    r,s,_=path(y)
    z=relative(q,s)
    v=bvec(y)
    h=length(v)/2
    cosine=sum(a*b for a,b in zip(v,z[1:]))*trig(h,True)/(h*2)-z[0]*trig(h)
    # Prove an angle lower bound by monotonicity of cosine, without acos.
    l,u=F(0),F('3.14')
    for _ in range(90):
        m=(l+u)/2
        if trig(I(m))>cosine: l=m
        else: u=m
    need(trig(I(l))>cosine)
    gap=norm2(y[:2])+2*sum(a*b for a,b in zip(y[2:4],diff(p,r)))-norm2(v)+4*I(l)*I(l)-t*t
    need(gap>0)
    print("Lower dual strictly positive, certified margin >",str(F(gap.a-1,D)))

def upper(d,C):
    need(C['test']=='correction')
    t=I(C['time'])
    x,y=ref(d,t),list(map(I,C['x']))
    p,q,_=path(x)
    r,s,knots=path(y)
    z=relative(s,q)
    if z[0]<0: z=[-a for a in z]
    err=length([z[0]-1]+z[1:])
    delta=length(diff(p,r)+[a*2 for a in z[1:]])
    need(err<1)
    rows=[]
    for w,i,j,k in knots:
        rows.extend([[I(1),I(0),2*(k*w-i*j),2*(i*i+k*k)-1,-2*(j*k+i*w)],
                     [I(0),I(1),1-2*(j*j+k*k),2*(i*j+k*w),2*(i*k-j*w)]])
    G=[[sum(r[i]*r[j] for r in rows) for j in range(5)] for i in range(5)]
    det=determinant(G)
    co=sum(determinant([r[:j]+r[j+1:] for r in G[:j]+G[j+1:]]) for j in range(5))
    need(det>0 and co<det*10000)
    # Eight samples; ||P|| < 100, sqrt(8)*||P|| < 300.
    radius=2*delta+I('1e-27')
    need(300*(err+I(6)/40000)+45000*radius<I('0.5'))
    slack=t-length(y[:2])-4000000*radius
    need(slack>0)
    print('Strict improvement, corrected speed slack >',str(F(slack.a-1,D)))

def run(C):
    d=C['inputs']
    need(C['method']=='pair' and F(d['r'])>=0 and F(d['c0'])!=0)
    need(0<F(C['upper']['time'])-F(C['lower']['time'])<F(C['tolerance']))
    need(F(C['lower']['time'])>0)
    # Machin lower bound.
    need(16*(F(1,5)-F(1,3*125)+F(1,5*3125)-F(1,7*78125))-4*F(1,239)>F('3.14'))
    lower(d,C['lower'])
    upper(d,C['upper'])
    print('INDEPENDENT INTEGER CHECK PASS')

if __name__=='__main__':
    for name in sys.argv[1:]:
        run(json.loads(Path(name).read_text()))
