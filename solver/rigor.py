"""Ball arithmetic for the plate-ball problem. Times are normalized to [0,1].
Only Python integers / fractions and Arb balls are used in acceptance tests.
"""
from fractions import Fraction as F
from flint import arb as B, arb_mat as Mat, ctx

class Unknown(Exception):
    """The chosen enclosure did not give the required strict test."""

def require(ok,why):
    if not ok: raise Unknown(why)

def rat(x):
    if isinstance(x, (float,bool)): raise ValueError('use decimal strings or exact integers')
    return F(x)
def ball(x):
    if isinstance(x,B): return x
    x=rat(x)
    return B(x.numerator)/x.denominator
def sq(x):
    return (x*x).nonnegative_part()
def n2(x):
    return sum(map(sq,x),B(0)).nonnegative_part()
def norm(x):
    out=n2(x).sqrt()
    require(out.is_finite(),'norm enclosure')
    return out
def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),B(0))
def conj(q):
    return [q[0],-q[1],-q[2],-q[3]]
def mul(p,q):
    w,x,y,z=p
    a,b,c,d=q
    return [w*a-x*b-y*c-z*d,w*b+x*a+y*d-z*c,w*c-x*d+y*a+z*b,w*d+x*c-y*b+z*a]
def expq(v):
    # Rotation vector -> unit quaternion. Only used at point data.
    h=norm(v)/2
    if h.is_zero(): return [B(1),B(0),B(0),B(0)]
    require(h>0,'axis length indeterminate')
    s,c=h.sin_cos()
    return [c]+[a*s/(2*h) for a in v]
def rot(q):
    s,x,y,z=q
    return [[1-2*(y*y+z*z),2*(x*y-s*z),2*(x*z+s*y)],
            [2*(x*y+s*z),1-2*(x*x+z*z),2*(y*z-s*x)],
            [2*(x*z-s*y),2*(y*z+s*x),1-2*(x*x+y*y)]]
def angle(x):
    if isinstance(x,str) and x.startswith("pi*"):
        return B.pi()*ball(x[3:])
    return ball(x)
def classify(data):
    r=rat(data["r"])
    if r<0: raise ValueError('negative r')
    t=data["theta0"]
    zero=(rat(t[3:]).denominator==1 if isinstance(t,str) and t.startswith("pi*")
          else rat(t)==0)
    c=data["c0"]
    angle(data.get("alpha","0"))
    if c in ("1/sqrt3","-1/sqrt3"): return 'semicircle' if r==0 else 'finite'
    if rat(c)==0 and (r==0 or zero): return 'infinite'
    return 'finite'
def ray(data,T):
    # Rotate coordinates by -alpha, a length-preserving conjugation.
    classify(data)
    s,c=angle(data['theta0']).sin_cos()
    k=data['c0']
    curv=((1 if k[0]=='1' else -1)/B(3).sqrt() if k in ('1/sqrt3','-1/sqrt3') else ball(k))
    return [T*c,T*s,T*ball(data['r']),B(0),T*curv]
def multiplier(x):
    u,v,a,b,c=x
    return [v-b,a-u,c]

# State z=(u,v,c,q0,q1,q2,q3,px,py,a,b).
# Equations z'_i=sum d*z_j*z_k for the first seven states, p'=velocity.
terms=(((1,2,-2),),((0,2,2),),((10,0,2),(9,1,-2)),
       ((5,0,1),(4,1,-1)),((3,1,1),(6,0,1)),
       ((6,1,1),(3,0,-1)),((4,0,-1),(5,1,-1)))

def table_step(z,jcols,h,degree,err0,err1):
    # Power series by coefficient comparison. Column Jacobians use the product rule.
    V=[[v] for v in z]
    C=[[[v] for v in col] for col in jcols]
    zero=B(0)
    for n in range(degree):
        den=2*(n+1)
        for i,terms_i in enumerate(terms):
            value=zero
            for j,k,d in terms_i:
                w=V[j][0]*V[k][n] if j>=9 else dot(V[j][:n+1],V[k][n::-1])
                value+=d*w
            V[i].append(value/den)
            for J in C:
                v=zero
                for j,k,d in terms_i:
                    if j>=9: w=J[j][0]*V[k][n]+V[j][0]*J[k][n]
                    else: w=dot(J[j][:n+1],V[k][n::-1])+dot(V[j][:n+1],J[k][n::-1])
                    v+=d*w
                J[i].append(v/den)
        for H in [V]+C:
            H[7].append(H[0][n]/(n+1))
            H[8].append(H[1][n]/(n+1))
    def evaluate(H,e):
        ans=[]
        for row in H[:9]:
            y=row[-1]
            for a in row[-2::-1]: y=a+h*y
            ans.append(y+e)
        return ans+[H[9][0],H[10][0]]
    val=evaluate(V,err0)
    if C:
        dmax=max([B(1)]+[z.abs_upper() for col in jcols for z in col])
        e=B(0,(dmax*err1).upper())
        return val,[evaluate(J,e) for J in C]
    return val,[]

def integrate(x,degree=40,m=1,jac=False,maxsteps=None):
    """Return (p, quaternion, m left node quaternions, parameter derivative columns)."""
    u,v,a,b,c=x
    z=[u,v,c,B(1),B(0),B(0),B(0),B(0),B(0),a,b]
    cols=[[B(int(i==k)) for i in range(11)] for k in (0,1,9,10,2)] if jac else []
    speed=norm(x[:2])
    # invariant c^2-2(a*u+b*v); c'=b*u-a*v and u'=-v*c, v'=u*c
    cmax=(sq(c)+4*speed*norm(x[2:4])).nonnegative_part().sqrt()
    require(cmax.is_finite(),'curvature enclosure')
    M=max(B(1),speed.upper(),cmax.upper(),a.abs_upper(),b.abs_upper())
    require(M.is_finite(),'unbounded initial enclosure')
    steps=m*max(1,int((10*M/m).upper().ceil().fmpz()))
    if maxsteps is not None: require(steps<=maxsteps,'step budget')
    h=B(1)/steps
    rho=2*M*h
    require(rho<1,'series majorant')
    tail=rho**(degree+1)
    err0=B(0,(M*tail/(1-rho)).upper())
    err1=tail*((degree+2)-(degree+1)*rho)/(1-rho)**2
    samples=[]
    for k in range(steps):
        if k%(steps//m)==0: samples.append(z[3:7])
        z,cols=table_step(z,cols,h,degree,err0,err1)
        require(all(a.is_finite() and a.abs_upper()<4*M for a in z[:9]),'state wrapping')
        if jac: require(all(a.is_finite() for col in cols for a in col),'sensitivity wrapping')
    return z[7:9],z[3:7],samples,[col[7:9]+col[3:7] for col in cols]

def polygon(vectors):
    q=[B(1),B(0),B(0),B(0)]
    p=[B(0),B(0)]
    samples=[]
    m=len(vectors)
    for u,v in vectors:
        samples.append(q)
        q=mul(q,expq([v/m,-u/m,B(0)]))
        p=[p[0]+u/m,p[1]+v/m]
    return p,q,samples,[]

def check_short(T,target,path,speed):
    """Prove existence of an exact endpoint by a Hilbert control correction."""
    p,q,samples,_=path
    m=len(samples)
    require(speed<T,'no length slack')
    E=mul(q,conj(target[1]))
    if E[0]<0: E=[-z for z in E]
    eps=norm([E[0]-1]+E[1:])
    delta=norm([x-y for x,y in zip(p,target[0])]+[2*z for z in E[1:]])
    require(m>0 and eps<1,'lift')
    # D has blocks [I; R(t_j) A]. P=D^T (D D^T)^-1. beta >= ||P||_2.
    D=[]
    for qq in samples:
        R=rot(qq)
        D.extend([[B(1),B(0)]+[-R[i][1] for i in range(3)],
                  [B(0),B(1)]+[R[i][0] for i in range(3)]])
    Dt=Mat(D)
    gram=Dt.transpose()*Dt
    try: inv=gram.inv()
    except (ZeroDivisionError,ValueError): raise Unknown('singular sampling')
    require(inv.trace()>0 and inv.trace().is_finite()
            and all(e.is_finite() for e in inv.entries()),'Gram inverse')
    beta=inv.trace().sqrt().upper()
    L=B(m).sqrt()*beta
    # square-root of a common window length; keeps windows disjoint
    h=(1/(2*m+16*(1+speed)*L)).lower()
    require(h>0 and m*h*h<1,'window')
    radius=2*delta.upper()+B(2)**(-ctx.prec//2)
    k=(eps+speed*h)*L+L*L*radius/2
    upper=speed+beta*radius/h
    require(k< B(1)/2 and upper<T,'correction does not fit')
    return {'speed_bound':str(upper.upper()),'residual_bound':str(delta.upper()),
            'contraction_bound':str(k.upper()),'samples':m}

def same_lift(x):
    require(norm(multiplier(x))<2*B.pi(),'same lift calibration')
def opposite(T,target,y,path):
    # Arbitrary auxiliary normal arc. Its endpoint need not be the target.
    p,q=target[:2]
    d,s=path[:2]
    b=multiplier(y)
    W=mul(mul(q,conj(s)),expq(b))
    # Scalar part of (-q) q_aux^{-1} exp(b/2).
    cosd=-W[0]
    require(cosd<1 and cosd>-1,'antipodal endpoint in dual')
    lower=n2(y[:2])+2*dot(y[2:4],[p[i]-d[i] for i in range(2)])-n2(b)+4*sq(cosd.acos())
    require(lower>sq(T),'opposite lift bound')
    return {'squared_energy_gap':str((lower-sq(T)).lower())}
