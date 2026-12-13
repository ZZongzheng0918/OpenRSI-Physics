"""Heuristics propose rational data. All tests are rerun in certify.py without SciPy."""
from fractions import Fraction as F
from rigor import ctx, ray, ball
import numpy as np
from scout import root, end, guess, shoot, mul

def floats(data):
    return np.array([float(a) for a in ray(data,ball(1))])

def offset(y):
    return [format(float(x),'.17g') for x in y]

def refine(data,x,z,eps,degree):
    # A frozen numerical Jacobian is used only to propose new rational centers.
    from rigor import B, Mat, mul as qm, conj, integrate, norm
    def f(w):
        q,p=end(x*w[-1]),end(w[:5])
        h=mul(p[:4],q[:4]*[1,-1,-1,-1])
        return np.r_[2*h[1:],p[4:]-q[4:],np.linalg.norm(w[:2])-w[-1]]
    jac=np.column_stack([(f(z+d)-f(z-d))/2e-5 for d in 1.e-5*np.eye(6)])
    full=Mat([[ball(str(float(t))) for t in row] for row in np.linalg.inv(jac)])
    part=Mat([[ball(str(float(t))) for t in row] for row in np.linalg.inv(jac[:5,:5])])
    def mid(v):
        return F(str(v.mid().fmpq()))
    def update(w,fixed):
        y=list(map(ball,w[:5]))
        T=ball(w[5])
        p,q=integrate(ray(data,T),degree,maxsteps=500)[:2]
        a,s=integrate(y,degree,maxsteps=500)[:2]
        dif=[2*e for e in qm(s,conj(q))[1:]]+[a[i]-p[i] for i in range(2)]
        if not fixed: dif+=[norm(y[:2])-T]
        err=((part if fixed else full)*Mat([[d] for d in dif])).entries()
        ans=[mid(ball(v)-e) for v,e in zip(w,err)]
        return ans+[w[5]] if fixed else ans
    w=list(map(F,offset(z)))
    rounds=2+max(0,(eps.denominator.bit_length()-50)//22)
    for _ in range(rounds): w=update(w,False)
    # Emit short decimals for readability, only the verifier makes decisions.
    digits=12+len(str(eps.denominator))
    def quant(a): return round(a,digits)
    out=[]
    for sign in (-1,1):
        y=w[:5]+[quant(w[-1]+sign*eps/3)]
        for _ in range(2): y=update(y,True)
        out.append({'time':str(y[-1]),'x':[str(quant(v)) for v in y[:5]]})
    return out

def proposal(data,eps,start,degree=44):
    # Look for a trajectory of the same length on the opposite quaternion lift.
    x=floats(data)
    def eq(z):
        t=z[5]
        if t<.05 or t>4*start or np.linalg.norm(z[:5])>80+2*start:
            return z
        q=end(t*x)
        p=end(z[:5])
        w=mul(p[:4],q[:4]*[1,-1,-1,-1])
        return np.r_[2*w[1:],p[4:]-q[4:],np.linalg.norm(z[:2])-t]
    y=guess(x*start)
    res=root(eq,np.r_[y,start],tol=2e-12,options={'maxfev':90,'factor':.5})
    z=res.x
    if np.linalg.norm(eq(z))>1.e-7 or z[5]<=0:
        raise ValueError('no usable crossing')
    center=F(format(z[5],'.16g'))
    lo,hi=center-eps/3,center+eps/3
    if lo<=0: raise ValueError('nonpositive test time')
    pair=[]
    for t in [lo,hi]:
        aux,ds=shoot(x*float(t),z[:5])
        if ds[-1]>1.e-7 or ds[-2]>-.99: raise ValueError('wrong branch')
        pair.append({'time':str(t),'x':offset(aux)})
    if eps<F('1e-7'): pair=refine(data,x,z,eps,degree)
    pair[0]['test']='dual'
    pair[1]['test']='correction'
    pair[1]['m']=12
    return pair
