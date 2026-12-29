"""Independent checks linking (1), the real flux, (3) and heat5_check.
Uses real Gaussian antiderivatives and direct overlap of step functions.
The tolerances are diagnostics, not error bounds on the limiting optimum.
"""
from math import pi, log, exp, sqrt, cosh, erf, erfc, floor, ceil, fsum
from cmath import exp as cexp
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from heat5_check import predicted
from periodic5_check import limit as raw_flux

b=log(2)
def need(flag):
    if not flag: raise ArithmeticError('bridge check')
def g(x):
    return exp(-x*x/2)/sqrt(2*pi)
def normal(a,b):
    def right(t):return .5*erfc(t/sqrt(2))
    if a >= 0:return right(a)-right(b)
    if b <= 0:return right(-b)-right(-a)
    return (erf(b/sqrt(2))-erf(a/sqrt(2)))/2

def params(p,q,j,rho):
    x=b*q/j
    y=b*p/j
    alpha=rho/(2*cosh(x/2))**2
    delta=(1-rho)/(2*cosh(y/2))**2
    A=x*x*alpha+y*y*delta
    return x,sqrt(A),b/sqrt(A),y*delta/sqrt(A),x*sqrt(alpha*delta/A)

def wraps(s,H,sigma,step=1):
    return fsum(g((s+i)/H/sigma) for i in range(-24,25,step))/(abs(H)*sigma)

def real_mean(x,B,lam,sig,H,D,q,l,s,z):
    # Integrate the real flux in the independent Gaussian V. Split at every wrap.
    # t=s-H*V-r in (0,1), r an integer, a=x/q.
    f=wraps(s,H,sig)
    a=x/q
    tau=x*(l*H/q-D)
    shift=a*H*sig**2
    ans=[]
    for r in range(-24,25):
        lo,hi=sorted(((s-r-1)/H,(s-r)/H))
        lo=(lo-shift)/sig
        hi=(hi-shift)/sig
        C=exp(-a*(s-r)+.5*(a*H*sig)**2)*a/(1-exp(-a))
        I=normal(lo,hi)
        moment=shift*I+sig*(g(lo)-g(hi))
        ans.append(C*((B*z-tau)*I+(l-lam*B)*moment/(sig*sig)))
    return tau+fsum(ans)/f

def fourier(x,B,lam,sig,H,D,q,s,z):
    def terms(m):
        t=2*pi*m
        u=cexp(-.5*(t*H*sig)**2-1j*t*s)
        return u,u*(B*z+1j*t*(q*D-H*lam*B))/(1-1j*t*q/x)
    f,k=map(sum,zip(*(terms(m) for m in range(-96,97))))
    need(abs(f.imag)+abs(k.imag)<1e-11 and abs(f.real-wraps(s,H,sig))<1e-11)
    return (k/f).real

def pair_cost(v,w,L,c):
    # Direct integral of the squared displacement of a two-step quantile.
    # Input intervals are separated at rank w, at heights 0 and L/2.
    ans=0
    pieces=((0,w,0),(w,1,L/2))
    for lo,hi,h in pieces:
        for u,t,k in pieces:
            for j in range(floor(v)-1,floor(v)+3):
                overlap=max(0,min(hi,t+j-v)-max(lo,u+j-v))
                ans+=overlap*(k+j*L+c-h)**2
    return ans

def expected_cost(mu,sd,w,L,c):
    # Shift in rank is Gaussian. Exact overlap costs are affine between knots.
    knots=sorted({r+u for r in range(floor(mu-12*sd)-1,ceil(mu+12*sd)+2)
                    for u in (0,w,1-w)})
    vals=[pair_cost(t,w,L,c) for t in knots]
    ans=[]
    for a,b,p,q in zip(knots,knots[1:],vals,vals[1:]):
        l=(a-mu)/sd
        h=(b-mu)/sd
        I=normal(l,h)
        ans.append(p*I+(q-p)/(b-a)*((mu-a)*I+sd*(g(l)-g(h))))
    return fsum(ans)

def check_flux():
    diffs=[]; shifts=[]; raw=[]
    for p,q,j,H,D,k,l,rho in [(3,4,1,2,0,1,-1,.5),(3,4,1,-2,.25,1,-1,.5),
                              (0,1,1,2,1,1,0,.5),(2,3,2,-1,0,0,1,.5),
                              (1,2,1,1.7,-.12,0,1,.37),(5,3,2,-2.4,.15,-1,1,.63)]:
        x,A0,B,lam,sig=params(p,q,j,rho)
        need(q*k+p*l==j)
        for s in (.0,.11,.45,.94):
            for z in (-1.13,.0,1.29):
                args=x,B,lam,sig,H,D,q
                ref=real_mean(*args,l,s,z)
                diffs.append(abs(fourier(*args,s,z)-ref))
                shifts.append(abs(real_mean(*args,l+q,s,z)-ref))
                if rho==.5:
                    F,_=raw_flux(p,q,j,H,D,k,l,A0*z,(s+H*lam*z)%1)
                    val=x*(l*H/q-D)+F*A0/(g(z)*wraps(s,H,sig))
                    raw.append(abs(val-ref))
    for label,errors in [('Fourier and normal integral',diffs),('Bezout changes',shifts),
                         ('raw flux and standardized integral',raw)]:
        print(label,len(errors),'maximum error %.3g'%max(errors))
        need(max(errors)<2e-8)

def check_cost():
    x,A0,B,lam,sig=params(3,4,1,.5)
    for H,D,eta in ((2,0,0),(2,0,1),(-2,.25,1)):
        L=x*abs(H)
        c=-x*H*(.25+D/H)
        def avg(s,merge=False,reverse=False):
            f=wraps(s,H,sig)
            w=wraps(s,H,sig,2)/f if eta and not merge else 1.
            a,b=[real_mean(x,B,lam,sig,H,D,4,-1,s,z) for z in (0,1)]
            h=-c if reverse else c
            return f*expected_cost((a-h)/L,(b-a)/L,w,L,h)/2
        def integ(count,**kw):
            return fsum(avg((i+.5)/count,**kw) for i in range(count))/count
        ref=predicted(H,D,eta,512)
        direct=integ(128)
        print('H D eta',H,D,eta,'overlap %.10f'%direct,'difference %.3g'%abs(ref-direct))
        need(abs(ref-direct)<2e-9)
        if eta:
            err=abs(integ(128,merge=True)-ref)
            print('reject merged atoms, difference %.6g'%err)
            need(err>.01)
        if D:
            err=abs(integ(128,reverse=True)-ref)
            print('reject reversed shift, difference %.6g'%err)
            need(err>1e-5)
    print('PASS flux, rank shift and overlap comparisons, including negative controls')

if __name__=='__main__':
    check_flux()
    check_cost()
