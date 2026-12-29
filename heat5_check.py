"""Independent finite sorted energies and the fixed-template limit, standard Python."""
from math import exp, log, pi, sqrt, sin, cos, cosh, floor, fsum

b=log(2)
def check(v):
    if not v: raise ArithmeticError('check failed')

def variance(x):return .5/(4*cosh(x/2)**2)

def predicted(H,D,eta,nodes):
    # p=3, q=4, j=1, rho=1/2, eta=0 or 1. There are one or two positions per fiber.
    x=4*b
    y=3*b
    alpha,delta=variance(x),variance(y)
    A=x*x*alpha+y*y*delta
    B=b/sqrt(A)
    lam=y*delta/sqrt(A)
    sig=sqrt(delta-lam*lam)
    length=x*abs(H)
    c=-x*H*(.25+D/H)
    def fiber(s):
        f=1.
        k0=0.
        k1=B
        for m in range(1,41):
            a=2*pi*m
            phase=complex(cos(a*s),-sin(a*s))
            g=2*exp(-.5*(a*H*sig)**2)*phase
            f+=g.real
            factor=g/(1-1j*a*4/x)
            k0+=(factor*1j*a*(4*D-H*lam*B)).real
            k1+=B*factor.real
        direct=fsum(exp(-.5*((s+l)/H/sig)**2) for l in range(-16,17))/(abs(H)*sig*sqrt(2*pi))
        check(abs(f-direct)<1e-12 and f>.3 and k1>.25)
        intercept,slope=k0/f,k1/f
        # Periodic quantile minus its linear part has two jumps of half a period
        # separated in rank by w, or one full-period jump if eta=0.
        check(abs(H)==2 and eta in (0,1))
        w=fsum(exp(-.5*((s+l)/H/sig)**2) for l in range(-16,17,2))/(abs(H)*sig*sqrt(2*pi)*f) if eta else 0.
        extra=1/6-.5*w*(1-w)-fsum((.5+.5*cos(2*pi*m*w))*exp(-.5*(2*pi*m*slope/length)**2)*cos(2*pi*m*(intercept-c)/length)/(pi*m)**2 for m in range(1,151))
        return f*(intercept**2+slope**2+length**2*extra)/2
    return fsum(fiber((i+.5)/nodes) for i in range(nodes))/nodes

def binoms(n):
    t=[1]
    for i in range(1,n+1):t.append(t[-1]*(n-i+1)//i)
    return t

def actual(R,H,D):
    # sqrt(n)=R, y_n/x_n=(3+H/R)/4, b/x_n=1/4+D/R.
    n=R*R
    k=n//2
    x=b/(.25+D/R)
    y=x*(3+H/R)/4
    unit=x/(4*R)
    # Exact integer ranks, aggregating all degeneracies. Multiplicity per input
    # is doubled, and each output block enumerates the same energy list once.
    bins={}
    w=binoms(k)
    for i,wi in enumerate(w):
        for l,wl in enumerate(w):
            index=i*4*R+l*(3*R+H)
            bins[index]=bins.get(index,0)+wi*wl
    energies=sorted(bins)
    check(sum(bins.values())==1<<n)
    lnZ=k*(log(1+exp(-x))+log(1+exp(-y)))
    idx=0
    left=bins[0]
    ans=[];err=[];mass=[]
    size=len(energies)
    for i in energies:
        rest=2*bins[i]
        while rest:
            if left==0:
                idx+=1
                left=bins[energies[idx%size]]
            amount=min(rest,left)
            logprob=log(amount)-b-lnZ-i*unit
            prob=exp(logprob)
            ans.append(prob*((energies[idx%size]-i)*unit-b))
            if idx>=size:err.append(logprob)
            mass.append(prob)
            rest-=amount
            left-=amount
    check(idx==2*size-1 and left==0 and abs(fsum(mass)-1)<1e-11)
    pivot=max(err)
    return n*fsum(ans),pivot+log(fsum(exp(t-pivot) for t in err))

if __name__=='__main__':
    for H,D,eta in [(2,0,0),(2,0,1),(-2,.25,1)]:
        cost=predicted(H,D,eta,512)
        check(abs(cost-predicted(H,D,eta,128))<1e-10)
        print('H D eta',H,D,eta,'predicted %.10f'%cost,flush=True)
        for t in (2,3,4,5):
            R=H*((4*t if H>0 else -4*t)+1)-4*eta
            check((R+4*eta)//H%4==1)
            heat,logq=actual(R,H,D)
            print('n',R*R,'scaled %.9f'%heat,'difference %+.8f'%(heat-cost),'log10(error) %.4f'%(logq/log(10)),'feasible',logq<=-8*log(R),flush=True)
            check(logq<=-8*log(R))
    print('PASS: exact sorting indices and finite heat diagnostics, floating probability and limit calculations')
