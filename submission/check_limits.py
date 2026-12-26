"""Diagnostics for the extension theorems, independent of the exact sign checks.
Floating-point tests only. Requires SciPy. Run without Python optimization.
"""
import cmath
from math import pi, sqrt, tan, tanh, atanh
from scipy.integrate import quad

if not __debug__:
    raise RuntimeError("run without -O or -OO")


def robin_spectrum(b,t):
    # Edge trace f=exp(-bz). The bound state is sqrt(2t)*exp(-tz).
    # Continuum basis sqrt(2/pi)*(k*cos(kz)-t*sin(kz))/sqrt(k^2+t^2).
    atom=sqrt((1-t)*(1+t))*2*t/(b+t)**2
    def continuum(k):
        return sqrt(1+k*k)*(b-t)**2*k*k/((b*b+k*k)**2*(t*t+k*k))
    return atom+(2/pi)*quad(continuum,0,float('inf'),epsabs=1e-13,epsrel=1e-13)[0]


def robin_difference(b,t):
    # The resolvent formula after (19) with y=(1-t)*tan(angle)^2.
    def integrand(angle):
        y=(1-t)*tan(angle)**2
        return (1+y)*sqrt(2+y)/(b+1+y)**2
    return 4*sqrt(1-t)/pi*quad(integrand,0,pi/2,epsabs=1e-13,epsrel=1e-13)[0]


def check_robin():
    for b in (.25,1.,2.5,9.):
        for delta in (.7,.02,1e-4,1e-6,1e-8):
            t=1-delta
            diff=robin_spectrum(b,t)-robin_spectrum(b,1.)
            resolved=robin_difference(b,t)
            assert abs(diff-resolved)<3e-12
            # Projection of exp(-bz) on sqrt(2)*exp(-z).
            leading=sqrt(2*(1-t))*2/(1+b)**2
            if delta<=1e-8:
                assert abs(diff/leading-1)<.003
    print("PASS (19) 20 Robin spectral/resolvent pairs, including the threshold channel")


def comparison(gamma,nu,eta,a,b,d):
    # Alternative evaluation of R,P,Q_0 in (29). For z=k^2 their shared
    # denominator is (z+b/d)*z*(z+2) + (gamma/d)*z + (eta/d)*(b+d*z).
    # Find the small real root by a fixed-point iteration, then use Vieta.
    B=b/d+2
    C=(2*b+gamma)/d+eta
    D=b*eta/d
    small=-D/C
    for _ in range(10):
        small=-D/(C+B*small+small**2)
    mid=-(B+small)/2
    imag=sqrt(-D/small-mid**2)
    roots=(small,complex(mid,imag),complex(mid,-imag))
    R=P=Q=0j
    for z in roots:
        # (2/a)*sum_{n>=0} 1/(k_n^2 - z) = tanh(a*sqrt(-z))/sqrt(-z).
        l=cmath.sqrt(-z)
        v=cmath.tanh(l*a)/l/(3*z*z+2*B*z+C)
        R+=v*(2*z*z+z*(2*b/d+gamma/d+eta)+D)
        P+=v*(z+b/d)*z
        Q+=v*(z+b/d)
    assert all(abs(c.imag)<1e-12 and c.real>0 for c in (R,P,Q))
    return Q.real+P.real**2/R.real,P.real/R.real,1/R.real


def check_soft():
    # Evaluate the mixed-scale comparison estimates directly. Recover the score
    # interval from the bounds on the diagonal entries and PSD on the difference.
    for nu in (.3,.5):
        for rho in (.001,.25,.9):
            L=atanh(sqrt(rho))/(sqrt(rho)*2*sqrt(2)*nu**2)
            for factor in (.75,1.25):
                gamma=1.e16
                h=gamma**(-.25)
                a=L*factor*gamma**1.25
                eta=4*nu**4*rho*gamma**(-1.5)
                c=lambda b,d: comparison(gamma,nu,eta,a,b,d)
                jj,jg,gg=c(2,1)
                top_jj=c(2,1.5)[0]
                top_gg=c(2+.25/h,1+h)[2]
                assert top_jj>=jj*(1-1e-12) and top_gg>gg
                mix=sqrt(max(0.,top_jj-jj)*(top_gg-gg))
                lo=nu*(jg+sqrt(jj*gg))
                hi=nu*(jg+mix+sqrt(top_jj*top_gg))
                predicted=tanh(2*sqrt(2)*nu**2*L*factor*sqrt(rho))/sqrt(rho)
                assert max(abs(lo*lo-predicted),abs(hi*hi-predicted))<.001
                assert (hi<1 if factor<1 else lo>1)
    print("PASS (27)-(30) 12 soft-limit comparisons via partial fractions, squared-score tolerance 0.001")


if __name__=="__main__":
    check_robin()
    check_soft()
