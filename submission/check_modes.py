"""Numerical diagnostics for (5)-(12). The proof does not rely on this file.

The profiles solve the interior equations and Dirichlet traces (5).
They are not asserted to solve the exterior matching or the full eigenproblem.
Requires Python 3.10+, NumPy and SciPy.
"""
import cmath
from math import exp, pi, sinh
import numpy as np
from scipy.integrate import quad


def check(r,gamma,a):
    ell=r*r
    kap=(1-ell)**.5
    eta=1-ell**2+gamma*(1/r-1)
    assert 0<eta<.064 and kap<.18
    nu=.4
    b=1-nu
    # Positive real slow root and two nonreal decaying depth roots.
    roots=np.roots([1,0,0,0,gamma+eta-1,-gamma])
    q,= [complex(x) for x in roots if x.real>0 and x.imag>1e-6]
    imag=.05
    alpha=(b-(q*q).real+2*imag*(q*q).imag)/(ell-(q*q).real)
    rho=complex((1-alpha)/2,imag)
    modes=[(r,alpha),(q,rho),(q.conjugate(),rho.conjugate())]
    assert abs(sum(d*z*z for z,d in modes)-b)<1e-12
    assert abs(sum(d for z,d in modes)-1)<1e-12
    beta=.9
    maxdiff=0.
    for j in [0,1]:
        # In each mode, h=z^2 w and w=sinh(sqrt(1-z^2)x)/sinh(sqrt(1-z^2)a).
        # Direct differentiation in physical space.
        true=0j
        for z,d in modes:
            rate=cmath.sqrt(1-z*z)
            true+=d*z**(2*j)*rate/cmath.sinh(rate*a)

        def F(k):
            s=1+k*k
            sq=cmath.sqrt(s)
            A=1/(sq*(1+sq))
            V=sum(d/(z*sq*(z+sq)) for z,d in modes)-A
            D=s*s-1+eta+gamma*(1-1/sq)
            if j==0:
                return (-nu*k*k-eta+gamma*k*k*V)/D
            return (nu*k*k-eta*(s-nu)+gamma*k*k*(nu*A+s*V))/D

        def field(x):
            return sum(d*z**(2*j)*cmath.sinh(cmath.sqrt(1-z*z)*x)
                       /cmath.sinh(cmath.sqrt(1-z*z)*a) for z,d in modes).real

        for n in (1,2,3,8,21):
            k=n*pi/a
            num=quad(field,0,a,weight="sin",wvar=k,epsabs=1e-12)[0]
            predicted=(-1)**(n+1)*(F(k)+(b if j else 1))/k
            assert abs(predicted-num)<1e-11
        # Check the contour remainder directly by Fourier integration
        # using csc(a k) = -2i sum_{m>=0} exp(i(2m+1)a k) above the axis.
        residue=alpha*ell**j*kap/sinh(kap*a)
        recovered=residue
        for m in range(4):
            freq=(2*m+1)*a
            re=quad(lambda x:F(x+1j*beta).real,0,np.inf,weight="cos",
                    wvar=freq,epsabs=2e-10,limlst=100)[0]
            im=quad(lambda x:F(x+1j*beta).imag,0,np.inf,weight="sin",
                    wvar=freq,epsabs=2e-10,limlst=100)[0]
            recovered-=4/pi*exp(-beta*freq)*(re-im)
        maxdiff=max(maxdiff,abs(recovered-true))
        assert abs(recovered-true)<1e-10
        assert abs(residue-true)>1e-10
    print(f"PASS interior test, gamma={gamma:g} a={a:g} kappa={kap:.6f}, 10 sine terms, 2 central derivatives within 1e-10")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    for data in [(127/128,1,6.1),(.9999,2,7),(.99,.25,9),(.998,3.5,8)]:
        check(*data)
