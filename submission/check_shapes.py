"""Independent floating-point check of the shape coefficient in PC-90962.
Use a conformal map of the disk and a Jacobi/real Fourier Galerkin solution.
These numerical tests are not part of the interval certificate.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.special import eval_jacobi, roots_legendre, ive

if not __debug__:
    raise RuntimeError("Run without -O")


def galerkin(m,k,epsilon,N=40,J=5):
    # F(zeta)=(zeta+eps*zeta^(m+1))/sqrt(1+(m+1)*eps^2).
    # Area=pi, strict convexity follows from (m+1)^2*abs(eps)<1.
    assert (m+1)**2*abs(epsilon)<1
    # In t=r^2 the area measure divided by pi is dt times angular average.
    t,wt=roots_legendre(N+(J+2)*m+12)
    t=(t+1)/2
    wt=wt/2
    total=(J+1)*N
    scale=1+(m+1)*epsilon**2
    v=(m+1)*epsilon*t**(m/2)
    w0=wt*(1+v*v)/scale
    wc=wt*2*v/scale
    a=np.zeros((total,total),dtype=complex)
    b=np.zeros(total)
    n=np.arange(N)
    s=1j*k*k
    for j in range(J+1):
        l=j*m
        # Basis (1-t)*t^(l/2)*P_n^(1,l)(2t-1) times normalized cosine.
        X=(1-t)*t**(l/2)*eval_jacobi(n[:,None],1,l,2*t-1)
        now=slice(j*N,(j+1)*N)
        a[now,now]=np.diag(4*(n+1)**2/(2*n+l+2))+s*(X*w0)@X.T
        if j:
            fac=np.sqrt(.5) if j==1 else .5
            a[now,old]=s*fac*(X*wc)@previous.T
            a[old,now]=a[now,old].T
        if j==0:
            b[now]=X@w0
        elif j==1:
            b[now]=(X@wc)*np.sqrt(.5)
        old,previous=now,X
    return b@np.linalg.solve(a,b)


def main():
    for m in (2,3,5,9):
        for k in (1.,4.,16.,48.,75.):
            z=k*np.exp(1j*np.pi/4)
            D=lambda l:l+z*ive(l+1,z)/ive(l,z)
            A=(D(2)+2)/(D(1)+1)
            predicted=2*(A*(D(m)-D(1))).real
            q0=galerkin(m,k,0.)
            disk=ive(2,z)/(z*z*ive(0,z))
            assert abs(q0/disk-1)<1e-9
            e=.12/(m+1)**2
            def value(h):
                q=galerkin(m,k,h)
                return (1-abs(q/q0)**2)/h**2
            coarse,fine=value(e),value(e/2)
            extrap=(4*fine-coarse)/3
            assert predicted>0 and min(coarse,fine)>0
            assert abs(extrap/predicted-1)<1e-4,(m,k,predicted,coarse,fine,extrap)
        print(f"PASS m={m}, five frequencies, positive deficits and Hessian agreement")
    print("PASS 20 conformal families at two amplitudes, relative tolerance 1e-4")


if __name__=="__main__":
    main()
