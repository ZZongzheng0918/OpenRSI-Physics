"""Axisymmetric Maxwell scattering by a dielectric Janus sphere, time dependence exp(-i omega t)."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from functools import lru_cache
import numpy as np
from scipy.special import spherical_jn,spherical_yn,eval_jacobi,gammaln,lpmv,roots_legendre
from scipy.linalg import block_diag
from numpy.linalg import solve
from scipy.constants import speed_of_light as c, hbar, k as kb

@lru_cache(None)
def franta():
    from pathlib import Path
    return np.loadtxt(Path(__file__).with_name("silica.dat")).T

def material(wavenumber,model='fit'):
    """wavenumber in cm^-1."""
    w=wavenumber*(2*np.pi*100*c)
    eps_m=1-(1.37e16)**2/(w*(w+1j*5.32e13))
    eps_d=2.
    for to,lo,g in [(450,505,51),(800,830,10),(1045,1240,10)]:
        z=wavenumber*(wavenumber+1j*g)
        eps_d*=(lo**2-z)/(to**2-z)
    if model=='glass':
        um,n,k=franta()
        wl=1e4/wavenumber
        eps_d=(np.interp(wl,um,n)+1j*np.minimum(1,um[-1]/wl)*np.interp(wl,um,k))**2
    elif model=='clear': eps_d=2.5
    elif model!='fit': raise ValueError(model)
    return eps_d,eps_m

@lru_cache(None)
def angles(m,n,L=130):
    """C1 at the equator, order n in mu on each hemisphere, regular polar factor."""
    v,w=roots_legendre(L+n+m+2)
    u=np.r_[(v+1)/2,(v-1)/2]
    w=np.tile(w/2,2)
    z=1-u*u
    north=(u>0)
    basis=[];base=[]
    for j in range(int(m==0),2):
        basis.append((u**j,np.full_like(u,j),u*0))
        base.append(int(j==0))
    for sign in [1,-1]:
        t=2*sign*u-1
        ok=u*sign>0
        for j in range(n-1):
            a=eval_jacobi(j,0,0,t)*ok
            b=eval_jacobi(j-1,1,1,t)*(j+1)*sign*ok if j else 0
            d=eval_jacobi(j-2,2,2,t)*(j+1)*(j+2)*ok if j>=2 else 0
            basis.append((u*u*a,2*u*a+u*u*b,2*a+4*u*b+u*u*d))
            base.append(0)
    f,g,h=np.array(basis).transpose(1,0,2)
    s=z**(m/2)
    val=f*s
    g1=(g*z-m*u*f)*s/np.sqrt(z)
    g2=m*f*s/np.sqrt(z)
    lap=s*(z*h-2*(m+1)*u*g-m*(m+1)*f)
    # Conditioning by orthonormalization in spherical gradient norm
    _,r=np.linalg.qr(np.column_stack((g1*np.sqrt(w),g2*np.sqrt(w))).T)
    inv=np.linalg.inv(r)
    val,g1,g2,lap=[inv.T@a for a in (val,g1,g2,lap)]
    base=np.array(base)@inv
    mats=[]
    for weights in (w*north,w*(~north)):
        mats.append(((g1*weights)@g1.T+(g2*weights)@g2.T,(lap*weights)@lap.T))
    W=2*m*np.outer(base,base)
    ell=np.arange(max(m,1),L+1)
    norm=np.sqrt((2*ell+1)/2*np.exp(gammaln(ell-m+1)-gammaln(ell+m+1)))
    Y=lpmv(m,ell[:,None],u)*norm[:,None]
    rotation=-(Y*w)@lap.T/np.sqrt(ell*(ell+1))[:,None]
    return mats,W,ell,rotation

@lru_cache(None)
def elements(nr,degree):
    # Piecewise polynomials in radial fraction; grade toward the outer surface.
    q,w=roots_legendre(18); q=(q+1)/2; w=w/2
    t=np.linspace(0,1,degree+1)
    p=[np.poly1d([1.])]
    for a in t:
        poly=np.poly1d(np.poly(t[t!=a]))
        p.append(poly/poly(a))
    v=np.array([f(q) for f in p[1:]])
    d=np.array([f.deriv()(q) for f in p[1:]])
    grid=1-(1-np.arange(nr+1)/nr)**2
    result=[]
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        h=b-a
        mats=np.array([(d*w)@d.T/h,(d*w)@v.T,(v*(w*h/(a+h*q)**2))@v.T,(v*w)@v.T*h])
        if i==0: mats=mats[:,1:,1:]
        result.append(np.concatenate((mats,mats[1:2].transpose(0,2,1))))
    return result

def surface(m,n,nr,degree,x,ep,em,L):
    ((A,C),(B,D)),W,ell,R=angles(m,n,L)
    a=(ep+em)/2; b=(ep-em)/2
    d=A.shape[0]; I=A+B
    G=block_diag(I,A/ep+B/em-b*b/(a*ep*em)*W)
    K=np.zeros_like(G)
    K[d:,:d]=x*b/a*W
    angular=block_diag(C+D,C/ep+D/em)
    mass=-x*x*block_diag(ep*A+em*B-b*b/a*W,I)
    coeff=np.array([G,K,angular,mass,K.T]).reshape(5,-1)
    d*=2
    for i,mats in enumerate(elements(nr,degree)):
        s=mats.shape[1]
        mat=(mats.reshape(5,-1).T@coeff).reshape(s,s,d,d).transpose(0,2,1,3).reshape(s*d,s*d)
        if i: mat[:d,:d]+=Z
        e=mat[:-d,-d:]
        Z=mat[-d:,-d:]-e.T@solve(mat[:-d,:-d],e)
        Z=(Z+Z.T)*0.5
    return Z,ell,R

def scatter(m,n,nr,x,ep,em,degree=2,L=130,lout=24):
    Z,ell,R=surface(m,n,nr,degree,x,complex(ep),complex(em),L)
    # Log derivative of t*h_l^(1)(xt), via stable outgoing ratio.
    der=np.empty(L+1,complex)
    der[0]=1j*x
    for l in range(1,L+1):
        der[l]=-l+x*x/(l-der[l-1])
    out=R.T@(der[ell,None]*R)
    dim=R.shape[1]
    Z[:dim,:dim]-=out
    Z[dim:,dim:]-=out
    ell=ell[ell<=lout];R=R[:len(ell)]
    j=spherical_jn(ell,x)*x
    invh=1/(j+1j*x*spherical_yn(ell,x))
    W=block_diag(invh[:,None]*R,invh[:,None]*R)
    T=(-1j*x*W)@solve(Z,W.T)-np.diag(np.tile(j*invh,2))
    return T,ell

def moments(T,ell,m):
    # cos(theta) in the outgoing far-field basis is imaginary antisymmetric.
    l=ell[:-1]; r=l+1
    short=np.sqrt(((r*r-m*m)*(r*r-1))/((4*r*r-1)*r*r))
    cross=m/(ell*(ell+1))
    H=T@T.conj().T
    emiss=-4*np.trace(T+H).real
    drift=-8*(np.dot(np.tile(short,2),np.diag(H,1).imag[np.arange(len(T)-1)!=len(ell)-1])
            +np.dot(cross,np.diag(H,len(ell)).imag))
    return np.array([drift,emiss])

def sample(a,wavenumber,n=6,nr=8,degree=2,L=130,margin=3,model='fit'):
    """a in micrometers. Returns dimensionless recoil and emitted energy per frequency."""
    x=2*np.pi*1e-4*a*wavenumber
    ep,em=material(wavenumber,model)
    M=max(1,int(1.25*x+margin))
    total=np.zeros(2)
    for m in range(M+1):
        T,ell=scatter(m,n,nr,x,ep,em,degree,L,max(M+4,14))
        total+=(2 if m else 1)*moments(T,ell,m)
    return total
