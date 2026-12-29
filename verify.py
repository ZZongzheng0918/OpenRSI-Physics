"""Analytic and numerical invariants of the scattering calculation."""
from janus import *

def mie(m,n,nr,x,eps):
    T,l=scatter(m,n,nr,x,eps,eps,3,130,12)
    r=np.sqrt(eps)*x
    z=1+r*spherical_jn(l,r,True)/spherical_jn(l,r)
    z=np.r_[z,z/eps]
    j=spherical_jn(l,x)
    y=spherical_yn(l,x)
    h=j+1j*y
    dj=j+x*spherical_jn(l,x,True)
    dh=dj+1j*(y+x*spherical_yn(l,x,True))
    rep=lambda a: np.tile(a,2)
    t=(z*rep(j)-rep(dj))/(rep(dh)-z*rep(h))
    return np.max(abs(T-np.diag(t)))

def by_direction(T,l,m):
    # Outgoing tangential waves, sampled in the direction cosine, without using
    # the tridiagonal cos(theta) matrix or dropping the linear-in-T terms.
    u,w=roots_legendre(48)
    den=np.sqrt(1-u*u)
    norm=np.sqrt((2*l+1)/2*np.exp(gammaln(l-m+1)-gammaln(l+m+1))/(l*(l+1)))
    leg=lpmv(m,l[:,None],u)
    prev=lpmv(m,l[:,None]-1,u)
    d=(l[:,None]*u*leg-(l+m)[:,None]*prev)/den
    g=1j*m*leg/den
    f=norm[:,None]*((-1j)**(l[:,None]+1))
    field=np.stack([np.vstack((-f*g,-f*d)),np.vstack((f*d,-f*g))])
    S=np.eye(len(T))+2*T
    cov=np.eye(len(T))-S@S.conj().T
    intensity=np.einsum('aji,jk,aki->i',field,cov,field.conj()).real
    return np.array([-(u*w)@intensity,w@intensity]),np.linalg.eigvalsh(cov)[0]

def check():
    error=max(mie(m,8,12,1.45,2.5+.7j) for m in (0,1,2,5))
    print('Mie maximum complex coefficient error',error)
    assert error<1e-7
    error=max(mie(m,9,19,1.45,material(1100)[1]) for m in (0,1,2,5))
    print('Drude Mie maximum complex coefficient error',error)
    assert error<1e-4
    max_sym,max_dir,max_swap,worst=0,0,0,0
    for x,ep,em in [(.75,*material(1145)),(3.1,*material(500,'glass')),
                    (7.2,*material(910)),(1.2,1.7,4.)]:
        for m in (0,1,2,3,5):
            T,l=scatter(m,7,12,x,ep,em,lout=15)
            max_sym=max(max_sym,np.max(abs(T-T.T)))
            direct,minimum=by_direction(T,l,m)
            worst=min(worst,minimum)
            v=moments(T,l,m)
            max_dir=max(max_dir,np.max(abs(v-direct)))
            Ts,_=scatter(m,7,12,x,em,ep,lout=15)
            max_swap=max(max_swap,np.max(abs(moments(Ts,l,m)-v*[-1,1])))
    print('reciprocity, direct far-field, mirror-swap maximum errors',max_sym,max_dir,max_swap)
    print('minimum radiation covariance eigenvalue',worst)
    assert max(max_sym,max_dir,max_swap,-worst)<1e-7
    x=0.01
    d=0.001
    v=np.zeros(2)
    for m in range(4):
        T,l=scatter(m,6,11,x,1+d,1+1j*d,3,lout=9)
        v+=(2 if m else 1)*moments(T,l,m)
    weak=v/[d*d*x**7,d*x**3]
    print('dilute normalized recoil and radiation',*weak)
    assert np.allclose(weak,[-2/27,4/3],rtol=.001)
    print('PASS')

if __name__=='__main__': check()
