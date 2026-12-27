"""Independent matrix checks of common-label copies. Needs NumPy and SciPy."""
import math
import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise SystemExit("Run without -O")


def generator(z,w):
    pi=np.array([1.,z,z*z])
    pi/=pi.sum()
    v=np.array([1.-w,w,-1.])
    R=np.outer(v,v/pi)/np.dot(v,v/pi)
    L=np.outer(pi,np.ones(3))-np.eye(3)-5*R
    assert np.min(L+10*np.eye(3))>0
    assert max(abs(L.sum(axis=0)))<1.e-13
    assert np.max(abs((L*pi)-(L*pi).T))<1.e-13
    assert np.max(abs(np.sort(np.linalg.eigvals(L))-[-6,-1,0]))<2.e-13
    return L,pi


def blk(U,V,l):
    n=len(U)
    C=np.kron(np.diag(np.ones(l+1),1),np.eye(n))
    for j in range(l+2):
        C[j*n:j*n+n,j*n:j*n+n]=V if j else U
    return math.factorial(l)*expm(C)[:n,-n:]


def lift(L):
    return np.kron(L,np.eye(3))+np.kron(np.eye(3),L)


def integrate():
    F,f=generator(.25,0)
    p=np.array([4.,2.,1.])/7
    d=math.log(2)
    nodes,weights=np.polynomial.legendre.leggauss(32)
    us=(nodes+1)/2
    weights=weights/2
    worst=0.
    mm=np.zeros(3)
    ss=0.
    for i,s in enumerate(us):
        z=(2+s)/4
        w=1-(1.5-2*z)**3
        G,_=generator(z,w)
        if i in (0,12,31):
            pts=[expm(d*(1-u)*F)@expm(d*u*G)@p for u in us]
            for l in (0,1,2,5):
                for k in (1,2):
                    if k==1:
                        U,V,q=d*F,d*G,p
                        data=pts
                    else:
                        U,V,q=d*lift(F),d*lift(G),np.kron(p,p)
                        data=[np.kron(x,x) for x in pts]
                    obs=blk(U,V,l)@q
                    ref=np.dot(weights*us**l,np.array(data))
                    worst=max(worst,np.max(abs(obs-ref)))
        for j,t in enumerate(us):
            y=(1+t)/2
            out=expm((d+math.log(y))*F)@expm(-math.log(y)*G)@p
            D=(1+z+z*z)*(1+z*w*w+z*z*(1-w)**2)
            weight=weights[i]*weights[j]*(s*t)**6*(y**6*D)**2
            mm+=weight*(out-f)**2
            ss+=weight
    rms=np.sqrt(mm/ss)
    assert worst<2.e-12
    assert (rms<np.array([4677,4728,102])/100000).all()
    assert abs(sum(rms)-.0950504924122)<2.e-12
    print("24 block vs quadrature checks, max absolute error %.3g"%worst)
    print("RMS:"," ".join("%.14f"%v for v in rms))
    print("The rational proof is independent of this quadrature.")


if __name__=="__main__":
    integrate()
