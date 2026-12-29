"""PC-006841. Run with python -I -B verify.py. NumPy and scipy only.
Lengths in the elastic calculation are in R, stresses are in GPa.
No external data files. See proof.md for equations and assumptions.
"""
import math
import numpy as np
from numpy import pi, sqrt, cos, sin, exp, einsum
from numpy.linalg import inv, solve, norm, eigvalsh
from scipy.linalg import schur, block_diag, expm
from scipy.special import spherical_jn, j1

I = np.eye(3)
n = I[2]
R = .715   # nm
V = 2*pi/3   # volume in R^3
H = 1.6
mu = 15.
eV = 1.602176634e-19
kb = 1.380649e-23
conv = 1.e-18*R**3/eV  # GPa R^3 to eV
unit = lambda a: np.array(a,dtype=float)/norm(a)
Sx = .5*(np.outer(I[0],n)+np.outer(n,I[0]))
Sy = .5*(np.outer(I[1],n)+np.outer(n,I[1]))
E = np.array([Sx,Sy,I/3])
x, y, d = I
def isotropic(lam, g):
    return lam*einsum('ij,kl->ijkl',I,I)+g*(einsum('ik,jl->ijkl',I,I)+einsum('il,jk->ijkl',I,I))
layer = isotropic(2*mu,mu)
def grain(a,b,c):
    O = np.array([unit(a),unit(b),unit(c)])
    assert norm(O@O.T-I)<1.e-12 and np.linalg.det(O)>0
    c11,c12,c44 = 106.75,60.41,28.34
    return isotropic(c12,c44)+(c11-c12-2*c44)*einsum('ia,ja,ka,la->ijkl',O,O,O,O)
lower = grain([0,0,1],[1,-1,0],[1,1,0])
upper = grain([-1,-1,3],[1,-1,0],[3,3,2])

def gauss(a,b,order):
    u,w = np.polynomial.legendre.leggauss(order)
    return (a+b)/2+(b-a)*u/2, (b-a)*w/2

def bulk(delta, C=layer, order=32, nang=80):
    """Homogeneous bilinear form, including interaction of two zones."""
    t=np.array(delta)*[1,1,2]
    L=norm(t)
    h=t/L if L else n
    a=unit(np.cross(h,I[np.argmin(abs(h))]))
    b=np.cross(h,a)
    u,w=gauss(0,min(1.,2/L) if L else 1.,order)
    v=2*pi*np.arange(nang)/nang
    om=u[:,None,None]*h+sqrt(1-u[:,None,None]**2)*(cos(v)[:,None]*a+sin(v)[:,None]*b)
    K=om*[1,1,2]
    A=einsum('ijkl,...j,...l->...ik',C,K,K)
    P=einsum('ijkl,akl->aij',C,E)
    g=einsum('aij,...j->...ia',P,K)
    q=einsum('aij,bij->ab',P,E)-np.swapaxes(g,-1,-2)@inv(A)@g
    return V*einsum('i,iab->ab',w*(1-1.5*L*u+.25*(L*u)**3),q.mean(axis=1))

def stroh(C,m):
    T=C[:,2,:,2]
    Rm=einsum('ikl,l->ik',C[:,2,:,:],m)
    Q=einsum('ijkl,j,l->ik',C,m,m)
    Ti=inv(T)
    M=np.block([[-1j*Ti@Rm,Ti],[Q-Rm.T@Ti@Rm,-1j*Rm.T@Ti]])
    return M,Ti,Rm

def graph(M,sign):
    """sign = +1 for decay toward plus infinity, -1 for minus infinity."""
    _,U,c=schur(M,output='complex',sort=lambda l: sign*l.real<0)
    assert c==3
    Z=U[3:,:3]@inv(U[:3,:3])
    B=M[:3,:3]+M[:3,3:]@Z
    assert norm(Z-Z.conj().T)<2.e-10 and min(eigvalsh(-sign*Z))>0
    assert norm(M@np.vstack((I,Z))-np.vstack((I,Z))@B)<2.e-10
    return Z,B

def setup(m,lo,hi,film=layer):
    M,Ti,Rm=stroh(film,m)
    Zp,Bp=graph(M,1)
    Zm,Bm=graph(M,-1)
    Zlo,_=graph(stroh(lo,m)[0],-1)
    Zhi,_=graph(stroh(hi,m)[0],1)
    P=Zm-Zp
    U=inv(P)
    D=block_diag(Zlo-Zm,Zp-Zhi)
    tau=einsum('ijkl,akl->ija',film,E)
    c1=Ti@tau[:,2,:]
    c2=1j*(einsum('ija,j->ia',tau,m)-Rm.T@c1)
    cp=U@(Zm@c1-c2)
    cm=c1-cp
    return Bp,Bm,U,D,cp,cm,M,c1,c2,Zlo,Zhi

def faces(k,m,z,stuff):
    """Two traces of the free solution. The reference film here is isotropic."""
    Bp,Bm,U,D,cp,cm=stuff[:6]
    w=k*sqrt(.75)
    f=3*spherical_jn(1,w)/w
    fp=-3*spherical_jn(2,w)/w
    def one(B,s,c):
        N=B+s*I
        assert norm(N@N)<1.e-10
        a=H/2-s*z
        g=(s*k*a*f+s*k/(4*sqrt(.75))*fp)
        return (s*V*exp(-k*a))[:,None,None]*(f[:,None,None]*c+g[:,None,None]*(N@c))
    return np.concatenate((one(Bm,-1,cm),one(Bp,1,cp)),axis=1)

def calc(sites,lo=lower,hi=upper,order=144,nang=96,kmax=36.):
    """6x6 update at each wavenumber, applied simultaneously to all sites."""
    k,w=gauss(0,kmax,order)
    pref=w*k**2/(2*pi*nang)
    N=len(sites)
    J=np.zeros((3*N,3*N))
    for theta in 2*pi*np.arange(nang)/nang:
        m=np.array([cos(theta),sin(theta),0])
        st=setup(m,lo,hi)
        Bp,Bm,U,D=st[:4]
        G=np.zeros((order,6,6),complex)
        G[:,:3,:3]=U
        G[:,3:,3:]=U
        t=k[:,None,None]*H
        G[:,3:,:3]=exp(-t)*(I+t*(Bp+I))@U
        G[:,:3,3:]=exp(-t)*(I-t*(Bm-I))@U
        assert np.max(abs(G-G.conj().transpose(0,2,1)))<1.e-10
        F=np.concatenate([faces(k,m,z,st)*exp(-1j*k*(a*m[0]+b*m[1]))[:,None,None]
                          for a,b,z in sites],axis=2)
        corr=F.conj().transpose(0,2,1)@D@solve(np.eye(6)+G@D,F)
        J+=einsum('k,kab->ab',pref,corr.real)
    assert norm(J-J.T)<5.e-9
    return J

def check_trace():
    """Independent low-k integration of the physical inhomogeneous Stroh ODE."""
    m=np.array([.6,.8,0])
    st=setup(m,lower,upper)
    Bp,Bm,U,D,cp,cm,M,c1,c2,Zlo,Zhi=st
    for k,z0 in [(0.25,0.), (1.25,.15), (3.,-.15)]:
        z,w=gauss(-.5,.5,72)
        a=sqrt(1-4*z*z)
        forcing=np.vstack((c1,c2))
        rhs=sum(wj*2*pi*aj*j1(k*aj)/k*expm(k*(H/2-z0-zj)*M)@forcing
                for zj,aj,wj in zip(z,a,w))
        A=expm(k*H*M)@np.vstack((I,Zlo))
        direct=solve(np.column_stack((-A,np.vstack((I,Zhi)))),rhs)
        G=np.block([[U,expm(-k*H*Bm)@U],[expm(k*H*Bp)@U,U]])
        corrected=solve(np.eye(6)+G@D,faces(np.array([k]),m,z0,st)[0])
        err=norm(direct-corrected)/norm(direct)
        print('direct two-boundary check k %.2f relative error %.2e'%(k,err))
        assert err<2.e-9

def rates(Es, Epair):
    """One-step renewal processes with midpoint barriers. Rates in Angstrom/s."""
    h=.10*V*(R*1.e-9)**3
    rho=1/(3*R*1.e-9)**2
    nu=1.e13
    def speed(T,tau,energy,group=1):
        # group=2 if a single cooperative hop consumes two potential sites
        return (1.e10*2*h*rho*nu*math.exp(-energy*eV/(kb*T))
                *math.sinh(tau*1.e6*group*h/(kb*T)))
    upperE=V*conv/2*(mu*.10**2+(8/3)*mu*.05**2)
    print('V nm^3 %.10f  h nm^3 %.10f  site density nm^-2 %.10f'%(V*R**3,h*1e27,rho*1e-18))
    print('unrelaxed energy eV %.10f'%upperE)
    print('T K, MPa, elementary Angstrom/s, cooperative Angstrom/s, benchmark fit where available')
    for T in [600,750,900]:
        for t in [50,100,130,170,200]:
            v=speed(T,t,Es)
            ref=27*math.sinh(t*.02) if T==750 else None
            print('%d %d %.7g %.7g %s'%(T,t,v,speed(T,t,Epair,2),'-' if ref is None else '%.7g'%ref))
    print('130 MPa ratio elementary/benchmark %.9g'%(speed(750,130,Es)/(27*math.sinh(2.6))))
    print('predicted slope in MPa^-1 %.10f'%(h*1.e6/(kb*750)))
    print('interval lower ratio for elementary law %.8g'%(speed(750,200,upperE)/(27*math.sinh(4))))
    print('interval lower ratio for pair law %.8g'%(speed(750,200,2*upperE,2)/(27*math.sinh(4))))
    # Loose directed constants for bounds in the text
    assert .00739<h*1.e6/(kb*750)<.0074
    assert upperE<.598
    assert speed(750,200,upperE)/(27*math.sinh(4))>1.e5
    assert speed(750,200,2*upperE,2)/(27*math.sinh(4))>100

def general_mode(k,m,sites,film,lo,hi,order=42,thickness=H):
    """Stable matrix exponentials plus axial Gauss quadrature for any SPD film.
    Returns the 3-by-3 blocks of the per-mode boundary correction (includes k).
    Lengths scaled by R and fixed reference axes x,y,z as in the paper.
    """
    Bp,Bm,U,D,cp,cm,M,c1,c2,Zlo,Zhi=setup(m,lo,hi,film)
    zz,w=gauss(-.5,.5,order)
    a=sqrt(1-4*zz*zz)
    weights=w*2*pi*a*j1(k*a)/k
    F=[]
    for x0,y0,z0 in sites:
        assert abs(z0)+.5<=thickness/2
        top=sum(f*expm(k*(thickness/2-z0-z)*Bp)@cp for f,z in zip(weights,zz))
        bot=-sum(f*expm(k*(-thickness/2-z0-z)*Bm)@cm for f,z in zip(weights,zz))
        F.append(np.vstack((bot,top))*exp(-1j*k*(x0*m[0]+y0*m[1])))
    F=np.column_stack(F)
    G=np.block([[U,expm(-k*thickness*Bm)@U],[expm(k*thickness*Bp)@U,U]])
    assert norm(G-G.conj().T)<1.e-10
    return k*F.conj().T@D@solve(np.eye(6)+G@D,F)

def general_check():
    # Deliberately anisotropic film, oblique direction, two depths.
    m=unit([.4,-.9,0])
    sites=[[0.,0.,.10],[2.,.6,-.12]]
    C=.75*upper
    for k in [.2,2.,6.,15.]:
        A=general_mode(k,m,sites,C,lower,upper,order=40)
        B=general_mode(k,m,sites,C,lower,upper,order=64)
        C0=general_mode(k,m,sites,C,C,C,order=40)
        assert norm(A-B)<1.e-10 and norm(A-A.conj().T)<1.e-10
        assert norm(C0)<1.e-10
        print('anisotropic film k %.2f norm %.7g refinement %.2e'%(k,norm(A),norm(A-B)))

def rational_bounds():
    """Exact inequalities behind the no-go result. No floating estimates used."""
    from fractions import Fraction as F
    def ex(t):
        assert t>=0 and t<40
        term=F(1)
        lo=term
        for i in range(1,41):
            term=term*t/i
            lo+=term
        hi=lo+term*t/41/(1-t/42)
        return lo,hi
    def sh_lower(s):
        l=ex(s)[0]
        return (l-1/l)/2
    # pi enclosed by Machin's identity and the alternating series.
    def at(q):
        lo=sum((-1)**j*F(1,q)**(2*j+1)/(2*j+1) for j in range(12))
        return lo,lo+F(1,q)**25/25
    pl=16*at(5)[0]-4*at(239)[1]
    pu=16*at(5)[1]-4*at(239)[0]
    assert F(314159,100000)<pl<pu<F(314160,100000)
    assert F(17321,10000)**2>3
    assert 8*pl/(9*F(17321,10000))-F(7,6)>F(445,1000)
    assert 15*(F(445,100000)+F(8,9)*F(5,100)**2)-F(1,4)*F(233,1000)>F(4,100)
    rad=F(715,1000)
    vl,vu=(2*q/3*rad**3 for q in [pl,pu])
    hmin=vl/10
    kT=F(1380649,10**29)*750
    slope=hmin*F(1,10**21)/kT
    pref=2*hmin*10**14/(3*rad)**2
    bound=vu/8*F(1,10**18)/kT
    assert bound<F(93,10) and pref>33*10**11
    assert 2*vu/10*F(1,10**21)/kT<F(1,50)
    assert slope*200>F(147,100)
    assert 27*ex(F(4))[1]/2<750
    for group,factor in [(1,10**5),(2,100)]:
        assert pref*sh_lower(200*slope*group)>750*factor*ex(group*bound)[1]
    # Exclusion with freely varying radii, in nm and Angstrom/second.
    hstar=kT*10**21/50
    assert hstar==F(20709735,10**8)
    assert hstar*F(10,8)*F(1,10**18)/kT==25
    for g in (13,14):
        # Cube (13) and cancel R_g^6 exactly. 14 is beyond this test.
        top=(2*10**14*hstar/(9*g))**3
        radius3max=15*hstar/(pl*g)
        radius3min=15*hstar/(pu*g)
        lo,hi=ex(F(25))
        if g==13:
            assert top>radius3max**2*(27*hi)**3
        else:
            assert top<radius3min**2*(27*lo)**3
    print('free radius exclusion through group size 13 PASS')
    print('exact activation and rate inequalities PASS')

def main():
    rational_bounds()
    general_check()
    np.set_printoptions(precision=9,suppress=True)
    check_trace()
    b0=bulk([0,0,0])
    beta=b0/(V*mu)
    print('homogeneous coefficients')
    print(beta)
    assert norm(beta-np.diag([.445599434875,.445599434875,8/9]))<1.e-9
    # Independent mixed-angle checks at coincident and separated centers
    assert norm(bulk([0,0,0],order=56,nang=144)-b0)<1.e-10
    pts=np.array([[0.,0.,0.],[3.,0.,0.],[0.,3.,0.],[0.,0.,.2],[0.,0.,-.2],[2.4,1.8,.1]])
    P=calc(pts,order=112,nang=80,kmax=30)
    A=calc(pts,order=176,nang=160,kmax=42)
    print('max change of interface entries in GPa R^3 %.3g'%np.max(abs(A-P)))
    assert np.max(abs(A-P))<5.e-6
    assert min(eigvalsh(A))>-1.e-9
    assert norm(calc(pts[:2],lo=layer,hi=layer,order=24,nang=12))<1.e-10
    print('center self matrix in GPa R^3')
    print(A[:3,:3]+b0)
    e=.1*y+.05*d
    u=.1*x+.05*d
    Eself=.5*conv*e@(A[:3,:3]+b0)@e
    for j,pos in enumerate(pts):
        sl=slice(3*j,3*j+3)
        L=A[sl,sl]+b0
        print('self',pos,'y+d %.9f  x+d %.9f eV'%(.5*conv*e@L@e,.5*conv*u@L@u))
        if j in (1,2,5):
            B=bulk(-pos)
            assert norm(B-bulk(-pos,order=64,nang=160))<1.e-8
            L=A[:3,sl]+B
            print('pair',pos,'yy %.9f yx %.9f eV'%(conv*e@L@e,conv*e@L@u))
            if j==1:
                Es2=2*Eself+conv*e@L@e
    rates(Eself,Es2)
    print('PASS')
if __name__=='__main__':
    main()
