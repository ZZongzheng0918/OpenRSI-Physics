"""Compare to independent SciPy basis evaluation and the original Cartesian stress engine."""
from pathlib import Path
import subprocess,os,json,sys
import numpy as np
from fractions import Fraction
from scipy.interpolate import BSpline
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'reference'))
import check
def audit(code):
    W=json.loads((p/f'b0{code}.json').read_text())
    T=[np.array([float(Fraction(x)) for x in W[k]]) for k in ['y','z']]
    ny,nz=map(len,T)
    v=np.array(W['v'])/1e12
    U=np.zeros((ny+1,nz+1));V=np.zeros_like(U)
    U[:-1,:-1]=v[:ny*nz].reshape(ny,nz)
    V[1:-2,:-2]=v[ny*nz:].reshape(ny-2,nz-1)
    def test(y,z):
        def basis(x,t):return BSpline(np.r_[0.,0.,t,t[-1],t[-1]],np.eye(len(t)+1),2)(x)
        a,b=[BSpline(np.r_[0.,0.,t,t[-1],t[-1]],np.eye(len(t)+1),2) for t in T]
        def val(f,i,j):return np.einsum('ij,ij->i',a(y,i)@f,b(z,j))
        r=-val(V,1,1)
        return np.stack([r,np.sqrt(3)*r,val(U,1,0),val(U,0,1),val(V,0,2)-val(V,2,0)],axis=1)
    r=subprocess.run([str(p/('audit.exe' if os.name=='nt' else 'audit')),f'upper0{code}.txt',str(code)],cwd=p,capture_output=True,text=True,check=True)
    q=[np.fromstring(line,sep=' ') for line in r.stdout.splitlines()]
    A=np.stack([a[:13] for a in q]);i,_,_,y,z,c,err,n=A[:,:8].T
    i=i.astype(int);n=n.astype(int)
    E=np.concatenate([a[13:].reshape(-1,8) for a in q])
    loc=np.repeat(np.arange(len(n)),n);x,s,w=E[:,:3].T
    def stress(y,z):
        xp=np.where(s<0,x,np.sign(x)*np.sqrt(np.maximum(0,s-y[loc]**2)))
        e=check.stress_to_dev5(check.hertz_total(xp,y[loc],z[loc],code/100.))
        e[x>8]=0
        return e
    d=test(y,z)
    delta=abs(A[:,8:13]-d).max()
    ep=abs(stress(y,z)-E[:,3:]).max()
    dy=np.diff(T[0])[i//(nz-1)]/256;dz=np.diff(T[1])[i%(nz-1)]/256
    Q=np.bincount(loc,weights=w)
    def work(a,b):
        e=stress(a,b)
        u=test(a,b)
        np.add.at(u,loc,w[:,None]*e)
        return .5*(np.bincount(loc,weights=w*np.sum(e*e,axis=1))-np.sum(u*u,axis=1)/Q-Q/(4.31730 if code==20 else 4.18070)**2)
    f=sum(work(y+a*dy/np.sqrt(3),z+b*dz/np.sqrt(3)) for a in (-1,1) for b in (-1,1))/4
    excess=np.max(np.abs(f-c)-err)
    print(code,'boxes',len(n),'atoms',len(E),'velocity derivative delta',delta,'elastic delta',ep,'mean excess',excess)
    if not (len(n)>2000 and delta<1.e-9 and ep<1.e-10 and excess<1.e-10):raise ArithmeticError('failed audit')
audit(20)
audit(22)
