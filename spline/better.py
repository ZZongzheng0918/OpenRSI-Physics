"""Explore all three rows of the weak equilibrium identity by a discrete KKT solve."""
from pathlib import Path
import numpy as np,sys,time,json
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.interpolate import BSpline
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'reference'))
import check as ck
sys.path.insert(0,str(root/'spline'))
from search import positions,n2
def mat(T,pt,k,z=False):
    d=2
    n=len(T)+d-1
    L=np.eye(n)[:,(1 if k and not z else 0):n-1-k]
    b=BSpline(np.r_[[T[0]]*d,T,[T[-1]]*d],L,d,extrapolate=False)
    return [sp.csr_matrix(b(pt,nu=j)) for j in range(3)]
def grad(T,y,z):
    blocks=[]
    for k in [0,1]:
        f=mat(T[0],y,k);g=mat(T[1],z,k,True)
        def P(i,j):return sp.kron(f[i],g[j],format='csr')
        Z=sp.csr_matrix(P(1,0).shape)
        blocks.append([Z,Z,P(1,0),P(0,1),Z] if not k else [-P(1,1),-np.sqrt(3)*P(1,1),Z,Z,P(0,2)-P(2,0)])
    return [sp.hstack(v,format='csr') for v in zip(*blocks)]
def pts(t,s):
    x,w=np.polynomial.legendre.leggauss(s)
    return ((t[:-1,None]+np.diff(t)[:,None]*(x+1)*.5).ravel(),(np.diff(t)[:,None]*w*.5).ravel())
def Hprod(A,x):return np.stack([a@x for a in A],axis=1)
def At(A,x):return sum(a.T@x[:,j] for j,a in enumerate(A))
def solve(code,N,s,goal):
    start=time.perf_counter()
    mu=int(code)/100.
    T=[np.linspace(0,1.,N+1),np.r_[0.,1/256,1/128,1/64,np.linspace(1/32,.53125,N//2+1)]]
    y,dy=pts(T[0],s);z,dz=pts(T[1],s)
    A=grad(T,y,z)
    y,z=(a.ravel() for a in np.meshgrid(y,z,indexing='ij'))
    w=np.outer(dy,dz).ravel()
    w/=w.mean()
    D,X=positions(y,z,mu,r=2)
    print(code,N,s,goal,D.shape,A[0].shape,flush=True)
    scale=1/np.sqrt(sum(a.power(2).T@w for a in A))
    A=[(a @ sp.diags(scale)).tocsr() for a in A]
    Z=sp.eye(5).toarray()
    # Banded form row by row
    B=sp.vstack(A,format='csr')[np.arange(5*len(y)).reshape(5,-1).T.ravel()]
    def proj(H,g,err):
        inv=np.linalg.inv(H)
        ig=np.einsum('nij,nj->ni',inv,g)
        C=sp.bsr_matrix((w[:,None,None]*inv,np.arange(len(y)),np.arange(len(y)+1)),shape=(len(y)*5,len(y)*5))
        K=B.T@(C@B)
        v=spsolve(K.tocsc(),err-At(A,w[:,None]*ig),permc_spec='MMD_AT_PLUS_A')
        r=-np.einsum('nij,nj->ni',inv,g+Hprod(A,v))
        return r,v
    limit=goal**-2
    def eval0(r,reg=0,full=False):
        q=D+r
        excess=n2(q)-limit
        i,j=np.nonzero(excess>0)
        e=excess[i,j]
        f=.5*(np.sum(w[j]*e**2)+reg*np.sum(n2(r)*w))
        if not full:return f
        gj=2*e[:,None]*q[i,j]
        g=reg*r
        np.add.at(g,j,gj)
        H=(reg+2*np.bincount(j,weights=e,minlength=len(r)))[:,None,None]*Z
        np.add.at(H,j,4*q[i,j,:,None]*q[i,j,None,:])
        return f,g,H,i,j,gj
    # balanced start by projecting sampled feasible control
    modes=json.loads((root/f'submission/mu{code}.json').read_text())['modes']
    p=ck.stress_to_dev5(ck.eval_residual_stress6(y,z,modes))
    r,_=proj(np.tile(Z,(len(y),1,1)),-p,np.zeros(B.shape[1]))
    for it in range(110):
        reg=10.**(-min(12,5+it//6))
        f,g,H,i,j,gj=eval0(r,reg,True)
        err=At(A,w[:,None]*r)
        step,v=proj(H,g,err)
        t=1.
        df=np.sum(step*g*w[:,None])
        if it%3==0:
            force=Hprod(A,v)
            bal=force+g-reg*r
            F=np.sum(w[j]*np.einsum('ij,ij->i',gj,D[i,j]))
            G=np.sum(w[j]*np.sqrt(n2(gj)))+np.sum(w*np.sqrt(n2(bal)))
            print(it,len(i),'f=%.6g df=%.4g err=%.4g ub=%.8f'%(f,df,np.linalg.norm(err),G/max(F,1e-30)),'%.1f'%(time.perf_counter()-start),flush=True)
        if it>45 and -df<1e-16:break
        for _ in range(24):
            if eval0(r+t*step,reg)<f+1.e-4*t*df:break
            t*=.5
        r+=t*step
        if it%10==0:np.savez(root/f'spline/w{code}_{N}.npz',r=r,v=v*scale,T0=T[0],T1=T[1],goal=goal,s=s)
    np.savez(root/f'spline/dual{code}_{N}.npz',r=r,v=v*scale,T0=T[0],T1=T[1],goal=goal,s=s)
if __name__=='__main__':
    import json
    solve(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
