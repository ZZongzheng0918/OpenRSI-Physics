"""Compactly supported equilibrium fields. Numerical search only."""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.interpolate import BSpline
import time,sys,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'reference'))
import check as ck
def bc(T,d,i,k):
    # y even for rxx and phi, odd for psi; z value/derivative constraints
    n=len(T)+d-1
    L=np.eye(n)
    L=L[:,:n-(1,3,2)[k]]
    if i==0 and k!=2:L[:,1]+=L[:,0];L=L[:,1:]
    elif i==0:L=L[:,1:]
    else:L=L[:,(0,2,1)[k]:]
    return L
def knots(n=1):
    y=np.r_[np.arange(0,1.06251,.0625/n),1.1875,1.375,1.75,2.5,4.,6.]
    z=np.r_[0,1/256,1/128,1/64,1/32,np.arange(.0625,.43751,.03125/n),.5,.625,.8125,1.125,1.625,2.5,4.]
    return y,z
def make(a,T,d,i,k):
    L=bc(T,d,i,k)
    B=BSpline(np.r_[[T[0]]*d,T,[T[-1]]*d],L,d,extrapolate=False)
    return [sp.csr_matrix(np.nan_to_num(B(a,nu=j))) for j in range(3)]
def sample(T,r):
    return np.r_[(T[:-1,None]+np.diff(T)[:,None]*np.arange(r)[None,:]/r).ravel(),T[-1]]
def design(y,z,T,d,cart=True):
    def prod(a,b):
        if cart:return sp.kron(a,b,format='csr')
        return sp.hstack([b.multiply(a[:,i].toarray()) for i in range(a.shape[1])],format='csr')
    sub=[]
    for k in range(3):
        f=make(y,T[0],d,0,k);g=make(z,T[1],d,1,k)
        u=prod(f[0],g[0]);Z=sp.csr_matrix(u.shape)
        if k==0:sub.append([.5*u,-u/(2*np.sqrt(3)),Z,Z,Z])
        if k==1:
            a=prod(f[0],g[2]);b=prod(f[2],g[0])
            sub.append([-.5*a,(2*b-a)/(2*np.sqrt(3)),Z,Z,-prod(f[1],g[1])])
        if k==2:sub.append([Z,Z,prod(f[0],g[1]),-prod(f[1],g[0]),Z])
    return [sp.hstack(x,format='csr') for x in zip(*sub)]
def positions(y,z,mu,r=1):
    rim=np.sqrt(np.maximum(0,1-y*y))
    arr=np.r_[np.linspace(-3,-1.07,7),np.linspace(-1.06,1.06,106*r+1),np.linspace(1.07,3,7)]
    ext=np.array([rim,-rim,.998*rim,-.998*rim,.985*rim,-.985*rim,1.002*rim,-1.002*rim])
    x=np.vstack([np.tile(arr[:,None],len(y)),ext])
    D=ck.stress_to_dev5(ck.hertz_total(x,y[None,:],z[None,:],mu=mu))
    return np.vstack([D,np.zeros((1,len(y),5))]),np.vstack([x,np.full_like(rim,np.inf)])
def n2(a):return np.einsum('...i,...i->...',a,a)
def solve(code,N,d,s,goal):
    tic=time.monotonic()
    mu=int(code)/100
    T=knots(N)
    y,z=[sample(t,s) for t in T]
    M=design(y,z,T,d)
    y,z=(a.ravel() for a in np.meshgrid(y,z,indexing='ij'))
    D,X=positions(y,z,mu)
    print(code,N,d,s,goal,D.shape,M[0].shape,flush=True)
    scl=1/np.sqrt(sum([np.asarray(a.power(2).sum(axis=0)).ravel() for a in M]))
    B=[(m @ sp.diags(scl)).tocsr() for m in M]
    k=B[0].shape[1]
    I=sp.eye(k,format='csr')
    Q=sum(m.T@m for m in B)+1.e-9*I
    def res(x):return np.stack([m@x for m in B],axis=1)
    def merit(x,reg,nu,grad=False):
        R=res(x)
        w=D+R
        v=n2(w)-limit
        a,b=np.nonzero(v>0)
        e=v[a,b]
        f=.5*(e@e+reg*(x@(Q@x)))
        if not grad:return f
        vals=w[a,b]
        inds,inv=np.unique(b,return_inverse=True)
        weights=np.bincount(inv,weights=e)
        ss=2*np.sqrt(.5*weights)
        J=sum(B[j][b].multiply((2*vals[:,j])[:,None]) for j in range(5)).tocsr()
        g=J.T@e+reg*(Q@x)
        H=J.T@J+(reg+nu)*Q
        for j in range(5):
            A=B[j][inds].multiply(ss[:,None]).tocsr()
            H+=A.T@A
        m=np.unravel_index(v.argmax(),v.shape)
        return f,g,H.tocsc(),len(e),v[m],(X[m],y[m[1]],z[m[1]])
    x=np.zeros(k)
    for step in range(85):
        target=min(goal,4.12+.035*max(0,step-5))
        limit=target**-2
        reg=10**(-min(12,4+step//3))
        nu=max(1e-10,reg*.5)
        f,g,H,m,v,at=merit(x,reg,nu,True)
        if step%2==0:print(step,target,'%.8f'%(1/np.sqrt(v+limit)),m,'%.4g'%f,np.round(at,5),'%.1f'%(time.monotonic()-tic),flush=True)
        if step>18 and (v<3.e-7 or np.linalg.norm(g)<1e-10):break
        p=spsolve(H,-g,permc_spec='MMD_AT_PLUS_A')
        a=1.
        for _ in range(18):
            if merit(x+a*p,reg,nu)<f+1e-4*a*(p@g):break
            a*=.5
        x+=a*p
        if step in (22,36,55,83):np.savez(root/f'spline/test{code}_{N}_{d}.npz',x=x*scl,T0=T[0],T1=T[1],d=d)
    print('training bound',1/np.sqrt(limit+v),flush=True)
    np.savez(root/f'spline/test{code}_{N}_{d}.npz',x=x*scl,T0=T[0],T1=T[1],d=d)
if __name__=='__main__':solve(sys.argv[1],*map(int,sys.argv[2:5]),float(sys.argv[5]))
