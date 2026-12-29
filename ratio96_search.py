"""Exploratory numerical calibration. The final proof uses exact arithmetic."""
import numpy as np
from scipy.optimize import minimize
from pure_explore import matrices
from itertools import product

def grid(ns=10):
    s,d,t,r=np.meshgrid(np.linspace(-.105,.105,ns+1),np.linspace(0,.24,ns+1),np.linspace(-.136,.136,6),[-.055,.055])
    select=(s*s+(d/2.324)**2<=.113**2)&(s*s+d*d>1e-12)
    return [w[select] for w in (s,d,t,r)]

def arrays(dat,sig,C):
    s,d,t,r=dat
    lam=2.45 if sig>0 else 3
    L=np.array([[1.,-.6],[.6,1.]])
    J=np.array([[0.,-1.],[1.,0.]])
    k=1.36
    a0,b0=1/3,5/81
    A,D=matrices(s,d)
    h=1e-6
    As,Ds=matrices(s+h,d)
    Ad,Dd=matrices(s,d+h)
    aS,dS=matrices(s-h,d)
    aD,dD=matrices(s,d-h)
    F=((As-aS)[:,:,1]-(Ad-aD)[:,:,0])/(2*h)
    F[:,:2]+=(A[:,2,:1]*A[:,:2,1]-A[:,2,1:]*A[:,:2,0])@J.T
    B=((Ds-dS)*s[:,None,None]+(Dd-dD)*d[:,None,None])/(2*h)
    u=np.tan((s+d)/2)+np.tan((s-d)/2)
    v=np.tan((s+d)/2)-np.tan((s-d)/2)
    z=np.stack([s,d],axis=1)
    theta=t+2*np.arctan(7*v/27)
    y=r-u/3
    si=np.sin(theta);co=np.cos(theta)
    f=F[:,0]*co-F[:,1]*si+y*F[:,2]
    K=sig+C
    ell=C*2.6935
    Q=(K*D@D+sig*(D@B+B@D)/2)/k
    H=(np.einsum("nij,nj->ni",K*(D@L-np.diag([a0,b0]))+sig/2*B@L,z))/k
    H+=sig*lam/4*f[:,None]*(z@J.T)+ell/2*(A[:,0,:]*co[:,None]-A[:,1,:]*si[:,None])
    def grad(i,j):
        du=i*u**max(i-1,0)*v**j
        dv=j*u**i*v**max(j-1,0)
        return np.stack([(1+(u*u+v*v)/4)*du+u*v/2*dv,(1+(u*u+v*v)/4)*dv+u*v/2*du],axis=1)
    def field(i,j,l):
        val=[np.ones_like(s),si,2-2*co][l]
        deriv=[np.zeros_like(s),co,2*si][l]
        return -.5*(grad(i,j)*val[:,None]+A[:,2,:]*(deriv*u**i*v**j)[:,None])
    c1=(-4/9+10/81*27/32)*ell
    c2=(10/81)*(27/32-.5)*sig*lam
    H+=(c1+c2)*field(1,1,0)-c1/2*field(1,1,2)+ell/3*field(1,0,1)
    names=[(i,4-i-l,l) for l in range(3) for i in range(5-l)]
    T=np.stack([field(*x) for x in names],axis=1)
    return Q,H,T,K*(s*s+d*d),names

def solve(dat,sig,C):
    Q,H,T,g,names=arrays(dat,sig,C)
    Q=np.linalg.inv(Q)
    f0=1-np.einsum('ni,nij,nj->n',H,Q,H)/g
    h=np.einsum('nij,nj->ni',Q,H)
    A=-2*np.einsum('njk,nk->nj',T,h)/g[:,None]
    F=np.einsum('nik,nkl,njl->nij',T,Q,T)/g[:,None,None]
    def fun(z):return f0+A@z[:-1]-np.einsum('i,nij,j->n',z[:-1],F,z[:-1])-z[-1]
    def jac(z):return np.column_stack((A-2*np.einsum('nij,j->ni',F,z[:-1]),-np.ones(len(g))))
    v=np.zeros(len(names)+1)
    active=np.arange(len(g))[::max(1,len(g)//100)]
    for i in range(15):
        sol=minimize(lambda x:-x[-1],v,jac=lambda x:-np.eye(len(v))[-1],method='SLSQP',
                     constraints={'type':'ineq','fun':lambda x:fun(x)[active],'jac':lambda x:jac(x)[active]},
                     options={'ftol':1e-10,'maxiter':150})
        v=sol.x
        worst=np.argsort(fun(v))[:8]
        if fun(v)[worst[0]]>=-1e-6:break
        active=np.union1d(active,worst)
    print("sig C",sig,C,'margin',v[-1],fun(v).min(),'at',np.array(dat)[:,worst[0]],'coef',list(np.round(v[:-1],6)),flush=True)
if __name__=="__main__":
    dat=grid(12)
    for sig,C in [(1,0),(-1,3),(-1,2),(-1,5),(1,1)]:
        solve(dat,sig,C)
