"""Numerical search for a local cost certificate. No proof claims."""
import numpy as np
from scipy.optimize import minimize
a,b=1/3,5/81
K=1.36
rt=np.sqrt(K)
L=np.array([[1.,.6],[-.6,1.]])
J=np.array([[0.,-1.],[1.,0.]])
f=10/81
area=0
def tr(x):return np.swapaxes(x,-1,-2)
def matrices(s,d):
    r=np.zeros((*s.shape,5,5))
    r[...,:3,:3]=np.diag([1,2,1/6])
    for j in [-1,1]:
        phi=j*s-d
        sn,cs=np.sin(phi),np.cos(phi)
        base=np.array([[1,0,0,0,0],[0,1,j*.5,0,0]])
        m=np.array([0,0,j,1,-j])
        h=np.stack([-sn,cs],axis=-1)@base
        r+=base.T@base+h[...,None,:]*h[..., :,None]+h[...,None,:]*m[:,None]+m*h[..., :,None]+2/3*m*m[:,None]
    A=-np.linalg.inv(r[...,:3,:3])@r[...,:3,3:]
    D=(r[...,3:,3:]+r[...,3:,:3]@A)/2
    return A,D

def grid(ns=9,maxs=.27,maxd=.5,maxt=.68):
    s,d,t=np.meshgrid(np.linspace(-maxs,maxs,ns),np.linspace(0,maxd,(ns+1)//2),np.linspace(-maxt,maxt,ns))
    mask=(abs(s)+d<=.621)&(s*s+d*d>1e-9)
    return s[mask],d[mask],t[mask]

def prepare(s,d,t,c=.5,lam=2.664,degree=4):
    z=np.stack([s,d],axis=1)
    A,D=matrices(s,d)
    si=np.sin(t);co=np.cos(t)
    D0=np.diag([.28583,.05293])*rt
    # k=(D^2-c*D0^2)/K. v linear term is 2H.v
    k=(D@D-c*D0@D0)/K
    Q=np.linalg.inv(k)
    H=np.einsum('ji,jk,nk->ni',np.eye(2),L.T,z)
    H=(np.einsum('nij,nj->ni',D,H)-z@np.diag([a,b]))/K+c*z@J@D0/rt
    s,d=np.tan((s+d)/2)+np.tan((s-d)/2),np.tan((s+d)/2)-np.tan((s-d)/2)
    u=1+(s*s+d*d)/4
    v=s*d/2
    def grad(f,g):return np.stack([u*f+v*g,u*g+v*f],axis=1)
    # d phi0 = 2 z.D0 dz/K + q d(sd cos(theta)) + lam/3 d(s sin(theta))
    q=-4*lam/9+lam*f*a/(a+b)
    H+=.5*area*a/(a+b)*grad(d,s)
    H[:,1]-=.5*area*z[:,0]
    H+=.5*(lam*(A[:,0,:]*co[:,None]-A[:,1,:]*si[:,None])
           -q*grad(d*co,s*co)
           +A[:,2,:]*(q*s*d*si-lam*s*co/3)[:,None]
           -lam/3*grad(si,0*si))
    # Basis monomials s^i d^j theta^l, total degree 4 or 6
    B=[];names=[]
    for n in range(4,degree+1,2):
        for l in range(0,n):
            if l>2:continue
            for i in range(0,n-l+1):
                j=n-l-i
                row=np.zeros_like(H)
                tl=(1.,si,2-2*co)[l]
                tlp=(0.,co,2*si)[l]
                row+=grad(i*s**max(0,i-1)*d**j*tl,j*s**i*d**max(0,j-1)*tl)
                if l:row+=A[:,2,:]*(s**i*d**j*tlp)[:,None]
                if i+j<2:continue
                B.append(-.5*row)
                names.append((i,j,l))
    return H,Q,np.stack(B,axis=1),names

def trial(g,c=.5,lam=2.664,degree=4):
    s,d,t=g;H,Q,B,names=prepare(s,d,t,c,lam,degree)
    z=s*s+d*d
    f0=(1-c)*z-np.einsum('ni,nij,nj->n',H,Q,H)
    h= np.einsum('nij,nj->ni',Q,H)
    A=-2*np.einsum('njk,nk->nj',B,h)
    F=np.einsum('nik,nkl,njl->nij',B,Q,B)
    return f0,A,F,names

def optimize(g,c,lam=2.664,degree=4):
    s,d,t=g
    f0,A,F,names=trial(g,c,lam,degree)
    # Favor weighted quartic residual.
    P=(5.4*s*s+d*d)**2+.015*(s*s+d*d)*t*t
    w=P+.10*(s*s+d*d)*t*t
    def fun(z):return (f0+A@z[:-1]-np.einsum('i,nij,j->n',z[:-1],F,z[:-1])-z[-1]*P)/w
    def jac(z):return np.column_stack((A-2*np.einsum('nij,j->ni',F,z[:-1]),-P))/w[:,None]
    v=np.zeros(len(names)+1)
    active=np.arange(len(s))[::max(1,len(s)//200)]
    for i in range(12):
        sol=minimize(lambda x:-x[-1],v,jac=lambda x:-np.eye(len(v))[-1],method='SLSQP',
                     constraints={'type':'ineq','fun':lambda x:fun(x)[active],'jac':lambda x:jac(x)[active]},
                     options={'ftol':1e-10,'maxiter':150})
        v=sol.x
        worst=np.argsort(fun(v))[:8]
        if fun(v)[worst[0]]>=-1e-6:break
        active=np.union1d(active,worst)
    print('c,lam',c,lam,'gamma',v[-1],'feasible',sol.success,'worst',fun(v).min(),
          'at',np.array([s,d,t])[:,worst[0]],flush=True)
    print(list(zip(names,np.round(v[:-1],7))),flush=True)

if __name__=='__main__':
    for lam,area in [(4,.17),(5,.295),(0,-.308),(2.663,0)]:
        print('area',area,flush=True)
        g0=grid(13,.31,.55,.70)
        g1=grid(9,.002,.002,.70)
        optimize(tuple(np.concatenate([x,y]) for x,y in zip(g0,g1)),0 if area else .72,lam=lam)

