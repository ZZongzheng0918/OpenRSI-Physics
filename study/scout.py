"""Additional off-grid checks. Uses the upstream elastic solution, new sampling and local refinement."""
import numpy as np
from scipy.stats import qmc
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'reference'))
import check as ck

def probes(mu, modes, seed, power=12, target=0., count=80, loops=9):
    # Sobol samples in three regions with nonuniform surface and edge coverage.
    p=qmc.Sobol(2,scramble=True,seed=seed).random_base2(power)
    y,z=p.T.copy()
    n=len(y)
    i=n//2; j=3*n//4
    y[:i]*=1.26
    z[:i]=.54*z[:i]**2
    y[i:j]*=1.60; z[i:j]*=.96
    y[j:]*=4.; z[j:]*=3.8
    y=np.r_[y,np.zeros(n//8),np.linspace(0,1.5,n//8),np.linspace(0,1,n//8),0]
    z=np.r_[z,np.linspace(0,3.,n//8),np.zeros(n//8),np.full(n//8,.0003),0]
    e=ck.stress_to_dev5(ck.eval_residual_stress6(y,z,modes))
    def n2(x):return np.einsum('...k,...k->...',x,x)
    best=n2(e); bx=np.full(len(y),np.inf)
    # Retain both signs of the near-rim abscissa as well as the far-field branch.
    rim=np.sqrt(np.maximum(1-y*y,0))
    xbase=np.r_[np.linspace(-3.4,-1.1,14),np.linspace(-1.07,1.07,111),np.linspace(1.1,3.4,14)]
    for x in [*xbase,rim,-rim,.998*rim,-.998*rim,.985*rim,-.985*rim,1.001*rim,-1.001*rim]:
        f=n2(e+ck.stress_to_dev5(ck.hertz_total(x,y,z,mu)))
        improve=f>best
        if np.isscalar(x):bx[improve]=x
        else:bx[improve]=x[improve]
        best[improve]=f[improve]
    pts=np.array([bx,y,z]).T
    keep=[]
    for idx in np.argsort(-best):
        if target and best[idx]<1/(target+.018)**2 and len(keep)>=16:break
        if not keep or np.min(n2(pts[keep,1:]-pts[idx,1:]))>.032**2:
            keep.append(idx)
        if len(keep)>=count:break
    pts=pts[keep]; best=best[keep]; m=len(keep)
    def calc(a):
        x,y,z=a.T
        r=ck.stress_to_dev5(ck.eval_residual_stress6(y,z,modes))
        f=np.isfinite(x)
        r[f]+=ck.stress_to_dev5(ck.hertz_total(x[f],y[f],z[f],mu))
        return n2(r)
    rng=np.random.default_rng(seed)
    for k in range(loops):
        step=np.array([.023,.023,.014])*(.69**k)*np.maximum(1.,np.linalg.norm(pts[:,1:],axis=1)[:,None])
        directions=np.r_[np.eye(3),-np.eye(3),rng.normal(size=(12,3))]
        a=pts[None,:,:]+step[None,:,:]*directions[:,None,:]
        a[:,:,1:]=abs(a[:,:,1:])
        a=np.concatenate([a,a[:3].copy(),a[3:6].copy(),a[6:9].copy()])
        a[-9:-6,:,2]=0
        a[-6:,:,0]=np.sign(pts[:,0])*np.sqrt(np.maximum(0,1-a[-6:,:,1]**2))
        a[-3:,:,2]=0
        a[:,~np.isfinite(pts[:,0]),0]=np.inf
        v=calc(a.reshape(-1,3)).reshape(-1,m)
        w=np.argmax(v,axis=0)
        trial=v[w,np.arange(m)]
        mask=trial>best
        pts[mask]=a[w,np.arange(m)][mask];best[mask]=trial[mask]
    order=np.argsort(-best)
    return pts[order],1/np.sqrt(best[order])

if __name__=='__main__':
    s,digest=ck.load_submission(sys.argv[1]);mu=ck.INSTANCES[s['instance']]['mu']
    x,l=probes(mu,s['modes'],seed=160713,power=15,count=150,loops=22)
    print(json.dumps(dict(sha256=digest,observed_lambda=l[0],point=x[0].tolist(),ten_smallest=l[:10].tolist())))
