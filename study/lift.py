"""H3D-SD search. Target feasibility via a squared hinge loss and damped Newton steps.
Start at Lehn's pinned 243-mode solution. Never change the scoring program.
Run from PC-90024 with the Python environment described in log.md.
"""
from pathlib import Path
import sys, json, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'reference'))
import check as ck
sys.path.insert(0,str(ROOT/'study'))
from scout import probes

def basis(y,z,modes):
    return np.stack([ck.stress_to_dev5(ck.eval_residual_stress6(y,z,[dict(m,coeff=1.0)]))
                     for m in modes],axis=-1)
def grid(mu):
    # Extra points are concentrated near the rim, surface, and first few tenths of depth.
    yy=np.unique(np.r_[np.arange(0,1.201,.025),1.35,1.55,1.85,2.3,3.,4.2,6.,9.])
    zz=np.unique(np.r_[0,.002,.005,.009,.012,.018,.025,.032,.04,.05,.06,.07,.08,.09,
                      np.arange(.10,.501,.015),np.arange(.53,.91,.05),1,1.2,1.6,2.2,3.2,5,8])
    x=np.r_[np.linspace(-3,-1.06,9),np.linspace(-1.04,1.04,105),np.linspace(1.06,3,9)]
    y,z=(a.ravel() for a in np.meshgrid(yy,zz,indexing="ij"))
    yy2=np.r_[np.arange(0,1.26,.09),np.arange(1.3,3.41,.115),3.7,4.1,4.6,5.2,6.,7.,8.]
    zz2=np.r_[0.,.018,.055,.11,.18,.30,.48,.68,.86,np.arange(.96,3.21,.11),3.4,3.7,4.1,4.5,5.,6.,7.,8.]
    u,v=np.meshgrid(yy2,zz2)
    y,z=np.r_[y,u.ravel()],np.r_[z,v.ravel()]
    rim=np.sqrt(np.maximum(1-y*y,0))
    xx=np.vstack([np.broadcast_to(x[:,None],(len(x),len(y))),rim,-rim, .995*rim, -.995*rim])
    d=ck.stress_to_dev5(ck.hertz_total(xx,y[None,:],z[None,:],mu=mu))
    return y,z,np.vstack([d,np.zeros((1,len(y),5))]),np.vstack([xx,np.full_like(rim,np.inf)])

def solve(code,goal,steps=60,ext=False):
    t0=time.time()
    inst=f'H3D-SD-mu{code}'
    mu=ck.INSTANCES[inst]['mu']
    ref=json.loads((ROOT/f'study/control{code}.json').read_text())
    modes=ref['modes']
    for j in range(10):
        for b in [4.,11.,27.,61.]:
            for kind in ['rxx','phi','psi']:
                modes.append(dict(kind=kind,p=0,q=1,y0=round(.06+.12*j,3),z0=0.,alpha=48.,beta1=b,beta2=0.,coeff=0.))
    y,z,D,X=grid(mu)
    B=basis(y,z,modes)
    scales=np.maximum(1.e-9,np.sqrt((B**2).sum(axis=1).max(axis=0)))
    B/=scales
    c0=np.array([m['coeff'] for m in modes])*scales
    c=c0.copy()
    k=len(c)
    print(inst,'goal',goal,'sizes',B.shape,D.shape,flush=True)
    mat=B.reshape(-1,k)
    # Tikhonov penalty on the difference in sampled stresses, plus a coefficient penalty.
    T0=mat.T@mat/len(y)+1.e-6*np.eye(k)+1.e-3*np.diag((1.e-3/scales)**2)
    from scipy.special import expit
    goal2=goal**(-2)
    buffer=goal2*(.045*expit((y-1.20)/.04)+.05*expit((z-.92)/.07))
    ae=np.empty((0,5,k))
    de=np.empty((0,5))
    be=np.empty(0)
    def norm2(a):return np.einsum('...i,...i->...',a,a)
    def merit(c,reg,grad=False):
        r=(mat@c).reshape(-1,5)
        w=D+r
        val=norm2(w)-goal2+buffer
        i,j=np.nonzero(val>0)
        extra=de+(ae.reshape(-1,k)@c).reshape(-1,5)
        penalty=norm2(extra)-goal2+be
        bad=penalty>0
        violation=np.r_[val[i,j],penalty[bad]]
        delta=c-c0
        loss=.5*(violation@violation+reg*(delta@T0@delta))
        if not grad:return loss
        a=np.concatenate([w[i,j],extra[bad]])
        bb=np.concatenate([B[j],ae[bad]])
        dc=2*np.einsum('ij,ijk->ik',a,bb)
        g=violation@dc+reg*(T0@delta)
        h=dc.T@dc+reg*T0
        nonzero,indices=np.unique(j,return_inverse=True)
        weight=np.bincount(indices,weights=violation[:len(i)])
        A=(np.sqrt(2*weight)[:,None,None]*B[nonzero]).reshape(-1,k)
        h+=A.T@A
        if bad.any():
            ad=(np.sqrt(2*penalty[bad])[:,None,None]*ae[bad]).reshape(-1,k)
            h+=ad.T@ad
        return loss,g,h,len(violation),1/np.sqrt(max(val.max(),penalty.max(initial=-1))+goal2)
    final=goal
    init=4.3 if code=='020' else 4.16
    for rnd in range(13):
        goal=min(final,init+.0035*(1+rnd))
        goal2=goal**(-2)
        print("round goal",goal,flush=True)
        for step in range(26):
            reg=(2.e-6 if step<4 else (2.e-8 if step<10 else 4.e-10)) if rnd<2 else 2.e-10
            v,g,h,n,lam=merit(c,reg,True)
            if step%5==0: print(step,n,round(lam,7),'loss',v,round(time.time()-t0,2),flush=True)
            if lam>goal-.000045 or step>=14 and np.linalg.norm(g)<2e-10:break
            h.flat[::k+1]+=max(np.diag(h).max()*1.e-14,5.e-14)
            d=cho_solve(cho_factor(h),-g)
            # Backtracking protects inactive constraints.
            alpha=1.
            for _ in range(20):
                if merit(c+alpha*d,reg)<v+1.e-4*alpha*(d@g):break
                alpha*=.5
            c+=alpha*d
    
        trial=[dict(m,coeff=float(b)) for m,b in zip(modes,c/scales)]
        points,ls=probes(mu,trial,seed=807+rnd, power=13,count=130,loops=14,target=goal)
        print('round',rnd,'worst',ls[0],points[0],'time',time.time()-t0,flush=True)
        if not np.isfinite(ls[0]):raise ArithmeticError("nonfinite")
        sample=dict(ref,comment='Residual refinement in 495 modes from a 375-mode finite-sample control.',modes=trial)
        (ROOT/'study'/f'raise{code}_{final:.4f}_{rnd}.json').write_text(json.dumps(sample,indent=2)+'\n')
        if (goal==final and ls[0]>=goal-.00011) or rnd==12:break
        xe,ye,ze=points.T
        f=np.isfinite(xe)
        add=np.zeros((len(xe),5))
        add[f]=ck.stress_to_dev5(ck.hertz_total(xe[f],ye[f],ze[f],mu))
        ae=np.concatenate([ae,basis(ye,ze,modes)/scales])
        de=np.concatenate([de,add])
        be=np.r_[be,goal2*(.045*expit((ye-1.20)/.04)+.05*expit((ze-.92)/.07))]
    print('training',lam,'max_scaled_delta',abs(c-c0).max(),flush=True)
    sub=dict(ref,comment='Damped Newton refinement of Walter Lehn reference using a convex target feasibility loss.',
             modes=[dict(m,coeff=float(b)) for m,b in zip(modes,c/scales)])
    p=ROOT/'study'/f'lift{code}_{goal:.4f}.json'
    p.write_text(json.dumps(sub,indent=2)+'\n')
    sub,digest=ck.load_submission(str(p))
    result=ck.evaluate_certificate(ck.INSTANCES[inst],sub['modes'])
    print('check',result['lambda_pinned'],result['worst_point'],result['new_record'],round(time.time()-t0,2),flush=True)
    p.with_suffix('.verdict').write_text(json.dumps(dict(digest=digest,**result),indent=2)+'\n')
if __name__=='__main__':solve(sys.argv[1],float(sys.argv[2]))
