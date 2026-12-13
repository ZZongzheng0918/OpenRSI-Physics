"""Instrument the point and small-box expressions in cover.cpp and compare with original check.py."""
from pathlib import Path
import sys,json,subprocess,os
import numpy as np
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'reference'))
import check
rng=np.random.default_rng(724118)
def one(code):
    mu=int(code)/100
    modes=check.load_submission(str(p.parent/f'submission/mu{code}.json'))[0]['modes']
    n=1024
    t=rng.uniform(.001,2.,n)
    b=rng.uniform(.0008,.999,n)
    theta=rng.uniform(0.0002,.9999,n)
    v=rng.uniform(.005,.499,n)
    a=rng.uniform(.01,.99,n)
    z=np.minimum(np.sin(b*np.pi/2)/v,60)
    y=np.minimum(np.cos(b*np.pi/2)*np.sqrt(1+1/v**2)*np.sin(a*np.pi/2),14.)
    cases=np.r_[np.column_stack([t,b,theta]),np.column_stack([v,y,z])]
    typ=np.repeat([0,1],n)
    rows=np.column_stack([typ,cases,np.zeros((n*2,3))])
    # A point replay tests the exact nominal expressions. The next pass also
    # samples the small boxes about the same centers.
    tiny=np.tile(np.array([1.e-8,1.e-8,1.e-8]),(2*n,1))
    full=np.vstack([rows, np.column_stack([typ,cases,tiny])])
    txt=''.join(str(int(r[0]))+' '+' '.join(str(float(v)) for v in r[1:])+'\n' for r in full)
    r=subprocess.run([str(p/('probe.exe' if os.name=='nt' else 'probe')),str(int(code=='022'))],
                     text=True,input=txt,capture_output=True,check=True)
    table=np.fromstring(r.stdout.split('\n',1)[1],sep=' ').reshape(2,2*n,2,5,2)
    def evaldev(near,far):
        t,b,q=near.T
        v,y,z=far.T
        H=np.hypot(t,1)
        rr=np.cos(b*np.pi/2)*H
        xx=np.r_[rr*np.cos(q*np.pi/2),np.sqrt(np.maximum(0,(1+1/v**2)*(1-v*v*z*z)-y*y))]
        yy=np.r_[rr*np.sin(q*np.pi/2),y]
        zz=np.r_[t*np.sin(b*np.pi/2),z]
        residual=check.eval_residual_stress6(yy,zz,modes)
        return np.stack([check.stress_to_dev5(check.hertz_total(sign*xx,yy,zz,mu)+residual)*np.array([2,2*np.sqrt(3),1,1,1])
                         for sign in [-1,1]],axis=1)
    orig=evaldev(cases[:n],cases[n:])
    err=np.abs(orig-table[0,:,:,:,0])
    raw=err.max(axis=(1,2))
    print(code,'point components',err.size,'maximum absolute difference',err.max(),'worst',cases[raw.argmax()])
    if not np.all(err<1.e-8):raise ArithmeticError('stress discrepancy')
    for j in range(4):
        pert=rng.uniform(-1,1,tiny.shape)
        data=cases+tiny*pert
        val=evaldev(data[:n],data[n:])
        # This roundoff slack concerns the upstream floating diagnostic only.
        diff=np.abs(val-table[1,:,:,:,0])-table[1,:,:,:,1]
        print(code,'small-box check',j,'excess',diff.max())
        if not np.all(diff<1.e-8):raise ArithmeticError('range discrepancy')
one('020')
one('022')
