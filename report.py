"""Audit all recorded quadratures and compute the force tables."""
from integrate import *
from pathlib import Path
import sys

grid=[.0025,.005,.01,.02,.04,.08,.16,.32,.5,.7,1,1.1,1.2,1.3,1.4,1.5,2,3,4,5,7,10]
cases={
  'initial': ('fit',(6,10,4,2,130,3),list(radii)),
  'basis8': ('fit',(8,15,8,2,160,3),grid),
  'glass8': ('glass',(8,15,8,2,160,3),grid),
  'basis10': ('fit',(10,18,10,2,190,5),[.005,1,1.3,1.4,1.5,3,4,5,10]),
  'glass10': ('glass',(10,18,10,2,190,5),[.005,1,1.2,1.3,1.5,3,4,5,10]),
  'cubic': ('glass',(9,11,8,3,200,4),[1,10]),
  'clear': ('clear',(8,16,6,2,160,3),[.005,.08,1,3,10])
}

def audit(replay=False):
    forces={}
    count=0
    high_tail=0.
    print('case,um,F_N,W,F_per_um7,F_below700,F_700_900,F_900_1095,F_1095_1250,F_above1250')
    for name,(model,params,sizes) in cases.items():
        n,nr,order,degree,L,margin=params
        q=quadrature(order)
        f=forces[name]={}
        for a in sizes:
            path=Path(name)/('nm%05d.csv'%round(a*1000))
            data=np.loadtxt(path,delimiter=',')
            assert data.shape==(len(q),4)
            assert np.allclose(data[:,:2],q,rtol=1.e-12)
            assert np.isfinite(data).all()
            assert (abs(data[:,2])<=data[:,3]+1e-11).all()
            count+=len(data)
            if replay:
                for nu,w,recoil,power in data:
                    fresh=sample(a,nu,n,nr,degree,L,margin,model)
                    assert np.allclose(fresh,[recoil,power],rtol=1.e-4,atol=1.e-9*max(max(abs(fresh)),1.e-30)), (name,a,nu)
            force,power=thermal_sum(data)
            f[a]=force
            nu=data[:,0]
            z=thermal(nu)*data[:,1]*data[:,2]
            high_tail=max(high_tail,sum(abs(z[nu>4000]))/sum(abs(z)))
            limits=[0,700,900,1095,1250,6500]
            bands=[sum(z[(nu>=l)&(nu<h)]) for l,h in zip(limits,limits[1:])]
            assert abs(sum(bands)-force)<1.e-12*sum(abs(z))
            print(name,a,*(f'{x:.8e}' for x in [force,power*c,force/a**7,*bands]),sep=',')
    print('# total frequency-radius calculations',count)
    print('# maximum fraction above 4000 cm^-1 in sum of absolute contributions',high_tail)
    for base,fine in [('basis8','basis10'),('glass8','glass10')]:
        f=forces[base]
        for a,b in [(.0025,.16),(1,10),(3,5),(3,10),(4,10),(5,10)]:
            ratio=abs(f[b]/f[a])
            print('#',base,a,b,'absolute ratio',ratio,'secant power',np.log(ratio)/np.log(b/a))
        for a,b in [(1.3,1.4)] if base=='basis8' else [(1.2,1.3)]:
            assert f[a]>0 and f[b]<0 and forces[fine][a]>0 and forces[fine][b]<0
        for a,ref in forces[fine].items():
            print('# relative change',base,fine,a,ref/f[a]-1)
    print('# PASS')

if __name__=='__main__': audit('--replay' in sys.argv)
