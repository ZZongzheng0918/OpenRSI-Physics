"""Thermal integral, piecewise Gauss-Legendre quadrature. Zero background."""
from janus import *
from pathlib import Path
import argparse

intervals=[0,150,300,390,430,465,505,570,700,755,790,800,810,820,830,845,895,970,1015,1035,1045,1055,1070,1095,1120,1130,1140,1150,1160,1170,1180,1190,1200,1210,1230,1250,1280,1350,1450,1650,1850,2050,2350,2750,3250,4000,5000,6500]
radii=np.array([.0025,.005,.01,.02,.04,.08,.16,.32,.5,.7,1,1.5,2,3,4,5,7,10])
def quadrature(order):
    t,w=roots_legendre(order)
    u=np.asarray(intervals)
    return np.column_stack([((u[:-1,None]+u[1:,None])/2+np.diff(u)[:,None]*t/2).ravel(),
                             (np.diff(u)[:,None]*w/2).ravel()])
def thermal(freq,temp=300.):
    omega=2*np.pi*c*100*freq
    return (hbar*omega/np.expm1(hbar*omega/(kb*temp)))*100
def thermal_sum(data,temp=300.):
    return (thermal(data[:,0],temp)*data[:,1])@data[:,2:]
def integrate(a,n=6,nr=10,order=4,degree=2,L=130,margin=3,directory=None,model='fit'):
    quad=quadrature(order)
    rows=[]
    for u,w in quad:
        force,power=sample(a,u,n,nr,degree,L,margin,model)
        rows.append([u,w,force,power])
    if directory:
        np.savetxt(Path(directory)/('nm%05d.csv'%round(a*1000)),rows,delimiter=',',
                   header='cm_inverse,weight,force_kernel,power_kernel')
    f,h=thermal_sum(np.array(rows))
    print('%g n=%d nr=%d p=%d order=%d F=%.10e W=%.10e F/a^7=%.6g'%(a,n,nr,degree,order,f,h*c,f/a**7),flush=True)
    return f,h*c

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--config',nargs=6,type=int,default=(6,10,4,2,130,3))
    parser.add_argument('--radii',nargs='+',type=float,default=radii)
    parser.add_argument('--model',default='fit',choices=['fit','glass','clear'])
    parser.add_argument('--out',default='data')
    args=parser.parse_args()
    Path(args.out).mkdir(exist_ok=True)
    for a in args.radii: integrate(a,*args.config,directory=args.out,model=args.model)
