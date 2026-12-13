"""Optional untrusted numerical proposal generator. No acceptance test uses SciPy."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

def end(x):
    u,v,a,b,c=x
    def rhs(t,y):
        u,v,c,s,i,j,k,_,_=y
        return -v*c,u*c,b*u-a*v,(u*j-v*i)/2,(s*v+k*u)/2,(-s*u+k*v)/2,(-i*u-j*v)/2,u,v
    y=solve_ivp(rhs,(0,1),[u,v,c,1.,0,0,0,0,0],method='DOP853',rtol=3e-13,atol=1.e-14)
    if not y.success: raise ValueError("integration failed")
    return y.y[3:,-1]
def mul(p,q):
    w,x,y,z=p
    a,b,c,d=q
    return np.array([w*a-x*b-y*c-z*d,w*b+x*a+y*d-z*c,w*c-x*d+y*a+z*b,w*d+x*c-y*b+z*a])
def ray(r,theta,c):
    return np.array([np.cos(theta),np.sin(theta),r,0.,c])
def shoot(x,seed):
    q=end(x)
    t=np.linalg.norm(x[:2])
    def residual(y):
        if np.linalg.norm(y)>200+3*np.linalg.norm(x):
            return np.array(y)
        z=end(y)
        h=mul(z[:4],q[:4]*[1,-1,-1,-1])
        return np.r_[2*h[1:], z[4:]-q[4:]]
    res=root(residual,seed,tol=2.e-12,options={'maxfev':65,'factor':.6})
    y=res.x
    z=end(y)
    return y,np.array([np.linalg.norm(y[:2])-t,np.linalg.norm([y[0]-y[2],y[1]-y[3],y[4]]),z[:4]@q[:4],np.linalg.norm(residual(y))])
def guess(x):
    u,v,a,b,c=x
    p=end(x)[4:]
    d=2*(p@x[:2])*p/max(p@p,1e-15)-x[:2]
    return np.r_[d,0.,0.,-c]

if __name__=='__main__':
    for r,theta,c in [(0,0,.5773502691896258),(.1,0,.63),(.1,1.55,.6),(.2,1.5,.8),(.1,-1.55,.5),(.3,0,.7),(0,0,.55),(0,0,.58)]:
        x=ray(r,theta,c)
        y=guess(x*5.44)
        print((r,theta,c))
        for T in [5.44,5.46,5.4,5.5]:
            y,ds=shoot(x*T,y)
            print(T,'gap %.6g  B1 %.6f B2 %.6f lift %.2g err %.3g'%(ds[0],np.hypot(np.linalg.norm(x[:2]-x[2:4]),c)*T, *ds[1:]))
