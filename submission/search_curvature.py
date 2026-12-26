"""Search only. Nothing produced here is trusted by verify_global.py."""
import math, json
import numpy as np
from scipy.optimize import linprog
from scipy.special import iv
from functools import lru_cache
from pathlib import Path
Q=10**7
N=192
R=1.12
P=[10,14,18,22,26,30,34,38,42,46,50,54,58,62,66,70,74,78,82,86,90,94,98,102,106,110,114,118,122,126,130,135,140,145,150,155,160,165,170,175,180,186,192,198,204,210,218,226,234,242,250,260,270,280,290,300,320,340,360,380,400]
# y=lambda/omega
def sample(n):
    return np.r_[np.arange(1,n)*2**(-8)/n, np.outer(2.**np.arange(-8,20),1+np.arange(n)/n).ravel(),2**20]
def table(y):
    w=y[:,None]*(np.array(P)/100.)**2
    U=np.exp(-w)
    return np.column_stack([np.ones(len(y)),1/y,U,U*w*(.5-w)])
y=sample(26)
A=table(y)
grid=sample(N)
A2=table(grid)
A2[0,1]=1/grid[0]
@lru_cache(None)
def goal(x):
    z=min(R*x,x+4)*(1+1j)/np.sqrt(2)
    return abs(iv(2,z)/iv(0,z))
def solve(l,h,j,k):
    x=math.sqrt(l*h)/1000
    t=(j+k)/2048
    c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
    obj=lambda y:(c+s*y)/(1+y*y)
    pp=np.array(P)/(100*x)
    b=np.r_[1,x*x/6,1-2.25675*pp+1.387*pp**2,-.5*pp**2*np.maximum(0,.73-.115/np.maximum(.01,1-2.257*pp))]
    sol=linprog(b,-A,-obj(y),bounds=[(2e-6,None),(0,None)]+[(0,5)]*(2*len(P)),method='highs',options={'primal_feasibility_tolerance':2e-8})
    if not sol.success: raise ValueError(sol.message)
    a=np.maximum(0,np.rint(sol.x*Q)).astype(int)
    ids=np.flatnonzero(a)
    c0=a[0]
    extra=(2+(2*sum(a[2:2+len(P)])+20*sum(a[2+len(P):]))/Q)/(8*N*N)
    need=max(obj(grid)-np.sum(A2[:,ids]*(a[ids]/Q),axis=1))
    need=max(need,c+2**-15*s-(a[0]+a[1]*2**15+np.sum(a[2:2+len(P)]))/Q+0.0005*sum(a[2:2+len(P)])/Q)
    a[0]+=math.ceil(Q*(max(0,need)+extra+0.000003))
    B0=a[0]/Q+sum(a[2:2+len(P)])/Q
    B1=2.25675*sum(a[2:2+len(P)]*(np.array(P)/100))/Q
    B2=1.387*sum(a[2:2+len(P)]*(np.array(P)/100)**2)/Q
    def major(x):
        u=np.array(P)/(100*x)
        return B0-B1/x+B2/(x*x)+a[1]*x*x/(6*Q)-np.sum(a[2+len(P):]*(.5*u**2)*np.maximum(0,.73-.115/np.maximum(.01,1-2.257*u)))/Q
    e=1-.5*((k-j)/1024)**2
    slack=min(e*goal(m/1000)-major(m/1000) for m in [l,(l+h)/2,h])
    row=[int(a[0]),int(a[1]),[[P[(i-2)%len(P)]*(1 if i<2+len(P) else -1),int(a[i])] for i in ids if i>=2]]
    return slack,row,e*goal(x)-major(x)

out=[]
def recurse(l,h,j,k):
    slack,row,mid=solve(l,h,j,k)
    if slack>0.000035:
        out.append([l,h,j,k,row])
        return
    if h-l<=2 and k-j<=2:
        raise RuntimeError([l,h,j,k,slack,mid,row])
    if h-l>2 and (k-j<=2 or (h-l)/(h+l)*1.2>(k-j)/1024 or (mid>0.0002 and slack<-.001)):
        m=(l+h)//2
        recurse(l,m,j,k)
        recurse(m,h,j,k)
    else:
        m=(j+k)//2
        recurse(l,h,j,m)
        recurse(l,h,m,k)
if __name__=='__main__':
    cut=[2250,2600,3400,4000,4600,5200,6000,7300,9000,12000,16000,17000]
    for l,h in zip(cut,cut[1:]):
        recurse(l,h,0,1024)
        print('completed',h,'boxes',len(out),flush=True)
    Path("curvature.json").write_text('[\n'+',\n'.join(json.dumps(a,separators=(',',':')) for a in out)+'\n]\n')
