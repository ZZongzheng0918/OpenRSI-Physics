"""Optional generator. Regenerates unified9_cover.gz. Check with unified9_check.py. Based on global6_sixbuild.py."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import gzip,json
from pathlib import Path
from itertools import product
import numpy as np
N=6
ii,jj=np.triu_indices(N,1)
dd=jj-ii
w=np.array([156,268,125,500,1000,229,232,750,500,230,232,125,229,268,156])/1000
T=np.array([249,728,1123,1123,728,249])/1000
T=2*abs(np.eye(N)[jj]+np.eye(N)[ii]).T@(w*(dd%2)/dd**3)
D=np.eye(N)[jj]-np.eye(N)[ii]
D1=D@np.tril(np.ones((N,N-1)),k=-1)
G=np.diag(T)-.0045*np.outer(abs(D[4]),abs(D[4]))-.0014*abs(D[dd==1]).T@abs(D[dd==1])
F=np.diag(T)/T.sum()
B=D/np.sqrt(T)
q=np.ones((N-1))
corn=np.array(list(product([0,1],repeat=5)))

H0=np.eye(N)
def par(x):
 a,b,c,e,U,V,W,Q=x
 w=np.array([a,c,e,.5,1,b,.5-c,1-2*e,.5,1-2*(a+b),.5-c,e,b,c,a])
 T=2*abs(D).T@(w*(dd%2)/dd**3)
 A=np.array([U,W,Q,0,0,V,-W,-2*Q,0,-2*(U+V),-W,Q,V,W,U])
 Dp=D.copy();Dp[dd%2==1]=abs(Dp[dd%2==1])
 G=np.diag(T)-.0045*np.outer(abs(D[4]),abs(D[4]))-.0014*abs(D[dd==1]).T@abs(D[dd==1])+Dp.T@(A[:,None]*Dp)
 return w,G,T
def mat(c):
    return (B.T*(c**3*w)[:,None,:])@B
def fit(x,rounds=36):
    y=np.zeros((len(x),6,6));u=y
    best=-np.inf*np.ones(len(x))
    assert not np.any(x<0)
    C=np.zeros_like(x)
    for k in range(rounds):
        c=1/np.sqrt(np.maximum(x*x+((B@y)*B).sum(2),.25))
        g=mat(c)
        a,z=np.linalg.eigh(g)
        scale=np.maximum(a[:,-1],1)**(1/3)
        vec=(z[:,:,-1]@B.T*c)**2
        dl=(1.02*np.maximum(a[:,-1]-1,0)/(3*np.sum(w*c*vec*vec,axis=1)))[:,None]
        v=c*(1-dl*vec)
        ok=(a[:,-1]<1.08)&(a[:,-2]<.96)
        c=np.where(ok[:,None],v,c)
        scale2=np.maximum(np.linalg.eigvalsh(mat(c))[:,-1],1)**(1/3)
        c0=c/scale2[:,None]
        val=(w*(1.5*c0-.5*c0**3*x*x)).sum(1)
        ok=val>best
        C[ok]=c0[ok]
        best[ok]=val[ok]
        y+=np.minimum(.158,1.4/scale**3)[:,None,None]*(g-np.eye(6))
        a,z=np.linalg.eigh(y)
        v=(z*np.maximum(a,0)[:,None,:])@np.swapaxes(z,1,2)
        y=v+(.55 if k>4 else .2)*(v-u)
        u=v
    return C
Q=1<<38
X0=np.array([.110,.239,.232,.230,.026,-.0048,.026,.0078])
w,G,T=par(X0)
F=np.diag(T)/T.sum()
def pick(X,width,t,rounds,better=False):
 global B
 a=G-2*t*F
 B=D@np.linalg.inv(np.linalg.cholesky(a)).T
 x=(X+width/2)@D1.T
 v=fit(x,rounds=rounds)
 b=np.floor(Q*v-.002).astype(np.int64)
 v=b/Q
 y=(X[:,None,:]+width*corn)@D1.T
 p=(w*(1.5*v-2/dd)).sum(1)[:,None]+(w*(y/dd**2-.5*v[:,None,:]**3*y*y)).sum(2)
 return b,p.min(1)
def go():
 X=np.zeros((1,5))
 print('T',T,'spectrum',np.linalg.eigvalsh(G-D.T@(w[:,None]/dd[:,None]**3*D)),flush=True)
 tree=[]
 for k in range(120):
  h=8./2**(k//5)
  width=np.where(np.arange(5)<k%5,h/2,h)
  near=(X>=1-1/1024).all(1)
  cells=[0 if a else [] for a in near]
  rem=np.flatnonzero(~near)
  split=np.zeros(len(X),bool)
  for j in range(12):
   if not len(rem):break
   t=.07/3**j
   z,p=pick(X[rem],width,t,18 if k<21 else (45 if k<40 else 17))
   stop=(p<1e-12-.9*t*t)
   split[rem[stop]]=True
   for l,i in enumerate(rem):
    if stop[l]:cells[i]=-1
    else:cells[i].append(z[l].tolist())
   rem=rem[(~stop)&(p<1e-12)]
  if len(rem):raise ArithmeticError('slope depth')
  tree.extend(cells)
  X=X[split]
  if len(X):
   far=np.linalg.norm(X+width/2-1,axis=1)
   print(k,len(X),round(far.max(),4),np.round(X[far.argmax()]+width/2,4),sum(near),flush=True)
  if len(X)==0:
   dest=Path(__file__).with_name('unified9_cover.gz')
   with gzip.open(dest,'wt',encoding='ascii') as f:json.dump(tree,f,separators=(',',':'))
   print('Candidate nodes',len(tree));return
  if len(X)>25000:raise ArithmeticError(('unresolved',X[0],X[-1]))
  X=np.vstack([X,X+np.eye(5)[k%5]*h/2])
 raise ArithmeticError('depth')
if __name__=='__main__':go()
