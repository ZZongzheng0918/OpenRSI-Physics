"""Search only, not a proof."""
import numpy as np
from scipy.optimize import linprog
import sys
M=int(sys.argv[1]) if len(sys.argv)>1 else 6
R=int(sys.argv[2]) if len(sys.argv)>2 else 40
P=float(sys.argv[3]) if len(sys.argv)>3 else 0
s,t=np.meshgrid(np.linspace(0,1,R+1),np.linspace(0,1,R+1))
mu=s.flatten()
t=t.flatten()
m=1-mu**2*t**2
w=1-t
a=(1-mu)*w
j=np.r_[ (1+mu+(1-mu)*(2*t+mu*t**2))/3, 1-a+(a*a-mu*mu)/3]
b=np.r_[ (6*t*t-3*mu**2*t**4+4*t*(m*w+mu*w*w)+m*w*w+2*mu*w**3)/3,2-8*a/3+a*a-mu**2 ]
L=1.5*np.r_[mu,mu]
X=3*L*(1-j)-1
q=np.linspace(0,1.25,R+1)
r=np.linspace(.53,.78,35)
q=np.r_[q,r]
L=L[:,None];X=X[:,None];j=j[:,None];b=b[:,None]
z=1.5*q-1
obj=L*j*q
Y=((3-2*L)*j*j-b*q*q)*.5
Z=obj*(b-1)
cols=[(i,k) for i in range(M+1) for k in range(M+1-i) if i+k]
def dg(i,k):
    return (3*i*X**(i-1)*z**k*Z if i else 0)+(1.5*k*X**i*z**(k-1)*Y if k else 0)
A=np.empty((0,len(cols)+1)); B=np.empty(0)
def append(ids):
    global A,B
    A=np.vstack((A,np.column_stack([dg(*ik).ravel()[ids] for ik in cols]+[obj.ravel()[ids]])))
    B=np.r_[B,np.broadcast_to(j*j,obj.shape).ravel()[ids]]
append(np.random.default_rng(0).choice(obj.size,5000))
for it in range(60):
    opt=linprog(np.r_[np.zeros(len(cols)),-1],A_ub=A,b_ub=B,bounds=[(-2,2)]*len(cols)+[(.8,1)],method='highs')
    if not opt.success:print(opt.message);break
    val=sum(c*dg(*p) for c,p in zip(opt.x,cols))+opt.x[-1]*obj-j*j
    h=np.argpartition(val.ravel(),-300)[-300:]
    h=h[val.ravel()[h]>1e-7]
    print(it,len(h),opt.x[-1],val.max(),flush=True)
    if len(h)==0:break
    append(h)
print(cols);print(opt.x.tolist())
