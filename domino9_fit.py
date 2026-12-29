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
base=X[:,None]**np.arange(M+1)
der=np.zeros_like(base)
der[:,1:]=base[:,:-1]*(3*np.arange(1,M+1))
Bm=base*b[:,None]-(j*L*(b-1))[:,None]*der
Y=base*(.75*(3-2*L)*j)[:,None]
Z=base*(L*(b-1))[:,None]
# f coefficient j and b are independent of cost correction.
u=int(sys.argv[4]) if len(sys.argv)>4 else 2
pen=(L-1)**u*L*P
a=1.5*j*b
A=np.empty((0,2*M+3)); B=np.empty(0)
def more(h):
    global A,B
    v=np.cbrt(a[h])
    A=np.vstack((A,np.column_stack((Y[h]-Bm[h]*(.75*j[h]/v**2)[:,None],Z[h],L[h]))))
    B=np.r_[B,v-pen[h]]
more(np.arange(L.size))
for i in range(35):
    r=linprog(np.r_[np.zeros(2*M+2),-1],A_ub=A,b_ub=B,bounds=[(-10,10)]*(2*M+2)+[(.7,1.1)],method="highs",options={"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
    if not r.success:print(r.message);break
    c=r.x[:M+1];d=r.x[M+1:-1]
    a=1.5*j*(Bm@c)
    val=1.5*np.cbrt(a)-Y@c-Z@d-pen-r.x[-1]*L
    h=np.where(val<-1e-7)[0]
    print(i,round(r.x[-1],9),min(val),min(a),len(h),flush=True)
    if not len(h):break
    a=np.maximum(a,.0001)
    more(h)
print(c.tolist());print(d.tolist())
