"""Numerical proposal for PC-91296; values are not used as lower bounds."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.fft import fft,ifft
def basis(M,N,mult=2):
    phase=2*np.pi*np.arange(N)/N
    j=np.arange(1,M+1)[:,None]
    c,s=np.cos(j*phase),np.sin(j*phase)
    v=4*mult*j
    B=np.vstack([phase*0+1,c,s])
    E=np.vstack([phase*0,-v*s,v*c])
    # Periodic antiderivative with initial value zero, plus any secular term.
    k=np.fft.fftfreq(N,1/N); k[0]=1
    freq=1/(4*mult*1j*k);freq[0]=0;freq[N//2]=0
    return B,E,freq,phase/(4*mult)
def motion(P,data):
    B,E,freq,t=data
    s,d=np.moveaxis(P@B,-2,0)
    vs,vd=np.moveaxis(P@E,-2,0)
    a,b=s+d,s-d
    da,db=vs+vd,vs-vd
    sa,ca=np.sin(a),np.cos(a)
    sb,cb=np.sin(b),np.cos(b)
    xx=3+sa*sa+sb*sb
    yy=4+ca*ca+cb*cb
    xy=sa*ca-sb*cb
    xw=-sa-sb-.5*(sa*ca+sb*cb)
    yw=cb-ca+.5*(cb*cb-ca*ca)
    ww=2+.25*(ca*ca+cb*cb)+ca+cb
    x=-sa*da+sb*db
    y=-ca*da-cb*db
    w=(2/3+ca/2)*da-(2/3+cb/2)*db
    yy-=xy*xy/xx
    ww-=xw*xw/xx
    yw-=xw*xy/xx
    y-=xy*x/xx
    w-=xw*x/xx
    omega=(w-yw*y/yy)/(ww-yw*yw/yy)
    Y=(y-yw*omega)/yy
    X=(x-xy*Y-xw*omega)/xx
    f=sa*X+ca*Y-(2/3+ca/2)*omega+2/3*da
    g=-sb*X+cb*Y+(2/3+cb/2)*omega+2/3*db
    U=a+(f-.6*g)/1.36
    V=b+(g+.6*f)/1.36
    J=np.pi/4*np.mean(U**2+V**2,axis=-1)
    # Integrate over the entire T. Secular yaw uses a separate mode multiplier.
    o=omega.mean(axis=-1)
    theta=ifft(fft(omega)*freq)
    theta=theta-theta[...,0,None]
    Z=fft((X+1j*Y)*np.exp(1j*theta))/len(t)
    k=np.fft.fftfreq(len(t),1/len(t))
    a=o*np.pi/4
    # k omega_0 T / 2 = k*mult*pi
    b=a[...,None]+k*(np.pi**2/(2*(t[1]-t[0])*len(t)))
    b[...,0]=1
    return J,np.real(np.exp(1j*a)*np.pi/2*(np.sinc(a/np.pi)*Z[...,0]+np.sin(a)*((Z/b).sum(-1)-Z[...,0]))),o
def search(M,N,initial=None,mult=2):
    frame=basis(M,N,mult)
    A=np.ones((2,2*M+1))
    A[:,1:M+1]=np.arange(1,M+1);A[:,M+1:]=np.arange(1,M+1)
    Y=np.zeros_like(A);Y[0,1]=.075;Y[1,M+1]=-.172
    if initial is not None:
        m=(initial.shape[1]-1)//2
        Y[:,:m+1]=initial[:,:m+1]
        Y[:,M+1:M+1+m]=initial[:,m+1:]
    def evaluate(X):
        J,D,o=motion(X.reshape(2,-1)/A,frame)
        return np.array([100*J,100*D+1])
    def jac(X):
        z=(X[None,:]+np.vstack([np.eye(X.size),-np.eye(X.size)])*1.e-6).reshape(-1,2,2*M+1)
        J,D,o=motion(z/A,frame)
        W=np.array([J,D])*5e7
        return W[:,:X.size]-W[:,X.size:]
    r=minimize(lambda t:evaluate(t)[0],(Y*A).ravel(),jac=lambda t:jac(t)[0],constraints={'type':'eq','fun':lambda t:evaluate(t)[1],'jac':lambda t:jac(t)[1]},method='SLSQP',options={'ftol':1.e-13,'maxiter':80})
    Y=r.x.reshape(2,-1)/A
    if abs(evaluate(r.x)[1])>1.e-11: print('search residual',evaluate(r.x)[1])
    return Y
if __name__=='__main__':
    P=None
    for m in [3,5,7,11]:
        P=search(m,96,P)
    # Use the repeated trial in full-period coordinates.
    Y=np.zeros((2,45));Y[:,::2]=P
    np.set_printoptions(precision=15)
    print('repeat',motion(P,basis(11,256)))
    print(P)
    Q=search(22,128,Y,mult=1)
    print('free',motion(Q,basis(22,256,mult=1)))
    print(Q)
