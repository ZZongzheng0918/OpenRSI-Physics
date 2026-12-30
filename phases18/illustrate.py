"""Floating-point illustrations for (3), never invoked by the proof. NumPy only."""
import math
import numpy as np
def parameters(d):
    lo=0; hi=math.pi/(2*d)
    for _ in range(80):
        u=(lo+hi)/2
        if math.cos(d*u)>math.sqrt(d)*math.sin(u):lo=u
        else:hi=u
    u=(lo+hi)/2
    b=np.array([math.tan(d*u),1/math.tan(u)])
    z=2*b/(np.pi*(1+b*b))
    lam=1/(z[0]+d*z[1])
    variance=lam*4*b/(np.pi*(1+b*b)**2)
    const=4.**(-d-1)/np.sqrt(2*np.pi*(variance[0]+d*variance[1]))
    return b,lam,z*lam,const
def table(d,T,n=32768,R=96.):
    b,lam,rho,c=parameters(d)
    h=2*R/n
    dv=2*np.pi/(n*h)
    t=h*np.arange(-n//2,n//2)/np.sqrt(T)
    w=1j+t
    transforms=[]
    for a,r in zip(b,rho):
        f0=2*np.arctan(a)/np.pi
        f=np.log((w-a)/(w+a))/(1j*np.pi)
        g=np.exp(T*(lam*(f-f0)-1j*r*t))/(2-1j*t)**2
        tr=np.fft.fft(np.fft.ifftshift(g))*(h/(2*np.pi))
        transforms.append(tr.real)
    def zero(f):
        return np.fft.ifft(np.fft.fft(f[0])*np.fft.fft(f[1])**d).real[0]*dv**d
    v=zero(transforms)
    u=zero(np.abs(transforms))
    return v/c,u/c,(v/u)**2
print("Floating point only. d, T, normalized origin, normalized L1 mass, silence.")
for d in (2,3,5):
    for T in (16,64,256,1024):
        v,u,p=table(d,T)
        print(d,T,f"{v:.8f}",f"{u:.8f}",f"{p:.8f}")
