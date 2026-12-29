"""Rational checks for domino6_uniform.md. Python 3.8+ standard library."""
from fractions import Fraction as Q
from math import factorial

def q(s):
    return Q(str(s))

def need(ok):
    if not ok:
        raise ArithmeticError("inequality or identity failed")

def exp_upper(x, n=12):
    return (sum(x**k/factorial(k) for k in range(n+1))
            + x**(n+1)/factorial(n+1)/(1-x/(n+2)))

# Subscripts are powers of omega, X, Y. Polynomial coefficients are rational.
class Poly(dict):
    def __add__(self,v):
        v = poly(v)
        return Poly((k,self.get(k,0)+v.get(k,0)) for k in set(self)|set(v))
    __radd__=__add__
    def __mul__(self,v):
        out=Poly()
        for a,t in self.items():
            for b,s in poly(v).items():
                k=tuple(i+j for i,j in zip(a,b))
                out[k]=out.get(k,0)+s*t
        return out
    __rmul__=__mul__
    def __sub__(self,v):return self+(-1)*v
    def __rsub__(self,v):return v+(-1)*self
    def __pow__(self,n):
        ans=poly(1)
        for _ in range(n):ans=ans*self
        return ans

def poly(x):
    return x if isinstance(x,Poly) else Poly({(0,0,0):Q(x)})

def symbol_check():
    w,X,Y=(Poly({idx:Q(1)}) for idx in [(1,0,0),(0,1,0),(0,0,1)])
    jr,ji=Q(3,2)*(1-X),-Q(3,2)*Y
    kr,ki=2-w*Y,w*X
    br,bi=2*jr-2-kr,2*ji-ki
    yr,yi=br+Q(2,3)*w*bi,bi-Q(2,3)*w*br
    den=1+Q(4,9)*w**2
    a=den*(-Q(1,2)+jr+Q(1,2)*(jr**2+ji**2)-Q(1,2)*(kr*jr+ki*ji))
    a+=(-1)*(jr*yr+ji*yi)+Q(1,2)*(kr*yr+ki*yi)+Q(3,8)*(br**2+bi**2)
    # Here yr,yi = den * Re,Im of the linear energy response.
    b=Q(3,2)+2*w*Y+Q(3,8)*w**2*(X**2+Y**2)
    b+=w**2*(Q(1,18)+Q(1,3)*(Q(2,3)-X+w*Y))
    need(not any((a-b).values()))
    print("PASS rational polynomial identity for the Fourier symbol")

def kernel_check():
    # sinc(x) >= -11/50. Use pi > 3.14 from Machin's formula.
    v=q(.22)
    atan=lambda x,n:sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    need(16*atan(Q(1,5),4)-4*atan(Q(1,239),1)>q(3.14))
    need(sum((-1)**j*Q(4,3)**(2*j)/factorial(2*j) for j in range(4))>v)
    need(1-v*v < v*v*(q(3.14)+Q(4,3))**2)
    for name,d,l,u,Imax in [('D',1,q(.2287),q(.2288),q(.013)),
                            ('P',0,q(.3903),q(.3904),q(.054))]:
        derivative=lambda t:3-d-3*(1+d)*t-12*t*t
        need(derivative(l)>0>derivative(u))
        tmax=u+u**3/3+u**5/(5*(1-u*u))
        fmax=Q(2,3)*(1-l)**2*(1+l)*(d+3*u)
        area=Q(2,3)*d*(l-l*l/2)+l*l-Q(2,3)*l**3
        need(tmax*fmax-area < Imax)
        print("PASS",name,"positive derivative moment <",Imax)
    qmax=Q(2,3)*(1+v)+(1+v)*q(.013)
    need(qmax<q(.84))
    need(Q(3,2)-2*q(.84)+Q(3,8)*q(.84)**2>Q(1,50))
    pmin=-v/3-(1+v)*q(.054)
    need(Q(1,18)+pmin/3>Q(4,9*50))
    print("PASS uniform quadratic lower bound 1/50")

def constants():
    u=Q(1,10**5)
    b=1+u
    e=exp_upper(b)
    need(e<q(2.72))
    need((1-u)**2>=q(.99) and b<2)
    need(2/(1-u)<q(2.1))
    need(2+q(1.1)*u<q(2.1))
    need(q(3.1)*e/2<q(4.3))
    source=2*((2*b-1)*e+1)+q(3.1)*e*b**2
    need(source/q(.99)+2*q(4.3)*u<17)
    je=Q(3,2)*(17+u/3+u)
    ke=4*b*17+2+u**2/3+Q(4,3)+4*u
    need(je<27 and ke<74)
    j=q(2.1)
    k=q(3.4)
    need(2+27*u<j and Q(10,3)+74*u<k)
    d=(1-k*u)/(1+j*u)
    need(1-j*u>q(.999) and d>q(.999))
    ye=(54+74+2*j+(j+k)*(j+Q(10,3))/q(.999))/q(.999)
    need(ye<166 and Q(10,3)+166*u<k)
    print("PASS shape and energy remainders 17, 27, 74, 166")
    need(Q(5,16)**2 < q(.32)**2*(1-k*u)**7)
    lip=(1+j+Q(3,2)*k)*27+((j+k)/2)*74+(j+Q(5,4)*k)*166
    err=Q(3,8)*j*k*k+q(.32)*(1+j*u)*k**3+(j+k)**2*j/(2*q(.999))
    need(lip+err<1600)
    need(Q(1,50)-1600*u==Q(1,250))
    print("PASS cubic loss <1600, final lower coefficient 1/250")

if __name__=="__main__":
    symbol_check()
    kernel_check()
    constants()
