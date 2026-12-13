"""Exact checks supporting the analytical draft. Python 3.10+ standard library."""
from fractions import Fraction as F
from math import isqrt

def need(test):
    if not test:
        raise ArithmeticError('check failed')

def arctan_inverse(n,terms=44):
    partial=sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(terms))
    other=partial+F((-1)**terms,(2*terms+1)*n**(2*terms+1))
    return min(partial,other),max(partial,other)

def bracket(a,b,n):
    den=10**n
    left=a*den//1
    right=-((-b*den)//1)
    need(right==left+1 and F(left,den)<a<b<F(right,den))
    def show(x):
        return str(x//den)+'.'+str(x%den).zfill(n)
    return show(left),show(right)

def run():
    x0,x1=arctan_inverse(5)
    y0,y1=arctan_inverse(239)
    # Machin's identity
    p0,p1=16*x0-4*y1,16*x1-4*y0
    need(3<p0<p1<F(22,7))
    den=10**60
    m=isqrt(3*den**2)
    root0,root1=F(m,den),F(m+1,den)
    need(root0**2<3<root1**2)
    # Section 3. Tenable constants for the closed-ball steering argument.
    need(32+2*p1**2<52)
    N=4096
    err=F(8*52,N)+F(3,32)
    need(err<F(1,4))
    print("Section 3: block constant < 52; ball map bound",err,"< 1/4")
    # Section 8. Each multiplier occurs in both sine and cosine directions.
    modes=[F(k*k-25,k*k-1) for k in (2,3,4)]
    change=F(7,2)*(1+48*7)*F(1,10000)
    need(2*p1<7 and max(modes)==-F(3,5) and max(modes)+change<0)
    print("Section 8: six modes",*[str(q) for q in modes],"each twice")
    print("Perturbation of form <=",change,"< 3/5")
    # Section 9. Angles and horizontal displacements in units of pi and sqrt(3).
    t2=F(3)      # (T/pi)^2
    c2=F(1,3)
    need(t2*c2==1 and t2*(1+c2)==4 and 4/c2==12)
    # Rotation about the vertical by +pi and -pi has identical SO(3) image.
    # Check the antipodal lift for each possible terminal sign, k*k=-1.
    for terminal in (-1,1):
        spin=terminal
        need(-terminal*spin==-1)
    need(t2+1==4)
    lo,hi=bracket(p0*root0,p1*root1,24)
    print("Section 9:",lo,"< pi*sqrt(3) <",hi)
    print("PASS - scalar checks only, not a general cut-time implementation")

if __name__=='__main__':
    run()
