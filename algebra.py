"""Small exact algebra checks for proof.md. This is not formal proof verification."""
from fractions import Fraction as F
from math import comb

def need(condition):
    if not condition:
        raise ArithmeticError("certificate failed")

def evaluate(poly,z):
    return sum(v*z**i for i,v in enumerate(poly))

def quartic(r):
    return 81*(r-4)**4-r*(16-3*r)**3

def check():
    # Confirm the polynomial identity in Section 2.1 by degree + 1 evaluations.
    f=[24,-72,47,7,-9,40,-16]
    for z in range(7):
        need(evaluate(f,z)==192-24*(7-4*z)*(1+z)-(7-4*z)**2*(1+z+z*z)*z*z)
    breaks=[F(0),F(1,2),F(3,4),F(1)]
    for lo,hi in zip(breaks,breaks[1:]):
        # Coefficients in ascending powers of t, clearing with 4^6.
        a=[0]*7
        for i,v in enumerate(f):
            for j in range(i+1):
                for k in range(7-i):
                    a[j+k]+=4**(6-i)*v*comb(i,j)*int(4*lo)**(i-j)*int(4*hi)**j*comb(6-i,k)
        need(min(a)>0)
        print("4^6 (1+t)^6 f((lo+hi*t)/(1+t))",str(lo),str(hi),a)
    # Section 2.3. Equality of two quadratics, tested on a unisolvent tensor grid.
    for x in range(3):
        for y in range(3):
            for r in range(3):
                need((x+y)**2+x*x+F(y*y,2)-3*r*(x+y)+F(3*r*r,2)==
                     F(3,2)*(y+F(2*x-3*r,3))**2+x*(F(4*x,3)-r))
    print("Marked-path square completion PASS")
    # Conditional centered moments and the skewness comparison after clearing.
    for x in [F(i,100) for i in range(1,10)]:
        m,b,c=[1/(i*(1-x)) for i in range(2,5)]
        need(b-m*m==(1-4*x)/(12*(1-x)**2))
        need(c-3*m*b+2*m**3==x**2/(4*(1-x)**3))
    print("Conditional moments PASS")
    lo,hi=F(474934448892122,10**14), F(474934448892123,10**14)
    need(F(47,10)<lo<hi<5 and quartic(F(47,10))<0 and quartic(lo)<0<quartic(hi) and quartic(5)>0)
    need(hi/11<F(431759,10**6) and F(431758,10**6)<lo/11)
    need(F(4,11)<F(618,1000) and hi/11<F(724,1000))
    print("474934448892122/10^14 < eta < 474934448892123/10^14")
    print("upper bounds 4/11, eta/11 < 431759/10^6 respectively")
    print("Both clause (b)(ii) cutoffs satisfied.")

if __name__=="__main__":
    check()
