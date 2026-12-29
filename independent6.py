"""Separate rational enclosure of the analytic upper estimate and 12 finite tests.
No imports from other submission files. Run with standard Python 3.12.
"""
from fractions import Fraction as Q
from math import comb

def need(v):
    if not v:
        raise ArithmeticError('invalid enclosure')

def exp_interval(t):
    # Positive exponential series. Bound the omitted terms geometrically.
    need(0 < t < 1)
    s = term = Q(1)
    for j in range(1, 28):
        term *= t/j
        s += term
    return s, s + term*t/28/(1-t/29)

def logs(r, digits):
    lo=Q(digits,10**15)
    hi=lo+Q(1,10**15)
    need(exp_interval(lo)[1] < r < exp_interval(hi)[0])
    return lo,hi

def pi_interval():
    # pi/4 = arctan(1/2) + arctan(1/3)
    def series(q,n):
        return sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n))
    return tuple(4*(series(2,n)+series(3,n)) for n in (32,33))

# Polynomials in X = 2 cos(pi s) with integer coefficients, constant first.
def add(a,b):
    out=[0]*max(len(a),len(b))
    for poly in (a,b):
        for j,u in enumerate(poly):
            out[j]+=u
    return out

def scale(a,c):
    return [u*c for u in a]

def times(a,b):
    out=[0]*(len(a)+len(b)-1)
    for j,u in enumerate(a):
        if u:
            for k,v in enumerate(b):
                out[j+k]+=u*v
    return out

def average(a):
    return sum(a[2*j]*comb(2*j,j) for j in range((len(a)+1)//2))

def exact_estimate():
    p=Q(5,8)
    denom=8**64
    # Harmonics 1 through 8. Build numerator polynomials of 1-f0 and g0.
    cur,prev=[0,1],[2]
    a,g=[0],[0]
    for m in range(1,9):
        coeff=5**(m*m)*8**(64-m*m)
        if m%2:
            g=add(g,scale(cur,coeff))
        else:
            a=add(a,scale(cur,-coeff))
        cur,prev=add([0]+cur,scale(prev,-1)),cur
    need(average(a)==0 and average(g)==0)
    r=2*sum(p**(j*j) for j in (2,4,6,8))
    v=2*sum(p**(j*j) for j in (1,3,5,7))
    err=2*p**81/(1-p**19)
    need(r+err<Q(31,100) and v+err<2)
    # Horner iteration for P=1+A+...+A^29, with A=1-f0.
    poly,div=[1],1
    for _ in range(29):
        div*=denom
        poly=add([div],times(a,poly))
    # Since A^30 >= 0, P is a lower approximant for 1/f0.
    i0=Q(average(poly),div)
    j0=Q(average(times(times(g,g),poly)),div*denom**2)
    rem=r**30/(1-r)
    de=err/((1-r)*(1-r-err))
    je=de*v*v+err*(2*v+err)/(1-r-err)
    I=(i0-de,i0+de+rem)
    J=(j0-je,j0+je+v*v*rem)
    pi=pi_interval()
    b=logs(2,693147180559945)
    t=logs(Q(49,24),713766467762680)
    u=logs(Q(8,5),470003629245735)
    d=Q(49,24)+Q(24,49)
    # B = b*d/(2t), length = 4*t*d*sqrt(2u)/pi
    def cost(i):
        B2=(b[i]*d/(2*t[1-i]))**2
        L2=32*t[i]**2*d**2*u[i]/pi[1-i]**2
        return B2*I[i]/2 + L2*(Q(1,48)+J[i]/16)
    C=cost(0),cost(1)
    need(Q(1110664531758,10**12)<C[0]<=C[1]<Q(1110664531759,10**12))
    for name,(lo,hi),threshold in zip(('I','J','upper estimate'),(I,J,C),
                                      (1050005346,687623275,1110664569)):
        need(0<lo<=hi<Q(threshold,10**9))
        n=10**12
        print(name,lo*n//1,'to',hi*n//1+1,'in units of 1e-12')
    print('PASS independent rational enclosure of the upper estimate')

def finite():
    # A bound for system-one probability, not an enclosure of the finite heat.
    w=1+Q(25,288)
    need(w/(2*w*w-1)<Q(4,5))
    for H,fourD,eta in [(2,0,0),(2,0,1),(-2,1,1)]:
        for j in (2,3,4,5):
            m=4*j*(1 if H>0 else -1)+1
            R=m*H-4*eta
            n=R**2
            need(n>=100 and m%4==1 and (m*H-R)==4*eta)
            need(Q(2,3)*min(Q(4*R,R+fourD),Q(3*R+H,R+fourD))>Q(5,3))
            need(4**n*n**4<5**n)
    print('PASS exact erasure feasibility at all 12 diagnostic sizes')

if __name__=='__main__':
    exact_estimate()
    finite()
