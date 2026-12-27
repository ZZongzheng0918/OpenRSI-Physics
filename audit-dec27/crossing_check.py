"""Exact inequalities for the finite-width test and the two contour errors.
Standalone. Run with Python 3.10 or later, assertions enabled.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O")


def sinh(x):
    a = sum(x**(2*j+1) / factorial(2*j+1) for j in range(16))
    return a, a + x**33 / factorial(33) / (1-x*x/(34*35))


def arctan(x):
    p = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(10))
    return p, p+x**21/21


def check():
    # Bivariate polynomial identity in the two positive exponents and nu.
    # Each exponent occurs to degree at most 4 and nu to degree at most 2.
    for i in range(5):
        for j in range(5):
            for v in range(3):
                q, A = i*j, i*i+j*j
                assert j*(i*i-v)**2-i*(v-j*j)**2 == (i-j)*(q*q+(A-2*v)*q-v*v)
    print("PASS half-line difference identity on a unisolvent 5 x 5 x 3 grid")

    L, U = F('1.4142'), F('1.4143')
    assert L**2 < 2 < U**2
    coth = F(4097,4095)
    assert 3*coth/L < F(3,2)**2
    assert 2*L*(1-F(1,4))**2/coth > F('1.59')
    width = F('6.36')
    assert 4*F('1.59') == width
    eta, k, r = F('.043'), F('.148'), F('.988')
    assert F('.207')**2 < eta and eta+F('.207') == F(1,4)
    ell = 1-k*k
    assert 1-eta > ell**2 and ell > r*r
    energy = F('.251')
    g,T = F('.58'), F('.40')
    assert coth/4 < energy < F('.51')**2
    assert energy*(F(1,3)+(2+F(2,3)/width)/g) < 1
    assert g*g*(1+g*width/2) < T**4*width**2
    C = F('.575')
    assert F('.51')**2 < 2*r**3*F('.38')**2
    assert F(4,27) < F('.4')**2
    assert F('.38')**2*2*F('.4') < F('.34')**2
    assert F('.5')-(2*C-1) > F('.34')
    assert F('.5')-C/(2*r**3) > F('.17')
    assert ell*C > F('.562')
    print("PASS width, detuning, trace and slow-mode lower bounds")

    l1,h1=arctan(F(1,5))
    l2,h2=arctan(F(1,239))
    pi, Pi = F('3.14159'), F('3.14160')
    assert pi < 16*l1-4*h2 < 16*h1-4*l2 < Pi
    b = F('.9')
    s = 1-b*b
    assert s+ell>1 and b*b/(b*b-k*k)<F('1.03')
    assert F('.435')**2<s and F('1.61')*F('.435')*(1+F('.435'))>1
    assert F('.51')**4 < 4*s**3*F('1.30')**4 and 1+b*b < 2
    assert F('.5')+eta/(b*b) < F('.56')
    assert F('.5')+eta*(1+1/(b*b)) < F('.60')
    assert F('1.61')/2 < F('.81')
    limits = [F('2'), F('3.10')]
    assert F('1.03')*Pi*(F('.56')/width+F('1.3')*T) < limits[0]
    assert F('1.03')*(Pi*(F('.60')/width+F('.81')*g)+6*F('.51')*T)<limits[1]
    assert 2/width+k-b < 0
    errors=[F('.195'),F('.302')]
    for bound, target in zip(limits, errors):
        ratio=bound*width*sinh(k*width)[1]/(pi*k*sinh(b*width)[0])
        assert ratio < target
    assert C-errors[0]==F('.38') and F('.562')-errors[1]==F('.26')
    assert 2*F('.38')*F('.26') > F('.197')
    print("PASS normalized contour errors < 0.195 and 0.302")
    print("PASS normalized -m_a > 0.197 at every zero")


if __name__=="__main__":
    check()
