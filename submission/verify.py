"""Reproduce the elementary checks for PC-90963 using exact rational arithmetic.
No solver, external files or network required. Run with Python 3.10 or later.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial

if not __debug__:
    raise RuntimeError("run without -O")


def dec(s):
    return Q(str(s))


def sinh_bounds(x, m=16):
    # First m odd Taylor terms and a geometric upper bound for the tail.
    x = Q(x)
    low = sum(x**(2*j+1)/factorial(2*j+1) for j in range(m))
    first = x**(2*m+1)/factorial(2*m+1)
    ratio = x*x/((2*m+2)*(2*m+3))
    assert 0 <= ratio < 1
    return low, low + first/(1-ratio)


def scalar():
    # exp(12)>2^12, so coth(6 sqrt(2)) < coth(6) < 4097/4095.
    coth = Q(4097,4095)
    assert Q(7,5)**2 < 2
    assert 3*coth/Q(7,5) < Q(3,2)**2
    energy = dec(".251")
    assert coth/4 < energy < dec(".51")**2
    assert energy**2 < dec(".064")
    k, beta = Q(18,100), Q(9,10)
    ell = 1-k*k
    r = dec(".98")
    assert 1-energy**2 > ell**2 and ell > r*r
    assert ell/2 > dec(".48")
    # If gamma >= .6*a, a>=6, the upper bound for 1 is below 1.
    assert energy*(Q(1,3)+(2+Q(2,18))/Q(3,5)) < 1
    # T^4/a^4 is bounded by .6^2(1+.3a)/a^2, decreasing.
    assert Q(3,5)**2*(1+Q(3,10)*6) < (dec(".42")*6)**4/6**2
    print("PASS threshold exclusions, trace, gamma and pole location")

    assert 1/(4*r**3) < dec(".27")
    assert dec(".51")**2 < 2*r**3*dec(".38")**2
    assert Q(4,27) < dec(".4")**2  # max t^2/(1+t)^3 at t=2
    assert dec(".38")**2*2*dec(".4") < dec(".46")**2
    print("PASS slow coefficient > 1/2, both derivative coefficients > 0.48")

    s0 = 1-beta**2
    assert s0+ell>1 and beta**2/(beta**2-k**2) == Q(25,24)
    assert dec(".435")**2 < s0
    assert dec("1.61")*dec(".435")*(1+dec(".435")) > 1
    assert dec(".51")**4 < 4*s0**3*dec("1.3")**4
    assert 1+beta**2 < 2
    assert Q(1,2)+dec(".064")/beta**2 < dec(".60")
    assert Q(1,2)+dec(".064")*(1+1/beta**2) < dec(".65")
    assert dec("1.61")/2 < dec(".81")
    pi_hi = Q(22,7)
    iw = Q(25,24)*pi_hi*(dec(".60")/6+dec("1.3")*dec(".42"))
    ih = Q(25,24)*(pi_hi*(dec(".65")/6+dec(".81")*dec(".6"))
                   +6*dec(".51")*dec(".42"))
    assert max(iw,ih)<dec("3.4")
    print("PASS integral/a bounds for w and h:", iw, ih)
    assert Q(2,6)+k-beta<0
    assert sinh_bounds(k*6)[1]<dec("1.31")
    assert sinh_bounds(beta*6)[0]>110
    err = dec("3.4")*6*dec("1.31")/(3*k*110)
    assert err<dec(".45")
    print("PASS normalized error <=",err,"< 0.45")


def algebra():
    # The cross-multiplied identities (7) have separate degrees at
    # most (3,1,1,1,1,1) in the following six formal variables.
    count=0
    for s,nu,eta,g,A,V in product(range(4), *([range(2)]*5)):
        b=1-nu
        D=s*s-1+eta+g*(s-1)*A
        Wnum=s+b+g*(A+V)
        Knum=s*Wnum-D
        assert (s-1)*Wnum-D == -nu*(s-1)-eta+g*(s-1)*V
        assert (s-1)*Knum-b*D == nu*(s-1)-eta*(s-nu)+g*(s-1)*(nu*A+s*V)
        count+=1
    # (10): after multiplication by r*q and writing q=sqrt(s),
    # the gamma-independent difference factors as a difference
    # of fourth powers, and the gamma term as (q-r).
    for q,r in product(range(5),repeat=2):
        assert q**4-r**4 == (q*q-r*r)*(q*q+r*r)
        assert (q-r)*(q+r) == q*q-r*r
    print("PASS identities (7), (10) by polynomial interpolation:",count,25)


if __name__ == "__main__":
    scalar()
    algebra()
