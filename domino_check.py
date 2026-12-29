"""Rational checks for domino_short.md. Standard library only."""
from fractions import Fraction as Q
from math import factorial

def r(s):
    return Q(str(s))

def exp_upper(x, n=10):
    # Ratio of successive omitted terms is at most x/(n+2).
    return sum(x**k/factorial(k) for k in range(n+1)) + (
        x**(n+1)/factorial(n+1)/(1-x/(n+2)))

T = Q(1,1000)
L = r(1.002)
h = r(.51)*T
M2 = h*h
assert 1/(1+T) >= r(.999) and 1/(1-T) <= L
assert L**2/2 < r(.51)
assert 2*L < 4 and r(.999)**2 > r(.99)
expL = exp_upper(L)
assert expL < 3
assert 2*expL*L**3/3 + expL*L**2*h + r(.99)*M2 < r(1.86)
assert r(1.86)/r(.99)+M2 < 2
assert 3*L**2 < r(3.1)

# Integrals of (1-w)^i (2w-w^2) at equilibrium.
assert [Q(1,i+1)-Q(1,i+3) for i in range(3)] == [Q(2,3),Q(1,4),Q(2,15)]
assert L+1+4*r(3.1) < 15
assert r(3.1)*L**2+Q(2,3)*(L+1)+6*r(3.1)+15*h < 24
products = r(4.6)*r(.51)
assert 4+products < r(6.4)
assert 12+2*products < 17

Jmin = Q(2,3)-r(3.1)*h
assert Jmin > r(.66)
eu = (r(2.5)*T+r(1.5)*r(3.1)*h)/Jmin
ev = 4*r(6.4)*T+Q(8,3)*M2
assert eu < r(.008) and ev < r(.026)
assert (1+r(7.5)*T)/Jmin < r(1.53)
assert 4*(Q(2,3)+17*T) < r(2.74)
assert r(2.74)*h < r(.002)
assert r(1.5)+eu < r(1.51) and Q(8,3)+ev < r(2.70)
assert r(1.51)**2+r(2.7)**2-4+r(.008)*r(2.7)+r(1.5)*r(.026) < r(5.64)

# Third derivative bound, including mixed terms after the product rule.
assert max(Q(10,27), Q(2,27))*r(1.002)/r(.998)**3 < Q(1,2)
rem = (r(1.53)+r(2.74))*h*(r(1.51)+r(2.70))**2/12
assert rem < r(.0033)
assert r(5.64)/9+r(.0033)<r(.631)
a = 2*r(1.492)
b = 3*r(.631)
margin = (a-b-r(1.07))-(a*b+r(.07))*M2
assert margin > 0
print("All exact constant checks passed.")
print("Final linear margin after quadratic losses exceeds 0.0209:",
      margin > r(.0209))
