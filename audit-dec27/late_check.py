"""Rational consequences of (A) and (B) in late.md. Python 3.10+, no packages."""
from fractions import Fraction as Q
from math import isqrt, factorial

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def root(x):
    assert isinstance(x, Q) and x > 0
    scale = 10**20
    n = isqrt((x.numerator * scale**2) // x.denominator)
    lo, hi = Q(n, scale), Q(n + 1, scale)
    assert lo**2 <= x < hi**2
    return lo, hi


def exponential(x):
    assert 0 < x <= 2
    v = sum(x**j / factorial(j) for j in range(25))
    rest = x**25 / factorial(25) / (1 - x / 26)
    return v, v + rest


def enclosure(A, d):
    # g=100, gamma=g^4, nu=1/2, b=2 and eta=1/(8*g^6).
    # Thus sigma=1/8, F=4*tanh(A/2). All arithmetic is rational.
    g = Q(100)
    a = A*g**5
    lo, hi = exponential(A)
    f0, f1 = (4*(e-1)/(e+1) for e in (lo, hi))
    sd0, sd1 = root(d)
    r0 = 1/root(2*sd1 + 2/g**2)[1] - 1/(a*g)
    r1 = 1/root(2*sd0 + 2/g**2)[0] + 1/(a*g) + 72/g**2
    # Q0/g in [q0,q1], R/g in [r0,r1], P <= 6/g.
    q0 = f0/(1+4/g**4) - 3/g**7
    q1 = f1 + 3/g**4
    assert 0 < r0 < r1 and 0 < q0 < q1
    # (29) gives S=(P/R + sqrt(Q0/R + (P/R)^2))/2.
    cross = 6/(g**2*r0)
    lower = root(q0/r1)[0]/2
    upper = (cross + root(q1/r0 + cross**2)[1])/2
    assert 0 < lower < upper
    return lower, upper


def main():
    # The upper comparison uses d=3/2 and the lower one d=1.
    assert enclosure(Q(3,2), Q(3,2))[1] < Q(998,1000)
    assert enclosure(Q(2), Q(1))[0] > Q(1032,1000)
    print("PASS comparison at a=15000000000, d=3/2: score < 0.998")
    print("PASS comparison at a=20000000000, d=1: score > 1.032")
    print("PASS signs using (A), (B) and (29) at p=1/10^8, nu=1/2, eta=1/(8*10^12)")


if __name__ == "__main__":
    main()
