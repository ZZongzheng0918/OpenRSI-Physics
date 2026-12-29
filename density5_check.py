"""Exact arithmetic checks for density5.md. Standard library only."""
from fractions import Fraction as F
from math import gcd, floor, ceil

def bezout(a, b):
    if not b:
        assert abs(a) == 1
        return a, 0
    t, u = bezout(b, a % b)
    return u, t - (a // b) * u

def prime_above(n):
    candidate = floor(n) + 1
    while True:
        k = 2
        while k*k <= candidate and candidate % k:
            k += 1
        if k*k > candidate:
            return candidate
        candidate += 1

def det(u, d):
    return u[0]*d[1]-u[1]*d[0]

def triangular(v, t, d, x):
    P, Q = v
    u = (P*t, Q*t)
    factor = -x*det(u, d)
    d = tuple(z / factor for z in d)
    a, b = bezout(P, Q)
    H = Q*d[0]-P*d[1]
    assert H == 1/(x*t)
    n = floor((a*d[0]+b*d[1])/H)
    a, b = a-n*Q, b+n*P
    tail = a*d[0]+b*d[1]
    assert a*P+b*Q == 1 and 0 <= tail < H
    assert (b*H+P*tail, -a*H+Q*tail) == d
    return H

def check_phase(D, H, alpha, beta):
    # The proof uses arbitrary positive beta, sampled here at rationals.
    k = floor(D*alpha+beta)+1
    ad = (k-beta)/D
    q = prime_above(D**2*(1+H)+2)
    p = ceil(ad*q)
    if p % q == 0:
        p += 1
    j = k*q-D*p
    r = -bezout(p, q)[0]
    assert p > 0 and j > 0 and gcd(j,q) == 1
    assert -p*r % q == 1 and r*j % q == D
    assert beta-F(2*D,q) < F(j,q) <= beta
    assert alpha < F(p,q) < alpha+F(1,D)+F(2,q)
    assert H*F(D,q) < F(1,D)

def main():
    count = 0
    for m in (5, 11, 24, 61, 133):
        a = 0
        while (a+1)**2 <= 2*m*m:
            a += 1
        g = gcd(a, m)
        for v, t in (((a//g, m//g), F(g,m)), ((-1,m), F(1,m))):
            H = triangular(v, t, (F(2), F(1)), F(1))
            for alpha in (F(0), F(1,3), F(7,4)):
                for beta in (F(1,2), F(1), F(19,7)):
                    check_phase(m, H, alpha, beta)
                    count += 1
    print(count, "combined exact checks passed.")

if __name__ == "__main__":
    main()
