"""Exact consistency checks for proof.md using Python 3.12."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from spectral21_check import G, I


def inverse(a):
    n = len(a)
    b = [list(row)+[Q(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        pivot = b[i][i]
        assert pivot > 0
        b[i] = [v/pivot for v in b[i]]
        for j in range(n):
            if j != i:
                b[j] = [x-b[j][i]*y for x, y in zip(b[j], b[i])]
    return [r[n:] for r in b]


def endpoints():
    count = 0
    for root in [G(Q(3, 5), Q(4, 5)), G(Q(5, 13), Q(-12, 13))]:
        for m in range(1, 4):
            for radii in combinations([1, 2, 4], m):
                for zero in [False, True]:
                    pts = [-x for x in radii] + list(radii) + ([0] if zero else [])
                    n = len(pts)
                    ep = [root**x for x in pts]
                    em = [v.conj() for v in ep]
                    def sine(j):
                        return (root**j).i*2/j
                    # The length diagonal is free for this algebraic identity.
                    M = [[sine(x-y) if x != y else Q(20+abs(x))
                          for y in pts] for x in pts]
                    A = inverse(M)
                    def pair(a, b):
                        return sum(a[i]*A[i][j]*b[j] for i in range(n) for j in range(n))
                    def X(a):
                        return [x*v for x, v in zip(pts, a)]
                    def derivative(a, b):
                        # a has the minus endpoint phase, b the plus phase.
                        return I*(pair(a,X(b))-pair(X(a),b))/2 - (
                            pair(a,ep)*pair(em,b)+pair(a,em)*pair(ep,b))/2
                    r, sigma, beta = pair(ep,em), pair(ep,ep), pair(X(ep),ep)
                    assert r.i == sigma.i == 0
                    assert pair(X(ep),em) == I*(sigma*sigma-r*r)/2
                    assert pair(ep,X(em)) == -pair(X(ep),em)
                    assert derivative(em,ep) == -sigma*sigma
                    assert derivative(X(em),X(ep)) == -beta*beta.conj()
                    count += 1
    print("PASS reflected contractions and both differentiated inverse identities", count)


def exponential_samples():
    # Confluent exponential interpolation on the exact grid at resonant roots.
    phases = [G(1), I, G(-1), -I]
    for M in range(1, 5):
        for L in range(5):
            roots = phases[:M]
            N = M*(L+1)
            mat = [[a**j * (j**d) for a in roots for d in range(L+1)] for j in range(N)]
            val = G(1)
            for j in range(N):
                p = next(k for k in range(j,N) if mat[k][j] != 0)
                if p != j:
                    mat[j], mat[p] = mat[p], mat[j]
                    val = -val
                val *= mat[j][j]
                for k in range(j+1,N):
                    f = mat[k][j]/mat[j][j]
                    mat[k] = [v-f*w for v,w in zip(mat[k], mat[j])]
            v = prod((b-a)**((L+1)**2) for a,b in combinations(roots,2))
            v *= prod(a**d * factorial(d) for a in roots for d in range(L+1))
            assert val == v and val != 0
    print("PASS 20 confluent sampling determinants including mesh resonances up to size", N)


def levels():
    for n in [24, 80, 140]:
        # Explicit finite support in dyadic shells with arbitrarily tight clusters.
        radii = [Q(1, 2**j)*(1+Q(k, 10**20)) for j in range(n) for k in range(j%5+1)]
        c = [Q(1+sum(b >= Q(1, 2**(j+1)) for b in radii), 2**j) for j in range(n+10)]
        assert sum(c) <= 2+4*sum(radii)
        for J in [1, 4, 8]:
            total = sum(c[2*k]+sum(Q(4)**(j-k)*c[j] for j in range(k+J+1))
                        for k in range(1,n//2))
            assert total <= (1+Q(4**(J+1),3))*sum(c)
            for k in range(1, n):
                R = Q(16**k, k)
                a = Q(k, 4**k)
                assert R*a*Q(1, 4**(k+J)) == Q(1,4**J)
                assert R*Q(1,4**k) == Q(4**k,k)
    print("PASS dyadic summation and central scale factors")


if __name__ == "__main__":
    endpoints()
    exponential_samples()
    levels()
    print("Finite algebra checks only. Infinite estimates are proved in the notes.")
