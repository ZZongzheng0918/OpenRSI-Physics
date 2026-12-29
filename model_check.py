"""Exact resistance and curvature identities for PC-91296. Python 3.7+."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import endpoint_check as ep
import ratio96_check as ratio
from pure_check import Z


def zero(poly, label):
    if poly.t:
        raise ArithmeticError("Nonzero polynomial in " + label)


def resistance():
    # T = 12*t*R in velocity order (X, Y, heading, s, d).
    p, q = Z({(1, 0): 1}), Z({(0, 1): 1})
    u, v = 1+p*p, 1+q*q
    t = u*u*v*v
    T = [[Z() for _ in range(5)] for _ in range(5)]
    for i, a in enumerate([36, 48, 0, -8, -8]):
        T[i][i] = a*t
    T[2][4] = T[4][2] = 8*t
    for j, x, k, other in [(-1, p, u, v), (1, q, v, u)]:
        row = [-4*j*x, 2*(1-x*x), j*(3+x*x), 2*k, -2*j*k]
        for i, m in product(range(5), repeat=2):
            T[i][m] += 3*other*other*row[i]*row[m]

    # The denominators in endpoint_check and ratio96_check are h and g.
    # ratio.A and ratio.D store the numerators with denominator g.
    g, A, D = ratio.g, ratio.A, ratio.D
    det = sum(T[0][i]*(T[1][j]*T[2][k]-T[1][k]*T[2][j])
              for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)])
    zero(det-192*t*t*g, "rigid determinant")
    h, P, Q = ep.connection()
    zero(2*g-3*Z(h.terms), "denominator ratio")
    for i, j in product(range(3), range(2)):
        zero(2*A[i][j]-3*Z((P[i]+(-1)**j*Q[i]).terms),
             "connection basis %d,%d" % (i, j))
    print("PASS rigid determinant, denominator ratio and connection basis")
    for i, j in product(range(5), range(2)):
        residual = sum(T[i][a]*A[a][j] for a in range(3))+g*T[i][3+j]
        if i >= 3:
            residual -= 24*t*D[i-3][j]
        zero(residual, "resistance %d,%d" % (i, j))
    print("PASS 6 rigid equations and 4 Schur complement identities")
    return h, P, Q


def curvature(h, P, Q):
    # der(0), der(1) act as twice the respective joint-angle derivatives.
    # N = 2*h^2*F_ab. The (s,d) change of basis has determinant -2.
    # ratio.F = g^2*F_sd, so 4*ratio.F + 9*N must vanish.
    for i, (a, b, c) in enumerate(zip(P, Q, ep.bracket(P, Q))):
        N = h*(b.der(0)-a.der(1))-h.der(0)*b+h.der(1)*a+2*c
        zero(4*ratio.F[i]+9*Z(N.terms), "curvature component %d" % i)
        at_zero = Fraction(ratio.F[i].t.get((0, 0), 0), ratio.F[i].d)
        g0 = Fraction(ratio.g.t[(0, 0)], ratio.g.d)
        if at_zero/g0**2 != (Fraction(10, 81) if i == 0 else 0):
            raise ArithmeticError("curvature at the origin")
    print("PASS all 3 components of F_sd = -2 F_ab")
    print("PASS F_sd(0,0) = (10/81, 0, 0)")


if __name__ == "__main__":
    curvature(*resistance())
