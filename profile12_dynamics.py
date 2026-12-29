"""PC-91313. Independent dynamics-to-polynomials check, standard Python 3.12.

Run: python -I -B profile12_dynamics.py

Recompute the derivative of the storage in the main proof, keeping the
J, K, L and W equations separate. Extract X and Z by evaluating the
affine function of 1/D^2 at D=1 and D=2. Use the lower bound on the
history term, not an equality assumption about the past profile.

All calculations use exact rationals. The comparison uses a Cartesian
grid of 7 x 5 x 4 x 3 distinct nodes. After the 1/p terms cancel in the
storage derivative, X and Z are polynomials of coordinate degrees at
most (6,4,3,2), as explained below. This is an algebraic check of the
reduction. The ODE identities, geometry and sign certificates are
separate parts of the proof.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re
import runpy


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def gram_inverse():
    """Build the rational Gram majorant and invert by cofactors."""
    moments = []
    for j in range(5):
        partial = sum(F(2, 3)**k / (k+j+1) for k in range(100)) / 3
        moments.append(F((partial * 10**12) // 1, 10**12))
    q = ((F(2, 3), 0, 0), (F(2, 3), -1, 0), (F(2, 3), -3, F(12, 5)))
    M = [[sum(q[i][k]*q[j][r]*moments[k+r]
              for k in range(3) for r in range(3)) + F(3*(i == j), 10**10)
          for j in range(3)] for i in range(3)]

    def cofactor(i, j):
        a, b = [t for t in range(3) if t != i]
        c, d = [t for t in range(3) if t != j]
        return (-1)**(i+j) * (M[a][c]*M[b][d] - M[a][d]*M[b][c])

    det = sum(M[0][i]*cofactor(0, i) for i in range(3))
    check(M[0][0] > 0 and cofactor(2, 2) > 0 and det > 0, "Gram pivots")
    return [[cofactor(j, i)/det for j in range(3)] for i in range(3)]


def raw(s, t, r, w, coeff, H, p):
    """Use the physical ODEs, without the normalized U_d,V_d formulas."""
    L = F(3, 2)*s
    a = (1+3*t)/4
    b = 2*a + (r-1)/2
    c = ((2*w-1)/8 - a + 3*b/2)/6
    J, K, K2 = L*a, L**2*b/4, L**3*c

    # w_y = g, hence K = integral v*g^2 dy and K2 = integral v^2*g^2 dy.
    # At fixed y: vdot = 1/p - v^2 and gdot = -2*v*g.
    # The moving endpoint contributes zero to K since v(x,x) = 0.
    Ldot = 1/p - L**2
    Jdot = 1/p - 4*K
    Kdot = J/p - (1+2*2)*K2
    U = 3*(J-L) + 1
    V = F(3, 2) + 6*((1-L)*(J-L)+K-L**2/2)
    Udot = 3*(Jdot-Ldot)
    Vdot = 6*((1-L)*(Jdot-Ldot)-Ldot*(J-L)+Kdot-L*Ldot)

    # Monomial exponents in the order of the storage coefficients.
    psi = ((0, 1), (1, 0), (0, 2), (1, 1), (2, 0))
    phi = psi[2:] + ((0, 3), (1, 2), (2, 1), (3, 0))

    def derivative(offset, monomials):
        ans = F(0)
        for k, (i, j) in enumerate(monomials):
            if i:
                ans += coeff[offset+k]*i*U**(i-1)*V**j*Udot
            if j:
                ans += coeff[offset+k]*j*U**i*V**(j-1)*Vdot
        return ans

    Tdot = derivative(8, psi)
    Fdot = derivative(1, phi)
    T = F(3, 4) + sum(coeff[8+k]*U**i*V**j for k, (i, j) in enumerate(psi))

    # z_* is the shifted Legendre moment vector of
    # g(Lt) - 2Lt + (2L-1)t^2. Integrate in xi = 1-t using
    # int xi^j (1-xi) dxi = 1/((j+1)(j+2)) and the corresponding
    # identity for (1-xi)^2.
    moments = [a, b/4, c]
    z = [sum(d*(moments[j] - F(2, j+1)*L/(j+2)
                + (2*L-1)*F(2, j+1)/(j+2)/(j+3))
             for j, d in enumerate(poly))
         for poly in ((1,), (-1, 2), (1, -6, 6))]
    lower = coeff[0]*L**2*(sum(z[j]*z[k]*H[j][k]
                               for j in range(3) for k in range(3))
                            - (L-1)**2/2)

    def residual(D):
        W = J/D**2
        Wdot = 3-2*L-W/(p*J)
        Ydot = Wdot*J+W*Jdot
        # Replace c_0 Bdot by -lower, an upper bound.
        Sdot = ((Ldot-Jdot)/2 + T*Ydot + (W*J-F(4, 9))*Tdot
                + Fdot - lower)
        return -Sdot - L**2

    # residual(D) = L^3 X/(2D^2) - 3L Z/2.
    one = residual(1)
    X = (one-residual(2))*8/(3*L**3)
    Z = (L**3*X/2-one)*2/(3*L)
    return X, Z


def main():
    here = Path(__file__).resolve().parent
    reference = runpy.run_path(str(here/'profile11_net.py'))
    proof = (here/'profile11_full.md').read_text(encoding='utf-8')
    coeff = list(map(F, re.findall(r'-?\d\.\d{7}', proof)))
    check(len(coeff) == 13 and coeff == reference['x'], "storage coefficients")
    H = gram_inverse()
    check(H == reference['H'], "Gram inverse")
    print("PASS storage coefficients and rational Gram inverse by cofactors")

    # After cancellation of 1/p, U,V have L-degrees <=1,2. Their
    # derivatives have factors L^2 and degrees <=2,3. Thus Tdot and
    # Fdot have L-degrees <=5,7. In residual(D) the coefficient of
    # 1/D^2 has a factor L^3, the constant term a factor L. Dividing
    # out leaves L-degrees <=4,6. U,V and their derivatives are affine
    # in the last three coordinates. U,V do not use the last, and
    # U,J do not use the third. Only Vdot and the quadratic Gram form
    # depend on the last coordinate. This gives bounds (6,4,3,2).
    degrees = (6, 4, 3, 2)
    polys = reference['polys']()
    terms = []
    for poly in polys:
        row = []
        for key, value in poly.x.items():
            powers = tuple((key // 64**j) % 64 for j in range(4))
            check(0 <= key < 64**4 and all(i <= d for i, d in zip(powers, degrees)),
                  "exterior degrees")
            row.append((powers, value))
        terms.append(row)

    count = 0
    for i, j, k, l in product(range(7), range(5), range(4), range(3)):
        point = (F(i+1, 8), F(j, 4), F(k, 3), F(l, 2))
        values = raw(*point, coeff, H, F(7, 4))
        # At fixed spatial moments the storage derivative is affine
        # in 1/p, so two profiles' instantaneous p values suffice.
        check(values == raw(*point, coeff, H, F(1, 2)), "cancellation of 1/p")
        tab = [[a**r for r in range(d+1)] for a, d in zip(point, degrees)]
        for m in range(2):
            value = sum(v*tab[0][a]*tab[1][b]*tab[2][c]*tab[3][d]
                        for (a, b, c, d), v in terms[m])
            check(values[m]*polys[m].q == value, "dynamics polynomial")
        count += 1
    check(count == 420, "grid count")
    print("PASS cancellation of 1/p using Kdot = J/p - 5 K2")
    print("PASS raw storage derivative to exterior X,Z on 420 exact tensor nodes")


if __name__ == '__main__':
    main()
