"""Exact auxiliary checks for PC-91293. Requires Python >= 3.7, standard library.

No optimization, symbolic packages or data files. The dimension and rigidity
arguments are proved in proof.md, not inferred by this calculation.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def check(statement, message):
    if not statement:
        raise ArithmeticError(message)


def triples(degree):
    return [(i, j, degree - i - j)
            for i in range(degree + 1) for j in range(degree + 1 - i)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def haar(a, b):
    if a != b:
        return F(0)
    return F(2 * factorial(a[0]) * factorial(a[1]) * factorial(a[2]),
             factorial(2 + sum(a)))


def kernel():
    # basis f_(a,b)(x)=x^a conj(x)^b, |a|=2, |b|=1
    es = triples(1)
    basis = list(product(triples(2), es))
    gram = [[haar(add(b, c), add(a, d)) for c, d in basis]
            for a, b in basis]
    # K_s(x) = sum C_ij f_i(x) conj(f_j(s)).
    # Homogenize the second term by both ||x||^2 and ||s||^2.
    C = [[0 for _ in basis] for _ in basis]
    for a, b, c in product(es, repeat=3):
        i = basis.index((add(a, b), c))
        C[i][i] += 30
        j = basis.index((add(a, b), b))
        k = basis.index((add(a, c), c))
        C[j][k] -= 12
    for i, j in product(range(18), repeat=2):
        check(sum(C[i][k] * gram[k][j] for k in range(18)) == int(i == j),
              f"C G entry {i},{j}")
    print("Reproducing kernel: all 324 entries of C G = I_18.")


def saturation():
    cap, u = F(1, 18), F(2, 5)
    orth = 1 - cap - (F(1, 3) - cap) / u
    check(orth == F(1, 4), "orthogonal mass")
    mass = {}
    for t in [u, F(0)]:
        both = ((1 + t) / 12 - 2 * cap * t) / (u * u)
        if t:
            both += 2 * cap
        meet = 2 * orth - (1 - both)
        mass[t] = (both, meet)
    check(mass[u] == (F(9, 16), F(1, 16)), "nonorthogonal saturation")
    check(mass[u][1] > cap, "nonorthogonal pair contradiction")
    both, meet = mass[0]
    check((both, meet) == (F(25, 48), F(1, 48)), "orthogonal saturation")
    check(meet + 4 * cap < orth, "each set needs at least six nodes")
    check(both > (20 - (6 + 6 - 1)) * cap, "orthogonal pair contradiction")
    print("Saturated pairs: common orthogonal masses 1/16 and 1/48, both excluded for n <= 20.")
    D = (18, -12, -12)
    check(all(x + y != 0 for x, y in product(D, repeat=2)), "Sylvester map")
    check(1 - cap > F(2 * 3, 12), "last Haar contradiction")
    print("Diagonal sums are nonzero. The final lower bound 17/18 exceeds 1/2.")


# Arithmetic in Q[w]/(w^2+w+1). Each pair is a+b*w.
ZERO = (0, 0)
ONE = (1, 0)
ROOTS = [ONE, (0, 1), (-1, -1)]


def plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def conj(x):
    return (x[0] - x[1], -x[1])


def dot(x, y):
    result = ZERO
    for a, b in zip(x, y):
        result = plus(result, mul(conj(a), b))
    return result


def monomial(x, alpha):
    ans = ONE
    for a, k in zip(x, alpha):
        for _ in range(k):
            ans = mul(ans, a)
    return ans


def attainment():
    # Use unnormalized rays and divide by the cube of the squared length.
    nodes = []
    for root in ROOTS:
        v = [ZERO, ONE, mul((-1, 0), root)]
        for k in range(3):
            nodes.append((v[k:] + v[:k], F(2, 45)))
    for k in range(3):
        nodes.append(([ONE if i == k else ZERO for i in range(3)], F(1, 20)))
    for a, b in product(ROOTS, repeat=2):
        nodes.append(([ONE, a, b], F(1, 20)))
    check(len(nodes) == 21 and sum(w for v, w in nodes) == 1, "normalization")
    check(all(w > 0 and dot(v, v)[0] > 0 for v, w in nodes), "positive weights")
    for (x, _), (y, _) in combinations(nodes, 2):
        check(mul(dot(x, y), dot(y, x)) != mul(dot(x, x), dot(y, y)),
              "repeated ray")
    for a, b in product(triples(3), repeat=2):
        s = ZERO
        for x, w in nodes:
            term = mul(monomial(x, a), conj(monomial(x, b)))
            s = plus(s, mul((w / dot(x, x)[0] ** 3, 0), term))
        check(s == (haar(a, b), 0), f"moment {a},{b}")
    print("Attainment: 21 distinct weighted rays, 210 pair tests, 100 Haar moments.")


if __name__ == "__main__":
    kernel()
    saturation()
    attainment()
