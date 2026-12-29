"""Exact six-edge polynomial certificate. Python 3.7+, standard library only.

Each polynomial is a dictionary from exponent tuples to integer coefficients.
The six variables are positive lengths L[0], ..., L[5].
"""

from itertools import combinations


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def constant(n):
    return {(0,) * 6: n} if n else {}


def combine(*polynomials):
    result = {}
    for poly in polynomials:
        for m, c in poly.items():
            result[m] = result.get(m, 0) + c
    return {m: c for m, c in result.items() if c}


def mul(*polynomials):
    result = constant(1)
    for poly in polynomials:
        updated = {}
        for m, c in result.items():
            for n, d in poly.items():
                monomial = tuple(a + b for a, b in zip(m, n))
                updated[monomial] = updated.get(monomial, 0) + c * d
        result = {m: c for m, c in updated.items() if c}
    return result


def diff(poly, other):
    return combine(poly, {m: -c for m, c in other.items()})


def dot(x, y):
    return combine(*(mul(a, b) for a, b in zip(x, y)))


def certify(emit=None):
    L = [{tuple(int(j == k) for k in range(6)): 1} for j in range(6)]
    t = [combine(*L[:j]) for j in range(7)]
    H = [combine(L[i], L[i + 1]) for i in range(5)]
    B = [combine(*t[i:i + 3]) for i in range(5)]
    G = [mul(a, b) for a, b in zip(H, B)]
    T = [combine(t[j + 1], t[j + 2]) for j in range(4)]

    def cofactor(i, j):
        if i in (j, j + 1):
            return {}
        r, s = sorted(set(range(5)) - {i, j, j + 1})
        perm = [i, j, j + 1, r, s]
        sign = (-1) ** sum(a > b for a, b in combinations(perm, 2))
        return mul(constant(sign), H[r], H[s], diff(B[s], B[r]))

    X = [combine(*(cofactor(i, j) for j in range(4))) for i in range(5)]
    Y = [combine(*(mul(T[j], cofactor(i, j)) for j in range(4)))
         for i in range(5)]
    require([sum(x.values()) for x in X] == [60, -72, 24, -72, 60],
            "X at equal lengths")
    require([sum(y.values()) for y in Y] == [420, -552, 144, -312, 300],
            "Y at equal lengths")
    for vector in (X, Y):
        for constraint in (H, G):
            require(not dot(vector, constraint), "moment restriction")
    C = [diff(mul(X[j], Y[j + 1]), mul(Y[j], X[j + 1])) for j in range(4)]
    require(not combine(*C) and not dot(T, C), "area restrictions")
    D = dot(C, [combine(X[j], X[j + 1]) for j in range(4)])
    require(all(sum(m) == 10 for m in D), "homogeneous degree")
    if emit is not None:
        emit('alternate cubic',D)
    require(len(D) == 1515, "number of nonzero coefficients")
    require(all(c < 0 for c in D.values()), "strict coefficient signs")
    require((min(D.values()), max(D.values())) == (-2252, -1), "range")
    require(sum(D.values()) == -207360, "D at equal lengths")
    print("Moment and area polynomial identities hold exactly.")
    print("D: degree 10, 1515 nonzero coefficients, all negative, range [-2252,-1].")
    print("D(1,1,1,1,1,1) = -207360.")


if __name__ == "__main__":
    certify()
