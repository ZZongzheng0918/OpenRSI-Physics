"""Independent exact check of both qutrit designs. Python 3.7+, no packages."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial


# The basis monomial for mask m uses sqrt(2), sqrt(3), i in bits 0,1,2.
def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def add(*xs):
    c = Counter()
    for x in xs:
        c.update(x)
    return {k: v for k, v in c.items() if v}


def scale(q, x):
    return {k: q*v for k, v in x.items() if q*v}


def mul(a, b):
    r = Counter()
    for k, u in a.items():
        for l, v in b.items():
            t = k & l
            r[k ^ l] += u*v*(2 if t & 1 else 1)*(3 if t & 2 else 1)*(-1 if t & 4 else 1)
    return {k: v for k, v in r.items() if v}


def bar(x):
    return {k: -v if k & 4 else v for k, v in x.items()}


zero, one, r2, r3, ii = {}, {0: 1}, {1: 1}, {2: 1}, {4: 1}
c = {0: F(-1, 2), 6: F(1, 2)}
cube = [one, c, bar(c)]
four = [one, ii, scale(-1, one), scale(-1, ii)]
axes = [(one, zero, zero), (zero, one, zero), (zero, zero, one)]

# Each triple consists of a weight, an unnormalized vector and its norm squared.
def design21():
    for z in cube:
        x = (zero, one, scale(-1, z))
        for k in range(3):
            yield F(2, 45), x[k:]+x[:k], 2
    for x in axes:
        yield F(1, 20), x, 1
    for z, w in product(cube, repeat=2):
        yield F(1, 20), (one, z, w), 3


def design23():
    for x, d in zip(axes, [18, 18, 48]):
        yield F(1, d), x, 1
    for z, w in product(cube, four):
        yield F(25, 48*12), (mul(r2, z), mul(r2, w), one), 5
    for w in four:
        yield F(25, 144*4), (zero, mul(r2, w), r3), 5
    a = {2: F(1, 3), 7: F(1, 3)}
    b = {2: F(-1, 2), 4: F(1, 2)}
    for z, p in [(a, F(3, 10)), (b, F(1, 5))]:
        for phase in (z, bar(z)):
            yield F(25, 144)*p, (mul(r2, phase), zero, r3), 5


def dot(x, y):
    return add(*(mul(bar(a), b) for a, b in zip(x, y)))


def multi(t):
    return tuple(t.count(k) for k in range(3))


def expected(t, u):
    a, b, c = multi(t)
    if (a, b, c) != multi(u):
        return zero
    return {0: F(factorial(a)*factorial(b)*factorial(c), 60)}


def check(rows, n, saturated):
    require(len(rows) == n and sum(q for q, _, _ in rows) == 1, 'support or mass')
    require(sum(q == F(1, 18) for q, _, _ in rows) == saturated, 'saturation')
    for q, x, d in rows:
        require(0 < q <= F(1, 18) and dot(x, x) == {0: d}, 'weight or norm')
    pairs = 0
    for (_, x, d), (_, y, e) in combinations(rows, 2):
        require(mul(dot(x, y), dot(y, x)) != {0: d*e}, 'repeated ray')
        pairs += 1
    idx = list(product(range(3), repeat=3))
    vals = [(q/d**3, [mul(mul(x[a], x[b]), x[c]) for a, b, c in idx])
            for q, x, d in rows]
    for j, t in enumerate(idx):
        for k, u in enumerate(idx):
            v = add(*(scale(q, mul(y[j], bar(y[k]))) for q, y in vals))
            require(v == expected(t, u), ('third moment', t, u, v))
            # The Haar score for u_guess=e1 from the fourth moment, against
            # (1 + occupation of e1)*Pi_3/60 on the ordered triples.
            alpha = multi(t + (0,))
            a, b, c = alpha
            h = F(factorial(a)*factorial(b)*factorial(c), 360) if alpha == multi(u+(0,)) else 0
            require(scale(h, one) == scale(F(1+t.count(0), 6), v), 'score')
    print('n=%d: %d distinct pairs, %d saturated, 729 tensor and 729 score entries exact'
          % (n, pairs, saturated))


def characters():
    indices = [(i, j) for i, j in product(range(4), repeat=2) if 1 <= i+j <= 4]
    exc = []
    for p, q in combinations(indices, 2):
        a, b = (x-y for x, y in zip(p, q))
        require(0 < max(abs(a), abs(b), abs(a+b)) <= 3, 'hexagon')
        if a*b == 0 and max(abs(a), abs(b)) == 3:
            exc.append((p, q))
    require(len(indices) == 12 and exc == [((0, 1), (3, 1)), ((1, 0), (1, 3))], 'pairs')
    print('12 characters, 66 differences, exceptional pairs:', exc)


if __name__ == '__main__':
    characters()
    check(list(design21()), 21, 0)
    rows23 = list(design23())
    check(rows23, 23, 2)
    # Preserve all weights and squared moduli but rotate only E1 by -1.
    bad = [(q, (scale(-1, x[0]), zero, r3), d)
           if d == 5 and not x[1] else (q, x, d) for q, x, d in rows23]
    try:
        check(bad, 23, 2)
    except ArithmeticError as e:
        require(e.args[0][:3] == ('third moment', (0, 0, 0), (2, 2, 2)), 'negative control')
        print('negative control: rotating E1 alone breaks the predicted pure-cube moment')
    else:
        raise AssertionError('mutant accepted')
