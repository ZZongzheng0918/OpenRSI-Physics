"""PC-014985. Run with Python 3.8+; no third-party packages or ODE sampling.

Use the expanded damping polynomials. Count and isolate all distinct real
roots on each branch by exact Sturm variations, including repeated roots
and end collisions. Evaluate one-sided signs from derivative jets. Compare
the cycle counts and the regular barriers with the manuscript. This is
a finite arithmetic cross-check, not a proof of flow convergence.
"""
from fractions import Fraction as Q


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def derivative(p):
    return trim(i * p[i] for i in range(1, len(p)))


def value(p, x):
    v = Q(0)
    for c in reversed(p):
        v = x * v + c
    return v


def jet_sign(p, x, side):
    """Sign just to the left (-1) or right (+1) at a rational x."""
    parity = 1
    while p:
        y = value(p, x)
        if y:
            return parity if y > 0 else -parity
        p = derivative(p)
        parity *= side
    raise ValueError("zero polynomial")


def negative_remainder(p, q):
    while len(p) >= len(q):
        c = p[-1] / q[-1]
        rem = list(p)
        offset = len(p) - len(q)
        for j, y in enumerate(q):
            rem[offset + j] -= c * y
        p = trim(rem)
    return tuple(-y for y in p)


def sturm(p):
    chain = [p, derivative(p)]
    while chain[-1]:
        chain.append(negative_remainder(chain[-2], chain[-1]))
    return chain[:-1]


def variations(chain, x, side):
    signs = [jet_sign(p, x, side) for p in chain]
    return sum(s != t for s, t in zip(signs, signs[1:]))


def isolates(p, lo, hi):
    """Disjoint open rational brackets with one distinct root each."""
    chain = sturm(p)

    def visit(l, r, vl, vr):
        count = vl - vr
        if not 0 <= count <= len(p) - 1:
            raise AssertionError((p, l, r, count))
        if count == 0:
            return []
        if count == 1:
            return [(l, r)]
        # An interior nonroot exists among any degree+1 distinct probes.
        for denominator in range(2, len(p) + 2):
            m = l + (r - l) / denominator
            if value(p, m):
                break
        else:
            raise AssertionError("nonzero polynomial has too many roots")
        vm = variations(chain, m, 1)
        return visit(l, m, vl, vm) + visit(m, r, vm, vr)

    return visit(lo, hi, variations(chain, lo, 1), variations(chain, hi, -1))


def hidden_brackets(p, inner):
    # Strictly greater than every root in magnitude by Cauchy's bound.
    upper = 2 + max(abs(c / p[-1]) for c in p[:-1])
    lo, hi = (Q(0), Q(1)) if inner else (Q(1), upper)
    marks = isolates(p, lo, hi)
    return [(l, r) for i, (l, r) in enumerate(marks)
            if i > 0 and (not inner or i + 1 < len(marks))
            and jet_sign(p, l, 1) < 0 and jet_sign(p, r, -1) > 0]


def check(actual, expected, context):
    if actual != expected:
        raise AssertionError((actual, expected, context))


def quadratic(a, mu):
    return a*a - mu, -2*a, Q(1)


def quartic(mu):
    # Expanded independently, coefficients in increasing powers of energy.
    return (Q(24, 125) - Q(6, 5)*mu, -Q(172, 125) + Q(13, 5)*mu,
            Q(86, 25) - mu, -Q(17, 5), Q(1))


def probes(events):
    points = {Q(n, 23) for n in range(-8, 98)}
    for x in events:
        for h in [Q(0), Q(1, 997), Q(1, 2**32)]:
            points.update([x, x + h, x - h])
    return sorted(points)


def run():
    n = 0
    for a in map(Q, ["1001/1000", "6/5", "3/2", "2", "5/2", "17/3"]):
        boundary = (a - 1)**2
        for mu in probes([Q(0), boundary, a*a]):
            p = quadratic(a, mu)
            inside = 2 * len(hidden_brackets(p, True))
            outside = len(hidden_brackets(p, False))
            check((inside, outside), (0, int(0 < mu < boundary)), (a, mu))
            n += 1
    print("Quadratic family, rational parameter pairs checked:", n)

    events = [Q(0), Q(1, 25), Q(4, 25), Q(9, 25), Q(64, 25)]
    points = probes(events)
    c, d = Q(3, 5), Q(2)
    for mu in points:
        p = quartic(mu)
        inside, outside = hidden_brackets(p, True), hidden_brackets(p, False)
        # Compare with the predicted identity of each attracting mark.
        expected = (2 * int(0 < mu < events[2] and mu != events[1]),
                    int(events[3] < mu and mu != events[4]))
        check((2*len(inside), len(outside)), expected, mu)
        for l, r in inside:
            check(l < c < r, mu > events[1], ("inner fixed mark", mu))
        for l, r in outside:
            check(l < d < r, mu < events[4], ("outer fixed mark", mu))
        if mu in events:
            print("Quartic endpoint", str(mu).rjust(5), "hidden cycles:", sum(expected))
    print("Quartic family, rational parameters checked:", len(points))

    # A repeated zero can separate without being repelling on both sides.
    # (E-2)^2(E-3) gives a hidden outer attractor, while moving that
    # repeated zero to the branch end, (E-1)^2(E-3), removes hiddenness.
    for root in [Q(1), Q(2)]:
        p = (-3*root**2, root**2 + 6*root, -3 - 2*root, Q(1))
        check(len(hidden_brackets(p, False)), int(root > 1), root)
    print("Repeated root on a regular oval versus saddle endpoint: PASS")
    print("All exact checks passed.")


if __name__ == "__main__":
    run()
