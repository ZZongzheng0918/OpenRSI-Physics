"""Independent heat and projection checks for PC-90962 issue 9471.

Run python -I -B heat_check.py path/to/submission on the submitted JSON files.
Only python-flint 0.9.0 is required. No imports from the submission.
"""
from collections import namedtuple
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Assertions required.")
ctx.prec = 128
data_dir = (Path(sys.argv[1]) if len(sys.argv) > 1 else
            Path(__file__).resolve().parents[1] / "submission")
hashes = {
    "stronger": "b70a942c759473f76e0995c6f11319ddf39ab71cd2961c940de12461ccb65a0b",
    "curvature": "386073ea9b48e894c4dbdda2d40d8b8a15556c03b42fb92cb36562a1a5287090",
    "heat_extra": "34b57c9ded6f8f41579a992ace97860dfd015cbd91d0091b6465f0fdbd80e294",
}
PI, ROOT = A.pi(), A(2).sqrt()
ONE = A(1)
COST = [1, 16, 3, 30]  # upper bounds on |(u d/du)^2 f_i|
Row = namedtuple("Row", "center c a terms b0 b1 b2")


def read_rows(name):
    # Frequency labels discarded. Only the half-angle center is needed.
    raw = (data_dir / (name + ".json")).read_bytes()
    assert sha256(raw).hexdigest() == hashes[name]
    for _, _, j, m, *rest in json.loads(raw):
        if name == "heat_extra":
            c, a, terms = rest
        else:
            (c, a, pairs), = rest
            terms = [(int(p < 0), abs(p), w) for p, w in pairs]
        assert c > 0 and a >= 0 and 0 <= j < m <= 1024
        assert all(0 <= f <= 3 and 10 <= p <= 400 and w > 0 for f, p, w in terms)
        c, a = A(c) / 10**7, A(a) / 10**7
        terms = [(f, p, A(w) / 10**7) for f, p, w in terms]
        b0, b1, b2 = c, A(0), A(0)
        for f, p, w in terms:
            if f == 1:
                continue
            b0 += w
            b1 -= (1 if f == 2 else 2) * A("1.128375") * w * p / 100
            if f == 0:
                b2 += A("1.387") * w * p**2 / 10000
        yield Row((j + m) << 21, c, a, terms, b0, b1, b2)


def spectral(row):
    # Independent secants in log y. The samples are not the original grid.
    b = A(row.center) / 2**32
    cos, sin = (1 - b*b)/(1 + b*b), 2*b/(1 + b*b)
    M = ONE/2 + sum(COST[f]*w for f, p, w in row.terms)
    terms = [(f, A(p*p)/10000, w) for f, p, w in row.terms]
    eps = ONE / 2**24
    small = row.c + row.a/eps
    large = row.c
    for f, z, w in terms:
        if f != 1:
            small += w*(1-z*eps)
        if f in (1, 3):
            large -= w*A("1e-70")
    assert small > cos + eps*sin and large > eps
    def gap(y):
        val = row.c + row.a/y - (cos + sin*y)/(1 + y*y)
        for f, z, w in terms:
            u = z*y
            e = (-u).exp()
            if f == 1:
                e *= u*(ONE/2-u)
            elif f == 2:
                e *= 1+u
            elif f == 3:
                e *= 1+u-2*u*u
            val += w*e
        assert val > 0
        return val

    def visit(l, r, gl, gr, h2over8, depth):
        cost = h2over8*(M + row.a/l)
        if gl > cost and gr > cost:
            return 1
        assert depth < 26
        mid = (l*r).sqrt()
        gm = gap(mid)
        return (visit(l, mid, gl, gm, h2over8/4, depth+1) +
                visit(mid, r, gm, gr, h2over8/4, depth+1))
    return visit(eps, 1/eps, gap(eps), gap(1/eps), (48*A(2).log())**2/8, 0)


def disk(k):
    # Truncated ratio, 81 positive weights. This is increasing in k.
    den, num, factor = ONE, A(0), ONE
    q = (k/2)**4
    for j in range(1, 81):
        factor *= q / (j*j*(2*j-1)*(2*j))
        den += factor
        num += factor*j/(j+1)
    return (num/den).sqrt()


def cover(rows, x0, x1, target, kind, rmax=0):
    # Rigorously cover the full half-angle parameter on every accepted x cell.
    # kind 0 = (20), 1 = (23), 2 = (E1).
    H = 2**32
    def visit(l, r, depth):
        B = disk(target(l))
        assert B > 0
        savings = {}
        def adjust(f, p):
            if (f, p) in savings:
                return savings[f, p]
            z = A(p)/(100*l)
            w = A(p)/(100*r)
            if kind == 1:
                den = 1-A("2.257")*z
                ans = A(0)
                if den > 0:
                    e = A("0.730")-A("0.115")/den
                    if e > 0:
                        ans = -w*w*e/2
            else:
                def T(t):
                    return A("1.129")*t*(1+t*t)/(2+t*t)*(-1/(t*t)).exp()
                if f == 1:
                    U = A("0.847")*z**3*(-1/(z*z)).exp()
                    gain = (w/rmax)**2 - T(2*z) - U
                    ans = -gain/2 if gain > 0 else A(0)
                else:
                    ans = T(z if f == 2 else 2*z)
            savings[f, p] = ans
            return ans
        arcs = []
        for row in rows:
            def base(x):
                return row.b0 + row.b1/x + row.b2/(x*x) + row.a*x*x/6
            upper = max(base(l).upper(), base(r).upper())
            if kind:
                upper += sum(w*adjust(f, p) for f, p, w in row.terms if f)
            center = row.center
            b = A(center)/H
            # cos(2 arctan(t) - 2 arctan(b)) >= 1-2(t-b)^2/(1+b^2)
            rad2 = (1 - upper/B)*(1+b*b)/2
            if rad2 > 0:
                R = int((H*rad2.sqrt()).lower().floor().unique_fmpz())-1
                if R >= 0:
                    assert B*(1-2*(A(R)/H)**2/(1+b*b)) > upper
                    arcs.append((center-R, center+R))
        reach = 0
        for lo, hi in sorted(arcs):
            if lo > reach:
                break
            reach = max(reach, hi)
            if reach >= H:
                return 1
        assert depth < 25, (l, r, reach)
        mid = (l+r)/2
        return visit(l, mid, depth+1)+visit(mid, r, depth+1)
    return visit(A(x0), A(x1), 0)


def exit_test():
    # Independent exit-time quadrature with exact exp(-t) cell integrals.
    n, steps = 700, 91
    def cap(t):
        # First three positive terms in |I_0(z h)|^2
        return (1 + t**4/8 + t**8/1536).rsqrt()
    integral = A(-6).exp()*cap(A(6))
    for j in reversed(range(6*n)):
        l, h = A(j)/n, A(j+1)/n
        sup = cap(l)
        if 5*j < 9*n:
            u, c = PI/4+l, PI/4+h+A("0.09")
            assert c+u < 2*PI
            # Equal subdivisions of [0,u] in the angle.
            prev, bound = ONE, u.cos()
            for a in range(1, steps+1):
                y = u*a/steps
                prob = (h/(2*(2*PI-c-y)).sqrt()).erf()
                here = y.cos()
                bound += (prev-here)*prob
                prev = here
            if bound < sup:
                sup = bound
        assert sup > 0
        integral += ((-l).exp()-(-h).exp())*sup
        if j < n:
            assert integral < A("0.462")*(1-h/10)**2
    assert (-ONE).exp() < A("0.462")*A("0.9")**2
    assert 100*A(-9).exp() < A("0.462")
    assert 10*A(-9).exp()/A("0.74") < A("0.002")
    R, K = A("1.06"), A(125)/6
    X = K/R
    assert R/(R+(R*R-1).sqrt()) > A("0.74")
    assert A("0.74")*X/ROOT > 10
    error = ROOT/X+2*ROOT/(X*X)
    assert error/(1-error) < A(".09")
    assert 1/(1-ROOT/X) < A("1.078")
    W = (2*K.sqrt()*(-(K-1)/ROOT).exp() +
         (2*K).sqrt()/4*(-K/(2*ROOT)).exp() +
         (-K/(5*ROOT)).exp()/K + ROOT/(4*K)*(A(5)/4)**(A(3)/2))
    assert W < A(".03")
    assert R*R*(A("1.078")+2*ROOT*A(".464"))-A(".94") < 5*ROOT/4
    print("exit: PASS", 6*n, "cells,", steps, "levels, .462 and .464 bounds")


def elementary():
    assert A("1.128375") < 2/PI.sqrt() < A("1.129")
    assert A("1.5")/PI.sqrt() < A("0.847")
    assert 2*A(2).log() < A("1.387")
    assert 2*A(2).log() - 4/PI < A(".115")
    assert 4/PI.sqrt() < A("2.257") and ONE/A("1.17")**2 > A(".730")
    assert 2*200**2*A(-200).exp() < A("1e-70") and 2**24 > 100*200
    poly = [[0,2,2], [0,1,11,11,2], [0,0,4,2], [0,0,20,22,4]]
    for weights, cap in zip(poly, COST):
        assert sum(w*(j/A(1).exp())**j/2 for j,w in enumerate(weights) if w) < cap
    assert 35*117**4 > 64*100**4
    assert ONE/(1-ROOT/36)+2*ROOT < A("3.88")
    r = A("1.064")
    assert ROOT*A("2.45") > A("3.88")*r*r - A(".94")
    assert 36*r*(r-1) > A("2.45") and 36*ROOT > 2*A("3.88")
    assert (A("2.25")*A("1.17"))**2 < A(29)/4
    assert (A("2.4")*A("1.12"))**2 < A(29)/4
    assert 40*A("1.06")*A(".06") > A("2.45")
    assert (A("3.5")*A("1.06"))**2 < 14
    assert (7*A("1.055"))**2 < 55 and (10*A("1.03"))**2 < 107
    assert 41*A("1.03")*A(".03") > A("1.25")
    assert A(".285")/A("1.055") > A(".27")


def threshold(r, shift=0):
    if not shift:
        return lambda x: A(r)*x
    return lambda x: min((A(r)*x).lower(), (x+A(shift)).lower())


def main():
    elementary()
    print("elementary: PASS")
    tables = {}
    for name in hashes:
        rows = list(read_rows(name))
        tables[name] = rows
        count = sum(spectral(row) for row in rows)
        print(name, len(rows), "rows: PASS", count, "logarithmic spectral cells, both tails")
    print("global: PASS", cover(tables["stronger"], 1, 36, threshold("1.17", 2), 0))
    print("curvature: PASS", cover(tables["curvature"], "2.25", 17, threshold("1.12"), 1))
    heat = tables["heat_extra"]
    for l, r in [("1.06", "1.07"), ("1.07", "1.12")]:
        print("heat:", l, r, "PASS", cover(heat, "2.4", 40, threshold(l), 2, A(r)))
    for left, right, ratio, add in [
        ("3.5", 7, "1.055", ".27"), (7, 10, "1.03", ".27"),
        (10, 24, "1.02", ".27"), (24, 34, "1.02", 0), (34, 41, "1.03", 0)
    ]:
        print("angles:", left, right, "PASS",
              cover(heat, left, right, threshold(ratio, add), 2, A("1.06")))
    exit_test()
    print("PASS all heat, perimeter and joint frequency-perimeter certificates")


if __name__ == "__main__":
    main()
