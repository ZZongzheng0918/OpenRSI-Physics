"""Exact finite adversarial tests of parameter choices, separate from the v64 tables."""
from fractions import Fraction as F
from math import ceil, floor

if not __debug__:
    raise SystemExit("Run without -O")


def critical():
    # Check every layer at modest depths, then the ends and kinks of very deep meshes.
    rows = cap_equal = 0
    for n in [*range(129), 1000, 10**6, 10**12]:
        k = n + 2
        a, nxt, v = F(2, k), F(2, k+1), F(2, k+2)
        assert v == a/(1+a) and v < nxt < a
        B, lam, xi = 1+v, 1+3*v/4, v*v/100
        assert k*v/4 == (1-v)/2
        assert B-B/2-lam/2 == v/8 and 1+B-5*lam/2+B/2 == -3*v/8
        # The short-window cutoff is at x=(1-v)/2-1/8.
        # The maximum in omega switches at x=(1-2v)/3.
        cuts = [0, k-1, k-1/(2*v), 4*(1-2*v)/(3*v)]
        ids = range(k) if n <= 128 else sorted({
            floor(z)+t for z in cuts for t in range(-1,3) if 0 <= floor(z)+t < k})
        for i in ids:
            rows += 1
            x = i*v/4
            tau, m = 1-x, 2*(v+x-xi)
            d = tau-xi
            w = max(xi, d-m)
            h = v*(1-v-2*x)+xi
            small = max(0, h-xi-v/4)+xi
            assert 0 < m < B and 0 < w < 1 and 0 < small <= h < v
            assert 2*(B-d)-m == 4*xi and tau+m/2 == B-xi
            assert d-w <= m and B+d-2 < m
            assert (1+a)*w < B and d+a*w < B
            assert d-(1+h-m/2) == v*v+2*v*x-3*xi > 0
            assert tau-v/4-(1+small-m/2) > 0
            assert h > max(0, tau-(1-v)*(B-m)-m/2)
            assert small > max(0, tau-v/4-(1-v)*(B-m)-m/2)
            cap = B/2-h-m/2
            assert cap == (1-2*v)*((1-v)/2-x) >= 0
            assert (cap == 0) == (n == 0)
            cap_equal += int(cap == 0)
    assert cap_equal == 2
    print("delay layers:", rows, "non-strict cap equalities:", cap_equal)
    kappas = [F(3), F(1), F(99,100), F(3,10), F(1,10), F(1,1000), F(1,10**16)]
    for kap in kappas:
        q = max(3, ceil(3/kap))
        a = F(2, 3*q+2)
        assert 5*a/4 < F(1,q) and F(3,3+q) < kap
        assert F(5,4)*2 < 3 and min(F(5,4), 6*F(5,4)) > 1
        assert 3*q < 4*q+2-q
        assert -3*(4*q+3)+F(5,2)*(4*q+3) == -F(4*q+3,2)
        assert F(3,3+q)*(1+F(q,3)) == 1
    print("critical exponent choices:", len(kappas), "smallest kappa:", min(kappas))


def subcritical():
    # Choose q after theta, including targets arbitrarily close on the scale of this test.
    us = {F(i,2000) for i in range(1,1000)}
    us.update([F(1,3), F(1,10**12), F(1,2)-F(1,10**12)])
    count = 0
    for u in sorted(us):
        p, b, sig = 1+u, F(1,2)-u, F(1,2)+u
        low = u/(1-u)
        g = min(p/(2*(1-u)), (2+4*u)/(5*(1-u)))
        end = min(g,u*p/(b-u*u)) if b>u*u else g
        inf = max((b-u*u)/p, b/(p+u*g))
        assert 0 < low < end and inf == b/(p+u*end) < b
        if u == F(1,4):
            assert inf == F(5,29)
        if u == F(1,3):
            assert inf == F(1,10)
        for target in ((inf+b)/2, inf+F(1,10**15)):
            count += 1
            q = (max(low,(b/target-p)/u)+end)/2
            assert low < q < end and b/(p+u*q) < target
            delta = min(p+u*z-b*z/u for z in (low,q))
            assert delta > 0
            parts = floor(2*(2*b+u)*(q-low)/delta)+1
            e = (q-low)/parts
            eta = e/8
            eps = (e-eta)/(2*(q/u+eta))
            assert (2*b+u)*e < delta/2 and 0 < eps < 1
            # Affine constraints. Only the endpoints are needed, even for tiny mesh.
            for z in (low+e,q):
                ai = z/u+2*e
                assert b*ai-u*(z-e) < p-delta/2
                assert -ai+(1+eps)*(z/u+eta) < -e
                assert e/u-2*e+eta > 0 and z/u-1-z > 0

            def margins(t):
                return (p*t-2*q, (p+1)*t-1-5*q/2, sig*t-q,
                        sig*(1+q)-3*q/2, 1+q-t, q/u-1-q, 1-q+2*u*t)
            lim = 1/(1-u)
            ell = lim-min(*margins(lim),lim-1)/8
            assert 1 < ell < lim and min(margins(ell)) > 0
    print("subcritical parameter choices:", count, "u values:", len(us))


def safeguards():
    t = F(1,2**14)
    assert t**8 == F(1,2**112)
    # Majorize (1-theta)^(-p) by the p=2 expression on [0,t].
    assert 2-7*t > 0 and (1+4*t)/2 < F(51,100) < F(94,100)**8
    assert 4+256*F(94,100)*(1+4*t) < 246
    assert t < F(1,4) and 256**4*t**3 < 1  # n <= theta^6
    for j in (1,2,4,16,50,500):
        T = 2**j
        cprev, c = 2-F(2,T), 2-F(1,T)
        assert c-cprev == F(1,T) and cprev*246+1 <= c*256
    # Rank-one noncommuting projections P and Q. Compare on an input vector.
    P = lambda v: (v[0],0)
    Q = lambda v: ((v[0]+v[1])*F(1,2),)*2
    sub = lambda v,w: tuple(a-b for a,b in zip(v,w))
    for x in [(1,0),(0,1)]:
        bare = tuple(map(sum,zip(P(x),sub(x,Q(x)),Q(sub(x,P(x))))))
        correction = sub(P(x),Q(P(x)))
        assert sub(bare,correction) == x
        if x == (1,0):
            assert correction == (F(1,2),-F(1,2)) and bare != x
    print("scalar recursion and noncommuting projection control: passed")


if __name__ == "__main__":
    critical()
    subcritical()
    safeguards()
    print("Finite checks only. The uniform claims require the written proof.")
