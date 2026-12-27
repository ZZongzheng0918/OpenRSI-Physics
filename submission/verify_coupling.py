"""Arb inequalities for coupling.md. Run with python-flint 0.9.0."""

import sys
from pathlib import Path
from math import comb, factorial

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_conformal import Q, J, bessel, polynomials, D
from flint import acb, arb_mat


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def response(w):
    return bessel(2, J*w)/bessel(0, J*w)/8


def derivative_test():
    c = Q(3922)/100
    x = Q(578)/100
    require(sum((-x/4)**k/factorial(k)**2 for k in range(8)) > 0, "disk root")
    require(x*x/8 > c*Q(1064)/10000 and c > (Q(626)/100)**2, "eigenvalue")
    a, b, d, e = [bessel(j, 10*J) for j in range(4)]
    v = d/a/8
    dv = J*(e*a/12 - d*b/4)/(8*a*a)
    require(10*abs(v)**2 + (100+c)*(v.conjugate()*dv).real < 0,
            "disk derivative at 10")


# Time in thousandths, coefficient in ten-millionths.
DATA = [(1, 4251), (2, 51385), (4, 81920), (8, 114936), (10, 708),
        (18, 141407), (20, 15930), (40, 5652), (50, 174146)]
CURVE = [(Q(t)/1000, Q(d)/10**7) for t, d in DATA]
SIN, COS = (Q(87)/100).sin_cos()
A, B, C = Q(1)/20, Q(17249)/100000, Q(1)/2000


def spectral_function(x, derivative):
    z = acb(COS, SIN)/(x+10*J)
    if derivative:
        y = -A*(-x/1000).exp()/1000-B/(x*x)+(z/(x+10*J)).real
    else:
        y = C+A*(-x/1000).exp()+B/x-z.real
    for t, d in CURVE:
        p = x*t
        k = t*(-4*p*p+10*p-2) if derivative else 4*p*p-2*p
        y -= d*k*(-p).exp()
    return y


def spectral_box(a, b, depth=0):
    m, r = (a+b)/2, (b-a)/2
    if spectral_function(m, False) > r*abs(spectral_function(Q(m, r), True)):
        return 1
    require(depth < 32, ("spectral box", a, b))
    return spectral_box(a, m, depth+1) + spectral_box(m, b, depth+1)


def spectral_test():
    derivative_test()
    cells = spectral_box(Q(626)/100, Q(65536))
    require(sum(d for _, d in CURVE) < 1 and
            4*65**2*(-Q(65)).exp()+Q(1)/65536 < C, "infinite spectral tail")
    r = Q(112)/100
    heat = 1-4/(1000*Q.pi()).sqrt()+Q(2).log()/500
    total = C+A*heat+B*Q(1064)/10000
    for t, d in CURVE:
        bot = 1-Q(2257)/1000*r*t.sqrt()
        require(bot > 0, "curvature denominator")
        total -= 2*d*t*(1-Q(115)/1000*r*r/bot)
    require(total < Q(635)/10000, "integral of spectral majorant")
    # Shift 45 is evaluated with an independent longer series below.
    delta = abs(response(Q(10)))
    lower = (10*delta/(SHIFT*(Q(45)**2+100).sqrt())).asin() - (Q(10)/45).atan()
    require(lower > Q(81)/100 and delta > Q(1064)/10000*(Q(93)/100).cos()
            and delta*(Q(6)/100).cos() > Q(6355)/100000, "angle at 10")
    print("PASS spectral endpoint, finite intervals:", cells, "and infinite tail")


def shift_series(j):
    y = Q(1)
    for i in range(42, 0, -1):
        y = 1+45*y/(4*i*(j+i))
    return y+Q(0, Q(1)/10**50)


SHIFT = shift_series(2)/shift_series(0)/8
MU = Q(267)/1000
# All h_n, n <= N, are evaluated by the matrix of verify_conformal.py.
N, M, DEG = 80, 26, 64
ELEVATE = arb_mat([[Q(comb(k, i))/comb(DEG, i) if i <= k else Q(0)
                    for i in range(D+1)] for k in range(DEG+1)])
BANDS = [(232, 280, [355, 890, -310]),
         (280, 304, [248, 1010, -332]),
         (304, 320, [190, 1080, -353])]
EPS = Q(1)/10**7


def scan(lo, hi, envelope):
    """Tabulate simultaneous lower bounds on h_n(0), h_n(.267)."""
    h = [{n: Q(2) for n in [1]+list(range(3, N+1))} for _ in range(2)]
    for j in range(lo, hi):
        a, b = Q(j)/32, Q(j+1)/32
        mid = -response((a+b)/2).arg()
        rad = (b-a)/(2*a)
        ell = (a*abs(response(a))/(SHIFT*(45**2+b*b).sqrt())).asin()-(b/45).atan()
        low, high = (mid-rad+ell)/2, (mid+rad+(b/4).atan())/2
        require(low > 0 and high < Q.pi()/2, "test directions")
        for theta in (low, high):
            sn, cs = (theta/2).sin_cos()
            for w in (a, b):
                h0 = bessel(0, J*w)
                xi = acb(cs, sn)/h0
                poly = [(xi*(J*w/4)**i).real/factorial(i)**2 for i in range(D+1)]
                coeff = ELEVATE*arb_mat([[v, (envelope[i] if i < 3 else 0)-v]
                                        for i, v in enumerate(poly)])
                require(all(y > Q(1)/65536 + EPS for y in coeff.entries()),
                        ("radial weights", w, theta))
                table = polynomials(w, h0, theta)
                for n in h[0]:
                    i = 6*(n-1)
                    ell_n = table[i]
                    an, cn = (table[i+3], table[i+5]) if n != 1 else (Q(0), Q(0))
                    for k, mu in enumerate((Q(0), MU)):
                        hn = ell_n-(1-mu)*an+mu*(2*cn-table[5])
                        h[k][n] = min(h[k][n], (hn-Q(1)/16384-EPS).lower())
    return h


def kernels(envelope, c):
    """Fourth order and squared third order row weights."""
    raw = {}
    def weight(i, j, l):
        key = (min(i, j), max(i, j), l)
        if key not in raw:
            raw[key] = sum(a*b/(4*(i+p)*(j+q)*(l+p+q))
                           for p, a in enumerate(envelope)
                           for q, b in enumerate(envelope))
        return raw[key]
    coeff = {}
    for m in range(3, N+1):
        for n in range(m, N+1):
            l = m+n
            if n > M:
                q, g = c/8, c/2
            else:
                q = sum(p*(l-p)*weight(max(m,p), max(n,l-p), l)
                        for p in range(3, l-2))
                g = 2*m*n*(l-1)*(weight(m, l-1, l) + weight(n, l-1, l))
            coeff[m, n] = q, g*g/(m*n*(l-1))
    return coeff


def triangular(h, c, coeff, k):
    lo, hi = Q(k)/16, Q(k+1)/16
    mu = MU*hi
    hn = {n: min(((1-v)*h[0][n]+v*h[1][n]).lower() for v in (lo, hi))
          for n in h[0]}
    loss = Q(1)/10**6
    tail = Q(1)/250
    reserve = {3: Q(0), 4: Q(0)}
    minimum = Q(1)
    for l in range(5, 2*N):
        budget = Q(0)
        for m in range(max(3,l+1-N), (l+1)//2+1):
            n = l+1-m
            q, g2 = coeff[m, n]
            gap = (hn[m]+hn[n]-reserve[m]-reserve[n])/2 - mu*q - loss
            require(gap > 0, ("pair", k, m, n, gap))
            minimum = min(minimum, gap.lower())
            if l <= N:
                budget += (1 if m == n else 2)*g2/gap
        if l <= N:
            reserve[l] = (mu*(1-mu)*budget/4).upper()
    ht = hn[1]-Q(1)/(2*(N+1))-tail
    htmin = min([ht.lower()]+[(hn[n]-reserve[n]).lower() for n in reserve])
    minimum = min(minimum, ((ht+htmin)/2-mu*c/8-loss).lower())
    require(minimum > 0, ("infinite pairs", k))
    need = mu*(1-mu)*c*c*(Q(N).log()-Q(1)/2)/(8*minimum*(N+1)*(N+2))
    require(need < tail, ("infinite reserve", k, need))


if __name__ == "__main__":
    spectral_test()
    for left, right, data in BANDS:
        p = [Q(v)/1000 for v in data]
        require(p[2] < 0 and p[1]+2*p[2] > 0, "envelope monotonicity")
        c = sum(p)**2
        bounds = scan(left, right, p)
        pairs = kernels(p, c)
        for k in range(16):
            triangular(bounds, c, pairs, k)
        print("PASS frequencies [%d/32, %d/32], both directions, 16 mu intervals" %
              (left, right))
    print("PASS coupled pairs 3..80, infinite pairs, and infinite cubic reserve")
