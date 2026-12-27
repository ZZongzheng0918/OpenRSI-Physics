"""Supplementary exact checks for PC-90962. Python 3.10+, standard library.
Usage: python -I -B modes_check.py [path/to/submission/inverse.json]
This does not import the original verifiers. All arguments to Fraction
are integers or decimal strings. There are no binary floats.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run without -O")

S = 10**24
EPS = F(1, S)


def down(x):
    return F((x*S)//1, S)


def up(x):
    return -down(-x)


def root(x):
    """Lower square root. Adding EPS gives an upper bound."""
    return F(isqrt((x*S*S)//1), S)


@lru_cache(maxsize=None)
def decay(x):
    """Enclose exp(-x) by Taylor at x/1024 and ten squarings."""
    assert x >= 0
    if x >= 65:
        return F(0), EPS
    p, q = x.numerator, 1024*x.denominator
    # At the last step 1-y/13+y^2/(13*14)-... is between 0 and 1.
    lo, hi = 0, S
    for k in range(12, 0, -1):
        lo, hi = S-(p*hi+k*q-1)//(k*q), S-p*lo//(k*q)
    for _ in range(10):
        lo, hi = lo*lo//S, (hi*hi+S-1)//S
    return F(lo, S), F(hi, S)


def trig(x, odd):
    assert 0 <= x <= F(6, 5)
    terms = [(-1)**j*x**(2*j+odd)/factorial(2*j+odd) for j in range(17)]
    return down(sum(terms[:-1])), up(sum(terms))


def rem(a, n):
    return a**(n+1)/factorial(n+1)**2/(1-a/(n+2)**2)


def disk_sq(x, j):
    """Lower and upper bounds for |H_j|^2 and its x derivative."""
    term, val, der = F(1), F(1), F(0)
    for n in range(1, 26):
        q = x/F(16*n*(j+n)*(j+2*n)*(j+2*n-1))
        if n == 25:
            break
        term *= q
        val += term
        der += n*term/x
    assert 0 < q < 1
    return (down(val), up(val+term*q/(1-q)), down(der),
            up(der+term*q*(25-24*q)/((1-q)**2*x)))


def h32(w, j, part):
    return sum((-1)**((i-part)//2)*(F(w, 4)**i)*factorial(j)
               / (factorial(i)*factorial(i+j)) for i in range(part, 33, 2))


def disks():
    # Small, intermediate and extended numerator tails, then disk denominators.
    for a, n, digits, factor in [(2, 10, 12, 2), (F(5, 2), 10, 11, 2),
                                 (F(7, 2), 10, 9, 1), (F(49, 4), 21, 18, 1),
                                 (F(25, 4), 32, 40, 1), (F(49, 4), 42, 50, 1)]:
        assert rem(F(a), n) < F(factor, 10**digits)
    h = {j: sum(F(45, 4)**i*factorial(j)/(factorial(i)*factorial(i+j))
                for i in range(43)) for j in (0, 2)}
    shift = (h[2]+F(1, 10**50))/(8*h[0])
    c, t, tau = F('39.22'), F('.1064'), F('.9988')
    a = F('5.78')
    assert sum((-a/4)**j/factorial(j)**2 for j in range(8)) > 0
    assert a*a/8 > c*t and c > F('6.26')**2
    db, proj = {}, {}
    for w in range(10, 15):
        a, A, da, _ = disk_sq(w*w, 0)
        b, B, _, dB = disk_sq(w*w, 2)
        if w == 10:
            assert B*A + (100+c)*(dB*A-b*da) < 0
        db[w] = root(b/(64*A))
        u, v, y, z = (h32(w, j, p) for j in (0, 2) for p in (0, 1))
        l, m = u*y+v*z, v*y-u*z
        assert min(l, m) > EPS
        co, si = (trig(F('.665'), k)[0] for k in (0, 1))
        proj[w] = down((l*co+m*si-EPS)/(8*A))
    d = db[10]
    assert 10*d > shift*(45*trig(F('.81'), 1)[1]+10*trig(F('.81'), 0)[1])
    assert d > t*trig(F('.93'), 0)[1] and d*trig(F('.06'), 0)[0] > F('.06355')
    assert tau*10*d > trig(F('.65'), 1)[1]
    assert 14*trig(F('1.19'), 0)[1] < F('5.78')*trig(F('1.19'), 1)[0]
    assert 1 < 4*133**3*F('.0004')**2
    for w in range(10, 14):
        for k in [w, w+1]:
            assert (1-tau*tau)*(k*k+33)*db[k]**2 > F((2*w+1)**2, 27*(w*w+33)**2)
    print('PASS Taylor remainders, disk derivative, phase limits and spectral interpolation')
    return db, proj


def check_row(w, phi, top, start, base, torsion, terms):
    """Second-derivative interpolation for the multiplier minus its target.
    Terms are (t,c,p,q) with multiplier (c+p*u+q*u^2) exp(-u), u=t*x.
    """
    co, si = (trig(phi, k)[1] for k in (0, 1))
    # Everywhere on the infinite tail u>=65. Each u^j exp(-u) decreases.
    assert all(t*top >= 65 for t, *_ in terms)
    assert base > F(1, top)+EPS*sum(abs(c)+65*abs(p)+65**2*abs(q)
                                   for _, c, p, q in terms)
    base = down(base)

    def endpoint(x):
        y = base+torsion/x-(co*x+si*w)/(x*x+w*w)
        for t, c, p, q in terms:
            u = x*t
            factor = c+u*(p+u*q)
            y += factor*decay(u)[factor < 0]
        assert y > 0, (w, phi, x, y)
        return down(y)

    def cell(a, b, left, right, depth):
        # Triangle inequality on the complex resolvent gives 2/a^3.
        curvature = 2*(1+torsion)/a**3
        for t, c, p, q in terms:
            u = b*t
            r = abs(c-2*p+2*q)+u*(abs(p-4*q)+u*abs(q))
            curvature += t*t*r*decay(a*t)[1]
        if min(left, right) > curvature*(b-a)**2/8:
            return 1
        assert depth < 40, (w, phi, a, b)
        m = (a+b)/2
        mid = endpoint(m)
        return cell(a, m, left, mid, depth+1)+cell(m, b, mid, right, depth+1)
    return cell(start, F(top), endpoint(start), endpoint(F(top)), 0)


def d3():
    terms = [(F(1, 1000), F('.05'), 0, 0)]
    data = [(1,4251),(2,51385),(4,81920),(8,114936),(10,708),
            (18,141407),(20,15930),(40,5652),(50,174146)]
    # sqrt(1000*pi) < 56.05, log 2 < .694.
    def atan_sum(d, k):
        return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(k))
    assert 16*atan_sum(5,7)-4*atan_sum(239,2) < F(355,113)
    assert F('56.05')**2 > F(355000, 113) and 2*decay(F('.694'))[1] < 1
    base, torsion = F('.0005'), F('.17249')
    total = base+torsion*F('.1064')+F('.05')*(1-4/F('56.05')+F('.694')/500)
    for j, b in data:
        t, d, r = F(j,1000), F(b,10**7), F('1.12')
        den = 1-F('2.257')*r*(root(t)+EPS)
        assert den > 0
        total -= 2*t*d*(1-F('.115')*r*r/den)
        terms.append((t,0,2*d,-4*d))
    assert total < F('.06350')
    count = check_row(10,F('.87'),65536,F('6.26'),base,torsion,terms)
    print('PASS D3, finite cells',count,'and infinite tail')


def heat(kind, t, r):
    z, u = r*root(t), F('1.06')**2*t
    def translated(x):
        return F('1.129')*(root(x)+EPS)*(1+x)/(2+x)*decay(1/x)[1]
    if kind == 'L':
        return 1-F('2.25675')*z+F('1.387')*r*r*t, (1,0,0)
    if kind == 'G0':
        return 1-F('1.128375')*z+translated(u), (1,1,0)
    if kind == 'G1':
        return 1-F('2.25675')*z+translated(4*u), (1,1,-2)
    assert kind == 'J'
    extra = F('.847')*u*(root(u)+EPS)*decay(1/u)[1]
    return -max(F(0),t-translated(4*u)-extra)/2, (0,F(1,2),-1)


def i2(path, db, proj):
    rows = json.loads(path.read_text(encoding='ascii'))
    rad = {65:25,93:10,104:3,109:3,114:5}
    l, h = 65, 65
    for p, e in rad.items():
        assert p-e <= h
        h = max(h, p+e)
    assert h >= 119
    expected = {(w,p) for w in range(10,15) for p in (58,*rad)}
    count = 0
    for w, p, data in rows:
        expected.remove((w,p))
        if p == 58:
            goal, r = proj[w]-F('.0004'), F(1)
        else:
            goal, r = F('.9988')*db[w]*trig(F(rad[p],100),0)[0], F('1.038')
        base, torsion, terms = goal-F(1,10**8), F(0), []
        for kind, tick, coef in data:
            assert type(tick) is int and type(coef) is int and coef > 0
            d = F(coef,10**12)
            if kind == 'T':
                assert tick == 0
                torsion += d
                base -= d/8
            else:
                assert 5 <= tick <= 1400
                t = F(tick,10000)
                cap, (a,b,c) = heat(kind,t,r)
                base -= d*cap
                terms.append((t,d*a,d*b,d*c))
        count += check_row(w,F(p,100),131072,F('5.78'),base,torsion,terms)
    assert not expected
    print('PASS I2, 30 spectral rows, finite cells',count,'and infinite tails')

def torsion(r, R, y, Y, depth=0):
    # r^2/(1+r^2)^2 has its only maximum at one.
    factor = min(z*z/(1+z*z)**2 for z in (r,R))
    gap = max(F(0), r*(1-Y*Y)-Y, y-R*(1-y*y))
    if factor*(1+y*y+gap*gap) > 12*F('.01865'):
        return 1
    assert depth < 35
    if R-r >= Y-y:
        q = (r+R)/2
        return torsion(r,q,y,Y,depth+1)+torsion(q,R,y,Y,depth+1)
    q = (y+Y)/2
    return torsion(r,R,y,q,depth+1)+torsion(r,R,q,Y,depth+1)


def structure():
    assert F('.603')**2 < F(267,733) and F('1.61')**2 > F(72,28)
    cells = torsion(F('.603'),F('1.61'),F(0),F(1))
    r = F('1.038')
    for a in (F('.48'), F('.92')):
        X = F('.101')
        assert min(a*(r-a)-a*X/3, 2*a*(r-a)/3+X*X/2) > r*r-1
    assert 1/(2*r) > F('.48') and 1-F('.92')**2 < F('.154')
    t = F('.46')
    for hi, *vals in ((12,-113,1695,-670),(13,-252,1902,-750),
                      (F('13.5'),-312,1988,-780),(14,-342,2028,-790)):
        a,b,c = (F(i,1000) for i in vals)
        assert b+2*c > 0 and c+F(hi)/80 < 0 and F('.43') < a+b+c < 1
        assert a+t*(b+t*c)+F(hi)*(1-t)**2/80 < F('.569')
    assert F('1.25')*t*3/4 > F('.43')
    assert F('.72')*7 <= 2*t*6
    assert F('.577')+ (F('.1')+F('.04')/F('.846'))/91 < F('.60')
    # P2 uniform bound for the absolute frequency second derivative.
    cost = (F(1,4)+(F('1.5')**2+17*F('.625'))/112
            +2*(F('.28')**2+F('2.2')/8)/24+F('.02')/8+F('.001'))
    assert cost < F(1,2)
    print('PASS C6, rational rectangles',cells,'and I4, I10, P2 constants')

    for N in (80, 90):
        seen = set()
        for l in range(5,2*N):
            for i in range(max(3,l+1-N),(l+1)//2+1):
                j = l+1-i
                L = i+j
                assert (i,j) not in seen and i <= j <= l-2
                seen.add((i,j))
                # Constant-envelope quartic row times 4*L*i*j.
                row = sum(min(j*p,i*(L-p)) for p in range(3,L-2))
                assert 2*row == L*(i*j-6)
        assert seen == {(i,j) for i in range(3,N+1) for j in range(i,N+1)}
        # 6 log 2 < log N and log 2 > 2(1/3+1/81).
        assert sum(F(1,i) for i in range(2,N)) < 12*(F(1,3)+F(1,81))
    print('PASS triangular pair counts 3081 and 3916, D7 and harmonic tails')

    for m, cap in ((3,226),(4,87),(5,43),(6,24)):
        u, total = F(1), F(0)
        for j in range(1,301):
            u *= 1-F(m-2,m*j)
            total += u*u/(m*j+1)
        total += u*u*F(301,300)**2/(2*(m-2))
        assert total/(1+total) < F(cap,1000)
    for m in range(2,7):
        for p in (1,m):
            for L in range(2*m+2,181,p):
                ids = range(m+1,L-m,p)
                assert len(ids)*p == (L-1)-(2*m+1-p)
                for i in ids:
                    row = sum(min(i,L-i,j,L-j) for j in ids)
                    assert p*row == i*(L-i)-(m+1)*(m+1-p)
    print('PASS subordination caps and restricted resonance counts through i+j=180')


if __name__ == '__main__':
    assert F(27,10)**65 > S and sum(F(1, factorial(j)) for j in range(6)) > F(27,10)
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]/'submission'/'inverse.json'
    from hashlib import sha256
    assert sha256(src.read_bytes()).hexdigest() == '16f6c76dce80462cb0193d63eba3e597743e9e83d12287b7dc10998a627b1557'
    db, proj = disks()
    d3()
    i2(src, db, proj)
    structure()
