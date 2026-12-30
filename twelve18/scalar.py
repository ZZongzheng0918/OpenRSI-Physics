"""Verify the spectral majorant of lemma.md for PC-91370, side 12.

Run python -I -B scalar.py with python-flint 0.9.0. Input numbers are
integers or decimal strings. No sampling or floating-point tolerances.
"""

from math import comb
from flint import arb as R, arb_mat, arb_poly, ctx

ctx.prec = 440
if not __debug__:
    raise RuntimeError("This checker requires assertions")

# Rational data. Arb encloses a decimal string by a real ball.
A_ENDPOINTS = ("1.7558798", "1.7558800")
CUTS = ("8", "12.18", "12.88", "13.1", "13.26", "16")
WEIGHTS = (".043", ".68", ".79", ".85", ".88")
NS, NY = 18, 16
SCALE = 10**35
a = R(A_ENDPOINTS[-1])


def root(z):
    return (4 + R(z).sqrt()).sqrt()


def c(z):
    return 1 / (16 * R(z).sqrt() * root(z))


def S(z):
    return (root(z) - a) / 4


def b(z):
    return (c(z) - S(z) / (2 * z)) / R(z).sqrt()


def coeff(f):
    """Coefficients of the quadratic interpolant in powers of z-10."""
    u, v, w = map(f, (10, 13, 16))
    return u, (4 * v - 3 * u - w) / 6, (u + w - 2 * v) / 18


def interp(f, z):
    p, q, r = coeff(f)
    return p + (z - 10) * (q + r * (z - 10))


def make(z):
    """P, C, B of the lemma. The argument can also be an Arb polynomial."""
    F = (z - 10) * (z - 13) * (z - 16)
    _, v, w = coeff(S)
    d0 = (c(10) - v) / 18
    d3 = -(c(13) - v - 6 * w) / 9
    P = interp(S, z) + F * (d0 + (z - 10) * ((d3 - d0) / 3))
    C = interp(c, z) - F * (R(".731") / 10**6)
    B = interp(b, z) + F * (R(".7525") / 10**6)
    return P, C, B


def L(q, z):
    u, v = (q - 4) / 8, (z - 12) / 4
    p = R("32.845") + u * (R("86.92") + u * (
        R("-125.49") + u * (R("72.73") - R("18.13") * u)))
    p += v * (R("-45.41") + u * (R("-30.78") + R("31.34") * u)
              + R("34.68") * v)
    return p / 10**6


def quotients():
    """Exact divisibility follows from interpolation. Enclose the quotients."""
    s = arb_poly([0, 1])
    t = s * s - 4
    G = (s - root(10)) * (s - root(13))
    W = root(16) - s
    P, C, B = make(t * t)
    S0 = (s - a) * R(".25")

    def quotient(f, g):
        q, r = divmod(f, g)
        assert all(0 in x for x in r.coeffs())
        return q

    return (quotient(P - S0, G * G * W),
            quotient(16 * t * s * C - 1, G * W),
            quotient(16 * t**3 * s * B - t + 8 * s * S0, G * W))


def bernstein_inverse(n):
    """Inverse of the evaluation matrix at i/n for i=0,...,n."""
    scaled = arb_mat([[comb(n, j) * i**j * (n-i)**(n-j)
                       for j in range(n+1)] for i in range(n+1)])
    return scaled.inv() * n**n


LEFT = bernstein_inverse(NS)
RIGHT = bernstein_inverse(NY).transpose()


def value(s, y, sign, rho):
    """The polynomial t times (right minus left) in the spectral inequality."""
    t, q = s * s - 4, y * y - 4
    z = t * t
    r = q * q - z
    P, C, B = make(z)
    S0 = (s - a) / 4
    g = (y - a) / 2 if sign > 0 else R(0)
    return (t * (P + (C + B*q)*r + L(q, z)*r*r - g)
            + q * (S0 + rho * (P - S0)))


def lower_coefficients(s0, s1, y0, y1, sign, rho):
    """Integer lower bounds with common positive denominator SCALE."""
    values = arb_mat([[value(s0 + (s1-s0)*i/NS, y0 + (y1-y0)*j/NY,
                             sign, rho)
                       for j in range(NY+1)] for i in range(NS+1)])
    m = LEFT * values * RIGHT
    return [[int((m[i, j]*SCALE).lower().floor().unique_fmpz())
             for j in range(NY+1)] for i in range(NS+1)]


def split(row):
    """de Casteljau at 1/2. Both children gain the same factor 2**degree."""
    left, right = [], []
    while row:
        left.append(row[0] << (len(row)-1))
        right.append(row[-1] << (len(row)-1))
        row = [a0 + a1 for a0, a1 in zip(row, row[1:])]
    return left, right[::-1]


def discriminant_test(s, y, sign, rho, polys):
    """All interval operations refer directly to the full current box."""
    t, q = s * s - 4, y * y - 4
    z = t * t
    G = (s - root(10)) * (s - root(13))
    W = root(16) - s
    U, V, H = (f(s) for f in polys)
    c0 = 1 / (16 * t * s)
    b0 = (c0 - (s-a) / (8*z)) / t
    D = c0 + b0 * (q + 2*sign*t) + L(q, z) * (q + sign*t)**2
    if sign > 0:
        D += 1 / (4 * s * (y+s)**2)
    E = rho*G*U/t + (q + sign*t) * (V/(16*t*s) + H*q/(16*t**3*s))
    return U > 0 and D > 0 and 4*U*(1 + sign*rho)*D - W*E**2 > 0


def check(mat, s0, s1, y0, y1, sign, rho, polys, depth=0):
    """Return counts for the two tests and the maximum leaf depth."""
    if min(map(min, mat)) > 0:
        return 1, 0, depth
    if depth > 4 and discriminant_test(
            s0.union(s1), y0.union(y1), sign, rho, polys):
        return 0, 1, depth
    if depth >= 38:
        raise ValueError("Unverified cell", s0, s1, y0, y1)
    args = (sign, rho, polys, depth+1)
    if depth % 2 == 0:  # split in y
        m = (y0 + y1) / 2
        left, right = zip(*(split(row) for row in mat))
        u = check(left, s0, s1, y0, m, *args)
        v = check(right, s0, s1, m, y1, *args)
    else:  # split in s
        m = (s0 + s1) / 2
        left, right = zip(*(split(row) for row in zip(*mat)))
        u = check(list(zip(*left)), s0, m, y0, y1, *args)
        v = check(list(zip(*right)), m, s1, y0, y1, *args)
    return u[0]+v[0], u[1]+v[1], max(u[2], v[2])


if __name__ == "__main__":
    print("a z_min z_max sign rho Bernstein_leaves discriminant_leaves max_depth")
    assert len(CUTS) == len(WEIGHTS) + 1
    total_b, total_d, max_depth = 0, 0, 0
    for endpoint in A_ENDPOINTS:
        a = R(endpoint)
        polys = quotients()
        for z0, z1, weight in zip(CUTS, CUTS[1:], WEIGHTS):
            s0, s1, rho = root(z0), root(z1), R(weight)
            for sign, y0, y1 in ((-1, R(0), a), (1, a, R(4))):
                mat = lower_coefficients(s0, s1, y0, y1, sign, rho)
                nb, nd, k = check(mat, s0, s1, y0, y1, sign, rho, polys)
                print(endpoint, z0, z1, sign, weight, nb, nd, k, flush=True)
                total_b += nb
                total_d += nd
                max_depth = max(max_depth, k)
    print("Totals", total_b, total_d, max_depth)
    print("PASS L=12 scalar support")
