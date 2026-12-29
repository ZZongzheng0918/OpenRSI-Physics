"""Exact sign certificate for the half-stroke endpoint lemma. Python 3.7+."""
from collections import defaultdict
from functools import reduce
from math import factorial, gcd


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


class Poly:
    """Bivariate integer polynomials as terms (i,j) -> coefficient."""

    def __init__(self, obj):
        if isinstance(obj, int):
            obj = {(0, 0): obj}
        self.terms = {k: v for k, v in obj.items() if v}

    def __add__(self, other):
        if isinstance(other, int):
            other = Poly(other)
        out = defaultdict(int, self.terms)
        for k, v in other.terms.items():
            out[k] += v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k: v*other for k, v in self.terms.items()})
        out = defaultdict(int)
        for (i, j), a in self.terms.items():
            for (k, l), b in other.terms.items():
                out[i+k, j+l] += a*b
        return Poly(out)

    __rmul__ = __mul__

    def der(self, axis):
        # Twice the angle derivative, (1+t^2) d/dt.
        out = defaultdict(int)
        for ij, a in self.terms.items():
            for sign in [-1, 1]:
                k = list(ij)
                k[axis] += sign
                if ij[axis]:
                    out[tuple(k)] += a*ij[axis]
        return Poly(out)

    def ds2(self):
        return self.der(0) + self.der(1)

    def drop(self, axis):
        # Exact division by (1+t^2), or None if it does not divide.
        out = {}
        a = defaultdict(int, self.terms)
        m = max((k[axis] for k in a), default=0)
        n = max((k[1-axis] for k in a), default=0)
        for i in range(m, 1, -1):
            for j in range(n+1):
                v = a[(i,j) if axis == 0 else (j,i)]
                if v:
                    k = (i-2,j) if axis == 0 else (j,i-2)
                    out[k] = v
                    a[k] -= v
        if any(v and ij[axis] < 2 for ij, v in a.items()):
            return None
        return Poly(out)


def normalize(polys):
    # Remove common positive factors only.
    for axis in [0, 1]:
        while True:
            small = [p.drop(axis) for p in polys]
            if any(p is None for p in small):
                break
            polys = small
    g = reduce(gcd, (v for p in polys for v in p.terms.values()))
    return [Poly({k: v//g for k,v in p.terms.items()}) for p in polys]


def bracket(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], Poly(0))


def connection():
    p = Poly({(1,0): 1})
    q = Poly({(0,1): 1})
    u, v = 1+p*p, 1+q*q
    sa, ca, sb, cb = 2*p, 1-p*p, 2*q, 1-q*q
    t = u*u*v*v
    # Resistance and rigid-shape coupling, scaled by 12*t.
    X = 36*t+12*(sa*sa*v*v+sb*sb*u*u)
    Y = 48*t+12*(ca*ca*v*v+cb*cb*u*u)
    Z = 24*t+3*(ca*ca*v*v+cb*cb*u*u)+12*(ca*v+cb*u)*u*v
    L = 12*(sa*ca*v*v-sb*cb*u*u)
    M = -12*(sa*v+sb*u)*u*v-6*(sa*ca*v*v+sb*cb*u*u)
    N = 12*(cb*u-ca*v)*u*v+6*(cb*cb*u*u-ca*ca*v*v)
    A, B, C = Y*Z-N*N, M*N-L*Z, L*N-Y*M
    D, E, F = X*Z-M*M, L*M-X*N, X*Y-L*L
    det = X*A+L*B+M*C

    def apply(x,y,z):
        return [A*x+B*y+C*z, B*x+D*y+E*z, C*x+E*y+F*z]

    P = apply(-12*sa*u*v*v, -12*ca*u*v*v, 8*t+6*ca*u*v*v)
    Q = apply(12*sb*v*u*u, -12*cb*v*u*u, -8*t-6*cb*v*u*u)
    items = normalize([det]+P+Q)
    return items[0], items[1:4], items[4:]


def wedge():
    d, p, q = connection()
    # Before normalization, f = 2*d^2 F for the curvature in angle coordinates.
    f = normalize([d*(y.der(0)-x.der(1))-d.der(0)*y+d.der(1)*x+2*z
                   for x,y,z in zip(p,q,bracket(p,q))])
    c = bracket([x+y for x,y in zip(p,q)], f)
    W = d*(f[0]*f[2].ds2()-f[2]*f[0].ds2()) - 2*f[2]*c[0]
    return normalize([W])[0]


def bernstein(poly, sign_p, sign_q):
    # Substitute p = sign_p*(31/100)*u, q = sign_q*(31/100)*v.
    # Multiply every tensor coefficient by 100^(m+n) m! n!.
    m = max(i for i,j in poly.terms)
    n = max(j for i,j in poly.terms)

    def row(h, a, sign):
        return [(sign*31)**i * 100**(h-i) * factorial(h-i)
                * factorial(a)//factorial(a-i) for i in range(a+1)]

    mid = [[sum(z*poly.terms.get((i,j), 0) for i,z in enumerate(row(m,a,sign_p)))
            for j in range(n+1)] for a in range(m+1)]
    vals = [sum(z*w for z,w in zip(row(n,b,sign_q), seq))
            for seq in mid for b in range(n+1)]
    require(min(vals)>0, "Bernstein sign")
    print("quadrant", sign_p, sign_q, "degree", (m,n), "positive coefficients",len(vals),
          "floor(10^6 min / max)",10**6*min(vals)//max(vals))


if __name__ == "__main__":
    W = wedge()
    for a in [-1,1]:
        for b in [-1,1]:
            bernstein(W,a,b)
