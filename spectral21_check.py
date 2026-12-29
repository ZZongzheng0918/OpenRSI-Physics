"""Exact finite identities for matrix.md. Python 3.12 standard library."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod, comb, factorial


class G:
    """Gaussian rationals."""

    def __init__(self, a=0, b=0):
        if isinstance(a, G):
            self.r, self.i = a.r, a.i
        else:
            self.r, self.i = Q(a), Q(b)

    def __neg__(self):
        return G(-self.r, -self.i)

    def __add__(self, z):
        v = G(z)
        return G(self.r+v.r, self.i+v.i)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-G(z))

    def __rsub__(self, z):
        return G(z) + (-self)

    def __mul__(self, z):
        v = G(z)
        return G(self.r*v.r-self.i*v.i, self.r*v.i+self.i*v.r)

    __rmul__ = __mul__

    def __truediv__(self, z):
        v = G(z)
        t = self * v.conj()
        d = v.r**2+v.i**2
        return G(t.r/d, t.i/d)

    def conj(self):
        return G(self.r, -self.i)

    def __eq__(self, z):
        v = G(z)
        return self.r == v.r and self.i == v.i

    def __pow__(self, n):
        return prod([self if n > 0 else G(1)/self] * abs(n), start=G(1))


I = G(0, 1)


def det(rows):
    a = [list(map(Q, row)) for row in rows]
    n = len(a)
    v = Q(1)
    for j in range(n):
        k = next((k for k in range(j, n) if a[k][j]), None)
        if k is None:
            return Q(0)
        if k != j:
            a[k], a[j] = a[j], a[k]
            v = -v
        v *= a[j][j]
        for i in range(j+1, n):
            c = a[i][j] / a[j][j]
            for l in range(j+1, n):
                a[i][l] -= c * a[j][l]
    return v


def pencil():
    nc = nv = 0
    for m in range(5):
        for H in combinations([4, 5, 7, 8, 11], m):
            b = 3
            J = list(H) + [b]
            def C(a, c):
                return Q(1, a+c)
            base = [[-C(a, c) for c in J] for a in J]
            den = det([row[:-1] for row in base[:-1]])
            h = Q(1, 2*b)*prod(Q(a-b, a+b)**2 for a in H)
            base[-1][-1] += h
            assert det(base) == 0 and den
            # Rational interpolation gives the null vector v.
            v = []
            for a in J:
                val = prod(Q(b-r, r+b) for r in H)
                val *= prod(-a-r for r in H)
                val /= prod(r-a for r in J if r != a)
                v.append(val)
            assert v[-1] == 1
            assert all(sum(x*y for x, y in zip(row, v)) == 0 for row in base)
            for i in range(m+1):
                for j in range(m+1):
                    base[i][j] += 1
                    assert det(base) == den*v[i]*v[j]
                    base[i][j] -= 1
                    nv += 1
            for c in [1, 2]:
                block = [row + [-C(a, c)] for row, a in zip(base, J)]
                block.append([-C(c, a)/h for a in J] + [1-C(c, c)/h])
                k = C(b, c)*prod(Q((a-b)*(a-c), (a+b)*(a+c)) for a in H)
                assert -det(block)/den == k*k/h > 0
                nc += 1
    print("PASS exact Cauchy coefficients", nc, "and normalized adjugate entries", nv)


def phases():
    # The length diagonal is left independent of the phase in this algebra.
    n = 0
    for root in [G(Q(3, 5), Q(4, 5)), G(Q(5, 13), Q(-12, 13))]:
        for a in [3, 4, 6]:
            for c in [3, 4, 6]:
                for length in [9, 13]:
                    def S(k):
                        return G(length) if not k else (root**k-root**(-k))/(I*k)
                    # Use an even two-signed-point tail with sign-invariant inverse.
                    pts = [-1, 1]
                    m = length+4
                    A = [[m, -S(2)], [-S(2), m]]
                    def pair(x, y):
                        return sum(x[i]*A[i][j]*y[j] for i in range(2) for j in range(2))/(m*m-S(2)*S(2))
                    def correct(x, y):
                        return pair([S(x-i) for i in pts], [S(y-i) for i in pts])
                    ep = [root**i for i in pts]
                    em = [v.conj() for v in ep]
                    Ea, Ec = root**(2*a), root**(2*c)
                    bare = S(a-c)-S(a+c)+(a+5)*(a == c)
                    lhs = root**(a+c)*(bare-correct(a,c)+correct(a,-c))/I
                    left = [(v-Ea*w)/(a-x) for v,w,x in zip(ep,em,pts)]
                    right = [(v-Ec*w)/(c-x)-(w-Ec*v)/(c+x) for v,w,x in zip(ep,em,pts)]
                    rhs = -(1-Ea*Ec)/(a+c) + pair(left,right)/I
                    rhs += (length+a+5)*Ea/I if a == c else (Ec-Ea)/(a-c)
                    assert lhs == rhs
                    assert pair(ep,ep).i == 0 and pair(ep,em).i == 0
                    n += 1
    print("PASS odd Schur identities with a reflecting tail", n)


def bounds():
    for m in range(1, 61):
        coeff = comb(3*m, m)
        assert coeff <= 2**(3*m)
        assert 2*m*(m*2**m*coeff)**2 < 2**(12*m)
        assert sum(Q(1, factorial(i)*factorial(m-1-i)) for i in range(m)) == Q(2**(m-1), factorial(m-1))
    for j in range(1, 50):
        gamma = Q(j, 100)
        assert -1+(1+gamma)/4 < -Q(1, 2)
        assert 1-2*gamma > 0
        eta = Q(1, j)
        eps = eta/9
        assert -eta+2*eps < -eta/2
        assert -eta/2+eps < -eta/4
    print("PASS finite recurrence constants, interpolation basis sums and power margins")
    print("These finite checks do not certify infinite-support recovery by themselves.")


if __name__ == "__main__":
    pencil()
    phases()
    bounds()
