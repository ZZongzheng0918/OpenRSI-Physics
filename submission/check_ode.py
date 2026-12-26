"""Independent ODE enclosure of the two comparison scores in Theorem 6.

Python 3.10+ with the standard library. No spectral sums or floating point.
The plate parameters are p=10, nu=1/2 and eta=1/50.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isqrt, lcm

if not __debug__:
    raise RuntimeError("Run without -O or -OO")

SCALE = 10**40
ORDER = 180
BOUND = 26


def ceil_div(n, d):
    assert d > 0
    return -((-n) // d)


@dataclass(frozen=True)
class Interval:
    """Closed interval with both endpoints stored in units of 1/SCALE."""
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        products = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, ceil_div(max(products), SCALE))

    def __truediv__(self, other):
        if other.hi < 0:
            return (-self) / (-other)
        assert other.lo > 0, "Division interval contains zero"
        return self * Interval(SCALE**2 // other.hi, ceil_div(SCALE**2, other.lo))

    def sqrt(self):
        assert self.lo >= 0
        return Interval(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE) + 1)


def exact(n):
    return Interval(n*SCALE, n*SCALE)


def propagator(a, d):
    # For load j*J + l*G the Riesz equation uses u=(2+d*D0)^(-1)g,
    # h=D0^(-1)g. Thus g''=2g+u/10+h/50-j, u''=(2u-g)/d, h''=-g.
    # Augment by j to get a constant matrix on (g,u,h,g',u',h',j).
    m = [[0]*7 for _ in range(7)]
    for i in range(3):
        m[i][i+3] = 1
    m[3] = [2, F(1, 10), F(1, 50), 0, 0, 0, -1]
    m[4][0], m[4][1] = -F(1)/d, F(2)/d
    m[5][0] = -1
    x = [[a*v for v in row] for row in m]
    assert max(sum(map(abs, row)) for row in x) <= BOUND

    # Write X=a*M=B/D. The Taylor polynomial through order k has
    # denominator D^k*k! and numerator S_k=D*k*S_(k-1)+B^k.
    den = lcm(*(v.denominator for row in x for v in row))
    b = [[v.numerator * (den // v.denominator) for v in row] for row in x]
    columns = list(zip(*b))
    power = total = [[int(i == j) for j in range(7)] for i in range(7)]
    divisor = 1
    for k in range(1, ORDER+1):
        power = [[sum(t*v for t, v in zip(row, col)) for col in columns]
                 for row in power]
        total = [[k*den*s + t for s, t in zip(row, add)]
                 for row, add in zip(total, power)]
        divisor *= den*k

    # Each entry error is bounded by the exponential series tail in
    # the induced infinity norm. The ratios after the first omitted
    # term are at most BOUND/(ORDER+2), giving one unit of padding.
    tail = F(BOUND**(ORDER+1), factorial(ORDER+1)) / (1-F(BOUND, ORDER+2))
    assert 0 < tail < F(1, SCALE)
    return [[Interval(s*SCALE // divisor - 1, ceil_div(s*SCALE, divisor) + 1)
             for s in row] for row in total]


def det(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    result = exact(0)
    for j, value in enumerate(matrix[0]):
        minor = [row[:j] + row[j+1:] for row in matrix[1:]]
        result += (-value if j % 2 else value) * det(minor)
    return result


def score(a, d):
    f = propagator(a, d)
    # Initial derivatives vanish. At the edge g'(a)=l, u(a)=h(a)=0.
    # Solve for the three missing initial values by Cramer's rule.
    rows = (3, 1, 2)
    matrix = [f[i][:3] for i in rows]
    determinant = det(matrix)
    assert determinant.lo > 0 or determinant.hi < 0

    def solve(j, l):
        rhs = [exact(l if i == 3 else 0) + exact(-j)*f[i][6] for i in rows]
        initial = []
        for index in range(3):
            replaced = [row[:index] + [v] + row[index+1:]
                        for row, v in zip(matrix, rhs)]
            initial.append(det(replaced) / determinant)

        def endpoint(i):
            return sum((f[i][k]*initial[k] for k in range(3)), exact(j)*f[i][6])

        # h''=-g and h'(0)=0 give J=-h'(a). Also G=g(a).
        return -endpoint(5), endpoint(0)

    jj, gj = solve(1, 0)
    jg, gg = solve(0, 1)
    assert jj.lo > 0 and gg.lo > 0
    assert max(jg.lo, gj.lo) <= min(jg.hi, gj.hi), "Gram symmetry failed"
    return (jg + (jj*gg).sqrt()) / exact(2)


def main():
    for a, d in ((F(8183, 1000), F(3, 2)), (F(8207, 1000), F(1))):
        result = score(a, d)
        unit = SCALE // 10**18
        lo, hi = result.lo // unit, ceil_div(result.hi, unit)
        assert hi-lo <= 2
        # With d=3/2 this bounds the true score from above.
        # With d=1 it bounds the true score from below.
        if d == F(3, 2):
            assert hi < 10**18
        else:
            assert lo > 10**18
        print(f"PASS ODE a={a} d={d} comparison S*10^18 in [{lo},{hi}]")
    print("PASS p=10 nu=1/2 eta=1/50: 8.183 < onset half-width < 8.207")


if __name__ == "__main__":
    main()
