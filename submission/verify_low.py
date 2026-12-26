"""Exact certificate for low.md. Python 3.10+, standard library, no numerical libraries."""
from fractions import Fraction as F
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Use Python without -O")

L = F(173, 1000)
K_UPPER = F(921, 10000)
RHO = F(46, 100)
N = 90
GRID = 50
# All scalar functions use x in [0,5], and 12*x/w <= 120/7 < 18.
REM = F(18 ** (N+1), factorial(N+1))
assert REM < F(1, 10**20)


def taylor(x, cycle):
    """Sum c_j*x^j/j!, j=0..N, with c_j periodic. Compute one rational."""
    p, q = x.numerator, x.denominator
    val, den = cycle[N % len(cycle)], 1
    for i in range(N-1, -1, -1):
        den *= (i+1)*q
        val = p*val + den*cycle[i % len(cycle)]
    return F(val, den)


def check_series():
    # J_0(sqrt(1/L)) > 0. Its derivative in z=x^2/4 is negative up
    # through this argument, by alternating terms starting with -1+z/2.
    z = 1/(4*L)
    assert z < 2 and sum((-z)**n / factorial(n)**2 for n in range(10)) > 0
    # Coefficients before division by I_0(sqrt(12))^2.
    den = sum(F(3**n, factorial(n)**2) for n in range(21))**2
    coeff = [F(3**n * (comb(2*n, n) - (comb(2*n, n-2) if n >= 2 else 0)),
               factorial(n)**2) for n in range(21)]
    # For n >= 21 dominate by 12^n/(n!)^2. Ratio <= 12/22^2 < 1/2.
    tail = F(2 * 12**21, factorial(21)**2)
    assert (sum(x/(n+1)**2 for n, x in enumerate(coeff))+tail) / den < K_UPPER
    assert coeff[1] / (2*den) < F(6, 100)
    assert (sum(x*n/(n+1) for n, x in enumerate(coeff))+tail) / den < F(1, 2)
    print("PASS 1/lambda_1(B) < 173/1000 and K < 921/10000, U(0) < 3/50, U(1) < 1/2")


def check():
    check_series()
    # Precompute certified lower bounds for cos x and sin x.
    table = []
    for i in range(5*GRID+1):
        x = F(i, GRID)
        table.append((x, taylor(x, (1,0,-1,0))-REM, taylor(x, (0,1,0,-1))-REM))
    # Linear interpolation of the function uses f'' bounded in absolute
    # value by M, so the drop below its two endpoint values is <= M*h^2/8.
    for y in (0,1):
        for x, cosx, sinx in table[GRID//2:]:
            assert F(3,4)*x - 1 + cosx + y*sinx > F(2, 8*GRID**2)
    print("PASS elementary trigonometric inequality on [1/2,5], both endpoint slopes")
    # Each row consists of left and right frequency endpoints in hundredths.
    rows = [(350,420),(420,450),(450,480),(480,500),(500,520),(520,530),
            (530,540),(540,545),(545,547),(547,549),(549,550)]
    cursor = 350
    floor = F(1, 200)
    checked = 0
    for left, right in rows:
        assert left == cursor < right
        cursor = right
        w, W = F(left,100), F(right,100)
        assert W*L < 1
        den = 64 + (64*L**2-1)*W**2
        assert 64*L**2 > 1 and den < 100  # c < 1/5
        # If |Q_Omega| >= |Q_B|, its tangent lies in [y_lo,y_hi].
        # Parameters in each triple are 100*(y,alpha,beta).
        if left < 480:
            triples = [(39 if left < 450 else 47,95,113),(85,100,150)]
            slope = 0
        else:
            triples = [(50,101,122),(96,121,252)]
            slope = RHO
        y_lo, y_hi = F(triples[0][0],100), F(triples[1][0],100)
        assert y_lo**2 * (64+(64*L**2-1)*w**2) <= w**2
        assert W*L <= y_hi
        t_min = w*(F(1,6)-(L-F(1,6))*W**2*L**2)
        assert t_min > 0 and L > F(1,6)
        exps = [taylor(-12*x/w, (1,))-REM for x, _, _ in table]
        for ty, ta, tb in triples:
            y, alpha, beta = (F(v,100) for v in (ty,ta,tb))
            r = alpha*w/4 - beta/2
            v = F(44,100)*beta
            assert r > 0
            if slope:
                r0 = (r-F(3,40)*v)/F(23,20)
                kappa = F(29,48)*r0+F(35,96)*v
                assert r0 > 0 and kappa >= F(9,20)
                assert F(9,20)*F(1,2) > slope**2
            offset = -3*alpha*W/8-beta*K_UPPER+slope*(t_min-y)
            M = 1+y+beta*(12/w)**2
            assert 5*alpha-1-y+offset > floor
            for (x, cosx, sinx), expx in zip(table, exps):
                val = cosx+y*sinx+alpha*x+beta*expx+offset
                assert val-M/(8*GRID**2) > floor, (w,W,y,x,val)
                checked += 1
    assert cursor == 550
    print(f"PASS {len(rows)} closed frequency intervals covering [7/2,11/2]")
    print(f"PASS {checked} grid bounds, including the interpolation allowance")
    print("PASS uniform scalar margin > 1/200, and angular penalty constants")


if __name__ == "__main__":
    check()
