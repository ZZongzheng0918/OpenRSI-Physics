"""Reproduce the one-port threshold-readout checks. Requires Python 3.7+.

Run: python readout.py
The report on standard output has no external inputs. Exact integer sums
certify all detector columns. Fock probabilities and their phase derivatives
use 72-digit Decimal arithmetic at theta=1/N radians.
"""
from decimal import Decimal as R, getcontext
from fractions import Fraction as Q
from math import factorial, gcd


def comb(n, k):
    return factorial(n) // (factorial(k) * factorial(n-k))


def lcm(*values):
    result = 1
    for value in values:
        result = result // gcd(result, value) * value
    return result


getcontext().prec = 72
ZERO, ONE = R(0), R(1)
TOL = R("1e-58")


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def close(x, y, why):
    require(abs(x - y) <= TOL * max(ONE, abs(x), abs(y)), why)


def detector(N, custom=None):
    """Return the exact-calibrated weights and the full P(D | j) rows.

    d = 1/h, eta = u/v. Common denominators permit exact summation
    even in the tails with more clicks than incident photons.
    """
    M = 1 << (N*N - 1).bit_length()
    h, u, v = 20*M, 4*N - 1, 4*N
    if custom is not None:
        M, h, u, v = custom
    t = [Q(1)]
    for c in range(N):
        t.append(t[c] * (1 - Q(2*M*v, u*(M-c))))
    # t[c] is zero for c > N. Compute w[D] with denominator T*(h-1)^M.
    T = lcm(*(a.denominator for a in t))
    packed = [a.numerator * (T // a.denominator) for a in t]
    hp = [h**i for i in range(M+1)]
    hm = [(h-1)**i for i in range(M+1)]
    scale = T * hm[M]
    w = [hm[D] * sum((-1)**l * comb(M-D, l) * hp[M-D-l] * packed[D+l]
                     for l in range(N-D+1)) for D in range(M+1)]
    require(all(z == 0 for z in w[N+1:]), "dark-weight support")
    # Upper envelope from the triangle inequality, including dark inversion.
    bound = abs(t[-1]) * Q(h+1, h-1)**M
    wmax = Q(max(map(abs, w)), scale)
    require(wmax <= bound, "weight bound")

    # Dark-count conditional law. Each row has denominator h^M.
    dark = []
    for c in range(N+1):
        row = [0]*c + [comb(M-c, D-c) * hm[M-D] * hp[c]
                       for D in range(c, M+1)]
        require(sum(row) == hp[M], "dark row normalization")
        require(sum(a*b for a, b in zip(row, w)) == hp[M]*hm[M]*packed[c],
                "inverse dark kernel")
        dark.append(row)

    # Direct sum over k surviving photons and onto maps to c occupied
    # bins, using Stirling numbers of the second kind. This does not
    # generate the detector law via the inverse-weight recurrence.
    stir = [[1] + [0]*N]
    for k in range(1, N+1):
        stir.append([0] + [c*stir[k-1][c] + stir[k-1][c-1]
                           for c in range(1, N+1)])
    law = []
    for j in range(N+1):
        base = (v*M)**j
        occ = [comb(M, c)*factorial(c)*sum(
                    comb(j, k)*u**k * ((v-u)*M)**(j-k) * stir[k][c]
                    for k in range(c, j+1)) for c in range(j+1)]
        require(sum(occ) == base, "loss and occupancy normalization")
        require(sum(occ[c]*packed[c] for c in range(j+1)) ==
                (-1)**j * base*T, "pre-dark parity")
        full = [sum(occ[c]*dark[c][D] for c in range(j+1))
                for D in range(M+1)]
        den = base * hp[M]
        require(sum(full) == den and min(full) > 0, "full likelihood")
        require(sum(a*b for a, b in zip(full, w)) == (-1)**j * den*scale,
                "full conditional parity")
        law.append([R(a)/den for a in full])
    return law, [R(a)/scale for a in w], R(bound.numerator)/bound.denominator


def sincos(x):
    """Sine and cosine from Taylor series for |x| <= 1/2."""
    require(abs(x) <= ONE/2, "angle outside series range")
    s, c = x, ONE
    for k in range(1, 45):
        s += (-1)**k * x**(2*k+1)/factorial(2*k+1)
        c += (-1)**k * x**(2*k)/factorial(2*k)
    close(s*s+c*c, ONE, "trigonometric normalization")
    return s, c


def monomial(s, c, r, t):
    """sin(x)^r cos(x)^t, together with its derivative in x."""
    value = s**r * c**t
    slope = ((r*s**(r-1) * c**(t+1) if r else ZERO) -
             (t*s**(r+1) * c**(t-1) if t else ZERO))
    return value, slope


def fock(a, b, s, c):
    """Single matched-mode input |a,b>, with s,c at half the phase.

    Coefficient of X^j Y^(a+b-j) in (cX+sY)^a (-sX+cY)^b.
    Squaring with the factorial ratio avoids numerical square roots.
    """
    p, dp = [], []
    for j in range(a+b+1):
        amp = slope = ZERO
        for i in range(max(0, j-b), min(a, j)+1):
            k = j-i
            coef = comb(a, i)*comb(b, k)*(-1)**k
            value, derivative = monomial(s, c, a-i+k, i+b-k)
            amp += coef*value
            slope += coef*derivative/2
        fac = R(factorial(j)*factorial(a+b-j))/(factorial(a)*factorial(b))
        p.append(fac*amp**2)
        dp.append(2*fac*amp*slope)
    close(sum(p), ONE, "Fock probabilities")
    close(sum(dp), ZERO, "Fock derivatives")
    return p, dp


def number_law(N, q, theta):
    """q is squared one-particle overlap. Second pulse occupies
    sqrt(q) a + sqrt(1-q) a_perp in internal mode space. Different
    perpendicular photon numbers are orthogonal sectors of the readout.
    """
    n = N//2
    p, dp = [ZERO]*(N+1), [ZERO]*(N+1)
    s, c = sincos(theta/2)
    for k in range(n+1):
        mix = comb(n, k) * (q**k if k else ONE) * (
            (1-q)**(n-k) if k != n else ONE)
        if not mix:
            continue
        x, dx = fock(n, k, s, c)
        y, dy = fock(0, n-k, s, c)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                p[i+j] += mix*a*b
                dp[i+j] += mix*(dx[i]*b + a*dy[j])
    close(sum(p), ONE, "ideal law")
    close(sum(dp), ZERO, "ideal law derivative")
    return p, dp


def parity_polynomial(N, q, theta):
    """Independent diagonal matrix element of the doubled-angle rotation."""
    s, c = sincos(theta)
    n = N//2
    value = derivative = ZERO
    for i in range(n+1):
        coef = (-1)**n * comb(n, i)**2 * ((-q)**i if i else ONE)
        a, b = monomial(s, c, 2*i, N-2*i)
        value += coef*a
        derivative += coef*b
    return value, derivative


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def fisher(p, dp):
    require(len(p) == len(dp) and min(p) > 0, "strict outcome support")
    return sum(d*d/a for a, d in zip(p, dp))


def verify(N, q, law, weights):
    theta = ONE/N
    p, dp = number_law(N, q, theta)
    # All D=0,...,M are included in both normalization and Fisher information.
    rows = list(zip(*law))
    obs = [dot(row, p) for row in rows]
    slope = [dot(row, dp) for row in rows]
    close(sum(obs), ONE, "observed probability")
    close(sum(slope), ZERO, "observed derivative")
    mean, deriv = dot(obs, weights), dot(slope, weights)
    exact, dexact = parity_polynomial(N, q, theta)
    close(mean, exact, "calibrated parity")
    close(deriv, dexact, "calibrated parity derivative")
    close(dot(p, [(-1)**j for j in range(N+1)]), exact, "Fock parity")
    close(dot(dp, [(-1)**j for j in range(N+1)]), dexact, "Fock derivative")
    var = sum(a*(b-mean)**2 for a, b in zip(obs, weights))
    info, ideal = fisher(obs, slope), fisher(p, dp)
    qfi0 = R(N*(N+2))/2
    qfi = N + q*N*N/2
    if q == ONE:
        close(ideal, qfi0, "ideal twin Fock FI")
    lower = deriv**2/var
    require(0 < lower <= info+TOL and info <= ideal+TOL and
            ideal <= qfi+TOL, "Fisher inequalities")
    return (obs[0], sum(obs[N+1:]), mean, deriv, info, info/qfi0,
            lower/qfi0, qfi)


def main():
    print("PC-5966 | Single-port threshold detector verification")
    print("theta=1/N rad, eta=1-1/(4N), M=next power of two >= N^2, d=1/(20M).")
    print("q = squared overlap of the two input modes. Parity = (-1)^j.")
    print("F0=N(N+2)/2 is the matched ideal QFI. Fq=N+q*N^2/2.")
    print("Full FI sums all D=0,...,M, with no postselection.")
    print("LB = squared derivative of mean weight divided by weight variance.")
    print("Exact detector tests include every incident j=0,...,N.")
    print()
    for N in (2, 4, 6, 8, 10, 12, 16):
        law, weights, bound = detector(N)
        print(f"N={N:2d}  M={len(weights)-1:3d}  F0={N*(N+2)//2:3d}  "
              f"max|w|={max(map(abs, weights)):.9f}  bound={bound:.9f}")
        print(" q     P(D=0)       P(D>N)        mean(w)       dmean/dtheta"
              "     full FI       FI/F0        LB/F0      Fq")
        for q in (ONE, ONE/2, ZERO):
            a, b, m, r, f, ratio, lb, fq = verify(N, q, law, weights)
            print(f"{q:.1f}  {a:.6E}  {b:.6E}  {m: .9f}  {r: .9f}"
                  f"  {f:12.8f}  {ratio:.8f}  {lb:.8f}  {fq:6.1f}")
        print()
    print("PASS: exact loss/collision, inverse dark and conditional parity checks.")
    print("PASS: probabilities, derivatives, doubled-angle parity and FI checks.")
    print("Arithmetic: exact integers and fractions for detector identities,")
    print("72-digit Decimal for optics and likelihoods, tolerance 1e-58")
    print("times max(1, |x|, |y|) for the equality checks.")


if __name__ == "__main__":
    main()
