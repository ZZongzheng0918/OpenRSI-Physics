"""Certified scalar inequalities in conformal.md. Requires python-flint."""

from math import factorial
from flint import arb, acb, arb_mat, ctx

ctx.prec = 112
Q = arb
J = acb(0, 1)
LIMIT = Q(29) / 4
MAX_MU = Q(267) / 1000
LOSS = Q(1865) / 100000
TAU = Q(17) / 25
N = 96
D = 10
ERROR = Q(1) / 10**9


def box(a, b):
    return Q((a + b) / 2, (b - a) / 2)


def torsion(r0, r1, y0, y1, depth=0):
    """r = sqrt(mu/(1-mu)), y = sqrt(1-3 nu/mu)."""
    r, y = box(r0, r1), box(y0, y1)
    loss = r**2 * (1 + y**2 + (r*(1-y**2)-y)**2)
    if loss > 12 * LOSS * (1+r**2)**2:
        return 1
    if depth > 30:
        raise ArithmeticError(("torsion", r, y))
    if depth % 2 == 0:
        m = (r0 + r1) / 2
        return (torsion(r0, m, y0, y1, depth+1)
                + torsion(m, r1, y0, y1, depth+1))
    m = (y0 + y1) / 2
    return (torsion(r0, r1, y0, m, depth+1)
            + torsion(r0, r1, m, y1, depth+1))


def bessel(j, s):
    """sum (s/4)^l j! / (l! (l+j)!), |s| <= 25."""
    a = acb(1)
    for l in range(32, 0, -1):
        a = 1 + s*a/(4*l*(j+l))
    e = Q(0, Q(1)/10**40)
    return a + acb(e, e)


REAL_Q = (bessel(2, acb(25))/bessel(0, acb(25))).real / 8


def matrix():
    """For each quadratic kernel collect terms by the sum of the powers."""
    length = 2*D+1
    rows = []
    for n in range(1, N):
        a, c, ell = [[Q(0) for _ in range(2*length)] for _ in range(3)]
        for p in range(D+1):
            for q in range(D+1):
                j = p+q
                w = Q(1)/(factorial(p)*factorial(q))**2
                if j:
                    diff = Q(n)/(n+j) - Q(1)/(1+j) if n > 1 else Q(j)/(j+1)
                    ell[j] += w*diff/4
                for u, k in ((a, w*n/(4*(n+p)*(n+q)*(n+j+1))),
                             (c, w*n/(8*(1+p)*(n+q)*(n+j+1)))):
                    u[j] += k
                    u[j+length] += k*(1, 0, -1, 0)[(p-q) % 4]
        rows.extend((ell, a, c))
    return arb_mat(rows)


MAT = matrix()


def polynomials(w, h, theta):
    sn, cs = (theta/2).sin_cos()
    xi = acb(cs, sn)/h
    xi2 = xi*xi
    rot = (xi2.real, -xi2.imag, -xi2.real, xi2.imag)
    norm = abs(xi)**2
    powers = [Q(1)]
    for _ in range(2*D):
        powers.append(powers[-1]*(w/4))
    vec = [[powers[j-1]*rot[(j-1)%4] if j else Q(0),
            powers[j]*rot[j%4]] for j in range(2*D+1)]
    vec.extend([[Q(0), v*norm] for v in powers])
    return (MAT*arb_mat(vec)).entries()


def rotation_ok(w, h, q, theta):
    # For small frequencies use |W| <= 1. At higher frequencies verify
    # W'(1) = Re(exp(i theta/2) i w q) >= 0 to use the better bound.
    if w < 4:
        c = Q(1)
    else:
        sn, cs = (theta/2).sin_cos()
        if not (acb(cs, sn)*J*q).real > 0:
            return False, "wall derivative"
        c = cs*cs
    vals = polynomials(w, h, theta)
    ell_inf, b = vals[0], vals[5]
    for mu in (Q(0), MAX_MU):
        base = -mu*(b+c/8) - c*((Q(3)/4-TAU)*mu/16 + (1-mu)/(16*TAU))
        slope = c*((Q(3)/4-TAU)*mu/2 + 3*(1-mu)/(16*TAU))
        if not ell_inf + base - Q(1)/(2*N) > ERROR:
            return False, ("tail", mu, theta)
        for n in range(3, N):
            i = 6*(n-1)
            ell, a, cn = vals[i], vals[i+3], vals[i+5]
            f = ell - (1-mu)*a + 2*mu*cn + base + slope/n
            if not f > ERROR:
                return False, ("mode", n, mu, theta, f)
    return True, None


def frequency_check(w):
    h = bessel(0, J*w)
    qb = bessel(2, J*w)/h/8
    q = bessel(1, J*w)/h/2
    delta = abs(qb)
    lower = (w*delta/(REAL_Q*(625+w*w).sqrt())).asin() - (w/25).atan()
    if lower < 0:
        lower = Q(0)
    elif not lower > 0:
        lower = Q(0, abs(lower).upper())
    if not delta/lower.cos() > Q(1)/8 - LOSS:
        return False, "torsional rigidity"
    theta_b = -qb.arg()
    for endpoint in (lower, (w/4).atan()):
        ok, why = rotation_ok(w, h, q, (theta_b+endpoint)/2)
        if not ok:
            return False, why
    return True, None


def certify(a, b, depth=0):
    ok, why = frequency_check(box(a, b))
    if ok:
        return 1, depth
    if depth >= 25:
        raise ArithmeticError((a, b, why))
    mid = (a+b)/2
    left = certify(a, mid, depth+1)
    right = certify(mid, b, depth+1)
    return left[0]+right[0], max(left[1], right[1])


if __name__ == "__main__":
    r0, r1 = Q(603)/1000, Q(161)/100
    if not (r0**2 < MAX_MU/(1-MAX_MU) and r1**2 > Q(72)/28):
        raise ArithmeticError("torsion endpoints")
    cells = torsion(r0, r1, Q(0), Q(1))
    print("PASS torsion exclusion (267/1000 <= mu <= 18/25), rectangles:", cells)
    intervals, depth = certify(Q(0), LIMIT)
    print("PASS omega in [0, 29/4], intervals:", intervals, "max depth:", depth)
    print("PASS two phase endpoints, two mu endpoints, 3 <= n < 96 and n >= 96")
    print("PASS kernel polynomial margins greater than 10^-9")
