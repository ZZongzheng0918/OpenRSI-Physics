"""Checks for the finite-cell identities. Python 3.10+, standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, factorial, prod, comb, exp, pi
from pathlib import Path
import sys


def require(value, message):
    if not value:
        raise AssertionError(message)


def add(*a):
    return tuple(map(sum, zip(*a)))


def sub(a, b):
    return tuple(i-j for i, j in zip(a, b))


def mf(a):
    return prod(map(factorial, a))


def through(d, n):
    if not d:
        yield ()
        return
    for k in range(n+1):
        for tail in through(d-1, n-k):
            yield (k,)+tail


def splits(a):
    return product(*(range(x+1) for x in a))


def algebra(d):
    """Expand the two compositions on formal derivatives of b and M.
    Key = (derivatives on b, derivatives on M, original moment index)."""
    z = (0,)*d
    rows = 0
    for a in through(d, 2):
        n = 2-sum(a)
        RT, RR, bR = [defaultdict(Q) for _ in range(3)]
        for r in through(d, n):
            outer = Q((-1)**sum(r), mf(r))
            bR[z, r, add(a, r)] += outer
            for t in through(d, n-sum(r)):
                idx = add(a, r, t)
                RR[z, add(r, t), idx] += outer/mf(t)
                for on_b in splits(r):
                    factor = prod(comb(x, y) for x, y in zip(r, on_b))
                    RT[add(t, on_b), sub(r, on_b), idx] += outer*factor/mf(t)
        nonzero = lambda D: {k:v for k,v in D.items() if v}
        require(nonzero(RT) == dict(bR), ('RT', d, a))
        require(nonzero(RR) == {(z,z,a): Q(1)}, ('inverse', d, a))
        rows += 1
    return rows


def warm():
    """Check spatial reconstruction of the moving-frame flux and source.
    Use six indices for (xi,pi), differentiate only in the first three.
    In the source input there is one less power of pi. No constant drift."""
    count = 0
    for ab in through(6, 2):
        a, b = ab[:3], ab[3:]
        n = 2-sum(ab)
        for i in [-1] + [j for j in range(3) if b[j]]:
            source = int(i != -1)
            b0 = tuple(j-int(k==i) for k,j in enumerate(b))
            out, goal = defaultdict(Q), defaultdict(Q)
            for l in through(3, n):
                sign = Q((-1)**sum(l), mf(l))
                for m in through(3, n+source-sum(l)):
                    if source and not sum(m):
                        continue
                    goal[(0,0,0),m,l,add(a,l),add(b0,m)] += sign/mf(m)
                    for x in through(3, n+source-sum(l)-sum(m)):
                        for h in splits(l):
                            coef = prod(comb(p,q) for p,q in zip(l,h))
                            key = add(x,h),m,sub(l,h),add(a,l,x),add(b0,m)
                            out[key] += sign*coef/(mf(m)*mf(x))
            require({k:v for k,v in out.items() if v} == dict(goal), ('warm',ab,i))
            count += 1
    return count


def inverse():
    # Formal Taylor coefficients in z^2, independent of numerical zeros.
    w = [Q(6*(-1)**j*(j+1),factorial(2*j+3)) for j in range(18)]
    A = [v*(1+Q(2*j,3)) for j,v in enumerate(w)]
    B = [v - (w[j-1]/3 if j else 0) for j,v in enumerate(A)]
    for j in range(len(w)):
        require(A[j] == Q((-1)**j,factorial(2*j+1)), 'sphere')
        require(B[j] == Q((-1)**j,factorial(2*j)), 'cos')
        result = sum(B[i]*B[j-i] for i in range(j+1))
        result += sum(A[i]*A[j-1-i] for i in range(j))
        require(result == int(j==0), 'ball inverse')
    worst = 0
    for z in (0.07, 1., pi, 4.493409457909064, 2*pi, 13., 98., 211.):
        # Includes a zero of the volume average and zeros of the sphere.
        W = 3*(sin(z)-z*cos(z))/z**3
        dw = 3*((z*z-3)*sin(z)+3*z*cos(z))/z**4
        aa = W+z*dw/3
        bb = aa-z*z*W/3
        worst = max(worst, abs(cos(z)*bb+z*sin(z)*aa-1))
    require(worst < 1e-11, 'ill-conditioned zero check')
    return worst


def obstructions():
    for k in range(2, 13):
        sums = [[0]*k for _ in range(3)]
        for j in range(k**3):
            s = (j%k + (j//k)%k + j//(k*k))%k
            for d in range(3):
                sums[d][s] += j**d
        require(all(len(set(row))==1 for row in sums), 'one-cell matching')
    for n in range(2,11):
        # Distinct velocities along one axis in [0,1/2].
        diffs = [sum((-1)**i*comb(n,i)*Q(i,2*n)**m for i in range(n+1))
                 for m in range(n+1)]
        require(not any(diffs[:-1]) and diffs[-1]!=0, 'transport obstruction')


def traveling():
    """Check the stationary first integrals along the Lorentz force and
    the Maxwell vector potential equation at independent sample points."""
    w,u,beta,charge,n0 = 0.35,0.44,1.06,1.27,0.77
    worst = 0
    for a,t in product((-.7,-.02,.57,1.2),(-.6,.3,1.5)):
        rho,j1,j3 = 0.,0.,0.
        for s,sig in product((-1,1), repeat=2):
            q=s*charge
            n=n0*exp(sig*beta*q*u*a)
            rho+=q*n
            j1+=q*n*w
            j3+=q*n*sig*u
            for v1,v2,v3 in product((-.4,.1,.31), repeat=3):
                f=(q*v3*t,0.,q*(w-v1)*t)
                dh=sum(x*y for x,y in zip((v1,v2,v3),f))
                worst=max(worst,abs(dh-w*f[0]),abs(f[2]+q*t*(v1-w)))
        from math import sinh
        a2=-4*charge*u*n0*sinh(beta*charge*u*a)/(1-w*w)
        worst=max(worst,abs(rho),abs(j1),abs(j3+(1-w*w)*a2))
    require(worst < 1e-13, 'traveling Maxwell example')
    return worst


def main():
    lines=[f"Exact operator and inverse checks: {algebra(3)} spatial and {algebra(6)} joint rows",
           f"Exact moving-frame flux and source checks: {warm()} rows",
           f"Ball inverse through z^34, worst selected-mode error {inverse():.3e}"]
    obstructions()
    lines+=["Exact matching and differing next flux: K=2..12, finite differences n=2..10",
            f"Warm traveling fields: maximum sampled residual {traveling():.3e}", "PASS"]
    text='\n'.join(lines)+'\n'
    print(text,end='')
    if '--record' in sys.argv:
        (Path(__file__).resolve().parents[1]/'records'/'algebra.txt').write_text(text, encoding='utf-8')


if __name__ == '__main__':
    main()
