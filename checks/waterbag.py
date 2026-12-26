"""Relativistic transverse waterbag checks. Standard library, no external data.
Run python -I -B checks/waterbag.py, optionally with --record.
Profiles are local time slices, not time-domain simulations.
"""
import argparse
from math import asinh, comb, fsum, log2, sqrt
from pathlib import Path


def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def simpson(n):
    for i in range(n+1):
        yield i/n,(1 if i in (0,n) else (4 if i%2 else 2))/(3*n)


def check_states():
    """Randomized states with transverse momentum w and w_x=-q A_x."""
    seed = 19371

    def uniform():
        nonlocal seed
        seed = (1664525*seed + 1013904223) % (2**32)
        return seed / 2**32

    def signed():
        return 2*uniform()-1

    error, residual, stress_min = 0., 0., float('inf')
    for _ in range(48):
        a = signed()*1.4
        b = a + 0.2 + 2*uniform()
        w2, w3, dx2, dx3 = (signed() for _ in range(4))
        m, c = 0.4+uniform(), 1+uniform()
        q, field, ax, bx = (signed() for _ in range(4))
        r = m*m + w2*w2 + w3*w3
        d = w2*dx2+w3*dx3
        e = q*field

        def energy(p):
            return sqrt(r+p*p)

        def speed(p):
            return p/energy(p)

        def force(p):
            return e-d/energy(p)

        def primitive(p):
            return 0.5*(p*energy(p)-r*asinh(p/sqrt(r)))

        at = force(a)-ax*speed(a)
        bt = force(b)-bx*speed(b)
        j = k = dj = dk = source = 0.
        for t, weight in simpson(1024):
            dp = weight*(b-a)
            p = a+(b-a)*t
            j += dp*speed(p)
            k += dp*speed(p)*p
            # Interior x derivatives at fixed p. Boundary terms are added below.
            dj -= dp*p*d/energy(p)**3
            dk -= dp*p*p*d/energy(p)**3
            source += dp*force(p)
        exact_source = e*(b-a)-d*(asinh(b/sqrt(r))-asinh(a/sqrt(r)))
        error = max(error, abs(j-(energy(b)-energy(a))),
                    abs(k-(primitive(b)-primitive(a))), abs(source-exact_source))
        residual = max(residual, abs(c*(bt-at+speed(b)*bx-speed(a)*ax+dj)),
                       abs(c*(b*bt-a*at+b*speed(b)*bx-a*speed(a)*ax+dk-source)))
        stress_min = min(stress_min, c*(k-j*(b+a)/2))
    check(error < 2e-11 and residual < 2e-11 and stress_min > 0.,
          ('point states', error, residual, stress_min))
    return error, residual, stress_min


# A nonuniform smooth slice near x=0 with C=1. Endpoints are polynomials.
# The support has order-one width independent of cell size.
A = (-0.71, 0.28, 0.32, -0.48, 0.19)
B = (1.15, -0.37, 0.17, 0.21, 0.23)
N = tuple(b-a for a,b in zip(A,B))
P = tuple(0.5*fsum(B[i]*B[j]-A[i]*A[j]
                   for i in range(5) for j in range(5) if i+j == k)
          for k in range(9))
MASS, CHARGE = 0.85, -1.1


def average(poly, x, h, order):
    """Average xi^order poly(x+xi), xi uniform on [0,h]."""
    return fsum(a*comb(i,j)*x**(i-j)*h**(order+j)/(order+j+1)
                for i,a in enumerate(poly) for j in range(i+1))


def derivative(poly):
    return tuple(i*poly[i] for i in range(1, len(poly)))


def raw(poly, x, h):
    dp = derivative(poly)
    return (average(poly,x,h,0)-average(dp,x,h,1)
            +0.5*average(derivative(dp),x,h,2))


def fields(x):
    # E_parallel obeys E_x=q n locally. w_x=-q A_x.
    e = 0.37+CHARGE*fsum(a*x**(i+1)/(i+1) for i,a in enumerate(N))
    w2, w3 = 0.27+0.61*x-0.53*x*x, -0.59+0.13*x+0.48*x*x
    dx2, dx3 = 0.61-1.06*x, 0.13+0.96*x
    return e,w2,w3,dx2,dx3


def coefficients(x,h):
    """Closure coefficients from the reconstructed averaged moment fields."""
    n,p = raw(N,x,h),raw(P,x,h)
    a,b = p/n-n/2,p/n+n/2
    e,w2,w3,dx2,dx3 = fields(x)
    r = MASS**2+w2*w2+w3*w3
    ha,hb = sqrt(r+a*a),sqrt(r+b*b)
    span = asinh(b/sqrt(r))-asinh(a/sqrt(r))
    return ((hb-ha)/n, 0.5*(b*hb-a*ha-r*span)/n,
            CHARGE*e-(w2*dx2+w3*dx3)*span/n, w2*span/n, w3*span/n)


def microscopic(x):
    """Independent integration directly from the unfiltered endpoints."""
    a,b = (fsum(c*x**i for i,c in enumerate(poly)) for poly in (A,B))
    e,w2,w3,dx2,dx3 = fields(x)
    r = MASS**2+w2*w2+w3*w3
    values = [0.]*5
    for t, weight in simpson(512):
        p = a+(b-a)*t
        H = sqrt(r+p*p)
        for i,value in enumerate((p/H,p*p/H,CHARGE*e-(w2*dx2+w3*dx3)/H,w2/H,w3/H)):
            values[i] += weight*(b-a)*value
    return values


def cell(h):
    """Rectangular cell [0,h] times [-h,h] twice. Transverse odd powers
    vanish, each square supplies h^2/3. Three longitudinal rows per field
    are independent. Hold the same applied field on both sides of the test.
    """
    step = 2**-10
    vals = [coefficients(i*step,h) for i in range(-2,3)]
    jet = []
    # Fourth-order stencils for the first and half the second derivatives.
    for m2,m1,o,p1,p2 in zip(*vals):
        jet.append((o, (m2-8*m1+8*p1-p2)/(12*step),
                    (-m2+16*m1-30*o+16*p1-p2)/(24*step*step)))
    polys = [tuple(average(poly,0.,h,i) for i in range(3)) for poly in (N,P)]
    rows = polys[0]
    direct = [[0.]*5 for _ in range(3)]
    for t,weight in simpson(64):
        state = microscopic(h*t)
        for degree in range(3):
            for i,value in enumerate(state):
                direct[degree][i] += weight*(h*t)**degree*value
    error = 0.
    for ix,iy,iz in ((i,j,k) for i in range(3) for j in range(3-i) for k in range(3-i-j)):
        trans = 0. if iy%2 or iz%2 else h**(iy+iz)/((iy+1)*(iz+1))
        for poly,moments in zip((N,P),polys):
            quad = fsum(weight*(h*t)**ix*fsum(v*(h*t)**k for k,v in enumerate(poly))
                        for t,weight in simpson(256))
            check(abs(trans*(moments[ix]-quad)) < 2e-12, 'raw moments')
        for i,co in enumerate(jet):
            closed = fsum(co[j]*rows[ix+j] for j in range(3-ix-iy-iz))
            error = max(error,abs(trans*(closed-direct[ix][i])))
    reconstructed = raw(N,0.,h)
    physical = microscopic(0.)
    maxwell = abs(CHARGE)*max(abs(reconstructed-N[0]),
        *(abs(reconstructed*jet[i][0]-physical[i]) for i in (0,3,4)))
    return error,maxwell


def run():
    a,b,c = check_states()
    lines = [f'48 states: max quadrature discrepancy {a:.5e}',
             f'Max number and momentum balance residual {b:.5e}',
             f'Min longitudinal stress {c:.5e}',
             '20 raw fields: h  max flux/source error  max physical source error']
    history = []
    for j in range(3,9):
        h = 2.**(-j)
        result = cell(h)
        history.append(result)
        lines.append(' '.join(f'{x:.8e}' for x in (h,*result)))
    rates = [log2(a/b) for a,b in zip(history[-2],history[-1])]
    check(all(abs(value-3)<0.1 for value in rates),('cell orders',rates))
    lines.append('last rates '+' '.join(f'{x:.5f}' for x in rates))
    return '\n'.join(lines+['PASS'])+'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--record',action='store_true')
    result = run()
    if parser.parse_args().record:
        (Path(__file__).resolve().parents[1]/'records'/'waterbag.txt').write_text(result,encoding='utf-8')
    print(result,end='')
