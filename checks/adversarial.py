"""Independent positive and adversarial checks for PC-4750 (NumPy).

Coordinates are dimensionless and m=q=1. The one-dimensional spatial
windows are probability measures supported along the first spatial axis.
The force controls use three-dimensional Maxwell fields. No PDF formulas
are imported. The examples concern the scope of assumptions, not an
unregularized existence theorem or a full numerical evolution.

Run with python -I -B checks/adversarial.py [--record].
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss


def require(cond, what):
    if not cond:
        raise ArithmeticError(what)


def rate(table):
    return np.log2(np.divide(table[-2], table[-1]))


def nonlinear_stream(lines):
    # Evaluate a cold nonlinear graph at one instant. N(x) and P(x)
    # are density and on-graph mechanical momentum. Compare actual
    # moment integrals with Taylor fluxes from analytic derivatives.
    # Asymmetric window [0,h] avoids cancellation of odd errors.
    a,b,c,d = .45, -.93, .81, -.5
    v0 = a / np.sqrt(1+a*a)
    v1 = b / (1+a*a)**1.5
    v2 = 2*c/(1+a*a)**1.5 - 3*a*b*b/(1+a*a)**2.5
    x, wt = leggauss(40)
    wt = wt / 2
    results = []
    for j in range(3, 10):
        h = 2.**(-j)
        xi = h*(x+1)/2
        n = 1.1 + .23*xi - .45*xi**2
        p = a + xi*(b+xi*(c+d*xi))
        v = p/np.sqrt(1+p*p)
        N = [wt@(n*xi**k) for k in range(3)]
        errors = []
        for actual, coeffs in ((v, (v0,v1,v2/2)),
                               (v**2, (v0**2,2*v0*v1,v1**2+v0*v2))):
            for k in range(3):
                raw = wt@(xi**k*n*actual)
                model = sum(coeffs[t]*N[k+t] for t in range(3-k))
                errors.append(abs(raw-model))
        # Invalid shortcut: factor the mixed velocity moment into
        # the density dipole times the cell mean velocity.
        errors.append(abs(wt@(xi*n*v) - N[1]*(wt@(n*v))/N[0]))
        results.append(errors)
    rates = rate(results)
    require(np.max(abs(rates[:6]-3))<.04, ('stream', rates))
    require(abs(rates[6]-2)<.02, ('factorization',rates[6]))
    lines.append('Nonlinear graph: final rates for v, v^2 (three weights each), then factorization')
    lines.append(' '.join(f'{r:.5f}' for r in rates))


def velocity_laws(lines):
    # Positive laws on {0,1,2,3}. Equal 1,p,p^2 moments do not identify
    # the integrated current, even for spatially homogeneous data.
    law1 = (Q(1,2),Q(0),Q(1,2),Q(0))
    law2 = (Q(1,3),Q(1,2),Q(0),Q(1,6))
    delta = [x-y for x,y in zip(law1,law2)]
    diff = [sum(q*i**j for i,q in enumerate(delta)) for j in range(4)]
    require(diff == [0,0,0,-1], ('moment mismatch', diff))
    def gap(scale):
        p = scale*np.arange(4)
        return abs(np.array(delta,dtype=float) @ (p/np.sqrt(1+p*p)))
    # Fixed laws violate an unconditional closure. Shrinking p with
    # h satisfies the hypothesis of the local narrow-packet model.
    fixed = gap(1.)
    shrinking = [gap(2.**(-j)) for j in range(4,11)]
    require(fixed>.05, fixed)
    require(abs(rate(shrinking)-3)<.001, shrinking)
    lines.append(f'Identical 1,p,p^2 laws: fixed current gap {fixed:.9f}, shrinking rate {rate(shrinking):.5f}')


def raw_positivity(lines):
    # Symmetric window [-h,h], n(y)=1+3/4 cos(ky), k h=2 pi.
    # n>=1/4, but the signed reconstruction is negative at 0.
    x, w = leggauss(64)
    z = 2*np.pi*x
    rt = (w/2)@(1+.75*(np.cos(z)+z*np.sin(z)-.5*z*z*np.cos(z)))
    require(abs(rt+.5)<1e-12, rt)
    lines.append(f'Window-scale mode: actual density at center 1.75, reconstructed density {rt:.9f}')
    # The family has no h-independent derivative bounds.


def close_pair(lines):
    # Prepared electrostatic donor at -2h, receiver at y=0. Omit
    # 1/(4*pi), hold the past charges fixed, use the exact donor field.
    # Receiver center x=-xi with xi=h*u in [-h,h]. At the center,
    # E=1/(2h-xi)^2. Scale the longitudinal force by h^2.
    # Substitution r=2-u gives primitive -6/r+8/r^2-4/r^3.
    def primitive(r):
        return -Q(6,r)+Q(8,r*r)-Q(4,r**3)
    estimate = (primitive(3)-primitive(1))/2
    direct = Q(1,4)
    require(estimate == Q(10,27) and estimate/direct-1==Q(13,27), 'pair integral')
    u, w = leggauss(64)
    for h in (1., .25, .03125, 2.**-14):
        xi = h*u
        r = 2*h-xi
        sampled = (w/2)@(1/r**2-2*xi/r**3+3*xi**2/r**4)
        require(abs(h*h*sampled-float(estimate))<1e-12, 'pair cubature')
    lines.append(f'Close donor: h^2 times direct {direct}, pickup {estimate}, relative error {estimate/direct-1}')


def diagonal(lines):
    # A unit smooth radial cloud rests until t=0. Prescribe acceleration
    # a=e1 at 0+ as a test history. Its own static E0 obeys div E0=chi.
    # At fixed position E_tt=-a*chi by Maxwell and the initial current
    # derivative. Translating the receiver contributes -int d1 chi E01.
    # The magnetic term has zero second derivative at 0+. Independently
    # integrate the radial electrostatic field E0(r)=int_0^r chi(s)s^2 ds/r^2.
    def bump(r):
        return np.exp(-1/(1-r*r))
    x,w = leggauss(140)
    r = (1+x)/2
    weight = w/2
    norm = 4*np.pi*(weight@(r*r*bump(r)))
    chi = bump(r)/norm
    dchi = -2*r*chi/(1-r*r)**2
    s = r[:,None]*r[None,:]
    E0 = ((s*s*bump(s))@weight)/(r*norm)
    sq = 4*np.pi*(weight@(r*r*chi*chi))
    # Integrate cos(theta)^2 over the sphere.
    translation = -2*np.pi*(w@(x*x))*(weight@(r*r*dchi*E0))
    curvature = translation-sq
    require(abs(translation/sq-1/3)<2e-12, ('self translation',translation,sq))
    require(abs(curvature/sq+2/3)<2e-12 and curvature<0, 'self correction')
    lines.append(f'Fixed cloud: self-force curvature {curvature:.9f}, divided by int chi^2 {curvature/sq:.9f}')


def main():
    lines = ['PC-4750: assumption stress tests and positive controls']
    for test in (nonlinear_stream,velocity_laws,raw_positivity,close_pair,diagonal):
        test(lines)
    report = '\n'.join(lines+['PASS'])+'\n'
    print(report,end='')
    if '--record' in sys.argv:
        (Path(__file__).resolve().parents[1]/'records'/'adversarial.txt').write_text(
            report,encoding='utf-8')


if __name__ == '__main__':
    main()
