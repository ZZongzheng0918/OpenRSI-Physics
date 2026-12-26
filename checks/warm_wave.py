"""PC-4750: independent warm wave check, double precision, NumPy only.
No PDE integration is assumed. Integrate velocity moments on R^3 and
the nonlinear wave profile locally. Then average the resulting solution.
"""
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

W, U, Q, BETA, N0 = 0.31, 0.42, 1.15, 1.32, 0.73
T = BETA * Q * U
D = 4*Q*U*N0/(1-W*W)
a0, a1 = .83, -.52


def integrate_momenta():
    # Spherical coordinates about the drift axis. Integrate azimuth exactly.
    x, dx = leggauss(160)
    mu, dm = leggauss(90)
    r = ((1+x)/(1-x))[:,None]
    H = np.sqrt(1+r*r)
    drift = np.hypot(W,U)
    weight = (2*np.pi*r*r*(2*dx/(1-x)**2)[:,None]*dm
              *np.exp(-BETA*(H-drift*r*mu)))
    weight /= weight.sum()
    speed = (weight*(r*mu/H)).sum()
    parallel = (weight*(r*mu/H-drift)*r*mu).sum()
    transverse = (weight*.5*r*r*(1-mu*mu)/H).sum()
    e = max(abs(speed-drift),abs(parallel-1/BETA),abs(transverse-1/BETA))
    if e>1e-10:
        raise ArithmeticError(('velocity',e))
    return speed/drift, e


def profile(xi):
    a, ap = a0+0*xi, a1+0*xi
    dt = xi/96
    def f(a):
        return -D*np.sinh(T*a)
    for _ in range(96):
        k1,l1 = ap,f(a)
        k2,l2 = ap+dt*l1/2,f(a+dt*k1/2)
        k3,l3 = ap+dt*l2/2,f(a+dt*k2/2)
        k4,l4 = ap+dt*l3,f(a+dt*k3)
        a = a + dt*(k1+2*k2+2*k3+k4)/6
        ap = ap + dt*(l1+2*l2+2*l3+l4)/6
    return a, ap, f(a)


def offsets(h,ratio):
    x,wt = leggauss(32)
    xi = h*(x+1)/2
    wt = wt/2
    a,ap,app=profile(xi)
    cp = -D*np.sinh(T*a0)
    cpp = -D*T*np.cosh(T*a0)*a1
    err = 0.
    current = 0.
    wrong = 0.
    for s in [-1,1]:
        for sig in [-1,1]:
            r = sig*s*T
            n = N0*np.exp(r*a)
            nx = n*r*ap
            nxx = n*(r*app+r*r*ap*ap)
            vel = sig*U*ratio
            current += s*Q*vel*(wt@(n-xi*nx+xi*xi*nxx/2))
            wrong += s*Q*vel*(wt@(n+xi*nx+xi*xi*nxx/2))
            # Physical longitudinal momentum balance in the moving frame.
            for j in range(3):
                lhs = wt@(xi**j*nx)/BETA
                force = a1+(cp*xi if j<=1 else 0)+(cpp*xi**2/2 if j==0 else 0)
                rhs = s*Q*vel*(wt@(xi**j*n*force))
                err = max(err,abs(lhs-rhs))
    target = -(1-W*W)*cp
    return np.array([abs(current-target),err,abs(wrong-target)])


def main():
    value, err = integrate_momenta()
    lines = [f'Warm profile: maximum mean speed or pressure error {err:.3e}',
             'Single-sided mean: h  Maxwell-current  momentum-balance  reversed-dipole']
    history = []
    for j in range(3,9):
        h = 2.**(-j)
        result = offsets(h,value)
        history.append(result)
        lines.append(' '.join(f'{x:.8e}' for x in [h,*result]))
    rates = np.log2(history[-2]/history[-1])
    lines.append('last rates '+' '.join(f'{x:.5f}' for x in rates))
    if not np.allclose(rates,[3,3,1],atol=.10,rtol=0):
        raise ArithmeticError(rates)
    text = '\n'.join(lines+['PASS'])+'\n'
    print(text,end='')
    if '--record' in sys.argv:
        (Path(__file__).resolve().parents[1]/'records'/'warm_wave.txt').write_text(text,encoding='utf-8')


if __name__ == '__main__':
    main()
