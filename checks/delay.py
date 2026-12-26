"""Self-exclusion and retarded derivatives in the paper, Sections 13-15.

The trajectories here are prescribed kinematic probes of the field functional.
No solution of a coupled delay initial value problem is assumed or claimed.
Units suppress the common 1/(4 pi). Requires NumPy only.
"""
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss


def root(t, x, origin, amp):
    # Monotone residual, bisection independent of derivatives.
    left, right = np.zeros_like(x), np.full_like(x, 8.)
    for _ in range(60):
        m = (left+right)/2
        rhs = np.abs(x-origin-amp*np.sin(t-m))
        left = np.where(m < rhs,m,left)
        right = np.where(m < rhs,right,m)
    r = (left+right)/2
    if np.max(np.abs(r-np.abs(x-origin-amp*np.sin(t-r)))) > 4e-15:
        raise ArithmeticError('retarded time')
    return r


def field(t,x):
    # Source at .28 sin(t), receiver on its positive axis.
    # E=(1+v)/(1-v) R^-2. The radiation term vanishes on this axis.
    r = root(t,x,0.,.28)
    v = .28*np.cos(t-r)
    acc = -.28*np.sin(t-r)
    jerk = -v
    rp = 1/(1-v)
    vp = -acc*rp
    rpp = vp*rp**2
    vpp = jerk*rp**2-acc*rpp
    g = (1+v)*rp
    gp = 2*vp*rp**2
    gpp = 2*vpp*rp**2+4*vp**2*rp**3
    return (g/r**2, gp/r**2-2*g*rp/r**3,
            gpp/r**2-4*gp*rp/r**3-2*g*rpp/r**3+6*g*rp**2/r**4)


def main():
    # min distance >= 3-.28-.17 = 2.55, speed <= .28.
    t=np.linspace(-2.,4.,141)[:,None]
    y=3.+.17*np.sin(t)
    x=y+np.linspace(-.16,.16,51)
    self_r=root(t,x,3.,.17)
    other_r=root(t,x,0.,.28)
    a=.36
    if not (np.max(self_r)<a and 2*a<np.min(other_r)):
        raise ArithmeticError('cutoff plateaus')
    lines=[f"max self delay {self_r.max():.7f} < {a}, "
           f"min distinct delay {other_r.min():.7f} > {2*a}"]
    # D_x Phi from the exact retarded phase: R_x=1/(1-v).
    # Verify the electric field independently by differentiating potentials.
    def potentials(t,x):
        r=root(t,x,0.,.28)
        v=.28*np.cos(t-r)
        phi=1/((1-v)*r)
        return phi, v*phi
    e=.0001
    fd=(-(potentials(t,y+e)[0]-potentials(t,y-e)[0])
        -(potentials(t+e,y)[1]-potentials(t-e,y)[1]))/(2*e)
    exact=field(t,y)[0]
    delta=np.max(abs(fd-exact))
    lines.append(f'Max error vs independent potential differences {delta:.3e}')
    if delta>1e-8:
        raise ArithmeticError('potential comparison')
    z,w=leggauss(22)
    lines.append('h   one-sided max error   symmetric max error')
    hist=[]
    for j in range(6):
        h=.14/2**j
        errors=[]
        for offset in (h*(1+z)/2,h*z):
            val,d1,d2=field(t,y-offset)
            diff=(val+d1*offset+.5*d2*offset**2-exact)@(w/2)
            errors.append(np.max(np.abs(diff)))
        hist.append(np.array(errors))
        lines.append(f'{h:.8f}  {errors[0]:.7e}  {errors[1]:.7e}')
    rates=np.log2(hist[-2]/hist[-1])
    lines.append(f'last rates {rates[0]:.5f} {rates[1]:.5f}')
    if not np.allclose(rates,[3,4],rtol=0,atol=.07):
        raise ArithmeticError('rate')
    out='\n'.join(lines+['PASS'])+'\n'
    print(out,end='')
    if '--record' in sys.argv:
        (Path(__file__).resolve().parents[1]/'records'/'delay.txt').write_text(out,encoding='utf-8')


if __name__=='__main__':
    main()
