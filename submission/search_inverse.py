"""Optional floating-point search. verify_inverse.py checks the output independently."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

times = [5, 10, 20, 30, 40, 50, 60, 80, 100, 120, 140, 160, 180, 200,
         220, 240, 260, 280, 300, 350, 400, 500, 600, 750, 900, 1100, 1400]
angles = (58, 65, 93, 104, 109, 114)
lam = np.geomspace(5.78, 1.e6, 1600)
p = np.array(times)[:, None]*1.e-4
u = lam*p
z1 = 1.06*np.sqrt(p)


def tail(z):
    return 1.129*z*(1+z*z)/(2+z*z)*np.exp(-1/z**2)


def solve(w, angle):
    z = (1. if angle == 58 else 1.038)*np.sqrt(p)
    m = np.exp(-u)
    kernels = np.vstack([m, (1+u)*m, (1+u-2*u*u)*m, (u/2-u*u)*m, 1/lam])
    targets = np.vstack([1-2.25675*z+1.387*z*z, 1-1.128375*z+tail(z1),
                         1-2.25675*z+tail(2*z1), -.5*np.maximum(
                             0, p-tail(2*z1)-.847*z1**3*np.exp(-1/z1**2)),
                         np.array([[.125]])]).ravel()
    names = [(kind, t) for kind in ('L', 'G0', 'G1', 'J') for t in times]+[('T',0)]
    obj = (np.exp(1j*angle/100)/(lam+1j*w)).real
    res = linprog(-obj, kernels, targets, np.ones((1, len(lam))), [1.],
                  bounds=(0,None), method="highs",
                  options={"dual_feasibility_tolerance": 1.e-9,
                           "primal_feasibility_tolerance": 1.e-9})
    if not res.success:
        raise ArithmeticError((w, angle, res.message))
    return [[key, t, k] for (key, t), val in zip(names, -res.ineqlin.marginals)
            if (k := round(float(val)*10**12)) > 0]


if __name__ == "__main__":
    rows = [[w, angle, solve(w, angle)] for w in range(10, 15) for angle in angles]
    Path(__file__).with_name('inverse.json').write_text(
        json.dumps(rows, separators=(',', ':'))+'\n', encoding="ascii")
    print("Generated", len(rows), "candidate spectral inequalities.")
