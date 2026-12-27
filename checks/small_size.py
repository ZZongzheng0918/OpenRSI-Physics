"""Exact finite-size stress test of Section 8 at N=2, M=4, theta=pi/6."""
from fractions import Fraction as Q
from math import comb

M = 4


def check(eta, dark):
    # Ideal J has probabilities 1/8, 3/4, 1/8 for twin one-photon inputs.
    # Their derivatives are sqrt(3)/4 times 1, -2, 1 respectively.
    a = 1 - eta
    pre = ((Q(1), Q(0), Q(0)),
           (a, eta, Q(0)),
           (a*a, 2*a*eta + eta**2/M, eta**2*(M-1)/M))

    def transition(j, D):
        return sum(pre[j][c] * comb(M-c, D-c) * dark**(D-c)
                   * (1-dark)**(M-D) for c in range(min(2, D)+1))

    prob, slope = [], []
    for D in range(M+1):
        x, y, z = (transition(j, D) for j in range(3))
        prob.append((x+6*y+z)/8)
        slope.append(x-2*y+z)
    assert sum(prob) == 1 and sum(slope) == 0 and min(prob) >= 0
    assert all(p > 0 or s == 0 for p, s in zip(prob, slope))
    fraction = Q(3, 64) * sum(s*s/p for s, p in zip(slope, prob) if p)
    bound = (1-(1-eta)**2) * (1-dark**M)
    assert 0 < fraction <= bound <= 1
    return fraction, bound


print("Matched twin input, N=2, M=4, theta=pi/6, QFI=4")
print("    survival         dark       FI/QFI        upper")
for k in (2, 10, 100, 1000, 10000):
    for eta, dark in ((Q(1, k), Q(0)), (Q(1), 1-Q(1, k)),
                      (Q(1, k), 1-Q(1, k))):
        ratio, cap = check(eta, dark)
        print(f"{str(eta):>12} {str(dark):>12} {float(ratio):12.5e} {float(cap):12.5e}")
print("All 15 exact Fisher-information upper bounds passed.")
