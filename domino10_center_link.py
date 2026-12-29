"""Exact center / exterior normalization check. Python 3.8+."""
from pathlib import Path
from fractions import Fraction as F
import runpy

here = Path(__file__).resolve().parent
net = runpy.run_path(str(here / 'profile11_net.py'))
center = net['lib']
P = center['P']
check = center['check']
coefs = list(map(F, (
    "0.0208924 0.0737903 -0.1727095 0.1316324 -0.2189177 0.8162816 "
    "-0.9890485 0.3853301 0.2193209 -0.2683483 -0.5041876 1.0669909 -0.7105650"
).split()))
check(net['x'] == coefs)
X, Q = center['build'](coefs)
Xnet, Znet = net['polys']()

# Parameters of the exterior root net.
s,t,r,w = [P(1,64**k) for k in range(4)]
L = F(3,2)*s
A = F(1,4)*(1+3*t)
B = 2*A + F(1,2)*(r-1)
C = (F(1,8)*(2*w-1) + F(3,2)*B - A)*F(1,6)

# Compute the moments directly from the raw integrals.
m = A-L+L**2*F(1,3)
n = B*F(1,4)-L*F(1,3)+L**2*F(1,12)
o = C-L*F(1,6)+L**2*F(1,30)
coords = [L-1, m, 2*n-m, 6*o-6*n+m]

def compose(poly):
    def horner(d, table):
        if d < 0:
            check(list(table) == [()])
            return P(table[()])
        rows = {}
        for powers,c in table.items():
            rows.setdefault(powers[-1],{})[powers[:-1]] = c
        ans = P()
        for j in range(max(rows),-1,-1):
            ans = ans*coords[d]
            if j in rows:
                ans = ans+horner(d-1,rows[j])
        return ans
    return horner(3,{tuple(center['decode'](k)):v for k,v in poly.x.items()}) * F(1,poly.q)

check(not (compose(X)-L**3*Xnet).x)
print('PASS center X = L^3 times exterior X')
check(not (compose(Q)-L**3*(Xnet-Znet**3)).x)
print('PASS center X-Z^3 = L^3 times exterior X-Z^3')
