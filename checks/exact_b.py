"""Corrected exact B certificate from archived proposals. Standard library only."""
import runpy
import time
import zlib
from fractions import Fraction as Q
from pathlib import Path

R = Path(__file__).resolve().parents[1]/"records"
mesh = runpy.run_path(str(Path(__file__).with_name("mesh.py")))
P, triangles = mesh["P"], mesh["triangles"]


def validate(n):
    path = R/f"B{n}.zlib"
    y = list(map(int,zlib.decompress(path.read_bytes()).split()))
    # Independently reconstruct the adjoint residual from the true boundary load.
    assert len(y) == (n+1)**2 and y[0] == 0 and P%(8*n)==0
    residual = [0]*len(y)       # measured in units 1/(48 n P)
    for h in range(n+1):
        q = 1 if h in (0,n) else 2
        a = h*(n+1)
        residual[a] -= 24*P*q
        residual[a+n//2] += 48*P*q
        residual[a+n] -= 24*P*q
        residual[h] -= 15*P*q
        residual[h+n*(n+1)] += 15*P*q
    # disk center = 5X/2, radius = 2|X|. Track the largest distance per side.
    largest = {1:0,-1:0}
    for a,b,c,o,h in triangles(n):
        X = P if h == 1 else 3*P//4
        u,v = n*o*(y[b]-y[a]), n*o*(y[c]-y[a])
        fac = (24 if h == 1 else 32)*o
        residual[a] += fac*(u+v)
        residual[b] -= fac*u
        residual[c] -= fac*v
        largest[h] = max(largest[h], (2*h*u-5*X)**2+(2*h*v)**2)
    d = Q(sum(map(abs,residual[1:])),48*n*P)
    # sqrt(2)n * 2sqrt(n) * d <= 3 n ceil(sqrt(n)) d
    eps = 3*n*mesh["ceilroot"](n)*d
    slack = min((2 if h == 1 else Q(3,2)) -
                Q(mesh["ceilroot"](largest[h]),2*P) for h in (1,-1))
    assert slack > eps
    floors = [16528,13796,11070,8337,5597,2849]
    ceilings = [3,36,409,4350,52667,554270]
    j = mesh["SIZES"].index(n)
    assert slack>=Q(floors[j],100000) and eps<=Q(ceilings[j],10**10)
    return slack,eps


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for n in mesh["SIZES"]:
        t = time.perf_counter()
        slack, eps = validate(n)
        print(f"B {n:3d} exact 15/64  margin >= {int(100000*slack)/100000:.5f}  "
              f"gradient error <= {int(eps*10**10+1)/10**10:.10f}  {time.perf_counter()-t:.6f} s")
