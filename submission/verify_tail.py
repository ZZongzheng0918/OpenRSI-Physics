"""Rigorous scalar bounds for tail.md. Python with python-flint 0.9.0."""
from flint import arb as R, ctx
ctx.prec = 112
pi, rt = R.pi(), R(2).sqrt()
K, r = R(125)/6, R(106)/100
X = K/r
a = R(74)/100
phi = R(9)/100
assert r/(r+(r*r-1).sqrt()) > a and a*X/rt > 10
assert (rt/X+2*rt/X**2)/(1-rt/X-2*rt/X**2) < phi
assert (1-rt/X)**(-1) < R(1078)/1000
w = (2*K.sqrt()*(-(K-1)/rt).exp() + rt*K.sqrt()/4*(-K/(2*rt)).exp()
     + (-K/(5*rt)).exp()/K + rt/(4*K)*(R(5)/4)**(R(3)/2))
assert w < R(3)/100
print("PASS geometric thresholds, phase, disk Riccati bound")
A = R(462)/1000
assert (-R(1)).exp() < A*(R(9)/10)**2
assert 100*(-R(9)).exp() < A
assert 10*(-R(9)).exp()/a < R(2)/1000
assert r*r*(R(1078)/1000+2*rt*R(464)/1000)-R(94)/100 < 5*rt/4

N, J = 500, 64
def major(i):
    lo, hi = R(i)/N, R(i+1)/N
    b = (1+lo**4/8).rsqrt()
    if 5*i < 9*N:
        u, c = pi/4+lo, pi/4+hi+phi
        assert u+c < 2*pi
        p, s = R(1), u.cos()
        for j in range(1,J+1):
            y = u*j/J
            q = y.cos()
            s += (p-q)*(hi/(2*(2*pi-c-y)).sqrt()).erf()
            p = q
        assert s > 0
        b = min(s.upper(), b.upper())
    return (-lo).exp()*b

integral = (-R(6)).exp()*(1+R(6)**4/8).rsqrt()
for i in reversed(range(6*N)):
    integral += major(i)/N
    if i < N:
        assert integral < A*(1-R(i+1)/(10*N))**2, (i, integral)
print("PASS 3000 distance cells, 64 angular steps, spatial and exit-time tails")
print("PASS integral below 0.462, scaled average below 0.464, strict comparison for k*d >= 5/4")
