"""Exact rational upper bound on the template infimum. Standard Python."""
from fractions import Fraction as F
from collections import defaultdict
def need(ok):
    if not ok: raise ArithmeticError('bound')
def conv(a,b):
    c=defaultdict(F)
    for i,u in a.items():
        for j,v in b.items():c[i+j]+=u*v
    return c
def constant(a):return a.get(0,0)
def logupper(x):
    t=(x-1)/(x+1)
    need(0<t<1)
    return 2*(sum(t**i/i for i in range(1,50,2))+t**51/(51*(1-t*t)))
def atanpartial(x,n):return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
pi_lower=16*atanpartial(F(1,5),12)-4*atanpartial(F(1,239),5)
need(pi_lower>F(314159,100000))
a=F(49,24)
t=(a-1)/(a+1)
xlow=4*sum(t**i/i for i in range(1,50,2))
xhigh=2*logupper(a)
Bhigh=logupper(F(2))*(a+1/a)/xlow
L2=4*xhigh**2*(a+1/a)**2*2*logupper(F(8,5))/pi_lower**2
q=F(5,8)
# Uniform tail bound for both Fourier series.
eps=2*q**49/(1-q**15)
a={i:-q**(i*i) for i in range(-6,7,2) if i}
g={i:q**(i*i) for i in range(-5,6,2)}
r=sum(map(abs,a.values()))
s=sum(g.values())
need(r+eps<F(31,100))
N=14
error=r**(N+1)/(1-r)+eps/((1-r)*(1-r-eps))
I,J=0,0
power={0:F(1)}
gg=conv(g,g)
for _ in range(N+1):
    I+=constant(power)
    J+=constant(conv(power,gg))
    power=conv(power,a)
I+=error
J+=error*s**2+eps*(2*s+eps)/(1-r-eps)
bound=Bhigh**2*I/2+L2*(F(1,48)+J/16)
def report(name,val):print(name,'<',str((val*10**9//1)+1)+'/1000000000')
report('I',I)
report('J',J)
report('limit',bound)
need(I<F(1050005346,10**9))
need(J<F(687623275,10**9))
need(bound<F(1110664569,10**9))
print('PASS all three advertised nine-place upper bounds')
need(bound<F(1111,1000))
print('PASS strict upper bound 1.111')
