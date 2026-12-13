"""Exact algebra and tail checks for Sections 4-8. Optional. Requires SymPy."""
from sympy import symbols, Rational as Q, I, im, factor, expand
from fractions import Fraction as Fr
from math import factorial
t,n,P=symbols('t n P',real=True)
nu=Q(3,10)
s=t*t+n*n
v=1/(1+t*t)
z=t*n
R=t+I*n
Z=z+I
e=1/(1+n)
u=(t-I)*e*v
w=z*(t-I*n)/s
A=n**3/s
B=t*n*n/s
C=t*t*n/s
def same(tag,a,b):
    if factor(a-b)!=0:raise ArithmeticError(tag)
    print(tag,'OK')
def imag(x):
    return im(expand(x))
same('root',R**2,Z**2+(1+t**2)*(1-n**2))
same('inverse',(R+Z)*u,1)
same('z/R',w*R,z)
L=(1-2*nu)/3*(1+n+n*n)*v/(1+n)
rr=L+A+n*((1-nu)*t*t*v+(1+nu)*t*P-2)
tt=-L-n*(2*nu+(1-nu)*t*t*v-(1+nu)*t*P)
same('normal hoop',tt,-L+n*((1+nu)*(t*P-1)+(1-nu)*v))
same('radial excess',rr-tt,2*L+A-2*(1-nu)*n*v)
same('Q factor',rr-tt,(1-n**2)*v*((1-2*nu)/3*(n+2)*e**2-t*t*n/s))
same('h',t*P-1,t*(P-t*v)-v)
f=-P/4+imag((-R-3*Z+4*I)*u/8)
zf=imag((-z/8-I*w/4)*u**2)
dz=-n+z*P
zdz=imag(-w*(R+I)*u/2)
g=imag(-z*(2*R+Z+3*I)*u**2/24)+2*nu*(P/32+imag((9*R**2+38*R*Z-32*I*R+25*Z**2-16*I*Z)*u**2/384))
j=imag((z+3*I*w)*u**3/24)+2*nu*imag((3*R+Z+8*I)*u**3/192)
same('f',f,-(P-t*v)/4)
same('zf',zf,C*v**2/4)
same('dz',dz,n*(t*P-1))
same('zdz',zdz,B*v/2)
same('g',g,nu*(P-t*v)/16+t*v**2*(Q(17,10)-Q(8,10)*e**2)/24)
same('j',j,B*v**3/8-t*v**3*(3-Q(4,10)*(n+3)*e**3)/24)
same('xz term',dz-2*z*f,n*(3*(t*P-1)+v)/2)
def exp_lower(x):return sum(x**k/factorial(k) for k in range(181))
scale=4*495*10**5*16000*8000
for tag,num,power in [('y',17**7*4**4,Fr(55,100)*Fr(148,10)**2),
                      ('z',4**7*65**4,Fr(896,10))]:
    if not scale*num*10**10<exp_lower(power):raise ArithmeticError(tag)
    print('tail',tag,'OK')
if not (exp_lower(Fr(120))>10**51 and Fr(2,2**17*factorial(17))<Fr(1,10**19)
        and (Fr(11,7)**24/factorial(24))<Fr(9,10**20)):
    raise ArithmeticError('analytic remainder')
print('analytic remainders OK')
