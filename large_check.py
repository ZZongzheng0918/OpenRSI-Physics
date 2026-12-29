"""Additional rational bounds for the common long-chain argument."""
from fractions import Fraction as Q
from math import factorial

def require(v):
    if not v:
        raise ArithmeticError('inequality failed')

def exp_gt(a, b):
    require(sum(Q(a)**i/factorial(i) for i in range(80)) > b)

exp_gt(7, 441)
for N, logupper, n, H in [(38000,'10.55','.00236',63),
                           (100000,'11.6','.00098',100),
                           (500000,'13.2','.000222',100)]:
    exp_gt(logupper, N)
    require(8*N*(Q(logupper)+Q('.63'))/(N*N-1) < Q(n))
    require(Q(n)*H**4 < N)
# strict lower bound on log 10 by the atanh series
require(2*sum(Q(9,11)**(2*i+1)/(2*i+1) for i in range(40)) > Q('2.3'))
require(sum(Q(1,i) for i in range(1,11))-Q('2.3') < Q('.63'))
C = sum(Q(2*max(k-t,0), k**3) for k in range(1,33) for t in range(4))
require(C > Q('4.74'))
for u,R,t,bound in [(30,'1.52','.18','.959'),(1500,'2','.5','.965')]:
    R,t = Q(R),Q(t)
    cost = Q(60*u,10**6)/t/(t-Q(1,10000))+(R-t)**-2+(R+t)**-2
    require(cost < Q(bound) < 1)
    print('tent',u,'upper',cost)
e0 = Q('.00018')
def four(n1,n2,upper,L):
    L=Q(L)
    require(Q(upper)**-3-27*n2 > L**-3)
    return 2*n1*L**4/Q('4.74')
def bonus(lo,e):
    return Q('1.76')*(1-Q(lo)**-3)-Q('4.025')*Q('4.254')*max(e-e0,0)
e1 = four((4+Q(8,10000))/10000,(4+Q(74,10000))/10000,'1.0015','1.01')
e2 = four(Q('.00098'),Q('.00098'),'1.03','1.06')
e3 = four(Q('.000222'),Q('.000222'),'1.03','1.06')
require(e1 < e0 and e2 < Q('.000523') and e3 < e0)
for lo,e in [('1.00003',e1),('1.0015',e2),('1.03',Q('.007'))]:
    require(bonus(lo,e) > Q('.000263')/2)
require(1-3*Q('.00236')*Q('1.42')**3 > Q('1.007')**-3)
require(1-3*Q(80,63**4)*Q('1.42')**3 > (1+e0)**-3)
require(Q('1.85')-Q(32,27)*Q('4.2')/Q('1.42')**3 > Q('.054')+Q('.000263')/2)
for H,w0,w1 in [(63,'1.21','3.31'),(100,'3.05','4.01')]:
    require(Q('1.04')**2*Q(w0)/H**2 < Q('.0183')**2)
    require(Q('1.04')**2*Q(w1)/H**2 < Q('.0301')**2)
require(Q('1.04')**2*Q('.000222')*Q(500005,500000) < Q('.0183')**2)
print('PASS central cuts, four-cut ratios, width, bonuses and N >= 500000')
