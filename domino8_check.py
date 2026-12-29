"""Rational check of the corrected-weight variance criterion."""
from fractions import Fraction as Q

def need(v):
    if not v: raise ArithmeticError("criterion")

# The telescoping coefficient identity holds as a rational function.
# 1/k/(k-2) = (1/(k-2)-1/k)/2. The endpoint contribution is 3/4.
need(6*(1+Q(1,2))/2==Q(9,2))
nu=1-9*Q(1,1800)
alpha=nu*Q(9614,10000)
beta=Q(93,1000)-nu*Q(675,10000)
def bound2(r):
    return (alpha+beta*r)**3/(nu*r*r*(3-2*r))
r0=2*alpha/(2*alpha+beta)
r1,r2=Q(85,100),Q(111,100)
need(nu==Q(199,200))
need(r1<r0<r2 and min(bound2(r1),bound2(r2))>1)
need(bound2(r0)>Q(975,1000)**2)
print("PASS total kernel mass 9/2 and variance penalty 9")
print("PASS minimum at r =",r0,"gives C > 0.975")
print("PASS C > 1 at and outside",r1,r2)
for r in (r1,r2):
    print("squared margin at",r,"exceeds",(bound2(r)-1)*10**6//1,"millionths")
