"""Exact rational bounds for the oscillatory and area estimates in pure.md."""
from fractions import Fraction as R
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import require

a,b=R(28583,100000),R(5293,100000)
k,l=8*a,8*b
E=R(1,1340)
lo,hi=R(333,106),R(355,113)
require(E*4/lo<R(3083,100000)**2)
require(k*l>R(1,2))
require((1+4*k*k)*(1+4*l*l)>(2*(k+l)+8/R("11.2"))**2)

def cs(i):
    return 2*(1+l*l*i*i)/(1-k*l*i*i)**2

def cd(i):
    return 2*(1+k*k*i*i)/(1-k*l*i*i)**2


for coeff,slope,prefactor,full,opp in [
    (cs,l,k,"0.954","1.30"),(cd,k,1,"3.22","3.53")]:
    N=400
    base=2*prefactor**2/(1+k*k)**2
    tail=2*(slope**2+R(1,N*N))/(k*l-R(1,N*N))**2/N
    for parity,limit in [(1,R(full)**2),(2,(R(opp)/2)**2)]:
        total=base+sum(coeff(n) for n in range(1+parity,N+1,parity))+tail
        print('sum upper',float(total),'required less than',float(limit))
        require(total<limit)
        if parity==1:
            require(total < R('.91' if coeff==cs else '10.35'))

require(8*k/(1+k*k)**2+1/(2*(a+b))<2)
require(R('0.31')**8/9/(1-R('0.31')**2/3)<R(1,80000))
t=R('.34')
require(t-t**3/6+t**5/120<R('.355')*(1-t**2/2+t**4/24-t**6/720))
for cost,rho,area,upper,small,big,smax,dmax in [
    ('.02763','.03083','.03436','.04606','.060','.0815','.125','.291'),
    ('.026935','.01703','.03629','.04490','.0685','.0795','.104','.240')]:
    cost,rho,area,upper,small,big,smax,dmax=map(R,(cost,rho,area,upper,small,big,smax,dmax))
    e=(cost/2-R('0.013315'))/R('.67')
    require(4*e/lo<rho**2)
    require((R('.02')-cost/2)/R('.18')>area)
    require(cost/R('.60')<upper)
    require(area-R('11.2')*e>hi*k*small**2)
    require(upper+2*e<lo*k*big**2)
    require(smax>big and (smax-big)**2>R('1.91')*rho**2)
    require(dmax>k*big and (dmax-k*big)**2>R('11.35')*rho**2)
    print("cost ceiling",float(cost),"E ceiling",float(e),"rho <",float(rho))
print("PASS")
