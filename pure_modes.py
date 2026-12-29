"""Area-diagonal fundamental, infinite Fourier tails and first Jensen bound."""
from fractions import Fraction as R
from itertools import product
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import require

a,b=R('.28583'),R('.05293')
k,l=8*a,8*b
lo,hi=R(333,106),R(355,113)
require(R(1,2)<k*l<1)
# Quadratic identities in (Re s1, Im s1, Re d1, Im d1). A grid of
# three distinct values per variable determines every polynomial here.
for x,y,u,v in product(map(R,(-1,0,1)),repeat=4):
    c,h=(x+v/k)/2,(y-u/k)/2
    w,t=u+k*y,v-k*x
    require((c-t/(2*k),h+w/(2*k),-k*h+w/2,k*c+t/2)==(x,y,u,v))
    require(x*v-y*u==k*(c*c+h*h)-(w*w+t*t)/(4*k))
    require(x*x+y*y+u*u+v*v==(1+k*k)*(c*c+h*h)+(1+1/k**2)*(w*w+t*t)/4
            +(k-1/k)*(c*t-h*w))
print("PASS: first harmonic reconstruction, area and norm identities on a determining grid")
require((1+4*k*k)*(1+4*l*l)>(2*(k+l)+8/R("11.2"))**2)
require(max(2/k,1/(2*(a+b)))<R('1.5'))
for label,slope,base,full,opp,cap in [
    ('s',l,1/(2*k*k),'.86','1.00','.74'),('d',k,R(1,2),'3.29','3.78','10.8')]:
    N=400
    tail=2*(slope**2+R(1,N*N))/(k*l-R(1,N*N))**2/N
    for step,limit in [(1,R(full)**2),(2,(R(opp)/2)**2)]:
        total=base+sum(2*(1+slope**2*n*n)/(1-k*l*n*n)**2
                       for n in range(1+step,N+1,step))+tail
        require(total<limit and (step==2 or total<R(cap)))
        print(label,"step",step,"squared error sum before shift factor <",float(total))
require(R('0.31')**8/9/(1-R('0.31')**2/3)<R(1,80000))
t=R('.34')
require(t-t**3/6+t**5/120<R('.355')*(1-t**2/2+t**4/24-t**6/720))
require(R('2.24')**2>5 and (1+R('2.24')/80000)**4*R('.9998')<1)
for cost,rho,area,upper,small,big,smax,dmax in [
    ('.02763','.03083','.03436','.04606','.060','.0815','.125','.294'),
    ('.026935','.0166','.03629','.04490','.0685','.0795','.104','.240')]:
    cost,rho,area,upper,small,big,smax,dmax=map(R,(cost,rho,area,upper,small,big,smax,dmax))
    budget=cost/2-R('0.013315')
    e=budget/R('.67')
    require((R('.02')-cost/2)/R('.18')>area)
    require(cost/R('.60')<upper)
    require(area-R('11.2')*e>hi*k*small**2)
    require(upper+R('1.5')*e<lo*k*big**2)
    # Area lower bound used only the crude e. Now exploit the positive quartic.
    q=10*k*k/(5+k*k)*small**2
    rho2=(4*budget/lo-R('.02')*R('.9998')*q*q)/R('.67')
    require(rho2<rho**2)
    require(smax>big and (smax-big)**2>R('1.74')*rho**2)
    require(dmax>k*big and (dmax-k*big)**2>R('11.8')*rho**2)
    print("cost ceiling",float(cost),"initial E <",float(e),"Jensen rho^2 <",float(rho2),"rho <",float(rho))
print("PASS")
