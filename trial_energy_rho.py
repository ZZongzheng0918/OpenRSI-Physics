"""Small-region entry and improved shape defect from the localized calibration."""
from fractions import Fraction as F

def require(ok):
    if not ok:raise ArithmeticError('failed rational check')
k=8*F('.28583')
pi_lo=F(333,106)
pi_hi=F(355,113)
r0=F('.01703')
budget=(F('.026934313')/2-F('.013315'))*4/pi_lo

def tan_bound(t,b):
    require(t-t**3/6+t**5/120<b*(1-t**2/2))

def update(S,r):
    q=F('5.4')
    f=(q+k*k)/2*S*S-(q-1)*k/(1+k*k)*S*F('1.415')*r
    require(f>0)
    require((q+k*k)*S>(q-1)*k/(1+k*k)*F('1.415')*r)
    return (budget-F('.12')*F('.9998')*f*f)/F('.67')

def verify():
    require(F('2.50')**2>1+k*k)
    require(F('1.383')**2>F('1.91') and F('3.37')**2>F('11.35'))
    require(F('2.5')*F('.0795')+(F('1.383')+F('3.37'))*r0<F('.28'))
    tan_bound(F('.14'),F('.15'))
    tan_bound(F('.104'),F('.107'))
    tan_bound(F('.240'),F('.2448'))
    require(F('.107')*(1+F('.15')**2)<F('.11'))
    require(F('.2448')<F('.25') and F('.15')<F('.25'))
    require(F('2.33')**2>F('5.4'))
    require((1+F('2.33')/80000)**4*F('.9998')<1)
    require(F('1.415')**2>2)
    S=F('.0685')
    r=r0
    for n in (1430,1410,1405):
        r2=update(S,r)
        print('rho^2 bound',float(r2),'threshold',n/100000)
        r=F(n,10**5)
        require(r2<r*r)
    for n,m in [(6935,1385),(6940,1383)]:
        S=F(n,10**5)
        require(F('.03629')-F('11.2')*pi_hi*r*r/4>pi_hi*k*S*S)
        r2=update(S,r)
        print('S lower',float(S),'rho squared below',float(r2),'new rho below',m/100000)
        r=F(m,10**5)
        require(r2<r*r)
    print('PASS')

if __name__=='__main__':verify()
