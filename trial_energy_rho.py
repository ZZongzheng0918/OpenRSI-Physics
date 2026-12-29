"""Second calibration and the improved squared defect via weighted Cauchy."""
from fractions import Fraction as F
def require(ok):
    if not ok: raise ArithmeticError('failed rational check')
k=8*F('.28583')
pi_lo=F(333,106)
pi_hi=F(355,113)
r0=F('.0166')
budget=(F('.026935')/2-F('.013315'))*4/pi_lo

def tan_bound(t,b):
    require(t-t**3/6+t**5/120<b*(1-t**2/2))

def verify():
    require(F('2.50')**2>1+k*k)
    require(F('1.32')**2>F('1.74') and F('3.436')**2>F('11.8'))
    require(F('2.5')*F('.0795')+(F('1.32')+F('3.436'))*r0<F('.28'))
    tan_bound(F('.14'),F('.15'))
    tan_bound(F('.104'),F('.107'))
    tan_bound(F('.240'),F('.2448'))
    require(F('.107')*(1+F('.15')**2)<F('.11'))
    require(F('.2448')<F('.25') and F('.15')<F('.25'))
    require(F('2.33')**2>F('5.4'))
    require((1+F('2.33')/80000)**4*F('.9998')<1)
    S=F('.0685')
    q=F('5.4')
    Q=2*q*k*k/(q+k*k)*S**2
    r2=(budget-F('.12')*F('.9998')*Q**2)/F('.67')
    require(r2<F('.0135')**2)
    require(pi_hi*F('.0135')**2/4<F('.000144'))
    require(F('.03629')-F('11.2')*F('.000144')>pi_hi*k*F('.0694')**2)
    print('mean Q >',float(Q),'rho squared <',float(r2))
    print('PASS: rho < .0135, E < .000144, S > .0694')

if __name__=='__main__': verify()
