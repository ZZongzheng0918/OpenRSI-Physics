"""Rational checks of every scalar premise for contact4 Sections 1, 2 and 6.
No imports from the other verification programs."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import re
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")
def inverse_bound(n):
    # columns are values of cardinal Lagrange polynomials in Bernstein coordinates
    sums=[0]*(n+1)
    for i in range(n+1):
        coeff=[F(1)]
        for j in range(n+1):
            if i==j:continue
            # (nx-j)/(i-j) = ((n-j)x - j(1-x))/(i-j)
            a=[F(0)]*(len(coeff)+1)
            for k,c in enumerate(coeff):
                a[k]-=c*j/(i-j)
                a[k+1]+=c*(n-j)/(i-j)
            coeff=a
        for k,c in enumerate(coeff):sums[k]+=abs(c)/comb(n,k)
    return max(sums)
def main():
    assert inverse_bound(3)==F(17,3)<6 and inverse_bound(5)==F(503,15)<40
    assert 2*64**35*10**15<factorial(35)**2
    assert 2*64**61*10**50<factorial(61)**2
    assert F(169,200)*83*88**2+166+1<544100
    assert 544100*3001**2*10**11 < 5*10**23
    assert 100*10**10*56**3<2**63
    assert 16**2<12**2*2 and 13+384*F(9,100)*F(115,100)<53
    print('PASS Bernstein inverse row norms 17/3, 503/15, node tails and integer budgets')
    rows=re.findall(r'^PASS (\d+) (\d+) (\d+) (-?1) (\d+)$',Path(__file__).with_name('verify_contact4-output.txt').read_text(encoding='utf-8'),re.M)
    assert len(rows)==430
    worst=0
    for row in rows:
        x,y,d,s,slack=map(int,row)
        A,B=F(x,1000)**2,F(y,1000)**2
        assert 24<A<B<=256 and 0<F(18,1000)+(B-A)/(2*A)<1
        err=3000*(2*(B-A)/A)**6*F(factorial(5),5**6)+F(40*6,10**10)
        worst=max(worst,err)
        d0=F(d,1000)/A
        u=F(408,100)*d0
        r=1+d0
        X=F(269,100)*d0
        assert u<F(15,100) and r<F(104,100)
        scale=10**20
        root=isqrt(((1-u)*scale**2).__floor__())
        assert F(root,scale)**2<=1-u<F(root+1,scale)**2
        for a in [F(91543,100000),F(root+1,scale)]:
            assert a*(r-a)-a*X/3>r*r-1
            assert 2*a*(r-a)/3+X*X/2>r*r-1
    assert worst<F(4934,10**11)<F(1,10**7)
    print('PASS all 430 signed frequency rows, conformal mass endpoints and interpolation error below 4.934e-8')
if __name__=='__main__':main()
