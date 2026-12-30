"""Exact finite regressions for the analytic proof. Python >=3.10, no external dependencies."""
from fractions import Fraction as Q
from math import comb
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def conv(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j]+=x*y
    return z

def moments(a):
    norm=sum(a)
    mean=Q(sum(i*x for i,x in enumerate(a)),norm)
    var=Q(sum(i*i*x for i,x in enumerate(a)),norm)-mean**2
    return mean,var

def signed():
    # For P(z)=(8+9z-z^2)/16 the gap 256(1-|P|^2) equals
    # (1-c)(94-32c), c=cos(t). Confirm coefficientwise.
    u,v,w=a=[8,9,-1]
    gap=[sum(a)**2-u*u-v*v-w*w+2*u*w,-2*v*(u+w),-4*u*w]
    assert gap==conv([1,-1],[94,-32]) and gap[0]>32
    assert moments(a)==(Q(7,16),Q(31,256))
    assert moments([9,10,-3])[1]<0
    z=[1]
    for k in range(1,513):
        z=conv(z,a)
        assert sum(z)==16**k
        if k in (1,2,4,8,16,32,64,128,256,512):
            assert moments(z)==(Q(7*k,16),Q(31*k,256))
            t=sum(map(abs,z))
            assert t>sum(z) # The next-to-leading coefficient or the leading one is negative.
            # Tensor three copies. At the origin the projection gives (sum/l1)^6.
            p=Q(sum(z),t)**6
            if k==1:assert p<Q(1,2)
            if k==512:assert p>Q(999,1000)
            print("signed tensor k",k,"silence times 10^12 rounded down",10**12*p//1)
    print("PASS signed-power regression, negative variance and threshold controls")

def alias():
    checks=0
    for d,n,q in product((1,2,3,6),range(1,14),range(1,12)):
        for rem in range(n+d):
            N=q*(n+d)+rem
            assert N//(n+d)==q and n*q+d*(q-1)<=N
            # Main-arc Lipschitz cost at X=1, including the integer floor.
            assert 2*n*(Q(1,n)-Q(q,N))==2*Q(q*d+rem,N)
            checks+=1
    for q in range(2,28):
        # 1+...+z^(q-1) vanishes at all nontrivial q-th roots.
        assert conv([1]*q,[1,-1])==[1]+[0]*(q-1)+[-1]
        assert conv([1]*(q-1),[1,-1])!=[1]+[0]*(q-1)+[-1]
    print("PASS dilation budgets and exact guard identities",checks)

def chebyshev():
    count=0
    for den in range(2,20):
        for num in range(1,den):
            t=Q(num,den) # tan(delta/2)
            c=(1-t*t)/(1+t*t)
            x=(3-c)/(1+c)
            assert x==1+2*t*t
            # cosh(2n asinh t) = sum_{r even} choose(2n,r) t^r (1+t^2)^(n-r/2)
            prev,cur=1,x
            for n in range(1,19):
                assert cur==sum(comb(2*n,2*j)*t**(2*j)*(1+t*t)**(n-j) for j in range(n+1))
                prev,cur=cur,2*x*cur-prev
                count+=1
    print("PASS rescaled Chebyshev identities",count)

def reflection():
    # Laurent-polynomial bookkeeping for H(x)+conj(H(-x)).
    test={(0,1,2):(1,3),(1,2,1):(-2,5),(0,0,0):(2,-8)}
    assert [sum(z[j] for z in test.values()) for j in (0,1)]==[1,0]
    reflect=lambda p:{tuple(-i for i in m):v for m,v in p.items()}
    conjugate=lambda p:reflect({m:(r,-i) for m,(r,i) in p.items()})
    partner=conjugate(reflect(test))
    assert set(partner)==set(test)
    assert not set(conjugate(test)).issubset(test)
    for m,(r,i) in test.items():
        assert partner[m]==(r,-i)
        assert sum(m)<=4 and min(m)>=0
    print("PASS conjugate reflection preserves frequency support, direct conjugation fails")

if __name__=="__main__":
    chebyshev()
    alias()
    reflection()
    signed()
    print("PASS all finite tests")
