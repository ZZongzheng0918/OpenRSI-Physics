"""Exact verification. Python standard library, no floating-point step in acceptance."""
from fractions import Fraction as Q
from math import factorial


# Sparse Q[z,y] polynomials used for the same-bath two-copy overlaps.
class Poly:
    def __init__(self, d):
        if isinstance(d, Poly):
            self.c = d.c
        elif isinstance(d, dict):
            self.c = {i:Q(a) for i,a in d.items() if a}
        else:
            self.c = {(0,0):Q(d)} if d else {}

    def __add__(self, other):
        d = self.c.copy()
        for i,a in Poly(other).c.items():
            d[i] = d.get(i,0) + a
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({i:-a for i,a in self.c.items()})

    def __sub__(self, other):
        return self + -Poly(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for (i,j),a in self.c.items():
            for (r,s),b in Poly(other).c.items():
                u = i+r,j+s
                d[u] = d.get(u,0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n,int) and n>=0
        p = Poly(1)
        for _ in range(n):
            p *= self
        return p

    def at(self, z, y):
        return sum(a*z**i*y**j for (i,j),a in self.c.items())

    def integral(self, k, l):
        # z=(2+s)/4, y=(1+t)/2. Uniform ds dt tilted by s^k t^l.
        # By integration by parts, J_n=integral_0^1 (a+b*s)^n s^k ds
        # can also be computed by the binomial expansion used below.
        def moments(a,b,h,n):
            return [sum(Q(factorial(i),factorial(r)*factorial(i-r)*(h+r+1)) *
                        a**(i-r)*b**r for r in range(i+1)) for i in range(n+1)]
        z = moments(Q(1,2),Q(1,4),k,max(i for i,j in self.c))
        y = moments(Q(1,2),Q(1,2),l,max(j for i,j in self.c))
        return sum(a*z[i]*y[j] for (i,j),a in self.c.items())


def target():
    z, y = Poly({(1,0):1}), Poly({(0,1):1})
    Z = 1+z+z**2
    w = 1-(Q(3,2)-2*z)**3
    v = (1-w,w,Poly(-1))
    K = 1+z*w**2+z**2*(1-w)**2
    D = Z*K
    h = (2*z-1)*(1+2*z*(1-w))
    U = [7*(1-y)*K*z**j+y*D*p+(y**6-y)*Z*h*v[j] for j,p in enumerate((4,2,1))]
    assert not (sum(U)-7*D).c
    V = (16*(U[0]+U[2]),17*U[1],U[0]+U[2])
    R = 64*17*21*y**6*D
    W = [32*y**5*(3*V[j]-17*D*f)+3*(17*U[j]-V[j]) for j,f in enumerate((16,4,1))]
    assert not sum(W).c
    return R,W


def tv(r):
    assert sum(r)==0
    return sum(abs(x) for x in r)/2


def apply(z,w,x,p):
    # Independent rank-one update, x=exp(-duration).
    pi = [z**j/(1+z+z*z) for j in range(3)]
    v = [1-w,w,-1]
    dot = lambda q: sum(a*b/c for a,b,c in zip(v,q,pi))
    return [f+x*(a-f)+(x**6-x)*b*dot(p)/dot(v) for a,b,f in zip(p,v,pi)]


def check():
    if not __debug__:
        raise SystemExit("Run without -O")
    pi = [Q(j,7) for j in (4,2,1)]
    pf = [Q(j,21) for j in (16,4,1)]
    def final(p,x):
        return [a-f for a,f in zip(apply(Q(1,4),Q(0),x,p),pf)]
    eps = Q(1,21)
    r = final(pi,Q(1,2))
    assert r == [Q(-265,5712),eps,Q(-1,816)] and tv(r)==eps
    print("direct at log(2):",*(str(a) for a in r))
    R,W = target()
    for z in (Q(1,2),Q(7,12),Q(5,8),Q(2,3),Q(3,4)):
        w = 1-(Q(3,2)-2*z)**3
        for y in (Q(1,2),Q(5,7),Q(20,21),Q(1)):
            p = apply(z,w,y,pi)
            r = final(p,1/(2*y))
            assert [a.at(z,y)/R.at(z,y) for a in W] == r
    y = Q(20,21)
    p = apply(Q(3,4),Q(1),y,pi)
    for x,value in [(Q(21,40),Q(1723295977,37022375565)),(Q(53,100),Q(182669373562,3887349434325))]:
        d = tv(final(p,x))
        assert y*x >= Q(1,2) and d==value < eps
        print("total time log(%s), TV %s, positive margin %s"%(1/(y*x),d,eps-d))
    squares = [a*a for a in W]
    R2 = R*R
    from decimal import Decimal, localcontext
    for k,l in [(0,6),(2,6),(6,6),(10,6),(14,6),(18,6)]:
        b = R2.integral(k,l)
        M = [a.integral(k,l)/b for a in squares]
        # Decimal is only for choosing candidate integers. All checks below are exact.
        with localcontext() as ctx:
            ctx.prec = 22
            upper = [int((Decimal(a.numerator)/a.denominator).sqrt()*100000)+1 for a in M]
        assert all(0<=a<Q(j,100000)**2 for a,j in zip(M,upper))
        print("k,l", k,l, "RMS ceilings / 100000",upper,"sum",sum(upper))
        if sum(upper)*21<200000:
            print("second moments:",*(str(a) for a in M))
            break
    else:
        raise AssertionError("no global certificate")


if __name__=="__main__":
    check()
