"""Small exact checks for PC-15824. Standard library only. No SDP."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial


# Sparse Laurent polynomials in t. For the one-variable fixture M=5, s=t^11.
def mono(a,p=0):
    return {p:Q(a)} if a else {}


def add(*terms):
    result={}
    for f in terms:
        for e,a in f.items():
            result[e]=result.get(e,0)+a
    return {e:a for e,a in result.items() if a}


def scale(k,f):
    return {i:k*a for i,a in f.items() if k*a}


def mul(*factors):
    u=mono(1)
    for f in factors:
        if not f:
            return {}
        u=add(*({i+j:x*y} for i,x in u.items() for j,y in f.items()))
    return u


def det(A,I):
    out={}
    for p in permutations(I):
        inv=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        out=add(out,scale((-1)**inv,mul(*(A[i][j] for i,j in zip(I,p)))))
    return out


def signature(A):
    # Coefficients of det(z I - A), in descending order.
    signs=[]
    for k in range(6):
        f=add(*(det(A,I) for I in combinations(range(5),k)))
        if f:
            v=(-1)**k*f[min(f)]
            signs.append((5-k,1 if v>0 else -1))
    def V(s):
        xs=[v*s**j for j,v in signs]
        return sum(i!=j for i,j in zip(xs,xs[1:]))
    return V(1)-V(-1)


def hermite(b):
    # Two planar endpoints separated by u^2, forced to be b apart.
    # P=(u^2-b)^2, Q=u^4, H=P-sQ+st+s^2 u^6.
    # Monic gradient u^5+A u^3+B u.
    A=add(mono(Q(2,3),-22),mono(Q(-2,3),-11))
    B=mono(-Q(2,3)*b,-22)
    H=[add(mono(b*b),mono(1,12)),{},mono(-2*b),{},add(mono(1),mono(-1,11)),{},mono(1,22)]
    # Power sums, counting multiplicities, also valid at b=0.
    a=[mono(5),{},scale(-2,A),{},add(scale(2,mul(A,A)),scale(-4,B))]
    for k in range(5,21):
        a.append(scale(-1,add(mul(A,a[k-2]),mul(B,a[k-4]))))
    def K(j):
        def entry(e):
            if j==1:
                return add(*(mul(v,a[i+e]) for i,v in enumerate(H)))
            return add(*(mul(v,w,a[i+l+e]) for i,v in enumerate(H) for l,w in enumerate(H)))
        tr=[entry(i) for i in range(9)]
        return [[tr[i+l] for i in range(5)] for l in range(5)]
    return signature(K(1)),signature(K(2))


def planar(a,b,c,lo,hi):
    # Axes e1, e2 and (e1+e2)/sqrt(2).
    off=c-(a+b)/2
    assert a*b>=off**2 and 0<=a<=1 and 0<=b<=1
    assert (1-a)*(1-b)>=off**2
    assert hi==min(1,a+b) and lo>=max(a,b) and (lo-a)*(lo-b)==off**2
    for i in range(11):
        x=lo+(hi-lo)*Q(i,10)
        C11=x-a
        C22=x-b
        C12=-off
        C33=a+b-x
        assert C11*C22>=C12*C12 and min(C11,C22,C33,1-x)>=0
        assert x==C11+C22+C33
        assert c==x-(C11+C22+2*C12)/2
    s1,s2=hermite(hi-lo)
    assert (s1==s2)==(hi==lo) and s1<=s2
    print("F interval",1-hi,1-lo,"reduced signatures",s1,s2)


def contraction_test(d):
    # The normalization and second moments for the uniform Choi-state section.
    D=d*d
    # E Tr(T rho) = 1/D. The degree-2 numerator for rank-one T is D^2+D.
    mean=Q(1,D)
    second=Q(D*D+D,D*D*(D*D+1))
    assert second-mean**2==Q(D-1,D*D*(D*D+1))>0
    # For L_I, sum over cycle decompositions in (contraction) is the rising factorial.
    for h in range(1,7):
        total=0
        for p in permutations(range(h)):
            seen=set()
            cycles=0
            for j in range(h):
                if j not in seen:
                    cycles+=1
                    while j not in seen:
                        seen.add(j)
                        j=p[j]
            total+=D**(2*cycles)
        assert total==factorial(D*D+h-1)//factorial(D*D-1)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    planar(Q(8,25),Q(9,50),Q(1,100),Q(1,2),Q(1,2))
    planar(Q(1,4),Q(1,4),Q(1,4),Q(1,4),Q(1,2))
    planar(Q(1),Q(1,2),Q(3,4),Q(1),Q(1))
    planar(Q(3,4),Q(3,4),Q(7,8),Q(7,8),Q(1))
    for d in range(2,7):
        contraction_test(d)
    print("4 planar fibers, 44 attainable samples, 4 reduced sign tests and 5 moment suites passed.")
    print("The reduced tests do not instantiate the large general determinant.")
