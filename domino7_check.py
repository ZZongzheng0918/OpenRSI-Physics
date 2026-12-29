"""Exact Bernstein subdivision and scalar checks for domino7_global.md."""
from fractions import Fraction as F
from math import factorial

def choose(n,k):
    return factorial(n)//factorial(k)//factorial(n-k)

class Poly(dict):
    """Bivariate integer polynomials in mu and x."""
    def __add__(self, y):
        out=Poly(self)
        for ij,t in poly(y).items():
            out[ij]=out.get(ij,0)+t
        return out
    __radd__=__add__
    def __neg__(self):
        return Poly({ij:-t for ij,t in self.items()})
    def __sub__(self,y):
        return self+(-poly(y))
    def __rsub__(self,y):
        return poly(y)+(-self)
    def __mul__(self,y):
        out=Poly()
        for (i,j),s in self.items():
            for (k,l),t in poly(y).items():
                pair=(i+k,j+l)
                out[pair]=out.get(pair,0)+s*t
        return out
    __rmul__=__mul__
    def __pow__(self,n):
        assert n>=0
        return self*(self**(n-1)) if n else poly(1)

def poly(v):
    return v if isinstance(v,Poly) else Poly({(0,0):v})

def coeffs(p):
    n=max(i for i,j in p)
    m=max(j for i,j in p)
    # Convert each monomial to the tensor Bernstein basis on [0,1]^2.
    return [[sum(F(v*choose(k,i)*choose(l,j),choose(n,i)*choose(m,j))
                 for (i,j),v in p.items() if i<=k and j<=l)
             for l in range(m+1)] for k in range(n+1)]

def halves(row):
    a,b=[],[]
    while row:
        a.append(row[0])
        b.append(row[-1])
        row=[F(x+y,2) for x,y in zip(row,row[1:])]
    return a,b[::-1]

def verify(B,depth=0):
    lo=min(map(min,B))
    if lo>0:
        return 1,depth,lo
    assert depth<20
    pieces=list(zip(*(halves(row) for row in B)))
    leaves=[]
    for part in pieces:
        for sub in zip(*(halves(row) for row in zip(*part))):
            leaves.append(verify(list(zip(*sub)),depth+1))
    return sum(v[0] for v in leaves),max(v[1] for v in leaves),min(v[2] for v in leaves)

def geometric():
    mu=Poly({(1,0):1})
    x=Poly({(0,1):1})
    w=1-x
    m=1-mu**2*x**2
    j=3*x-mu**2*x**3+m*w+mu*w**2
    assert not any((j-1-mu-(1-mu)*(2*x+mu*x**2)).values())
    k=6*x**2-3*mu**2*x**4+4*x*(m*w+mu*w**2)+m*w**2+2*mu*w**3
    D=4*60000**3*k*j-81*(j*(19228-2025*mu)+5580*mu)**3
    D=Poly({ij:t for ij,t in D.items() if t})
    b=coeffs(D)
    print("Bernstein degrees",len(b)-1,len(b[0])-1)
    count,depth,lo=verify(b)
    print("Leaves",count,"maximum depth",depth,"minimum certified D",lo)
    assert lo>0

def intervals(lo,hi,t,parts):
    """Bernstein lower bound after clearing the strictly positive denominator."""
    minimum=None
    for i in range(parts):
        r=lo+(hi-lo)/parts*(i+Poly({(1,0):1}))
        n=11*(81-12*r**2)
        d=12*(81-14*r**2)
        # nu=n/d and C^2 >= [nu (9614-675r)+930r]^3 /
        #                    [10000^3 nu r^2 (3-2r)].
        p=(n*(9614-675*r)+930*r*d)**3-t**2*10000**3*n*d**2*r**2*(3-2*r)
        lo_i=min(map(min,coeffs(p)))
        minimum=lo_i if minimum is None else min(minimum,lo_i)
    assert minimum>0
    print("C >",t,"for r from",lo,"to",hi,"parts",parts,"min margin",minimum)

def scalars():
    assert 2*(F(9614,10000)-F(27,400)*F(3,2))*F(11,12)-F(93,1000)*F(3,2)>0
    intervals(F(0),F(3,2),F(9315,10000),64)
    intervals(F(0),F(735,1000),F(1),1)
    intervals(F(117,100),F(3,2),F(1),1)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    geometric()
    scalars()
