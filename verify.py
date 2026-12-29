"""Exact series checks for Sections 1-3. The final crossing example uses floats."""
from fractions import Fraction as F
from math import factorial, sin, sqrt
from itertools import product

def check(ok):
    if not ok:
        raise ValueError("verification failed")

def add_coeff(d,key,n):
    d[key]=d.get(key,0)+n

def sym_coeffs():
    # Coefficients multiplying the symbolic even moments m_2i.  m_0=1.
    table={1:{():F(1)}}
    for k in range(1,4):
        p=2*k
        d2,d3={},{}
        for i in range(k+1):
            j=k-i
            key=tuple(sorted(t for t in [i,j] if t))
            z=F(-(-1)**k,factorial(2*i)*factorial(2*j)*(p+1)*(p+2))
            add_coeff(d2,key,z)
            add_coeff(d3,key,z)
        # Three-point determinant, using the span and the fraction along the span.
        for i in range(k+1):
            for j in range(k-i+1):
                r=k-i-j
                key=tuple(sorted(t for t in [i,j,r] if t))
                z=F(2*(-1)**k,(p+2)*(p+3)*factorial(2*i+2*j+1)*factorial(2*r))
                add_coeff(d3,key,z)
        table[p+2]=d2
        table[p+3]={k:v for k,v in d3.items() if v}
    check(table[4]=={(1,):F(1,12)})
    check(table[6]=={(2,):F(-1,360),(1,1):F(-1,120)})
    check(table[5]==table[7]=={})
    check(table[9]=={(1,2):F(1,8640),(1,1,1):F(-1,8640)})
    return table

def invariants(table,a,b):
    def evaluate(m):
        out=[F(1)]+[F(0)]*9
        for k,ts in table.items():
            for key,val in ts.items():
                for j in key:
                    val*=m[j]
                out[k]+=val
        return out
    x,y=evaluate(a),evaluate(b)
    p=[sum(x[k]*y[n-k] for k in range(n+1)) for n in range(10)]
    S,B,T=12*p[4],-360*p[6],8640*(p[9]-p[8])
    v,z=a[1],b[1]
    e,f=a[2]-v*v,b[2]-z*z
    check(S==v+z and B==e+f+4*(v*v+z*z) and T==v*e+z*f-60*v*z)
    check(T-S*(B-4*S*S)/2==(4*S-60)*v*z+(v-z)*(e-f)/2)
    return S,B,T

def rational_checks():
    tab=sym_coeffs()
    print("symbolic one-channel Fredholm coefficients through order 9 verified")
    # Infinite-support examples: even uniform measures on [-a,a].
    radii=[F(i,9) for i in range(10)]
    moments=[[a**(2*j)/F(2*j+1) for j in range(4)] for a in radii]
    count=0
    for a,b in product(moments,repeat=2):
        S,B,T=invariants(tab,a,b)
        if S:
            p=a[1]*b[1]
            m=(S**3-3*S*p)/(S*S-2*p)
            check(T==(B-3*S*S+6*p)*m-S**3+(3*S-60)*p)
        count+=1
    print(count,"exact scaled-uniform tests; all three observables agree")
    check(F(1,4*(60-4*2))==F(1,208))
    print("unrestricted variance diameter bound: 1/208")

def root(f,lo,hi):
    check(f(lo)*f(hi)<=0)
    for _ in range(64):
        mid=(lo+hi)/2
        if (f(mid)>0)==(f(lo)>0):
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

def lower(v,r):
    return (r+(sin(sqrt(v)*r)/sqrt(v) if v else r))/2

def upper(v,r):
    z=(r+sin(r))/2
    tr=(1-v)*r+v*z
    det=v*(1-v)*(r*z-4*sin(r/2)**2)
    return (tr+sqrt(tr**2-4*det))/2

def demo():
    star=root(lambda r:r+sin(r)-2,1,1.2)
    print("band-edge crossing (illustrative): %.10f"%star)
    for r in (1.02,1.05,1.08):
        x=root(lambda v:lower(v,r)-1,0,1)
        y=root(lambda v:upper(v,r)-1,0,1)
        check(0<x<y<1)
        print("r=%.2f: [%.9f, %.9f] (illustrative)"%(r,x,y))

if __name__=="__main__":
    rational_checks()
    demo()
