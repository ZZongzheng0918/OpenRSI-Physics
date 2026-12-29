"""Finite examples for the virtual-time determinant and endpoint estimates."""
import mpmath as mp
mp.mp.dps=160


def trace(m):
    return sum(m[i,i] for i in range(m.rows))


def gram(nodes,weights,y,parity):
    def g(a):
        return y if a==0 else 2*mp.sinh(a*y/2)/a
    out=mp.matrix(len(nodes))
    for i,a in enumerate(nodes):
        for j,b in enumerate(nodes):
            e=g(a-b)
            if parity:
                e=(e+parity*g(a+b))/2
            out[i,j]=e*mp.sqrt(weights[i]*weights[j])
    return out


def example(include_zero):
    pos=[mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]
    nodes=([-a for a in pos]+pos)+([mp.mpf(0)] if include_zero else [])
    masses=[mp.mpf(1)/len(nodes)]*len(nodes)
    absnodes=pos+([mp.mpf(0)] if include_zero else [])
    q=[(2 if a else 1)*masses[0] for a in absnodes]
    for y in [mp.mpf(1),mp.mpf(8),mp.mpf(40),mp.mpf(100)]:
        full=gram(nodes,masses,y,0)
        det=mp.det(mp.eye(len(nodes))+1j*full)
        A=gram(absnodes,q,y,1)
        C=-gram(absnodes,q,y,-1)
        eye=mp.eye(len(absnodes))
        # Signed odd Gram already has a minus sign.
        def even(t):return mp.det(eye+1j*gram(absnodes,q,t,1))
        def odd(t):return mp.det(eye+1j*gram(absnodes,q,t,-1))
        assert abs(even(y)*odd(y)/det-1)<mp.mpf("1e-75")
        B=-1j*(mp.diff(even,y)/even(y)-mp.diff(odd,y)/odd(y))
        rhs=mp.mpf(0)
        for mat,fn in [(A,mp.cosh),(C,mp.sinh)]:
            a=mp.matrix([mp.sqrt(w)*fn(y*b/2) for b,w in zip(absnodes,q)])
            rhs+=trace((eye+mat*mat)**-1*a*a.T)
        assert abs(rhs-mp.re(B))<mp.mpf("1e-75")
        assert rhs>=1/(1+y**2*mp.exp(2*y))
        rate=mp.log(abs(det))/(2*y)
        assert 2*y*rate<=2*y*sum(pos)+sum(mp.log(1+mp.e*y*p) for p in masses)
        print("zero line",include_zero,"y",int(y),"rate",mp.nstr(rate,10),
              "limit",mp.nstr(sum(pos),10))


for b in [False,True]:
    example(b)
print("PASS")
