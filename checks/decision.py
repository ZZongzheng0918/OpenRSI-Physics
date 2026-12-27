"""Exact uniform decision in the three-state class of Proposition 6.
Use rational polynomial weights w=N(z)/D(z) with positive denominator.
Input validity (Markov signs, domain and target hypotheses) is a promise.
"""
from fractions import Fraction as Q


def norm(p):
    p=list(map(Q,p))
    while p and not p[-1]:
        p.pop()
    return p


def add(*args):
    return norm(sum(p[i] for p in args if i<len(p)) for i in range(max(map(len,args))))


def scale(a,p):
    return norm(a*t for t in p)


def sub(p,q):
    return add(p,scale(-1,q))


def mul(*args):
    out=[Q(1)]
    for p in args:
        if not p or not out:
            return []
        z=[Q(0)]*(len(out)+len(p)-1)
        for i,a in enumerate(out):
            for j,b in enumerate(p):
                z[i+j]+=a*b
        out=norm(z)
    return out


def derivative(p):
    return norm(i*p[i] for i in range(1,len(p)))


def at(p,x):
    y=Q(0)
    for c in reversed(p):
        y=x*y+c
    return y


def divide(p,q):
    assert q
    a=[Q(0)]*max(0,len(p)-len(q)+1)
    while len(p)>=len(q):
        k=len(p)-len(q)
        a[k]=Q(p[-1])/q[-1]
        p=sub(p,[Q(0)]*k+scale(a[k],q))
    return norm(a),p


def exact(p,q):
    a,b=divide(p,q)
    assert not b
    return a


def gcd(p,q):
    while q:
        p,q=q,divide(p,q)[1]
    return scale(Q(1)/p[-1],p) if p else []


def odd_part(p):
    rem=gcd(p,derivative(p))
    y=exact(p,rem)
    out=[Q(1)]
    i=1
    while len(y)>1:
        next_y=gcd(y,rem)
        # y / next_y consists of factors of original multiplicity i.
        if i%2:
            out=mul(out,exact(y,next_y))
        rem=exact(rem,next_y)
        y=next_y
        i+=1
    return out


cubic=norm([-11,2,2,34])
root="positive cubic root"


def sign(x):
    return int(x>0)-int(x<0)


def endpoint(p,b):
    if b!=root:
        return sign(at(p,b))
    p=divide(p,cubic)[1]
    if not p:
        return 0
    l,h=Q(3,5),Q(7,10)
    g=gcd(p,cubic)
    if at(g,l)*at(g,h)<0:
        return 0
    # Root is unique and simple in the bracket. Test sign by bisection.
    L=sum(map(abs,derivative(p)))
    while True:
        m=(l+h)/2
        v=at(p,m)
        if abs(v)>L*(h-l)/2:
            return sign(v)
        c=at(cubic,m)
        if c==0:
            return sign(v)
        if c>0:
            h=m
        else:
            l=m


def side(p,x,d):
    t=1
    while p:
        u=endpoint(p,x)
        if u:
            return t*u
        p=derivative(p)
        t*=d
    return 0


def positive(p,a,b):
    if not p:
        return False
    if side(p,a,1)>0:
        return True
    q=odd_part(p)
    if len(q)<2:
        return False
    seq=[q,derivative(q)]
    while True:
        rem=divide(seq[-2],seq[-1])[1]
        if not rem:
            break
        seq.append(scale(-1/abs(rem[-1]),rem))
    assert len(seq[-1])==1
    def changes(x,d):
        s=[side(t,x,d) for t in seq]
        assert all(s)
        return sum(u!=v for u,v in zip(s,s[1:]))
    # An interior odd-multiplicity root flips the initially negative sign.
    return changes(a,1)>changes(b,-1)


def decide(N,D,b):
    z=norm([0,1])
    Z=norm([1,1,1])
    U=sub(D,N)
    H=add(mul(D,D),mul(z,N,N),mul(z,z,U,U))
    left=scale(15,mul(Z,N,norm([-1,2]),add(D,scale(2,mul(z,U)))))
    right=mul(sub(scale(21,z),scale(4,Z)),H)
    return positive(sub(left,right),Q(1,2),b)


def check():
    if not __debug__:
        raise SystemExit("Run without -O")
    a=Q(1,2)
    one=norm([1])
    P=norm([-a,1])
    T=norm([-Q(3,5),1])
    assert not positive([],a,root)
    assert not positive(mul(cubic,P,T,T),a,root)
    assert positive(mul(cubic,P,T,T,T),a,root)
    assert not positive(scale(-1,mul(P,P,T,T)),a,root)
    assert positive(mul(P,T,T),a,root)
    assert positive(cubic,a,Q(3,4))
    assert not positive(cubic,a,root)
    assert not positive(mul(cubic,cubic,cubic),a,root)
    assert not positive(T,a,Q(3,5))
    print("root tests: 9 passed (repeated roots and endpoint ties included)")
    s=norm([Q(3,2),-2])
    assert decide(sub(one,mul(s,s,s)),one,Q(3,4))
    # Only the auxiliary interval uses these constant weights. At target w=0.
    assert not decide(one,one,Q(3,5))
    assert not decide(one,one,root)
    assert decide(one,one,Q(3,4))
    assert decide(norm([Q(15,16)]),one,root)
    print("5 continuous families passed (yes, no, tie/no, yes, yes)")


if __name__=="__main__":
    check()
