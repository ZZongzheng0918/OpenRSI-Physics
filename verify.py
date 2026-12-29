"""Exact finite checks for quaternion.md. Python 3.10+, standard library only."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from math import factorial

def require(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


# Packed monomials in six variables, base 32. There is no carry at degree <=11.
def const(n):
    return {0:n} if n else {}

def add(*args):
    out = {}
    for a in args:
        for i,j in a.items():
            out[i] = out.get(i,0)+j
    return {i:j for i,j in out.items() if j}

def mul(*args):
    out = const(1)
    for a in args:
        tmp = {}
        for i,j in out.items():
            for k,l in a.items():
                tmp[i+k] = tmp.get(i+k,0)+j*l
        out = {i:j for i,j in tmp.items() if j}
    return out

def sign(perm):
    return (-1)**sum(i>j for i,j in combinations(perm,2))

def det(rows):
    return add(*(mul(const(sign(perm)), *(r[j] for r,j in zip(rows,perm)))
                 for perm in permutations(range(len(rows)))))

def geometry(emit=None):
    l = [{32**i:1} for i in range(6)]
    s = [add(*l[:i]) for i in range(7)]
    w = [add(l[i],l[i+1]) for i in range(5)]
    v = [mul(w[i],add(*s[i:i+3])) for i in range(5)]
    d = [add(s[i+1],s[i+2]) for i in range(4)]
    e = [[const(int(i==j)) for j in range(5)] for i in range(5)]
    B,C,D,A = [],[],[],[]
    for k in [0,2,4]:
        p = {(i,j):det([w,v,e[k],e[i],e[j]]) for i,j in product(range(5),repeat=2)}
        a = [p[i,i+1] for i in range(4)]
        B.append(add(*a))
        C.append(add(*map(mul,a,d)))
        A.append(a[0])
        vol = {}
        for i,j in combinations(range(4),2):
            lo,hi = sorted(set(range(4))-{i,j})
            delta = add(d[hi],mul(const(-1),d[lo]))
            m = add(p[i,j],p[i+1,j],p[i,j+1],p[i+1,j+1])
            vol = add(vol,mul(const((-1)**(i+j+1)),delta,m))
        D.append(vol)
    for name,row,deg,expected in [('volume',D,11,(1800,1,8664,1036800)),
                                   ('first area',A,10,(1017,1,865,69120))]:
        poly = det([B,C,row])
        require(all(sum((i//(32**j))%32 for j in range(6))==deg for i in poly))
        if emit is not None:
            emit(name,{tuple((i//(32**j))%32 for j in range(6)):v for i,v in poly.items()})
        co = poly.values()
        result = len(poly),min(co),max(co),sum(co)
        require(result==expected)
        print(name, 'degree',deg,'terms/min/max/sum',result)


# Signed basis units use indices +/-1,...,+/-4.
def qmul(a,b):
    u,v = abs(a)-1,abs(b)-1
    h = 1 if a*b>0 else -1
    if u==0 or v==0:
        return h*(u+v+1)
    if u==v:
        return -h
    return h*(7-u-v)*(1 if (v-u)%3==1 else -1)

def orthogonal_maps():
    units = range(1,5)
    cols = [[qmul(qmul(b,x),c if c==1 else -c) for x in units]
            for b,c in product(units,repeat=2)]
    for i,a in enumerate(cols):
        for j,b in enumerate(cols):
            require(sum(int(u==v)-int(u==-v) for u,v in zip(a,b))==4*(i==j))
    print('16 quaternion maps, 256 exact inner products')


# a+b*r+c*s+d*r*s with r^2=2 and s^2=214-140*r.
def pair_mul(u,v):
    a,b=u
    c,d=v
    return a*c+2*b*d,a*d+b*c

def times(u,v):
    r,t = pair_mul(u[:2],v[:2]),pair_mul(pair_mul(u[2:],v[2:]),(214,-140))
    a,b = pair_mul(u[:2],v[2:]),pair_mul(u[2:],v[:2])
    return (r[0]+t[0],r[1]+t[1],a[0]+b[0],a[1]+b[1])

def scale(u,v):
    return tuple(x*v for x in u)

def plus(u,v):
    return tuple(x+y for x,y in zip(u,v))

def upper():
    # Yu's construction, proposal 11416. Work in units of T/32.
    half=[(4,-2,0,0),(8,-4,0,0),(4,-2,0,0),(10,-3,-1,0),
          (10,-7,1,0),(-10,7,1,0),(-10,11,-1,0)]
    lengths=half+half[::-1]
    lo,hi=F(1414213,10**6),F(1414214,10**6)
    u,v=F(4),F(401,100)
    require(lo**2<2<hi**2 and u*u<214-140*hi<214-140*lo<v*v)
    for a,b,c,d in lengths:
        require(not d and a+min(b*lo,b*hi)+min(c*u,c*v)>0)
    require(tuple(map(sum,zip(*lengths)))==(32,0,0,0))
    frames='IXIYZYZIXIXZYZ'
    require(len(frames)==len(lengths) and all(a!=b for a,b in zip(frames,frames[1:])))
    zero,one=(0,)*4,(1,0,0,0)
    coeff={():one}
    alphabet='IXYZ'
    for frame,t in zip(frames,lengths):
        nxt={}
        for prev,val in coeff.items():
            factor=one
            for k in range(4-len(prev)):
                for word in product(alphabet,repeat=k):
                    sgn=(-1)**sum(a!='I' and frame not in ('I',a) for a in word)
                    term=scale(times(val,factor),sgn)
                    nxt[prev+word]=plus(nxt.get(prev+word,zero),term)
                factor=scale(times(factor,t),F(1,k+1))
        coeff=nxt
    require(len(coeff)==85)
    count=0
    for word,val in coeff.items():
        label=0
        for letter in word:
            label ^= alphabet.index(letter)
        if label:
            require(val==zero)
            count+=1
    require(count==63)
    print('14 positive intervals, all 84 bath words checked, 63 nonscalar coefficients zero')

def block_energy():
    # 2 L^3 / 12 + M^3 / 48 - 2 (1/4)^3 / 48 with sqrt(5) in (2.236,2.237)
    require(2236**2 < 5*10**6 < 2237**2)
    L,M=F(3000-2237,8000),F(2236-1000,4000)
    gap=2*L**3/12+M**3/48-2*F(1,4)**3/48
    require(gap>0 and M>2*F(3000-2236,8000))
    print('five-block energy excess greater than',gap)

if __name__=='__main__':
    orthogonal_maps()
    geometry()
    block_energy()
    upper()
