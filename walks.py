"""Independent integer walk audit of the two marked displacement identities."""
from collections import Counter,defaultdict
from itertools import product
if not __debug__: raise RuntimeError('Need assertions')
steps=((1,0),(0,1),(-1,0),(0,-1))
def path(word):
    x=y=0
    f=Counter()
    for dx,dy in word:
        if dy:
            for i in range(min(0,x),max(0,x)):
                f[i,min(y,y+dy)]+=dy*(1 if x>0 else -1)
        x+=dx
        y+=dy
    return (x,y),tuple(sorted((i,j,e) for (i,j),e in f.items() if e))
def poly(terms):
    p=defaultdict(Counter)
    for n,v in terms:
        for word in product(steps,repeat=n):
            xy,c=path(word)
            p[xy][c]+=v
    return {k:{c:x for c,x in v.items() if x} for k,v in p.items() if any(v.values())}
# K^2 - 12 and K^3
s=poly(((4,1),(2,-8),(0,4)))
t=poly(((6,1),(4,-12),(2,48),(0,-64)))
def n4(p):
    return {k for k in p if k[0]%4==k[1]%4==0}
ax={(4*x,4*y) for x,y in steps}
assert n4(s)==n4(t)==ax|{(0,0)}
for k in ax:assert s[k]=={():1}
def eval_i(coeffs):
    return sum(c*1j**(sum(v for i,j,v in a)%4) for a,c in coeffs.items())
for k,v in s.items():
    assert eval_i(v)==(1 if k in ax else 0)
for k in n4(t): assert eval_i(t[k])==0
near=set(product((-1,0),repeat=2))
outer={(x+dx,y+dy) for x,y in near for dx,dy in steps}-near
assert len(outer)==8
r={}
c={}
for d in (-1,1):
    for i,j in near:
        r[((i,j,d),)]=1
        c[((i,j,d),)]=4
    for i,j in outer:
        c[((i,j,d),)]=1
assert s[0,0]==r
u=t[0,0].copy()
for k,v in c.items():assert u.pop(k)==v
assert u.pop(())==24 and sum(u.values())==24
for k,v in u.items():
    (i,j,e),(a,b,f)=k
    assert abs(i-a)+abs(j-b)==1 and e==f and abs(e)==1 and v==u[((i,j,-e),(a,b,-f))]>0
m={():4}
for y,e in ((0,-1),(-1,1)):
    for a in range(4):
        for b in range(a+1,5):
            m[tuple((x,y,e) for x in range(a,b))]=1
assert t[4,0]==m
print('PASS four-step identity, K^3 diagonal, domino and marked multipliers')
# Search all words of length <= 9 for both parity formulas, including m=2,3.
from math import comb
for n in range(10):
    f=Counter({(0,0):1})
    for i in range(n):
        g=Counter()
        for (a,b),c in f.items():
            for dx,dy in steps:g[a+dx,b+dy]+=c
        f=g
    for m0 in range(2,10):
        observed=[sum(c for (x,y),c in f.items() if (x,y)!=(0,0) and x%m0==y%m0==0 and ((x+y)//m0)%2==v) for v in range(2)]
        expected=[sum(comb(n,k) for k in range(n+1) if (2*k-n)%m0==0 and ((2*k-n)//m0)%2==v)**2 for v in range(2)]
        expected[0]-=f[0,0]
        assert observed==expected
print('PASS winding classes by independent path convolution')
