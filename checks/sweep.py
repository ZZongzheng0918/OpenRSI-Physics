"""Independent small-mesh endpoint sweep in rational arithmetic.

The analytic proof concerns all intermediate conductivities on every mesh.
The sweep is a stress test only and does not use the large-mesh assembler.
"""
from fractions import Fraction as F
from itertools import product


def solve(K,b):
    a=[r[:]+[v] for r,v in zip(K,b)]
    for j in range(len(a)):
        assert a[j][j]>0
        a[j]=[x/a[j][j] for x in a[j]]
        for k in range(len(a)):
            if k!=j:
                a[k]=[x-a[k][j]*y for x,y in zip(a[k],a[j])]
    return [r[-1] for r in a]


def state(q):
    K=[[F(0) for _ in range(9)] for _ in range(9)]
    # Node labels 0,1,2 (bottom), 3,4,5, then 6,7,8 (top).
    # Local triangle energy is the sum over its two axis-aligned legs.
    for k,(u,v,w) in zip(q,[(0,1,3),(4,3,1),(1,2,4),(5,4,2),
                             (3,4,6),(7,6,4),(4,5,7),(8,7,5)]):
        for a in (v,w):
            K[u][u]+=k/2
            K[a][a]+=k/2
            K[a][u]-=k/2
            K[u][a]-=k/2
    b=[F(v,4) for v in (-1,0,1,-2,0,2,-1,0,1)]
    z=[F(0)]+solve([r[1:] for r in K[1:]],b[1:])
    assert [sum(a*x for a,x in zip(r,z)) for r in K]==b
    return z


def score(z,gl,gr):
    lines=[(z[i]+2*z[i+3]+z[i+6])/4 for i in range(3)]
    dy=[z[i+6]-z[i] for i in range(3)]
    read=2*lines[1]-lines[0]-lines[2]+(gl*(dy[0]+dy[1])+gr*(dy[1]+dy[2]))/4
    return 1-(1-read)**2


def check():
    if not __debug__:
        raise SystemExit("Run without -O")
    A=(F(1,4),F(1,3))
    B=(F(5,8),F(5,8))
    base=[F(1),F(1),F(4,3),F(4,3)]*2
    z=state(base)
    assert z==[F(0),F(1,2),F(7,8)]*3
    assert score(z,*A)==score(z,*B)==F(15,64)
    corners=[state(q) for q in product((F(1),F(4,3)),repeat=8)]
    for profile in (A,B):
        values=[score(x,*profile) for x in corners]
        assert max(values)==F(15,64) and min(values)<0
        print("n=2, transverse profile",*[str(q) for q in profile],
              "endpoint designs",len(values),"max",max(values),"min",min(values))
    for i in range(31):
        q=[1+F(((i+7)*(j+4)+j*j)%29,3*29) for j in range(8)]
        assert score(state(q),*A)<=F(15,64)
    print("31 additional interior-box tests passed on A")


if __name__=="__main__":
    check()
