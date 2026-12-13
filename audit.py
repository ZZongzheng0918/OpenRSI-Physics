"""Additional exact checks of the upper-bound derivations in proof.md.

The Sturm and interpolation checks are identities or sign certificates.
The final test on a witness is a regression test, not a universal proof.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import prod
import json

def need(test):
    if not test:
        raise ArithmeticError("audit failure")

def value(p,x):
    return sum(a*x**i for i,a in enumerate(p))

def trim(p):
    while p and p[-1]==0:
        p.pop()
    return p

def sturm(p):
    seq=[list(map(F,p)),[F(i*p[i]) for i in range(1,len(p))]]
    while len(seq[-1])>1:
        r=seq[-2].copy()
        b=seq[-1]
        while len(r)>=len(b):
            c=r[-1]/b[-1]
            for i in range(1,len(b)+1):
                r[-i]-=c*b[-i]
            trim(r)
        need(r)
        seq.append([-v for v in r])
    def variations(x):
        signs=[value(a,x)>0 for a in seq if value(a,x)]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    return variations

def signs():
    # Independent reconstruction from 4/3 - 2L - H(H-L), at R=4.
    f=[24,-72,47,7,-9,40,-16]
    for z in range(7): # degree <=6 after clearing
        k=F(1,4)+F(1-z,3)
        L=k*(1+z)
        H=L+k*z*z
        need(value(f,z)==144*(F(4,3)-2*L-H*(H-L)))
    changes=sturm(f)
    need(value(f,0)>0 and value(f,1)>0 and changes(0)==changes(1))
    # Expansion of 81(R-4)^4 - R(16-3R)^3
    g=[20736,-24832,10080,-1728,108]
    for R in range(5):
        need(value(g,R)==81*(R-4)**4-R*(16-3*R)**3)
    changes=sturm(g)
    need(changes(F(47,10))-changes(5)==1)
    print("Sturm counts PASS: 0 roots on [0,1] for f, 1 on [4.7,5] for the quartic")

def quadrature():
    # After clearing y^6 in the longest identity the total degree is
    # at most ten. An 11 by 11 grid suffices even outside the physical range.
    for R in map(F,range(7,18)):
        for y in map(F,range(18,29)):
            m,b,c=R/(2*y),R/(3*y),R/(4*y)
            variance=b-m*m
            centered=c-3*m*b+2*m**3
            need(12*y**2*variance==R*(4*y-3*R))
            need(4*y**3*centered==R*(R-y)**2)
            q=1-3/y
            need(3*(y-3)*(1-2*q)**2==q*(1-q)*(6-y)**2)
            need(centered**2*R*(4*y-3*R)**3==108*variance**3*(R-y)**4)
    print("Conditional moments and squared skewness identities PASS")

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mv(A,x):
    return [dot(row,x) for row in A]

def mm(A,B):
    return [[dot(row,col) for col in zip(*B)] for row in A]

def finite():
    # Compute B,D by forward substitution, then sum ordered subsets
    # and every possible position of the distinguished edge.
    path=Path(__file__).parent/"submission"/"pair43.json"
    raw=json.loads(path.read_text())
    S,T=[[[F(x) for x in row]+[F(0)] for row in raw[m]+[raw[b]]]
          for m,b in (("A","b"),("At","bt"))]
    r=F("0.283670137956955972917686")
    R=11*r
    G=[[int(i==j)+r*(S[i][j]+10*T[i][j]) for j in range(5)] for i in range(5)]
    inv=[]
    for i in range(5):
        inv.append([(int(i==j)-sum(G[i][k]*inv[k][j] for k in range(i)))/G[i][i]
                    for j in range(5)])
    B=[[int(i==j)-inv[i][j] for j in range(5)] for i in range(5)]
    D=[[R*x for x in row] for row in mm(inv,S)]
    v=[1-sum(row) for row in B]
    c=list(map(sum,S))
    delta=(G[1][1]-1)/R
    z=1-3*delta
    M=[[(G[i][j]-int(i==j))/R for j in range(5)] for i in range(5)]
    for i in range(5):
        need(sum(B[i])==sum(D[i]))
        need(mv(M,c)[i]==delta*c[i]+z*mv(S,c)[i]+int(i==4)*delta/2)
        need(c[i]==(1/R+delta)*sum(B[i])+z*mv(D,c)[i]+int(i==4)*R*delta/2)
    moments=[F(0)]*3
    count=0
    for n in range(1,5):
        for nodes in combinations(range(3,-1,-1),n):
            edges=list(zip((4,)+nodes,nodes))
            x=[G[j][j] for j in nodes]
            # Before cancellation, the numerator is (1-t).
            a=sum(x)
            b=sum(w*w for w in x)
            coeffs=[1,a-1,a*a+b-2*a]
            for mark in range(n):
                mass=v[nodes[-1]]*prod(x)/R
                mass*=prod((D if k==mark else B)[i][j] for k,(i,j) in enumerate(edges))
                need(mass>=0)
                count+=1
                for k in range(3):
                    moments[k]+=mass*coeffs[k]
    need(count==32 and moments==[1,R,R**2+2*R])
    print("Four-stage witness PASS: (3) including the output, all 32 marked terms in (4)")

if __name__=="__main__":
    signs()
    quadrature()
    finite()
