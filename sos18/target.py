"""Nonconstant Laurent targets. M[k,j] denotes normalized trace K^k T^j."""
from collections import Counter
from fractions import Fraction as F
from math import comb

def contact12():
    # Enclose the coefficients of -H(12+T) - C(12+T)(K²-12-T) - B(12+T)K³.
    # Multiplication means ordered moments. The arbitrary constant is omitted.
    from flint import arb as R, arb_mat, ctx
    ctx.prec=300
    s=[-2,1,4]
    z=[R(12+i) for i in s]
    t=[x.sqrt() for x in z]
    r=[(4+x).sqrt() for x in t]
    a=R(175588)/100000
    S=[250000*(x-a) for x in r]
    c=[62500/(x*y) for x,y in zip(t,r)]
    b=[(u-v/(2*w))/x for u,v,w,x in zip(c,S,z,t)]
    A=[[x**i for i in range(5)] for x in s]
    D=[[0]+[i*x**(i-1) for i in range(1,5)] for x in s[:2]]
    def solve(M,v):
        y=arb_mat(M).solve(arb_mat([[x] for x in v]))
        return [y[i,0] for i in range(len(v))]
    H=solve(A+D,S+c[:2])
    C=solve([row[:4] for row in A]+[[0,0,0,1]],c+[-R(731)/1000])
    B=solve([row[:4] for row in A]+[[0,0,0,1]],b+[R(7525)/10000])
    w=Counter()
    for i,u in enumerate(H):w[0,i]-=u
    for i,u in enumerate(C):
        w[2,i]-=u
        w[0,i]+=12*u
        w[0,i+1]+=u
        w[3,i]-=B[i]
    del w[0,0]
    return w

def target(L):
    w=Counter()
    if L==8:
        # 26415 h - tau[(K²-12)² p((K-4)/8)].
        w[3,0]=F(26415,24)
        w[2,0]=-6*w[3,0]
        rows=[['44.30','94.04','-183.45','101.22']]
        residual=[(4,0,1),(2,0,-24),(0,0,144)]
        variable=[]
    else:
        assert L==12
        variable=contact12()
        scale=10**22
        for k,x in variable.items():
            v=int((x*scale+0.5).floor().unique_fmpz())
            assert abs(x*scale-v)<1
            w[k]=F(v,scale)
        rows=[['32.845','86.92','-125.49','72.73','-18.13'],
              ['-45.41','-30.78','31.34'],['34.68']]
        residual=[(4,0,1),(2,0,-24),(2,1,-2),(0,0,144),(0,1,24),(0,2,1)]
    for j,row in enumerate(rows):
        for i,coefficient in enumerate(row):
            for k in range(i+1):
                p=F(coefficient)*comb(i,k)*(-4)**(i-k)/(8**i*4**j)
                for a,b,v in residual:w[k+a,j+b]-=p*v
    w.pop((0,0),None)
    return w,sorted(variable)
