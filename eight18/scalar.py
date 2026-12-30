"""Scalar majorant certificates for the eight-torus. Standard library only."""
from fractions import Fraction as Q
from math import comb
if not __debug__:raise RuntimeError('Require assertions')
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]+3*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def rational(x):return (Q(x),Q(0))
def scale(x,k):return mul(x,rational(k))
def positive(x):
    a,b=x
    return a>0 if b==0 else (a>=0 or 3*b*b>a*a) if b>0 else a>0 and a*a>3*b*b
zero=rational(0)
def val(T,x):
    y=zero
    for i in T[::-1]:y=add(mul(y,x),i)
    return y
def summ(*polys):
    out=[zero]*max(map(len,polys))
    for p in polys:
        for j,v in enumerate(p):out[j]=add(out[j],v)
    return out
def prod(*polys):
    t=[rational(1)]
    for p in polys:
        b=[zero]*(len(p)+len(t)-1)
        for j,v in enumerate(p):
            for k,w in enumerate(t):b[j+k]=add(b[j+k],mul(v,w))
        t=b
    return t
def div(p,r):
    t=p.copy()
    for j in range(len(t)-1,0,-1):t[j-1]=add(t[j-1],mul(r,t[j]))
    assert t[0]==zero
    return t[1:]
def bern(T,a,b):
    n=len(T)-1
    coeff=[zero]*(n+1)
    for i,t in enumerate(T):
        for j in range(i+1):
            coeff[j]=add(coeff[j],scale(t,Q(comb(i,j)*a**(i-j)*(b-a)**j,comb(n,j))))
    ans=[]
    for k in range(n+1):
        m=zero
        for j in range(k+1):m=add(m,scale(coeff[j],comb(k,j)))
        ans.append(m)
    return ans
def check(T,a,b,d=0):
    if all(map(positive,bern(T,a,b))):return (1,d)
    assert d<20 and positive(val(T,rational(a))) and positive(val(T,rational(b))),(a,b)
    m=(a+b)/2
    l,i=check(T,a,m,d+1);r,j=check(T,m,b,d+1)
    return l+r,max(i,j)
def verify(p,shift=0):
    # A=√3+shift, t=2√3, s=1+√3, c=1/(16ts)
    A=Q(shift),Q(1)
    t=Q(0),Q(2)
    s=Q(1),Q(1)
    c=Q(1,64),-Q(1,192)
    assert scale(mul(mul(c,t),s),16)==rational(1)
    b=add(scale(c,-Q(1,6)),scale(t,Q(shift)/1152))
    l=add(scale(mul(t,c),2),scale(b,-36))
    for occ in (False,True):
        x=[rational(-4),zero,rational(1)] if occ else [zero,rational(1)]
        u=prod(summ(x,[rational(-4)]),[rational(Q(1,8))])
        h=summ(prod(x,x),[rational(-12)])
        po=[zero]
        for j in reversed(p):
            po=summ(prod(po,u),[rational(Q(j)/10**6)])
        P=summ([rational((1-Q(shift))/4)],prod(h,[c]),prod(x,x,x,[b]),prod(x,[l]),prod(po,h,h))
        if occ:P=summ(P,[scale(A,Q(1,2)),rational(-Q(1,2))])
        r=s if occ else scale(t,-1)
        T=div(div(P,r),r)
        a,z=(Q('1.7'),Q(4)) if occ else (Q(-4),Q(-1))
        print('occupied' if occ else 'empty','quotient degree',len(T)-1,'cells/depth',check(T,a,z))
if __name__=='__main__':
    import sys
    opts=[sys.argv[1:]] if len(sys.argv)>1 else [['46.43','52.36','-47.71'],['44.30','94.04','-183.45','101.22']]
    for p in opts:
        print('p',p)
        verify(p)
