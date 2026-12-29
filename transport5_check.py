"""Finite analogues of the flux constraint and reanchoring, exact arithmetic."""
from fractions import Fraction as F
from itertools import permutations, product

def check(ok):
    if not ok:
        raise ArithmeticError("transport check failed")

def lift(q,r,L):
    k,t=divmod(r,len(q))
    return q[t]+L*k

def cost(q,p,r,L):
    return sum((lift(p,i+r,L)-x)**2 for i,x in enumerate(q))

def run():
    total=0
    for q,p,L in [([0,0,2],[1,4,4],5),([0,1,3,3],[0,0,1,2],4),
                  ([0,0,0,0],[0,1,2,3],7),([0,1,2,4],[0,1,2,4],5)]:
        n=len(q)
        for perm in permutations(p):
            for winds in product(range(-1,2),repeat=n):
                actual=sum((x+L*k-y)**2 for x,k,y in zip(perm,winds,q))
                check(actual>=cost(q,p,sum(winds),L))
                total+=1
        # Symmetric independent offsets of integer ranks. Every atom has mass 1.
        # The shift may have either sign and wrap more than one period.
        for shift in range(-2*n,2*n+1):
            for size in [1,2,6]:
                support=[-size,0,size]
                weights=[F(1,4),F(1,2),F(1,4)]
                draws=list(zip(support,weights))
                mixed=same=gap=0
                for a,ua in draws:
                    for b,ub in draws:
                        lhs=sum((lift(p,i+shift+b,L)-lift(q,i+a,L))**2 for i in range(n))
                        check(lhs==cost(q,p,shift+b-a,L))
                        mixed+=ua*ub*lhs
                        same+=ua*ub*(cost(q,q,b-a,L)+cost(p,p,b-a,L))/2
                for i in range(n):
                    gap+=sum(w*(lift(p,i+shift+a,L)-lift(q,i+a,L)) for a,w in draws)**2
                check(mixed-same==gap and gap>=0)
    print('PASS',total,'lifted permutations including ties and windings')
    print('PASS exact reanchoring and the conditional variance identity')
if __name__=='__main__':
    run()
