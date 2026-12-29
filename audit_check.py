"""Independent rational checks of two identities used in the analytic proof."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod

def require(condition):
    if not condition:
        raise ArithmeticError('identity failed')

for r in range(2,32,2):
    for s in range(2,32,2):
        n=r+s
        require(sum(Q((-1)**j*comb(n,j),(j+1)*(n-j+1)) for j in range(n+1))
                == Q(2,(n+1)*(n+2)))
print('PASS 225 cycle integrals in reduction section 4')

def solve(M):
    for i in range(len(M)):
        d=M[i][i]
        M[i]=[v/d for v in M[i]]
        for j in range(len(M)):
            if j != i:
                M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    return [row[-1] for row in M]

grid=[Q(1,j**2) for j in range(1,10)]
count=0
for n in range(len(grid)):
    for A in combinations(grid,n):
        for b in grid:
            if b in A:
                continue
            v=solve([[1/(x+y) for y in A]+[1/(x+b)] for x in A])
            require(1/b-sum(c/a for c,a in zip(v,A)) == prod((a-b)/(a+b) for a in A)/b)
            count+=1
print('PASS',count,'Cauchy projection residuals including empty higher set')
