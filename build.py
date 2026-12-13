"""Rational reconstruction of both unrestricted IMEX-SSP benchmarks. Python >=3.9."""
from fractions import Fraction as F
from pathlib import Path
import json
ROOT = Path(__file__).resolve().parent

def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), F(0))

def solve(rows, targets, seed):
    """Eliminate pivot columns. Rational free columns keep the designated seeds."""
    n = len(seed)
    mat = [list(map(F, row)) + [F(t)] for row, t in zip(rows, targets)]
    piv = []
    for j in range(n):
        r = len(piv)
        k = next((k for k in range(r,len(mat)) if mat[k][j]), None)
        if k is None:
            continue
        mat[r],mat[k] = mat[k],mat[r]
        mat[r] = [v/mat[r][j] for v in mat[r]]
        for l in range(len(mat)):
            if l!=r:
                a = mat[l][j]
                mat[l] = [t-a*z for t,z in zip(mat[l],mat[r])]
        piv.append(j)
    x = [F(0) if j in piv else F(seed[j]) for j in range(n)]
    for i,j in enumerate(piv):
        x[j] = mat[i][-1]-dot(x,mat[i][:-1])
    if not all(dot(row,x)==t for row,t in zip(rows,targets)):
        raise ArithmeticError("inconsistent linear system")
    return x

def quad(c, order, seed):
    return solve([[v**i for v in c] for i in range(order)],
                 [F(1,i+1) for i in range(order)], seed)

def reconstruct(s, digits):
    p = s-1
    raw = json.loads((ROOT/'reference'/'record'/f'record_{s}_{p}_K01.json').read_text())
    def fix(x):
        return round(F(x), digits)
    A,T = [[[fix(x) for x in row] for row in raw[key]] for key in ('A','At')]
    c = [sum(row) for row in A]
    b = quad(c,p,[fix(x) for x in raw['b']])
    if s==4:
        bt = quad(c,p,[fix(x) for x in raw['bt']])
    else:
        bt = b
        d = solve([[v**i for v in c] for i in range(3)] + [[0,0,0,0,1]],
                  [F(1,2),F(1,6),F(1,12),0],
                  [dot(b,col) for col in zip(*A)])
        w = [bi*(1-ci) for bi,ci in zip(b,c)]
        theta = 1-b[-1]*T[-1][-1]/w[-1]
        dt = [wi+theta*(di-wi) for wi,di in zip(w,d)]
    def matrix(seed, implicit):
        coords = [(i,j) for i in range(1,s) for j in range(i+int(implicit))]
        equations = []
        def add(f, target):
            equations.append(([f(i,j) for i,j in coords],target))
        for k in range(1,s):
            add(lambda i,j: int(i==k),c[k])
        if s==4:
            for u in (b,bt):
                add(lambda i,j: u[i]*c[j],F(1,6))
        else:
            for k in range(s):
                add(lambda i,j: b[i]*int(j==k),(dt if implicit else d)[k])
            add(lambda i,j: b[i]*c[i]*c[j],F(1,8))
            add(lambda i,j: d[i]*c[j], F(1,24))
        v = solve(*zip(*equations), [seed[i][j] for i,j in coords])
        x = [[F(0)]*s for _ in range(s)]
        for (i,j),a in zip(coords,v):
            x[i][j] = a
        return x
    return dict(schema_version='imex-ssp-v1', instance=raw['instance'],
                A=matrix(A,False),At=matrix(T,True),b=b,bt=bt)

if __name__=='__main__':
    import sys
    digits=int(sys.argv[1]) if len(sys.argv)>1 else 48
    (ROOT/'submission').mkdir(exist_ok=True)
    for s in (4,5):
        data = reconstruct(s,digits)
        path = ROOT/'submission'/f'pair{s}{s-1}.json'
        path.write_bytes((json.dumps(data,default=str,indent=2)+'\n').encode())
        print(path.name,'seed decimals',digits,'bytes',path.stat().st_size)
