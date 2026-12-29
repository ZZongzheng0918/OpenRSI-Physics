"""PC-91296. Exact polynomial certificate. CPython 3.7+, no packages."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, gcd

def require(ok):
    if not ok:
        raise ArithmeticError('certificate failed')

def choose(n, k):
    return factorial(n)//(factorial(k)*factorial(n-k)) if 0 <= k <= n else 0

def det(a):
    p = range(len(a))
    ans = 0
    for v in permutations(p):
        t = (-1)**sum(v[i] > v[j] for j in p for i in range(j))
        for i in p:
            t *= a[i][v[i]]
        ans += t
    return ans

def values(a,b):
    # rho*12*R, velocity ordering X, Y, heading, s, d.
    rho = ((1+a*a)*(1+b*b))**2
    A = [[0]*5 for _ in range(5)]
    for i,c in enumerate([36,48,0,-8,-8]):
        A[i][i] = c*rho
    A[2][4] = A[4][2] = 8*rho
    for j,t in [(-1,a),(1,b)]:
        k = 1+t*t
        g = [-4*j*t, 2*(1-t*t), j*(3+t*t), 2*k, -2*j*k]
        for i,l in product(range(5), repeat=2):
            A[i][l] += (3*rho//(k*k))*g[i]*g[l]
    # Common denominator for D=Schur(R)/2.
    def minor(i,j):
        idx = [0,1,2]
        r,c = (idx,idx) if i < 0 else (idx+[i],idx+[j])
        m = det([[A[u][v] for v in c] for u in r])
        q,rem = divmod(m,rho**(len(r)-1))
        require(rem==0)
        return q
    return (24*minor(-1,-1),minor(3,3),minor(3,4),minor(4,4))

def clean(x):
    return {k:v for k,v in x.items() if v}

def add(*xs):
    out = {}
    for x in xs:
        for key,c in x.items():
            out[key] = out.get(key,0)+c
    return clean(out)

def scale(c,x):
    return clean({k:c*v for k,v in x.items()})

def mul(x,y):
    out = {}
    for (i,j),u in x.items():
        for (k,l),v in y.items():
            key = (i+k,j+l)
            out[key] = out.get(key,0)+u*v
    return clean(out)

def interp():
    # cardinal polynomials on -2..2, each multiplied by 24
    grid = range(-2,3)
    def lag(t):
        v = {(0,0):1}
        h = 1
        for i in grid:
            if t != i:
                v = mul(v,{(1,0):1,(0,0):-i})
                h *= t-i
        require(24%h == 0)
        return scale(24//h,v)
    ans = [{} for _ in range(4)]
    for i,j in product(grid,repeat=2):
        b = mul(lag(i),{(0,u):v for (u,_),v in lag(j).items()})
        ans = [add(x,scale(t,b)) for x,t in zip(ans,values(i,j))]
    g = 0
    for x in ans:
        for t in x.values():
            g = gcd(g,t)
    for i,j in [(3,-5),(7,0),(-2,6)]:
        require(tuple(sum(t*i**a*j**b for (a,b),t in x.items()) for x in ans)
                == tuple(576*v for v in values(i,j)))
    d,f,g,h = [{k:v//g for k,v in x.items()} for x in ans]
    return d, [[f,g],[g,h]]

def mat(f):
    return [[f(i,j) for j in range(2)] for i in range(2)]

def mm(A,B):
    return mat(lambda i,j: add(*(mul(A[i][k],B[k][j]) for k in range(2))))

def tr(A):
    return mat(lambda i,j:A[j][i])

def lin(*args):
    return mat(lambda i,j:add(*(scale(c,A[i][j]) for c,A in args)))

def const(a,b,c,d):
    return [[{(0,0):a},{(0,0):b}],[{(0,0):c},{(0,0):d}]]

def times(x,M):
    return mat(lambda i,j:mul(x,M[i][j]))

def strip(p):
    den = 1
    for x in p.values():
        a = x.denominator
        den *= a//gcd(den,a)
    q = {k:int(v*den) for k,v in p.items()}
    g = 0
    for x in q.values(): g=gcd(g,x)
    return {k:x//g for k,x in q.items()}

def transform(p,n,R,axis):
    # Power coefficients to Bernstein, scaled by n! times a positive factor.
    coeff = []
    for i in range(n+1):
        row = []
        for k in range(n+1):
            if R is None:
                # t/(1-t), after multiplication by (1-t)^n
                h = int(i==k)
            else:
                # R*(2*t-1)
                h = R.numerator**i * R.denominator**(n-i)*sum(
                    choose(i,j)*(-1)**(i-j)*choose(n-i,k-j) for j in range(i+1))
            row.append(h*factorial(k)*factorial(n-k))
        coeff.append(row)
    ans = {}
    for ij,v in p.items():
        for k,t in enumerate(coeff[ij[axis]]):
            a = (ij[0],k) if axis else (k,ij[1])
            ans[a] = ans.get(a,0)+v*t
    return clean(ans)

def halves(row):
    n = len(row)-1
    x,y = [],[]
    for i in range(n+1):
        x.append(row[0] << (n-i))
        y.append(row[-1] << (n-i))
        row = [a+b for a,b in zip(row,row[1:])]
    return x,y[::-1]

def count(M,depth=0):
    if all(v>0 for row in M for v in row): return 1
    require(depth<24 and min(M[0][0],M[-1][-1],M[0][-1],M[-1][0])>0)
    A,B=zip(*(halves(row) for row in M))
    return count(list(zip(*A)),depth+1)+count(list(zip(*B)),depth+1)

def certify(p,n,R):
    p=strip(p)
    require(all(max(k)<=n for k in p))
    def box(a,b):
        q={k:v*a**k[0]*b**k[1] for k,v in p.items()}
        q=transform(transform(q,n,R,0),n,R,1)
        return count([[q.get((i,j),0) for j in range(n+1)] for i in range(n+1)])
    return sum(box(a,b) for a,b in product([-1,1],repeat=2)) if R is None else box(1,1)

def pos(label,M,n,R):
    require(M[0][1]==M[1][0])
    P=strip(M[0][0])
    V=add(mul(M[0][0],M[1][1]),scale(-1,mul(M[0][1],M[0][1])))
    print(label,'Bernstein leaves',certify(P,n,R),certify(V,2*n,R),flush=True)

def main():
    d,N = interp()
    L=const(1,-F(3,5),F(3,5),1)
    I=const(1,0,0,1)
    k=F(34,25)
    for name,W,l,R in [('global',const(11,-3,-3,17),F(13,10),None),
                       ('local',const(4,-1,-1,14),2,F(1,2))]:
        V=times(d,mm(mm(L,W),N))
        Q=lin((1,V),(1,tr(V)),(-k,times(mul(d,d),I)),(-l,mm(mm(N,W),N)))
        pos(name,Q,8,R)
    H=const(F(8,25),0,0,F(7,100))
    for a,b in product([F(1),F(10,9)],repeat=2):
        def euler(x):
            return clean({(i,j):v*(a*i+b*j) for (i,j),v in x.items()})
        # A = d^2 D and B = d^2 radial derivative of D
        A=times(d,N)
        B=lin((1,times(d,mat(lambda i,j:euler(N[i][j])))),(-1,times(euler(d),N)))
        G=lin((1,mm(tr(L),lin((1,A),(F(1,2),B)))),(-1,times(mul(d,d),H)))
        M=lin((1,mm(A,A)),(F(1,2),mm(A,B)),(F(1,2),mm(B,A)),(-1/k,mm(tr(G),G)))
        pos('radial '+str((a,b)),M,16,F(1,3))
    # exp((13/10)*pi/4)> 1+1+1/2+1/6; exp(pi/2)>exp(1.56)
    for x,w,y in [(F(1),34,F(9,10)),(F(156,100),20,F(3,5))]:
        e=sum(x**j/factorial(j) for j in range(8))
        require(F(2763,200000)*w*e < y*y*(e-1))
        if w == 20:
            require(F(2763,200000)*e < F(175,10000)*(e-1))
    for x,r in [(F(45,100),F(1,2)),(F(3,10),F(1,3))]:
        require(x-x**3/6+x**5/120 < r*(1-x**2/2))
    print('PASS: absolute joint angles < 3/5 and positive radial cost derivative')

if __name__=='__main__':
    main()
