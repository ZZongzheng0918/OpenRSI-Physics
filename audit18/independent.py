"""Independent ball arithmetic for Zhang's plane constants and the finite winding costs.
Requires python-flint 0.9.0. No imports from the candidate or from the cited repository.
"""
from math import comb
from flint import arb, arb_series, ctx

if not __debug__:
    raise RuntimeError("Checks require assertions")

N = 480
ctx.prec = 640
ctx.cap = N+1
a0, a1 = arb(17558798)/10**7, arb(17558800)/10**7
x = arb_series([12, 1])
t = x.sqrt()
s = (4+t).sqrt()
c = 1/(16*t*s)


def returns(n):
    return comb(n, n//2)**2 if n % 2 == 0 else 0


def moments(n):
    """Enumerate closed words with a signed plaquette counter for each face."""
    hist = [0]*(n*n//16+1)
    wind = {}
    def extend(i, j, k):
        if abs(i)+abs(j) > k:
            return
        if k == 0:
            hist[sum(abs(x) for x in wind.values())] += 1
            return
        extend(i-1, j, k-1)
        extend(i+1, j, k-1)
        for dy in (1,-1):
            y = min(j, j+dy)
            dx = range(min(0,i),max(0,i))
            for u in dx:
                wind[u,y] = wind.get((u,y),0)+dy*(1 if i>0 else -1)
            extend(i,j+dy,k-1)
            for u in dx:
                wind[u,y] -= dy*(1 if i>0 else -1)
    extend(0,0,n)
    assert sum(hist) == returns(n)
    return tuple(sum(h*a**k for a,h in enumerate(hist)) for k in (1,2))


area = {n:moments(n) for n in range(4,12,2)}
print("sum A, sum A^2 over closed words",area)


def plane(a, S, b):
    cb = sum(returns(n)*c[n] for n in range(0,N+1,2))
    bb = sum(returns(n)*b[n] for n in range(0,N+1,2))
    bs = sum(returns(n)*b[n-1]/4 for n in range(2,N+1,2))
    slope = 8*cb + 48*bb - 16*bs
    B = -24*(b[0]+4*b[2]+sum(returns(n)*abs(b[n]) for n in range(4,N+1,2))) - 56*bs
    F = arb(0)
    M = arb(0)
    for n in range(4,N+1,2):
        A1,A2 = area.get(n,(arb(returns(n)*n**2)/16,arb(returns(n)*n**4)/256))
        F += 16*A2*abs(S[n])
        M += A1*(32*abs(c[n])+192*abs(b[n])+104*abs(b[n-1]))
    # Same loose common tail as for the new winding estimates below.
    assert B-tail > arb(18900)/10**6
    assert bs-tail > arb(120)/10**6
    assert F+tail < arb(57)/10**6
    assert M+tail < arb(1266)/10**6
    print("a",a.str(10),"slope",slope.str(12),"plane budgets x 1e6",*( (v*10**6).str(12) for v in (B,bs,F,M)))
    return slope


def winding_data(S, b):
    rows = {}
    for n in range(4,N+1):
        Q = abs(S[n])
        assert (-1)**(n-1)*S[n] > 0
        H = 4*abs(2*c[n]+8*b[n])+16*abs(b[n])+4*abs(b[n-1])
        Y2 = 2*(H**2/3+8*b[n-1]**2)
        X0 = 24*abs(b[n])+18*abs(b[n-1])
        rows[n] = (H, X0+4*Y2/(15*Q), 4*n**4*Q, 4*n**2*Q)
    return rows


def winding(S, b):
    rows = winding_data(S,b)
    for m in range(4,128):
        F = arb(141)/10 if m==4 else arb(m*m)
        A = tail
        B = tail
        # One-dimensional walk on the cycle of length 2m, updated by adjacency.
        dist = [1]+[0]*(2*m-1)
        for n in range(1,N+1):
            dist = [v+w for v,w in zip(dist[-1:]+dist[:-1],dist[1:]+dist[:1])]
            if n<m:
                continue
            odd = dist[m]**2
            even = dist[0]**2-returns(n)
            assert min(odd,even)>=0
            if not odd+even:
                continue
            H, X0, DA, DB = rows[n]
            A += (odd+even)*(F*H+X0)+even*DA
            B += even*DB/(m*m)
        cost = B/abs(S[m])
        assert A*10**9 < 1061364 and cost*10**6 < 101368
        if m<=5:
            print("L",4*m,"A", A.str(12),"B/Q",cost.str(12))


tail = 2*10**8*(N+1)**4*(arb(2)/5)**(N+1)
assert 4*(N+2)**4 < 5*(N+1)**4
assert 4*(18900-18450)*(960-57) > 1266**2
slopes=[]
for a in (a0,a1):
    S = (s-a)/4
    b = (c-S/(2*x))/t
    slopes.append(plane(a,S,b))
    winding(S,b)
assert slopes[0]*slopes[1]<0 and all(abs(v)>tail for v in slopes)
print("PASS slope bracket, plane strip bounds and 124 finite sizes at both endpoints")
