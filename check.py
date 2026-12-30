"""Exact arithmetic for the finite winding estimate, PC-91370. No dependencies."""
from math import comb, isqrt
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Assertions are necessary")

N = 480
P = 10**35  # scaled Taylor coefficients
Z = 10**175  # final sums
def up(a,b):
    assert b>0
    return -((-a)//b)
def coeff(a):
    # Endpoints of a are scaled by P. All intervals inclusive.
    t=isqrt(12*P*P)
    assert t*t<=12*P*P<(t+1)**2
    s=isqrt(4*P*P+t*P)
    assert s*s<=4*P*P+t*P and 4*P*P+(t+1)*P<=(s+1)**2
    # f=1-sqrt(1-x), q=S(12)-S(12-12x)
    f=[0,P//2]
    g=f[:]
    q=[0]
    r=[0]
    for n in range(1,N+2):
        if n>=2:
            f.append(f[-1]*(2*n-3)//(2*n))
            g.append(up(g[-1]*(2*n-3),2*n))
        assert 2*n*n*f[n]>=P
        q.append((t*f[n]+16*sum(q[k]*q[n-k] for k in range(1,n)))//(8*(s+1)))
        r.append(up((t+1)*g[n]+16*sum(r[k]*r[n-k] for k in range(1,n)),8*s))
        assert 32*n*n*q[n]>=P
    # The constant numerator is negative.
    b=[(8*q[1]-(s+1-a))*P//(96*t)]
    e=[up((8*r[1]-(s-a))*P,96*(t+1))]
    assert b[0]<0 and e[0]<0
    # (1-x)^(-3/2) has positive Taylor coefficients j_n.
    j=[P]
    h=[P]
    for n in range(1,N+1):
        j.append(j[-1]*(2*n+1)//(2*n))
        h.append(up(h[-1]*(2*n+1),2*n))
    lo=[(8*q[1]-(s+1-a))]
    hi=[(8*r[1]-(s-a))]
    for n in range(1,N+1):
        lo.append(8*(n+1)*q[n+1]-(8*n-4)*r[n])
        hi.append(8*(n+1)*r[n+1]-(8*n-4)*q[n])
        v=sum(lo[k]*(j[n-k] if lo[k]>=0 else h[n-k]) for k in range(n+1))
        w=sum(hi[k]*(h[n-k] if hi[k]>=0 else j[n-k]) for k in range(n+1))
        b.append(v//(96*(t if v<0 else t+1)))
        e.append(up(w,96*(t+1 if w<0 else t)))
    for n in range(4,N+1):
        assert 8*e[n]<=-2*up((n+1)*r[n+1],12)
    # Lower bounds on the costs of continuing this scheme at m=2 or 3.
    # Here the b and q variables are still scaled by 12**n * P.
    assert -e[1]*10**6 >= 100*12*P
    assert -e[2]*10**6 >= 10*12**2*P
    assert -e[3]*10**6 >= 12**3*P
    assert r[3]*10**6 <= 8*12**3*P
    return q,r,[max(-l,u) for l,u in zip(b,e)]
q,r,b1=coeff(17558800*P//10**7)
q1,r1,b2=coeff(17558798*P//10**7)
assert (q,r)==(q1,r1)
b=list(map(max,b1,b2))
# Costs scaled by P*12**n
data={}
for n in range(4,N+1):
    c=up((n+1)*r[n+1],12)
    x=48*b[n]-8*(n+1)*q[n+1]//12+4*12*b[n-1]
    ysq=2*(x*x+24*(12*b[n-1])**2)
    data[n]=(x,24*b[n]+18*12*b[n-1]+up(4*ysq,45*q[n]),4*n**4*r[n],4*n*n*r[n])
# Both omitted budgets <= tail/Z.
tail=up(2*Z*10**8*(N+1)**4*2**(N+1),5**(N+1))
assert 4*(N+2)**4<5*(N+1)**4
@lru_cache(None)
def p(n,x):
    return comb(n,(n+x)//2) if x<=n and (n-x)%2==0 else 0
results=[]
for m in range(4,128):
    defect=twist=tail
    for n in range(m,N+1):
        x,y,v,w=data[n]
        total=p(n,0)
        other=2*sum(p(n,k) for k in range(2*m,n+1,2*m))
        even=other*(other+2*total)
        odd=(2*sum(p(n,k) for k in range(m,n+1,2*m)))**2
        assert 0<=odd+even<=4**n
        denom=P*12**n
        defect+=up(((odd+even)*(up(141*x,10) if m==4 else x*m*m)+(odd+even)*y+even*v)*Z,denom)
        twist+=up(even*w*Z,denom*m*m)
    ratio=up(twist*P*12**m*10**6,Z*q[m])
    units=up(defect*10**9,Z)
    assert units<1100000 and ratio<250000,(m,units,ratio)
    results.append((m,units,ratio))
    if m<11 or m==127:print('L',4*m,'defect cost x 1e9 <=',units,'twist cost / |S_m| x 1e6 <=',ratio)
print('PASS',len(results),'sizes. Maximum scaled costs',max(r[1] for r in results),max(r[2] for r in results))
