"""Arb checks for inverse.md. Only the verifier is needed, not the search."""
from pathlib import Path
from math import comb, factorial
import sys
import json
from flint import arb_mat, acb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_conformal import bessel, polynomials, Q, J, D
from verify_coupling import response, require


TAU = Q(9988)/10000
ANGLES = {65: 25, 93: 10, 104: 3, 109: 3, 114: 5}


def tr(z):
    return Q(1129)/1000*z*(1+z*z)/(2+z*z)*(-1/(z*z)).exp()


def term(kind, tick, r):
    if kind == 'T':
        require(tick == 0, "torsion")
        return Q(1)/8, (None, None)
    require(5 <= tick <= 1400, "time")
    t = Q(tick)/10000
    z, u = r*t.sqrt(), Q(106)/100*t.sqrt()
    if kind == 'L':
        return 1-Q(225675)/100000*z+Q(1387)/1000*z*z, (t, (1, 0, 0))
    if kind == 'G0':
        return 1-Q(1128375)/10**6*z+tr(u), (t, (1, 1, 0))
    if kind == 'G1':
        return 1-Q(225675)/100000*z+tr(2*u), (t, (1, 1, -2))
    require(kind == 'J', kind)
    v = t-tr(2*u)-Q(847)/1000*u**3*(-1/u**2).exp()
    return -max(Q(0), v.lower())/2, (t, (0, Q(1)/2, -1))


def spectral_row(w, phi, data):
    r = Q(1) if phi == 58 else Q(1038)/1000
    qb = response(Q(w))
    if phi == 58:
        sn, cs = (Q(665)/1000).sin_cos()
        goal = (acb(cs, sn)*qb).real-Q(4)/10000
    else:
        goal = TAU*abs(qb)*(Q(ANGLES[phi])/100).cos()
    base = goal-Q(1)/10**8
    torsion = Q(0)
    tests = []
    total = Q(0)
    for kind, tick, coeff in data:
        require(type(tick) is int and type(coeff) is int and coeff > 0, 'data')
        a = Q(coeff)/10**12
        target, (t, poly) = term(kind, tick, r)
        total += a
        base -= a*target
        if kind == 'T':
            torsion += a
        else:
            c, b, d = poly
            tests.append((t, a*c, a*b, a*d))
    sn, cs = (Q(phi)/100).sin_cos()
    phase = acb(cs, sn)
    top = 131072
    require(base > Q(1)/top+total*Q(1)/10**20, ('tail', w, phi, base))

    def box(a, b, depth):
        m, radius = (a+b)/2, (b-a)/2
        x = Q(m, radius)
        val = base+torsion/m-(phase/(m+w*J)).real
        der = (phase/(x+w*J)**2).real-torsion/x**2
        for t, c, p, q in tests:
            u = t*m
            val += (c+u*(p+q*u))*(-u).exp()
            u = t*x
            der += t*((p-c)+u*((2*q-p)-q*u))*(-u).exp()
        if val > radius*abs(der):
            return 1
        require(depth < 35, ('spectral gap', w, phi, m, val))
        return box(a, m, depth+1)+box(m, b, depth+1)
    return box(Q(578)/100, Q(top), 0)


def spectral():
    raw = json.loads((HERE/'inverse.json').read_text(encoding='ascii'))
    data = {(w, p): d for w, p, d in raw}
    require((1+65+2*65**2)*(-Q(65)).exp() < Q(1)/10**20, 'exp tail')
    require(TAU*10*abs(response(Q(10))) > (Q(65)/100).sin(), 'angle floor')
    require((Q(14)*100/578).atan() < Q(119)/100, 'angle ceiling')
    require(Q(1)/(2*Q(133)**(Q(3)/2)) < Q(4)/10000, 'angle interpolation')
    for w in range(10, 15):
        count = sum(spectral_row(w, p, data[w, p]) for p in [58]+list(ANGLES))
        if w < 14:
            for k in (w, w+1):
                gap = (1-TAU**2)*(k*k+33)*abs(response(Q(k)))**2
                require(gap > Q((2*w+1)**2)/(27*(w*w+33)**2), 'interpolation')
        print("PASS spectral inequalities at", w, "finite intervals:", count, flush=True)


N, M, DEG = 90, 30, 64
MU = Q(154)/1000
EPS = Q(1)/10**7
P = (1,-2,1)
BANDS = [(320,384,(-113,1695,-670)), (384,416,(-252,1902,-750)),
         (416,432,(-312,1988,-780)), (432,448,(-342,2028,-790))]
ELEVATE = arb_mat([[Q(comb(k,i))/comb(DEG,i) if i <= k else Q(0)
                    for i in range(D+1)] for k in range(DEG+1)])


def extra_kernels():
    rows, constants = [], {}
    for n in range(3,N+1):
        mix = [sum(Q(n*v)/(2*(n+i)*(n+j)*(n+i+j+1)) for j,v in enumerate(P))
               for i in range(D+1)]
        radial = [sum(Q(n*v)/(4*(1+i)*(n+j)*(n+i+j+1)) for j,v in enumerate(P))
                  for i in range(D+1)]
        imag = [-Q(n)/(10*(n+i)*(n+i+1)*(n+i+2)) for i in range(D+1)]
        rows.extend([mix, radial, imag])
        grad = Q(n)/200*(Q(1)/(n+1)-Q(2)/(n+3)+Q(1)/(n+5))
        constants[n] = (sum(v*mix[j] for j,v in enumerate(P)), grad)
    return arb_mat(rows), constants


EXTRA, TERMS = extra_kernels()


def scan(lo, hi, envelope):
    h = [{n: Q(1) for n in [1]+list(range(3,N+1))} for _ in range(2)]
    for j in range(lo,hi):
        a, b = Q(j)/32, Q(j+1)/32
        mid = -response((a+b)/2).arg()
        rad = (b-a)/(2*a)
        low = mid-rad-Q(85)/2000
        high = (mid+rad+(b*100/578).atan())/2
        require(low > 0 and high > low and high < Q.pi()/2, "directions")
        for theta in (low, high):
            sn, cs = (theta/2).sin_cos()
            for w in (a, b):
                h0 = bessel(0, J*w)
                xi = acb(cs,sn)/h0
                v = [(xi*(J*w/4)**i)/factorial(i)**2 for i in range(D+1)]
                r = [y.real-(w*P[i]/40 if i<3 else 0) for i,y in enumerate(v)]
                t = (-Q(43)/100,Q(125)/100)
                coeff = ELEVATE*arb_mat([[y-(t[i] if i<2 else 0),
                         (envelope[i] if i<3 else 0)-y] for i,y in enumerate(r)])
                require(all(y > Q(1)/65536+EPS for y in coeff.entries()),
                        ("radial envelope",j,w,theta))
                table = polynomials(w,h0,theta)
                mixed = (EXTRA*arb_mat([[y.real,y.imag] for y in v])).entries()
                for n in h[0]:
                    i = 6*(n-1)
                    if n == 1:
                        an = cn = shift = grad = Q(0)
                    else:
                        k = 6*(n-3)
                        pp,grad = TERMS[n]
                        an = table[i+3]-w*mixed[k]/40+(w/80)**2*pp
                        cn = table[i+5]-w*mixed[k+2]/40
                        shift = mixed[k+5]
                    for k,mu in enumerate((Q(0),MU)):
                        hn = table[i]-(1-mu)*an+mu*(2*cn-table[5])+shift-grad/(1-mu)
                        h[k][n] = min(h[k][n], (hn-Q(1)/16384-EPS).lower())
    return h


def kernels(r, u, c):
    lookup = {}
    def weight(i, j, l, first=False):
        key = (i, j, l, first)
        if key not in lookup:
            a = sum(x*y/(4*(i+p)*(j+q)*(l+p+q))
                    for p,x in enumerate(u if first else r) for q,y in enumerate(r))
            a += (Q(46)/100)**(l+1)/(2*i*j*(l+1))
            require(a > 0, 'kernel')
            lookup[key] = a
        return lookup[key]
    pairs = {}
    for m in range(3,N+1):
        for n in range(m,N+1):
            l = m+n
            if n > M:
                q,g = c/8,c/2
            else:
                q = sum(p*(l-p)*weight(max(m,p),max(n,l-p),l) for p in range(3,l-2))
                g = 2*m*n*(l-1)*(weight(m,l-1,l,True)+weight(n,l-1,l,True))
            pairs[m,n] = q,g*g/(m*n*(l-1))
    return pairs


def triangular(h,c,pairs,k):
    lo,hi = Q(k)/32,Q(k+1)/32
    mu = MU*hi
    hn = {n: min(((1-v)*h[0][n]+v*h[1][n]).lower() for v in (lo,hi))
          for n in h[0]}
    loss = Q(1)/10**6
    tail = Q(1)/250
    reserve = {3: Q(0),4: Q(0)}
    minimum = Q(1)
    for l in range(5,2*N):
        budget = Q(0)
        for m in range(max(3,l+1-N),(l+1)//2+1):
            n = l+1-m
            q,g2 = pairs[m,n]
            gap = (hn[m]+hn[n]-reserve[m]-reserve[n])/2-mu*q-loss
            require(gap > 0, ('pair',k,m,n,gap))
            minimum = min(minimum,gap.lower())
            if l <= N:
                budget += (1 if m == n else 2)*g2/gap
        if l <= N:
            reserve[l] = (mu*(1-mu)*budget/4).upper()
    ht = hn[1]-Q(3)/(5*(N+1))-tail
    htmin = min([ht.lower()]+[(hn[n]-reserve[n]).lower() for n in reserve])
    minimum = min(minimum, ((ht+htmin)/2-mu*c/8-loss).lower())
    require(minimum > 0, ('infinite pairs',k))
    need = mu*(1-mu)*c*c*(Q(N).log()-Q(1)/2)/(8*minimum*(N+1)*(N+2))
    require(need < tail, ('infinite reserve',k,need))


def modes():
    for lo,hi,data in BANDS:
        r = [Q(v)/1000 for v in data]
        u = [y+Q(hi)*P[i]/(32*80) for i,y in enumerate(r)]
        for g in (r,u):
            require(g[2] < 0 and g[1]+2*g[2] > 0, "envelope monotonicity")
        c = sum(r)**2
        require(c < 1 and c > (Q(43)/100)**2, "common bound")
        h = scan(lo,hi,r)
        pairs = kernels(r,u,c)
        for k in range(32):
            triangular(h,c,pairs,k)
        print("PASS inverse correction frequencies [%d/32,%d/32], 32 mu intervals"
              % (lo,hi), flush=True)


if __name__ == '__main__':
    spectral()
    modes()
    print("PASS mixed cubic and quartic bounds through n=90 and all higher modes")
