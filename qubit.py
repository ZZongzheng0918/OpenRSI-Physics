"""Exact qubit data test. Only the general fallback requires z3-solver."""
from fractions import Fraction as Q
from itertools import combinations
import json
import sys


def require(test, what):
    if not test:
        raise ValueError(what)


def row(measurement):
    total = [Q(0)]*9
    weight = Q(0)
    for w, a, b, c in measurement["probes"]:
        require(not any(isinstance(v, float) for v in (w, a, b, c)), "use strings for exact rationals")
        w, a, b, c = map(Q, (w, a, b, c))
        require(w >= 0 and a*a+b*b+c*c == 1, "probe normalization")
        weight += w
        coeff = (1-a*a, 1-b*b, 1-c*c, -2*a*b, -2*a*c, -2*b*c, -2*a, -2*b, -2*c)
        total = [u+w*v for u, v in zip(total, coeff)]
    require(weight == 1 and not isinstance(measurement["loss"], float), "row normalization or inexact loss")
    return total + [Q(measurement["loss"])]


def forced_rows(measurement):
    # Exact endpoint preprocessing. A positive weighted average at 0 or 1
    # pins each included loss to that endpoint, hence a PSD kernel vector.
    loss = Q(measurement["loss"])
    if loss not in (0,1):
        return
    for weight, a, b, c in measurement["probes"]:
        if not Q(weight):
            continue
        a,b,c = map(Q,(a,b,c))
        if loss == 1:
            # G (1,n)^T = 0.
            yield list(map(Q,[1,1,1,0,0,0,-a,-b,-c,1]))
            yield list(map(Q,[a,0,0,b,c,0,1,0,0,0]))
            yield list(map(Q,[0,b,0,a,0,c,0,1,0,0]))
            yield list(map(Q,[0,0,c,0,a,b,0,0,1,0]))
            continue
        # H (s+i t) = 0 for s perpendicular to n, t=n cross s.
        i,j,k = (-b,a,Q(0)) if a or b else (Q(1),Q(0),Q(0))
        l,m,o = b*k-c*j,c*i-a*k,a*j-b*i
        for x,y,v,xx,yy,vv in [(i,j,k,-l,-m,-o),(l,m,o,i,j,k)]:
            # A (x,y,v) + (xx,yy,vv) cross b_vector = 0.
            yield list(map(Q,[x,0,0,y,v,0,0,-vv,yy,0]))
            yield list(map(Q,[0,y,0,x,0,v,vv,0,-xx,0]))
            yield list(map(Q,[0,0,v,0,x,y,-yy,xx,0,0]))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*v*det([r[:j]+r[j+1:] for r in a[1:]]) for j,v in enumerate(a[0]))


# Rational rank-one reduction. The trial b=0 is only used to find one point.
# Every direction test below uses all nine coefficients, including the odd part.
def rref(eqs, n):
    """Exact reduction of n unknowns with one right hand side."""
    a = [list(map(Q, r)) for r in eqs]
    piv = []
    for j in range(n):
        k = len(piv)
        i = next((i for i in range(k,len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[k] = [x/a[k][j] for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j]:
                a[i] = [x-a[i][j]*t for x,t in zip(a[i],a[k])]
        piv.append(j)
    if any(r[-1] for r in a[len(piv):]):
        return None
    return piv,a[:len(piv)]


def affine(eqs,n,*,particular_only=False):
    """Return a particular solution and, when requested, a nullspace basis."""
    reduced = rref(eqs,n)
    if reduced is None:
        return None
    piv,a = reduced
    p = [Q(0)]*n
    for j,r in zip(piv,a):
        p[j] = r[-1]
    if particular_only:
        return p
    basis = []
    for k in range(n):
        if k not in piv:
            v = [Q(int(i==k)) for i in range(n)]
            for j,r in zip(piv,a):
                v[j] = -r[k]
            basis.append(v)
    return p, basis


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def plus(a,t,b):
    return [x+t*y for x,y in zip(a,b)]


def scale(t,a):
    return [t*x for x in a]


def sym(p):
    a,d,h,e,g,j = p[:6]
    return [[a,e,g],[e,d,j],[g,j,h]]


def skew(p):
    x,y,z = p[6:]
    return [[0,z,-y],[-z,0,x],[y,-x,0]]


def mul(a,b):
    return [[dot(r,c) for c in zip(*b)] for r in a]


def tr(p):
    return sum(p[:3])


def metric(p):
    return p[:3]+scale(2,p[3:])


def hs(p,q):
    return dot(metric(p),q)


def compressed(p,s):
    # For S=vv^T/(v^Tv), R=I-S, one has R E(b) R = E(S b).
    R = sym(plus(ID,-1,s))
    M = mul(mul(R,sym(p)),R)
    return [M[0][0],M[1][1],M[2][2],M[0][1],M[0][2],M[1][2]] + [
        dot(r,p[6:]) for r in sym(s)]


ID = list(map(Q,[1,1,1,0,0,0,0,0,0]))
PAIRS = list(combinations(range(3),2))


def minors(p):
    m = sym(p)
    return [m[i][k]*m[j][l]-m[i][l]*m[j][k] for i,j in PAIRS for k,l in PAIRS]


def rational_roots(a,b,c):
    from math import isqrt
    if not a:
        return [] if not b else [-c/b]
    d = b*b-4*a*c
    if d < 0:
        return []
    s = Q(isqrt(d.numerator), isqrt(d.denominator))
    if s*s != d:
        return []
    return sorted({(-b+s)/(2*a),(-b-s)/(2*a)})


def rank_one_points(data):
    trial = affine([r[:6]+r[-1:] for r in data],6)
    if trial is None:
        return
    p, basis = trial
    if not basis:
        candidates = [p]
    elif len(basis)==1:
        v, = basis
        for a,c,total in zip(minors(v),minors(p),minors(plus(p,1,v))):
            b = total-a-c
            if a or b or c:
                candidates = [plus(p,t,v) for t in rational_roots(a,b,c)]
                break
        else:
            return
    else:
        # Linear relaxation: treat t_i*t_j as independent unknowns.
        # Use it only if the linear coordinates t_i are already forced.
        q = len(basis)
        if q*(q+3)//2 > 6:
            return
        c = minors(p)
        sq = list(map(minors, basis))
        cols = [plus(plus(minors(plus(p,1,v)),-1,m),-1,c)
                for v,m in zip(basis,sq)] + sq
        for i,j in combinations(range(q),2):
            cols.append(plus(plus(minors(plus(basis[i],1,basis[j])),-1,sq[i]),-1,sq[j]))
        lifted = affine([list(r)+[-x] for r,x in zip(zip(*cols),c)],len(cols))
        if lifted is None or any(any(v[:q]) for v in lifted[1]):
            return
        for t,v in zip(lifted[0],basis):
            p = plus(p,t,v)
        candidates = [p]
    for p in candidates:
        p = p + [Q(0)]*3
        if 0 < tr(p) <= 1 and not any(minors(p)) and all(
                dot(r[:9],p)==r[9] for r in data):
            yield p


def project(s, directions):
    # Project R onto the compressed measurement nullspace, keeping a lift.
    basis = []
    for v in directions:
        c = compressed(v,s)
        for q,w in basis:
            t = -hs(c,q)/hs(q,q)
            c,v = plus(c,t,q), plus(v,t,w)
        if any(c):
            basis.append((c,v))
    P = plus(ID,-1,s)
    lift = [Q(0)]*9
    for q,w in basis:
        t = hs(P,q)/hs(q,q)
        P,lift = plus(P,-t,q),plus(lift,t,w)
    return P,lift


def product(p,q):
    A,E,B,F = sym(p),skew(p),sym(q),skew(q)
    real = [x-y for a,b in zip(mul(A,B),mul(E,F)) for x,y in zip(a,b)]
    imag = [x+y for a,b in zip(mul(A,F),mul(E,B)) for x,y in zip(a,b)]
    return real+imag


def primitive(values):
    from math import gcd, lcm
    n = lcm(*(x.denominator for x in values))
    ints = [int(n*x) for x in values]
    divisor = gcd(*ints)
    return [x//divisor for x in ints]


def rational_text(v):
    if v < 0:
        return "(- "+rational_text(-v)+")"
    if v.denominator==1:
        return str(v.numerator)+".0"
    return "(/ %d.0 %d.0)" % (v.numerator,v.denominator)


def feasible(p):
    a,b = sym(p),p[6:]
    g = [[1-tr(p)]+b]+[[t]+r for t,r in zip(b,a)]
    return (all(sum(det([[g[i][j] for j in ids] for i in ids])
                    for ids in combinations(range(4),k)) >= 0 for k in (2,3,4))
            and tr(p)**2 >= hs(p,p)
            and det(a) >= dot(b,[dot(r,b) for r in a]))

def rank_one_test(data):
    """Classify via a rank-one point, or return None to use the full test."""
    if not any(r[-1] for r in data):
        return None
    for p in rank_one_points(data):
        s = scale(1/tr(p), p)
        R = plus(ID,-1,s)
        kernel = affine([r[:9]+[0] for r in data],9)[1]
        P,lift = project(s,kernel)
        power = tr(P)
        require(power == hs(P,P) and not any(product(s,P)), "projector identity")
        result = dict(status="unique",method="rank-one projection",
                      projection_trace=str(power),fidelity=rational_text(1-tr(p)),
                      coordinates=list(map(rational_text,p)))
        if power >= 1:
            # Express P as a combination of the ORIGINAL measurements.
            cols = [list(col)+[t] for col,t in zip(zip(*data),metric(P)+[Q(0)])]
            coeff = primitive(affine(cols,len(data),particular_only=True))
            result["weights"] = coeff
            if power > 1:
                result["reason"] = "rank-two certificate"
                return result
        if tr(p) == 1:
            continue  # The top G diagonal is also singular. Use the full solver.
        if power == 1:
            # All feasible H obey H P=0. If P is real, G also forces b=0.
            def extra(v):
                return product(v,P) + ([] if any(P[6:]) else v[6:])
            restrictions = [list(t)+[Q(0)] for t in zip(*(extra(v) for v in kernel))]
            basis = affine(restrictions,len(kernel))[1]
            kernel = [[dot(col,u) for col in zip(*kernel)] for u in basis]
            lift = next((v for v in kernel if hs(R,v)),None)
            if lift is None:
                result["reason"] = "zero transverse trace"
                return result
            if hs(R,lift)<0:
                lift = scale(-1,lift)
        varied = next((v for v in kernel if tr(v)),None)
        if varied is None:
            result["reason"] = "trace in restricted span"
            return result
        # A strict transverse direction plus a small trace-changing perturbation.
        if not tr(lift):
            step = Q(1)
            while True:
                trial = plus(lift,step,varied)
                zc = compressed(trial,s)
                if tr(zc)>0 and (power==1 or tr(zc)**2>hs(zc,zc)):
                    lift = trial
                    break
                step /= 2
        step = Q(1)
        while True:
            alt = plus(p,step,lift)
            if feasible(alt):
                require(tr(alt)!=tr(p) and all(dot(r[:9],alt)==r[-1] for r in data),
                        "invalid variation")
                return dict(result,status="variable",other=rational_text(1-tr(alt)),
                            other_coordinates=list(map(rational_text,alt)))
            step /= 2
    return None


def conditions(p):
    import z3 as z
    a,d,h,e,g,j,u,v,w = p
    q = [u,v,w]
    A = [[a,e,g],[e,d,j],[g,j,h]]
    x = a+d+h
    G = [[1-x]+q] + [[q[i]]+r for i,r in enumerate(A)]
    # G PSD via e2,e3,e4 (trace is one).
    cons = [sum(det([[G[i][k] for k in ids] for i in ids])
                for ids in combinations(range(4), length)) >= 0 for length in (2,3,4)]
    cons += [a*d+a*h+d*h-e*e-g*g-j*j-u*u-v*v-w*w >= 0,
             det(A)-sum(q[i]*A[i][k]*q[k] for i in range(3) for k in range(3)) >= 0]
    # Redundant small principal minors and diagonals help with singular data.
    cons += [x <= 1, a >= 0, d >= 0, h >= 0,
             a*d >= e*e+w*w, a*h >= g*g+v*v, d*h >= j*j+u*u,
             a*(1-x) >= u*u, d*(1-x) >= v*v, h*(1-x) >= w*w]
    return 1-x, [z.simplify(c, som=True) for c in cons]


def decide(rows, timeout_ms=0):
    data = list(map(row,rows))
    if any(not (0 <= r[-1] <= 1) for r in data):
        return {"status":"incompatible"}
    fast = rank_one_test(data)
    if fast is not None:
        return fast
    import z3 as z
    reduced = rref(data + [r for job in rows for r in forced_rows(job)],9)
    if reduced is None:
        return {"status":"incompatible"}
    piv, coeff = reduced
    free = [j for j in range(9) if j not in piv]
    p = [z.Real("q"+str(j)) for j in range(9)]
    for j, r in zip(piv, coeff):
        p[j] = z.RealVal(str(r[-1])) - sum(z.RealVal(str(r[k]))*p[k] for k in free)
    F, cons = conditions(p)
    F = z.simplify(F, som=True)

    def sample(extra):
        solver = z.SolverFor("QF_NRA")
        if timeout_ms:
            solver.set(timeout=timeout_ms)
        solver.add(*cons, *extra)
        verdict = solver.check()
        if verdict == z.unknown:
            raise RuntimeError("inconclusive: "+solver.reason_unknown())
        if verdict == z.unsat:
            return None
        m = solver.model()
        return m.eval(F, model_completion=True), [m.eval(t, model_completion=True).sexpr() for t in p]

    result = {"rank_after_preprocessing":len(piv)}
    first = sample([])
    if first is None:
        return dict(result, status="incompatible")
    f, witness = first
    result.update(fidelity=f.sexpr(), coordinates=witness)
    second = sample([F != f])
    if second is None:
        return dict(result, status="unique")
    return dict(result, status="variable", other=second[0].sexpr(), other_coordinates=second[1])


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as handle:
        jobs = json.load(handle)
    for job in jobs:
        r = decide(job["rows"], job.get("timeout_ms", 0))
        print(job["name"], json.dumps(r, sort_keys=True), flush=True)
        if "expect" in job:
            require(job["expect"] == r["status"], job["name"])
        if "forced" in job:
            require(r["status"] == "unique" and r["fidelity"] == rational_text(Q(job["forced"])),
                    "unexpected forced value")
