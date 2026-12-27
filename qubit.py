"""Exact qubit data test, Theorem 4. Requires z3-solver. Run python qubit.py examples.json."""
from fractions import Fraction as Q
from itertools import combinations
import json
import sys
import z3 as z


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


def reduce_rows(rows):
    a = list(map(row, rows))
    for data in rows:
        a.extend(forced_rows(data))
    pivots = []
    for j in range(9):
        k = len(pivots)
        i = next((i for i in range(k, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        a[k] = [v/a[k][j] for v in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j]:
                a[i] = [p-a[i][j]*q for p,q in zip(a[i], a[k])]
        pivots.append(j)
    if any(r[-1] for r in a[len(pivots):]):
        return None
    return pivots, a[:len(pivots)]


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*v*det([r[:j]+r[j+1:] for r in a[1:]]) for j,v in enumerate(a[0]))


def conditions(p):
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
    if any(not (0 <= Q(r["loss"]) <= 1) for r in rows):
        return {"status":"incompatible"}
    reduced = reduce_rows(rows)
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
            require(r["status"] == "unique" and r["fidelity"] == z.RealVal(job["forced"]).sexpr(),
                    "unexpected forced value")
