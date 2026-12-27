"""Case C. Generate proposals with SciPy, replay all proof steps with integers."""
import argparse
import hashlib
import json
import runpy
import time
import zlib
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve()
mesh = runpy.run_path(str(HERE.with_name("mesh.py")))
SIZES, triangles = mesh["SIZES"], mesh["triangles"]
P = 1 << 49


def loads(n):
    # Integer numerators over 2n, via independent boundary trapezoids.
    b = [0]*(n+1)**2
    c = b.copy()
    for j in range(n+1):
        h = (2*j>n)-(2*j<n)
        for i,sign in ((0,-1),(n,1)):
            k = j*(n+1)+i
            b[k] = sign*(1 if j in (0,n) else 2)
            c[k] = h*b[k]
    return b,c


def search(n,np,coo_matrix,splu):
    # Endpoint descent in the negative output. The six updates are heuristic.
    a,x,y,o,_ = np.array(list(triangles(n))).T
    i = np.concatenate([a,a,x,y])
    j = np.concatenate([x,y,a,a])
    rhs = np.asarray(loads(n)).T/(2*n)
    m = len(rhs)
    # Start by grading according to the sensor sign alone.
    T = np.where(np.arange(2*n*n)<n*n,-1,1)
    visited = set()
    best = None
    objectives = []
    for it in range(7):
        key = (T<0).tobytes()
        if key in visited:
            break
        visited.add(key)
        t = np.where(T==1,1.,4./3.)
        v = -np.tile(t/2,4)
        K = coo_matrix((np.r_[v,-v],(np.r_[i,i],np.r_[j,i])),
                       shape=(m,m)).tocsc()
        W = np.vstack([np.zeros((1,2)),splu(K[1:,1:]).solve(rhs[1:])])
        q = float(rhs[:,1]@W[:,0])
        objectives.append(2*q-q*q)
        if best is None or objectives[-1]>best[0]:
            best = (objectives[-1],T,W)
        x1,x2 = (W[x]-W[a]).T
        y1,y2 = (W[y]-W[a]).T
        T = np.where(x1*x2+y1*y2>=0,1,-1)
    _,T,W = best
    return (T.tolist(),[round(float(x)*P) for x in W[:,0]],
            [round(float(y)*P) for y in W[:,1]]),objectives


def certify(n,T,x,y):
    # No binary floating point in this function. K has units 1/6.
    b,c = loads(n)
    assert len(T)==2*n*n and n%2==0
    assert len(x)==len(y)==len(b) and x[0]==y[0]==0
    assert all(type(a)==int for w in (T,x,y) for a in w)
    dx = [3*P*j for j in b]
    dy = [3*P*j for j in c]      # units 1/(6 n P)
    den = 6*n*P
    check_b = [0]*len(x)
    check_c = check_b.copy()
    raw = active = changed = 0
    for k,(a,u,v,o,_) in enumerate(triangles(n)):
        sign = T[k]
        assert sign in (-1,1)
        g = -1 if k<n*n else 1
        changed += sign!=g
        check_b[u] += o
        check_b[a] -= o
        check_c[u] += g*o
        check_c[a] -= g*o
        t3 = 3 if sign==1 else 4
        X1,X2 = n*(x[u]-x[a]), n*(x[v]-x[a])
        Y1,Y2 = n*(y[u]-y[a]), n*(y[v]-y[a])
        for r,A,B in ((dx,X1,X2),(dy,Y1,Y2)):
            r[a] += t3*(A+B)
            r[u] -= t3*A
            r[v] -= t3*B
        # The common orientation o cancels in every dot product.
        f = (9*(X1*X1+X2*X2) - 168*sign*(X1*Y1+X2*Y2)
             + 16*(Y1*Y1+Y2*Y2))
        raw += t3*max(0,f)
        active += f>0
    assert check_b==b and check_c==c and sum(dx)==sum(dy)==0
    ex,ey = [Q(2*mesh["ceilroot"](n)*sum(map(abs,r[1:])),den)
             for r in (dx,dy)]
    # q = c'x, corrected with a trial adjoint for b-Kx.
    q = Q(sum(a*j for a,j in zip(x,c)),2*n*P)
    q += Q(sum(a*j for a,j in zip(y,dx)),den*P)
    lam = Q(3,4)
    gap0 = Q(raw,16*36*3*2*n*n*P*P)
    inflation = Q(4,3)/(48*lam)*(
        lam**2*ex*(2+ex)+14*lam*(ex+ey+ex*ey)+ey*(2+ey))
    lo,hi = q-ex*ey,q+ex*ey+gap0+inflation
    assert 0<lo<=hi<1
    L,U = lo*(2-lo),hi*(2-hi)
    return dict(n=n,lower=str(L),upper=str(U),relative=str((U-L)/L),
                upper_reference=str((q+ex*ey)*(2-q-ex*ey)),
                positive=active,changed=changed,high=T.count(-1),
                ex=str(ex),ey=str(ey),raw=str(gap0),inflation=str(inflation))


def paper_checks(n,T,row):
    L,U = Q(row['lower']),Q(row['upper'])
    lower = [1162586322,1202440594,1212918595,1215402212,1216416023,1216599265]
    upper = [1180705113,1215052422,1224072115,1226866577,1226323302,1226537529]
    percent = [15585,10489,9196,9433,8145,8169]
    j = SIZES.index(n)
    assert Q(lower[j],10**10)<=L and U<=Q(upper[j],10**10)
    assert (U-L)/L<=Q(percent[j],10**6)
    if n==256:
        counts = [0]*8
        for k,s in enumerate(T):
            if s!=(-1 if k<n*n else 1):
                assert 120 <= k//(2*n) < 128 and s==1
                counts[(k%(2*n))//64] += 1
        assert counts==[377,290,130,36,34,125,286,383]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--generate",action="store_true")
    p.add_argument("--output",type=Path,default=HERE.parents[1]/"records")
    args = p.parse_args()
    dest = args.output
    if args.generate:
        import numpy as np
        from scipy.sparse import coo_matrix
        from scipy.sparse.linalg import splu
        dest.mkdir(exist_ok=False,parents=True)
    data = []
    measures = []
    for n in SIZES:
        f = dest/f"C{n}.zlib"
        if args.generate:
            tic = time.perf_counter()
            arrays,obj = search(n,np,coo_matrix,splu)
            construction = time.perf_counter()-tic
            f.write_bytes(zlib.compress(json.dumps(arrays,separators=(",",":")).encode(),9))
        T,x,y = json.loads(zlib.decompress(f.read_bytes()))
        tic = time.perf_counter()
        row = certify(n,T,x,y)
        verify = time.perf_counter()-tic
        if not args.generate and dest==HERE.parents[1]/"records":
            paper_checks(n,T,row)
        row["sha256"] = hashlib.sha256(f.read_bytes()).hexdigest()
        data.append(row)
        if args.generate:
            measures.append(dict(n=n,search_seconds=construction,check_seconds=verify,
                                 explored_objectives=obj))
        print(n, "changed",row["changed"],"positive",row["positive"],
              "L",float(Q(row["lower"])),"U",float(Q(row["upper"])),
              "gap percent",float(100*Q(row["relative"])),flush=True)
    if args.generate:
        for path,records in (("C-results.json",data),("C-costs.json",measures)):
            (dest/path).write_text(json.dumps(records,indent=2)+"\n",encoding="ascii")
    else:
        assert data==json.loads((dest/"C-results.json").read_text(encoding="ascii"))
        print("6 case C rational certificates matched.")


if __name__=="__main__":
    main()
