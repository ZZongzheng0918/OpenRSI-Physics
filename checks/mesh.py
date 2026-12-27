"""Reproducible mixed finite-element certificates for PC-5523.
The optional floating solver proposes integer nodal arrays only.
The independent replay path needs Python 3.8+ and no external packages.
"""
import argparse, hashlib, json, math, pathlib, time, zlib, sys, platform
from fractions import Fraction as Q

ROOT = pathlib.Path(__file__).resolve().parents[1]
RECORDS = ROOT/"records"
P = 1 << 44
SIZES = [8,16,32,64,128,256]
BASE = Q(15,64)


def ceilroot(x):
    s=math.isqrt(x)
    return s+int(s*s<x)


def up(x):
    assert x>=0
    return Q(ceilroot((x.numerator*P*P+x.denominator-1)//x.denominator),P)


def triangles(n):
    # (vertex, x-neighbour, y-neighbour, orientation, stripe sign)
    # G_e z = orientation*n*(z_x-z_0, z_y-z_0)
    for j in range(n):
        for i in range(n):
            a=j*(n+1)+i
            h=1 if 2*i<n else -1
            yield a,a+1,a+n+1,1,h
            yield a+n+2,a+n+1,a+1,-1,h


def propose(n):
    # Assemble K_* and c from local gradients. Pin vertex zero.
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    dof=(n+1)**2
    a,x,y,orient,h=np.array(list(triangles(n))).T
    t=np.where(h==1,1.,4./3.)
    i=np.concatenate([a,a,x,y])
    j=np.concatenate([x,y,a,a])
    v=-np.tile(t/2,4)
    # Sum incident edge weights for diagonal terms.
    K=coo_matrix((np.r_[v,-v],(np.r_[i,i],np.r_[j,i])),shape=(dof,dof)).tocsc()
    c=np.zeros(dof)
    np.add.at(c,x,orient*h/(2*n))
    np.add.at(c,y,orient*(5/8)/(2*n))
    np.add.at(c,a,-orient*(h+5/8)/(2*n))
    sol=spsolve(K[1:,1:],c[1:])
    return [0]+[round(float(v)*P) for v in sol]


def certify(n,family,sol):
    # This function never imports a numerical package or uses floating point.
    assert n%2==0 and P%(4*n)==0
    assert family in ("A","B")
    assert len(sol)==(n+1)**2 and sol[0]==0 and all(type(x)==int for x in sol)
    residual=[0]*len(sol)
    flux_check=[0]*len(sol)
    load=[0]*len(sol)
    xstar=[(4*min(i,n//2)+3*max(0,i-n//2))*(P//(4*n))
           for j in range(n+1) for i in range(n+1)]
    sq=active=0
    for a,b,c,s,h in triangles(n):
        t3=3 if h==1 else 4
        # All gradients below are in units 1/P.
        X=s*n*(xstar[b]-xstar[a])
        assert t3*X==3*P and xstar[c]==xstar[a]
        flux_check[b]+=s
        flux_check[a]-=s
        u=s*n*(sol[b]-sol[a])
        v=s*n*(sol[c]-sol[a])
        # C in units 1/(24P).  A: C_y=t/4.  B: C_y=5/8.
        cx=24*P*h
        cy=(2*t3 if family=="A" else 15)*P
        load[b]+=s*cx
        load[c]+=s*cy
        load[a]-=s*(cx+cy)
        xerr=s*(cx-8*t3*u)
        yerr=s*(cy-8*t3*v)
        residual[b]+=xerr
        residual[c]+=yerr
        residual[a]-=xerr+yerr
        # Distance of hY-(5/4)X to a ball of radius (3/4)|X|.
        # Ceil the radial length in units 1/(4P), then clip inward.
        L=ceilroot((4*h*u-5*X)**2+(4*h*v)**2)
        diff=max(0,L-3*X)
        sq+=diff*diff
        active+=int(diff>0)
    # Check all nodal loads against the separate boundary definition.
    for j in range(n+1):
        for i in range(n+1):
            a=j*(n+1)+i
            q=1 if j in (0,n) else 2
            assert flux_check[a]==q*(int(i==n)-int(i==0))
            horiz=24*P*q*(2*int(i==n//2)-int(i in (0,n)))
            def side(k):
                return 0 if k<0 or k>=n else (15 if family=="B" else (6 if k<n//2 else 8))
            vert=P*(side(i-1)+side(i))*(int(j==n)-int(j==0))
            assert load[a]==horiz+vert
    assert Q(sum(x*c for x,c in zip(xstar,load)),48*n*P*P)==Q(1,8)
    # The pinned residual coordinate multiplies a zero displacement.
    R2=Q(sq,2*n*n*(4*P)**2)
    E2=4*n*Q(sum(map(abs,residual[1:])),48*n*P)**2
    U=BASE+Q(7,8)*(up(R2)+up(E2))**2
    if family=="A":
        assert U==BASE and active==0
    assert U<1
    return dict(case=family,n=n,free=len(sol)-1,elements=2*n*n,
                lifted_order=len(sol)+4*n*n,clipped=active,
                R2=str(R2),E2=str(E2),upper=str(U),
                gap=str(U-BASE),relative=str(U/BASE-1))


def sample_a(n):
    return [(4*min(i,n//2)-3*max(0,i-n//2)+j)*(P//(4*n))
            for j in range(n+1) for i in range(n+1)]


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser=argparse.ArgumentParser()
    parser.add_argument("--generate",action="store_true",help="Build records in an empty directory")
    parser.add_argument("--output",type=pathlib.Path,default=RECORDS)
    args=parser.parse_args()
    folder=args.output
    if args.generate:
        import numpy,scipy
        if folder.exists() and any(folder.iterdir()):
            raise SystemExit("Choose an empty --output folder for generation")
        folder.mkdir(parents=True,exist_ok=True)
        info=dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,
                  platform=platform.system(),machine=platform.machine(),processor=platform.processor())
        (folder/"environment.json").write_text(json.dumps(info,indent=2)+"\n",encoding="ascii")
    results=[]
    for n in SIZES:
        for family in ("A","B"):
            start=time.perf_counter()
            filename=folder/("B%d.zlib"%n)
            if family=="A":
                sol=sample_a(n)
            elif args.generate:
                sol=propose(n)
            else:
                sol=list(map(int,zlib.decompress(filename.read_bytes()).split()))
            mid=time.perf_counter()
            row=certify(n,family,sol)
            end=time.perf_counter()
            if args.generate and family=="B":
                filename.write_bytes(zlib.compress(" ".join(map(str,sol)).encode("ascii"),9))
            if family=="B":
                row["proposal_sha256"]=hashlib.sha256(filename.read_bytes()).hexdigest()
            results.append(row)
            print("%s %3d  U=%.10f  relgap=%.8f%%  proposal=%.5f  exact=%.5f"%(family,n,
                 float(Q(row["upper"])),100*float(Q(row["relative"])),mid-start,end-mid),flush=True)
            if args.generate:
                with (folder/"timings.csv").open("a",encoding="ascii",newline="") as f:
                    if n==SIZES[0] and family=="A":
                        f.write("family,n,proposal_seconds,certificate_seconds\n")
                    f.write("%s,%d,%.8f,%.8f\n"%(family,n,mid-start,end-mid))
    expected=folder/"certificates.json"
    if args.generate:
        expected.write_text(json.dumps(results,indent=2)+"\n",encoding="ascii")
    else:
        assert results==json.loads(expected.read_text(encoding="ascii"))
        print("12 rational certificates matched. Proposal times above are replay/load times.")


if __name__=="__main__":
    main()
