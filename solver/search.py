"""PC-90033 cut solver. Verified certificates always replay with certify.py.

Default is a bounded search. Pass --complete for the unbounded fair schedule.
A search limit never substitutes for an exclusion or an existence test.
"""
from pathlib import Path
import sys,json,argparse,itertools
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from rigor import ctx, B, rat, ball, Unknown, classify, ray, norm, multiplier, integrate
from certify import at,verify

def unr(i):
    # Two-adic pairing gives a surjection N -> N^2.
    x=i+1
    n=(x & -x).bit_length()-1
    return n,((x>>n)-1)//2

def signed(n):
    return -((n+1)//2) if n%2 else n//2

def vectors(i):
    # A second independent route to UPPER, without the shooting heuristic.
    # All finite dyadic step controls with at least three knots occur.
    n,i=unr(i)
    depth,i=unr(i)
    den=1<<depth
    values=[]
    for _ in range(n+3):
        x,i=unr(i)
        y,i=unr(i)
        values.append([str(F(signed(x),den)),str(F(signed(y),den))])
    return values

def horizon(n):
    # All strictly positive dyadic numbers occur.
    d,j=unr(n)
    return F(j+1,1<<d)

def schedule():
    # For every horizon and certificate index, unbounded precision recurs.
    # A short initial list of geometric or numerical hints does not replace
    # exhaustive enumeration. This dyadic is close to a closed circle at 8*pi.
    yield F(7074237752028440,2**48),-1,12
    for total in itertools.count():
        for i in range(total+1):
            for j in range(total-i+1):
                yield horizon(i),j,total-i-j

def record(d,eps,method,**kw):
    return dict(schema='PC-90033/v1',inputs=d,tolerance=str(eps),method=method,**kw)

def half_circle(d,eps):
    bits=max(100,eps.denominator.bit_length()+40)
    while True:
        ctx.prec=bits
        t=B.pi()*B(3).sqrt()
        den=2**(bits-20)
        a=int((t*den).lower().floor().fmpz())
        b=int((t*den).upper().ceil().fmpz())
        if F(b-a+2,den)<eps:
            return record(d,eps,'semicircle',bits=bits,lower={'time':str(F(a-1,den))},
                          upper={'time':str(F(b+1,den))})
        bits*=2

def solve(d,eps,starts=(5.46,),trials=0,verbose=False):
    """Return a certificate or a clearly labelled incomplete progress report."""
    eps=rat(eps)
    if eps<=0: raise ValueError('positive tolerance required')
    ctx.prec=192
    kind=classify(d)
    if kind=='infinite': return record(d,eps,'equilibrium')
    if kind=='semicircle': return half_circle(d,eps)
    lo=hi=None
    def say(*args):
        if verbose: print(*args,file=sys.stderr,flush=True)
    def attempt(item,budget=None):
        nonlocal lo,hi
        t=rat(item['time'])
        if (lo and t<=rat(lo['time'])) or (hi and t>=rat(hi['time'])): return
        try: side,details=at(d,item,budget)
        except (Unknown,ZeroDivisionError) as ex:
            say('inconclusive',item['test'],str(t),str(ex))
            return
        if side=='lower': lo=item
        if side=='upper': hi=item
        say('certified',side,item['test'],str(t))
    def done():
        if lo and hi and rat(hi['time'])-rat(lo['time'])<eps:
            return record(d,eps,'pair',lower=lo,upper=hi)
    # Cheap bounds and analytic special families.
    x=ray(d,B(1))
    b=norm(multiplier(x))
    if b>0:
        for key,top in [('short',2/b),('sphere',B.pi().min(2*B.pi()/b))]:
            den=1<<54
            t=F(int((top*den).lower().floor().fmpz())-1,den)
            if t>0: attempt(dict(test=key,time=str(t)))
    if rat(d['r'])==25 and d['c0'] not in ('1/sqrt3','-1/sqrt3') and not str(d['theta0']).startswith('pi*'):
        attempt(dict(test='six',time='628318530717959/100000000000000'))
    if done(): return done()
    # A finite optional proposal stage. These values are never taken on trust.
    if starts:
        try:
            from fast import proposal
        except ImportError: starts=()
    for start in starts:
        deg=max(44,28+eps.denominator.bit_length()//2)
        bits=max(192,2*eps.denominator.bit_length()+100)
        ctx.prec=bits
        try:
            items=proposal(d,eps,start,deg)
        except (ArithmeticError,ValueError,RuntimeError,Unknown) as exc:
            say('proposal failed',str(exc))
            continue
        for item in items:
            attempt(dict(item,degree=deg,bits=bits),600)
        if done(): return done()
    # First generous but analytic upper bound, even far from a numerical seed.
    if not hi:
        try:
            ctx.prec=192
            p=integrate(ray(d,B(1)),40,maxsteps=200)[0]
            gap=1-norm(p)
            if gap>0:
                N=max(4096,int((16*B.pi()/gap).upper().ceil().fmpz())+1)
                attempt(dict(test="steer",prefix="1",N=N,time=str(104*N)),200)
        except (Unknown,ArithmeticError):
            pass
    if done(): return done()
    # Fair fallback. One round always has a finite work cap. No fixed
    # cap is placed on precision, local radii, ODE steps or cover size.
    for i,(t,j,k) in enumerate(schedule()):
        if trials is not None and i>=trials: break
        if (lo and t<=rat(lo['time'])) or (hi and t>=rat(hi['time'])): continue
        cfg=dict(time=str(t),degree=20+3*k,bits=96+16*k)
        steps=128+2**k
        # j doubles as polygon index and local radius exponent. Both
        # enumeration families are individually exhaustive.
        attempt(dict(cfg,test='sphere'),steps)
        if j>=0:
            choice,code=unr(j)
            v=vectors(code)
            m=choice+3
            if len(v)%m: m=len(v)
        else:
            v=[[1,0],[1,0],[0,1],[0,1],[0,-1],[0,-1],[-1,0],[-1,0]]
            m=8
        attempt(dict(cfg,test='polygon',velocities=v,m=m),steps)
        if done(): return done()
        if j<0: continue
        attempt(dict(cfg,test='cover',local_bits=1+j,nodes=1<<k),steps)
        if done(): return done()
    return record(d,eps,'unresolved',lower=lo,upper=hi)

def main():
    par=argparse.ArgumentParser(description=__doc__)
    for key in ['r','alpha','theta0','c0']:
        par.add_argument('--'+key,default='0')
    par.add_argument('--tol',default='1e-6')
    par.add_argument('--start',type=float,action='append',help='numerical time seeds, may be repeated')
    par.add_argument('--no-scout',action='store_true')
    cap=par.add_mutually_exclusive_group()
    cap.add_argument('--trials',type=int,default=0,help='additional exhaustive trials after fast tests')
    cap.add_argument('--complete',action='store_true',help='uncapped dovetailing, may be impractical')
    par.add_argument('--out',type=Path)
    par.add_argument('--verbose',action='store_true')
    args=par.parse_args()
    d={s:getattr(args,s) for s in ['r','alpha','theta0','c0']}
    answer=solve(d,args.tol,() if args.no_scout else (args.start or [5.46]),
                 None if args.complete else args.trials,args.verbose)
    raw=json.dumps(answer,indent=2)+'\n'
    if answer['method']=='unresolved':
        print('UNRESOLVED within budget',file=sys.stderr)
        print(raw)
        return 2
    verdict=verify(answer)
    if args.out: args.out.write_bytes(raw.encode())
    else: print(raw)
    print('VERIFIED',json.dumps(verdict))
    return 0

if __name__=='__main__': sys.exit(main())
