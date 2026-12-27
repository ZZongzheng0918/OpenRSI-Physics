"""Second implementation of (4) with exact gaps. The enclosure routines and
choice of successful parameters are shared with verify_contact4.py. Compute
new reserves without using its individual gaps or reserve values."""
import sys, os, multiprocessing as mp
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_contact4 as src
if not __debug__:raise RuntimeError("Assertions required")
S=10**10
def run_cell(cell):
    assert (src.M,src.N,src.S)==(44,140,S)
    original=src.budget
    seen=[]
    def check(H,Q,G,big,hp,mu,low,extra,wt=None):
        accepted=original(H,Q,G,big,hp,mu,low,extra,wt)
        if not accepted[0]:return accepted
        assert type(mu) is int and 0<2*mu<S and extra>0
        h={i:int(H[i])+(int(hp[i]) if hp else 0) for i in range(3,142)}
        w={i:int(wt[i]) if wt else S for i in h}
        assert min(w.values())>0 and min(h.values())>0 and min(big)>0
        floor=None
        b3,b4,bg=map(int,big)
        for l in range(5,141):
            charge=0
            for i in range(3,(l+1)//2+1):
                j=l+1-i
                assert i<=j<l and i+j-1==l
                if j<=44:
                    y,z=int(Q[i,j]),int(G[i,j])
                else:y,z=(b3 if i==3 else b4),bg
                assert min(y,z)>=0
                # Scaled by 2 S^2. Use one exact rational difference.
                delta=h[i]*w[j]+h[j]*w[i]-2*(mu*y+S*extra)
                assert delta>0
                floor=delta if floor is None else min(delta,floor)
                den=2*S*i*j*l*delta
                num=mu*(S-mu)*z*z*(1 if i==j else 2)
                units,rest=divmod(num,den)
                charge+=units+bool(rest)
            h[l]-=charge
            assert h[l]>0
        # For l>140 one input is at least 71. Entry 141 already
        # includes the subtraction of the common tail reserve.
        hlarge=min(h[j] for j in range(71,142))
        wlarge=min(w[j] for j in range(71,142))
        tail=min(h[i]*wlarge+hlarge*w[i]-2*(mu*(b3 if i==3 else b4)+S*extra)
                 for i in h)
        assert tail>0 and 5*mu*(S-mu)*bg**2 <= S*tail*141*142*low
        seen.append((mu,min(tail,floor)//(2*S)))
        return accepted
    src.budget=check
    try:result=src.one(cell)
    finally:src.budget=original
    count=56 if cell[0]<6050 else 24
    assert result[0] and len(seen)==count and len(set(m for m,_ in seen))==count
    assert min(g for m,g in seen)>=result[2]>0
    return count,min(g for m,g in seen)
if __name__=='__main__':
    cells=list(src.cells())
    assert len(cells)==430
    with mp.Pool(int(os.environ.get('PC_WORKERS','5'))) as pool:
        results=list(pool.imap(run_cell,cells))
    assert sum(n for n,g in results)==16016
    print('PASS second reserve recurrence, 430 directions and 16016 mass boxes, outputs 5 through 140 and infinite tails')
    print('Smallest floor of exact pair margin times 10^10:',min(g for _,g in results))
