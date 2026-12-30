"""Certified Hessian trace at the two remaining optimal uniform representatives."""
from flint import acb, arb, ctx
import flint
if not __debug__:
    raise RuntimeError("Assertions are necessary")
ctx.prec=180
print('python-flint',flint.__version__,'precision',ctx.prec)
I=acb(0,1)
for L in (8,12):
    V=L*L
    one=acb(1)
    root=(I*arb.pi()/L).exp() if L==8 else one
    w=(2*I*arb.pi()/L).exp()
    def hop(x,d):
        return root*(I**(x%4) if d else one)
    def step(x,d):
        return (x+L)%V if d else x//L*L+(x+1)%L
    def apply(X):
        y=[acb(0) for _ in X]
        for x in range(V):
            for d in range(2):
                j=step(x,d)
                a=hop(x,d)
                y[x]+=a*X[j]
                y[j]+=a.conjugate()*X[x]
        return y
    ds=[12] if L==8 else [10,13,16]
    neg=[-(4+arb(d).sqrt()).sqrt() for d in ds]
    other=[(4-arb(d).sqrt()).sqrt() for d in ds if d!=16]
    vals=neg+other+[-a for a in neg+other]+([arb(0)] if L==12 else [])
    M=len(vals)
    assert all(abs(a+arb(11)/4)<arb(1)/4 for a in neg)
    assert all(abs(a+arb(11)/4)>arb(7)/4 for a in vals[len(neg):])
    mult=[16] if L==8 else [16,16,4]
    dia=-sum(a*n for a,n in zip(neg,mult))/(2*V)
    P={}
    G={}
    for u in [0,1,L]:
        X=[acb(x==u) for x in range(V)]
        powers=[X]
        for k in range(M-1):
            powers.append(apply(powers[-1]))
        for j,a in enumerate(vals):
            t=[arb(1)]
            for k,b in enumerate(vals):
                if j==k:continue
                t=[(p-b*q)/(a-b) for p,q in zip([arb(0)]+t,t+[arb(0)])]
            P[j,u]=[sum(f*g for f,g in zip(t,e)) for e in zip(*powers)]
        for j,a in enumerate(neg):
            G[j,u]=[sum(P[k,u][x]/(vals[k]-a) for k in range(len(neg),M)) for x in range(V)]
    def velocity(x,d):
        y=step(x,d)
        v=I*hop(x,d)
        return ((x,y,v),(y,x,v.conjugate()))
    # Tr(P V_0 G V_x) = P[l,i] V_0[i,j] G[j,k] V_x[k,l]
    tr=[]
    for x in range(V):
        val=2*dia if x==0 else arb(0)
        for d in range(2):
            for a in range(len(neg)):
                for i,j,v in velocity(0,d):
                    for k,l,u in velocity(x,d):
                        val-=2*(P[a,i][l]*v*G[a,j][k].conjugate()*u).real
        tr.append(val)
    cos=[(w**i).real for i in range(L)]
    out=[]
    for p in range(L):
        for q in range(L):
            val=sum(c*cos[(p*(x%L)+q*(x//L))%L] for x,c in enumerate(tr))
            if p==q==0:
                val/=2
                assert val>arb(21 if L==8 else 2)/1000
                print('L',L,'constant sector',val)
            else:
                assert val>arb(43 if L==8 else 37)/1000
                out.append(val)
    print('L',L,'nonconstant sectors',len(out),'minimum',min(out,key=float))
print('PASS both Hessians')
