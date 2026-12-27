"""Conformal trial and weighted resonance certificate for PC-90962."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from flint import arb as R, acb as C, ctx, arb_mat
import numpy as np
from math import factorial, comb, ceil
from functools import lru_cache
import sys
ctx.prec=192
if not __debug__: raise RuntimeError("Keep assertions enabled")
D,N,M=34,140,44
S=10**10
J=C(0,1)
def q(x): return R(x)/1000
def lo(x): return int((S*x).lower().floor().unique_fmpz())
def hi(x): return -lo(-x)
def bval(n,k,u):
    return R(comb(n,k))*u**k*(1-u)**(n-k)
def trans(n):
    return arb_mat([[bval(n,k,R(j)/n) for k in range(n+1)] for j in range(n+1)]).inv()
def bern(n,d):
    return arb_mat([[R(comb(k,j))/comb(n,j) for j in range(d+1)] for k in range(n+1)])
def basis(w,j):
    x=[C(1)]
    for i in range(1,D+1):x.append(x[-1]*(J*w)/(4*i*(i+j)))
    return x
def exact(w,j):
    assert 0<w<=257
    terms=basis(w,j)
    for i in range(D+1,61):terms.append(terms[-1]*(J*w)/(4*i*(i+j)))
    v=sum(terms)
    e=R(0,2*(w/4)**61/factorial(61)**2)
    assert e.abs_upper()<R('1e-50')
    return v+C(e,e)
def disk(w):return exact(w,2)/(8*exact(w,0))
zz=lambda l:[R(0)]*l
F=5
T=trans(F)
for deg,bnd in ((3,6),(5,40)):
    M0=trans(deg)
    assert all(sum(abs(M0[i,j]) for j in range(deg+1))<bnd for i in range(deg+1))
assert R(2)*64**35/factorial(35)**2 < R("1e-15")
assert R(N).log()<R("5.5")
RAD=bern(90,D)
SQ=bern(100,2*D)
def build_trial(w,theta,amp,cr,kind):
    if kind==0:
        d=[R(i)*25/w/10000 for i in [-270,-929,4000,-4681,2395,-515]]+zz(D-5)
        c=[R(i)*25/w/10000 for i in [65,640,-3410,4860,-2885,730]]+zz(D-5)
    else:
        A=exact(w,1)/(2*exact(w,0))*C(0,theta/2).exp()
        x,y=basis(w,1),basis(w,2)
        d=[q(amp)/3*(A*(y[j]/exact(w,2)-(x[j-1]/exact(w,1) if j else 0))).imag for j in range(D+1)]
        c=[q(cr)*v for v in d]
    if kind==2:
        od,oc=build_trial(w,theta,0,0,0)[:2]
        d,c=([q(450)*u+q(550)*q(amp)*v for u,v in zip(x,y)] for x,y in [(d,od),(c,oc)])
    d,c=([R(float(v.mid())) for v in f] for f in [d,c])
    d[0]=-sum(d[1:]); c[0]=-sum(c[1:])
    def moments(f):
        df=[i*f[i] for i in range(1,D+1)]
        p=[sum(df[j]*df[i-j] for j in range(max(0,i-D+1),min(i+1,D))) for i in range(2*D-1)]+zz(2)
        coeff=(SQ*arb_mat([[v] for v in p])).entries()
        upper=[max([abs(z).upper() for z in coeff[i:]]) for i in range(len(coeff))]
        bound=sum(v*R(comb(100,i))/comb(N+100,N+i) for i,v in enumerate(upper))*(N+1)/(N+101)
        mm=[sum(v/(n+i+1) for i,v in enumerate(p)) for n in range(N+3)]
        return mm,bound,max(upper).sqrt()
    I,tail,dt=moments(d); cc,_,ct=moments(c)
    for f in d,c:
        assert max(abs(z).upper() for z in (RAD*arb_mat([[v] for v in f])).entries())<R('.09')
    return d,c,I,4*cc[1],tail,dt,ct


pairs=[(i,j) for i in range(3,M+1) for j in range(i,M+1)]
from flint import fmpz_mat
A=10**23
def integer(x):
    n=int((A*x).lower().floor().unique_fmpz())
    assert abs(x-R(n)/A)<R(2)/A
    return n

@lru_cache(None)
def kernels():
    y=range(D+1)
    def XX(n,i,j):return n*A//(2*(n+i)*(n+j)*(n+1+i+j))
    def ZY(n,i,j):return n*A//(2*(1+i)*(n+j)*(n+1+i+j))
    def G(m,n,i,j):
        h=m+n
        return A*m*n*(h-1)*(h+2*i)//(2*(m+i)*(n+i)*(h-1+j)*(h+i+j))
    def B(i,j):return A//(4*(1+i)*(1+j)*(2+i+j))
    def form(f):return [f(i,j) for i in y for j in y]
    def op(f):return fmpz_mat([form(lambda i,j:f(n,i,j)) for n in range(1,N+1)])
    X0=op(XX);Y0=op(ZY)
    B0=fmpz_mat([form(B)])
    G0=fmpz_mat([form(lambda i,j:G(m,n,i,j)) for m,n in pairs])
    L0=fmpz_mat([[n*A//(n+i)-A//(1+i) for i in range(2*D+1)] for n in range(1,N+1)]+[[-(A//(1+i)) for i in range(2*D+1)]])
    rows={}
    tau=lambda i:13 if i==3 else 10
    for L in range(6,2*M+1):
        ids=[(m,n) for m,n in pairs if m+n==L]
        if not ids:continue
        T0=fmpz_mat([[A//(4*(i+u)*(i+v)*(L+u+v)) for u in y for v in range(u+1)] for i in range(3,L-2)])
        weights=[]
        for m,n in ids:
            W=[0]*L
            for p in range(3,L-2):
                t=L-p
                i,j=max(m,p),max(n,t)
                w=A*p*t*tau(p)*tau(t)
                z=2*tau(m)*tau(n)
                W[i]+=w*i//(z*j)
                W[j]+=w*j//(z*i)
            weights.append(W[3:L-2])
        res=fmpz_mat(weights)*T0
        for h,pair in enumerate(ids):rows[pair]=[int(res[h,j])//A for j in range(res.ncols())]
    Q0=fmpz_mat([rows[key] for key in pairs])
    return X0,Y0,B0,G0,Q0,L0

def contract(coeff,a,b,mu,d,c,grad,theta):
    X0,Y0,B0,G0,Q0,L0=kernels()
    data=[[[integer(x) for x in row] for row in z] for z in coeff]
    def outer(i,j):
        return fmpz_mat([[x*y for x in z[i] for y in z[j]] for z in data]).transpose()
    sym=fmpz_mat([[(2 if i!=j else 1)*x*y for i,x in enumerate(z[1]) for j,y in enumerate(z[1][:i+1])] for z in data]).transpose()
    XX=X0*outer(0,0)
    ZY=Y0*outer(2,1)
    ZZ=B0*outer(2,2)
    G=G0*outer(0,1)
    Q=Q0*sym
    ds,cs=([integer(x) for x in row] for row in (d,c))
    def conv(x,y):
        m=[0]*(2*D+1)
        for i,r in enumerate(x):
            for j,s in enumerate(y):m[i+j]+=r*s
        return m
    WV=L0*fmpz_mat([conv(x[3],x[4]) for x in data]).transpose()
    CV=L0*fmpz_mat([conv(cs,x[4]) for x in data]).transpose()
    DV=L0*fmpz_mat([conv(ds,x[4]) for x in data]).transpose()
    h=[]
    for j in range(len(data)):
        w=a+(b-a)*(j//4)/F
        u=mu*(j%4)/3
        charge=u*(R(ZZ[0,j])/A**3+grad)
        h.append([2*(R(WV[i,j])/w+u*CV[i,j]+DV[i,j]-DV[N,j])/A**3
                   -(1-u)*XX[i,j]/A**3 + u*ZY[i,j]/A**3-charge for i in range(N)]+
                 [2*(R(WV[N,j])/w+u*CV[N,j])/A**3+theta.sin()/w-charge])
    def interp(V,err):
        P=T*arb_mat([sum(V[4*j:4*j+4],[]) for j in range(F+1)])
        n=len(V[0])
        R0=trans(3)*arb_mat([[P[k,i*n+j] for k in range(F+1) for j in range(n)] for i in range(4)])
        def cover(sign):
            rows=[[max(hi(sign*R0[i,k*n+j]+err) for k in range(F+1)) for j in range(n)] for i in range(4)]
            assert max(abs(y) for row in rows for y in row)<100*S
            return sign*np.array(rows,dtype=np.int64)
        return cover
    def values(A0):
        return [[R(A0[i,j])/A**3 for i in range(A0.nrows())] for j in range(A0.ncols())]
    H=interp(h,R('1e-7'))
    GG=interp(values(G),R('2e-7'))
    QQ=interp(values(Q),R('2e-7'))
    return H(-1),QQ(1),GG(-1),GG(1)

def calculate(a,b,theta,mu,d,c,grad,K,tau):
    assert tau==1300
    coeff=[]
    for j in range(F+1):
        w=a+(b-a)*j/F
        assert abs(exact(w,0))>1
        h=C(0,theta/2).exp()/exact(w,0)
        t=[x*h for x in basis(w,0)]
        for i in range(4):
            x=mu*i/3
            X=[z.real+w*(u/2+x*y) for z,u,y in zip(t,d,c)]
            Y=[z.real+w*(u+x*y) for z,u,y in zip(t,d,c)]
            Z=[z.real-w*(1-x)*y for z,y in zip(t,c)]
            coeff.append([X,Y,Z,[z.real for z in t],[z.imag for z in t]])
    assert max(sum(abs(x) for x in row).upper() for row in (d,c))<3000
    limits=T*arb_mat([sum([coeff[4*j+i][r] for r in range(3) for i in (0,3)],[]) for j in range(F+1)])
    tab=RAD*arb_mat([[limits[j,r*(D+1)+s] for r in range(6) for j in range(F+1)] for s in range(D+1)])
    kv=max(abs(x).upper() for x in tab.entries())
    K=R(hi(kv+q(1)))/S
    assert K < R("1.5"),(a,kv)
    assert max(sum(abs(x) for x in row).upper() for h in coeff for row in h)<3000
    return K,contract(coeff,a,b,mu,d,c,grad,theta)

def prices(I,mu,L,J,e,sig,mode):
    # Separate a short band of the g*S cost
    assert 7<=L<=J<=M
    x=mu/(1-mu)
    Jj=[I[j]-I[L] if j<L else R(0) for j in range(N+3)]
    if mode==0:
        qx=[(1+sig)*Jj[j]+(1+1/sig)*Jj[j+2] for j in range(L)]
    else:
        qx=Jj[:L]
        for h in range(L-1,6,-1):
            for j in range(5,h-1):
                qx[j]+=x*(h+1-j)*(1+1/sig)*qx[h]
            qx[h]*=1+sig
    gm,et=[R(0)]*3,[R(0)]*3
    for n in range(3,N+1):
        price=(1+e)*I[max(n+2,L)]
        if n>J:price+=I[n]/e
        gm.append(2*n*(I[n]+price))
        et.append(2*n*I[n]**2/e*sum((n+1-j)/I[j] for j in range(5,n-1)) if n<=J else R(0))
    # Cost of the convolution by Cauchy-Schwarz on the l-4 ordered inputs
    qc={(m,n):2*(1+e)*qx[m+n-1]*(m+n-5)*m*n for m,n in pairs if m+n-1<L}
    corr={(m,n):4*m*n*(m+n-1)*I[m+n-1] for m,n in pairs if m+n-1<=J}
    return gm,et,qc,corr

def subdivide(steps,left,right):
    rows=[]
    for k in range(4):
        p=[1]
        for x in [left]*(3-k)+[right]*k:
            p=[(p[i]*(steps-x) if i<len(p) else 0)+(p[i-1]*x if i else 0) for i in range(len(p)+1)]
        rows.append(p)
    return np.array(rows,dtype=np.int64)

def ceildiv(a,b):
    return -((-a)//b)

def budget(H,Q,G,big,hp,mu,low,extra,wt=None):
    h=H[:]
    if hp is not None:
        for j in range(3,N+2):
            h[j]+=hp[j]
    if wt is None:wt=[S]*(N+2)
    if min(wt[3:])<=0 or min(h[3:])<=0:return (0,0)
    b3,b4,bg=big
    gmin=S
    for l in range(5,N+1):
        charge=0
        for i in range(3,(l+1)//2+1):
            j=l+1-i
            if j>M:
                y=b3 if i==3 else b4
                z=bg
            else:
                y=Q[i,j];z=G[i,j]
            gap=(h[i]*wt[j]+h[j]*wt[i])//(2*S)-ceildiv(mu*y,S)-extra
            if gap<=0:return (0,l,i,j,gap,h[i],h[j],y,mu)
            charge+=ceildiv((1 if i==j else 2)*mu*(S-mu)*z*z,4*S*S*i*j*l*gap)
            gmin=min(gmin,gap)
        h[l]-=charge
        if h[l]<=0:return (0,l,0,0,h[l])
    half=min(h[N//2+1:])
    bigwt=min(wt[N//2+1:])
    dg=min((h[3]*bigwt+half*wt[3])//(2*S)-ceildiv(mu*b3,S),
           (min(h[4:])*bigwt+half*min(wt[4:]))//(2*S)-ceildiv(mu*b4,S))-extra
    if dg<=0:return (0,N+1,0,0,dg,half,h[N+1],h[3])
    # harmonic factor less than 5
    if 5*mu*(S-mu)*bg*bg>2*S*S*dg*(N+1)*(N+2)*low:
        return (0,N+2,0,0,dg,half,h[N+1],h[3])
    return (1,min(dg,gmin))

def trials(freq,PP,step=20,detail=False):
    left,right,D0,sign=freq
    k0,k1=q(left),q(right)
    a=k0**2;b=k1**2
    assert 5099<=left<right<=16000 and right*125<=126*left
    assert 3000*(2*(b-a)/a)**6*factorial(5)/5**6+40*6*R("1e-10") < R("1e-7")
    d0=q(D0)/a
    u0=R('4.08')*d0
    t=1+d0
    for v in (R('.91543'),(1-u0).sqrt()):
        X=q(2690)*d0
        assert v*(t-v)-v*X/3>t*t-1 and 2*v*(t-v)/3+X*X/2>t*t-1
    assert u0<R('.15')
    amp,cr,e,L,cut,sig,mode,kind,tau=PP
    e=q(e);sig=q(sig)
    mid=(a+b)/2
    theta=-disk(mid).arg()+sign*(q(18)+(b-a)/(2*a))
    d,c,I,grad,tail,dt,ct=build_trial(mid,theta,amp,cr,kind)
    K,(A,B,C0,C1)=calculate(a,b,theta,u0,d,c,grad,R(2),tau)
    gm,et,qc,corr=prices(I,u0,L,cut,e,sig,mode)
    kap=K*K
    big=(hi(kap*(R(1000)/(8*tau)+(1-R(1000)/tau)/(2*(M+4)))),
         hi(kap*(R(1)/8+(q(tau)-1)/(2*(M+4)))),hi(kap/2))
    # Infinite diagonal
    loss=(R('1.2')/k0+2*(dt+u0*ct)+u0*K*K)/(N+2)+kap/(2*(N+1)*(N+2))
    loss+=2*(2+e+1/e)*tail/(1-u0)
    low=hi(q(65)/a)
    extra=hi(q(1)/k0**3)
    assert 0<step<=56 and S*100*step**3<2**63
    have=[]
    for i in reversed(range(step)):
        mat=subdivide(step,i,i+1)
        bot=lambda P:((mat@P).min(axis=0)//step**3).tolist()
        top=lambda P:(-((mat@(-P)).min(axis=0)//step**3)).tolist()
        lo1=u0*i/step
        hi1=u0*(i+1)/step
        h=[0]+bot(A)
        for j in range(3,N+1):
            h[j]-=hi(gm[j]/(1-hi1)+et[j]*hi1/(1-hi1)**2)
        h[N+1]-=hi(loss)+low
        Q=dict(zip(pairs,top(B)))
        Gp,Gn=top(C1),bot(C0)
        G={p:max(p0,-p1) for p,p0,p1 in zip(pairs,Gp,Gn)}
        for pair,v in qc.items():Q[pair]+=hi(v/(1-hi1)**2)
        for j,p in enumerate(pairs):
            if p in corr:
                G[p]=max(Gp[j]-lo(corr[p]/(1-lo1)**2),hi(corr[p]/(1-hi1)**2)-Gn[j])
        mu=hi(hi1)
        assert 2*mu<S and min(Q.values())>=0
        r=budget(h,Q,G,big,None,mu,low,extra)
        if not r[0] and i:
            first=r
            for scale in [450,750,250,900,130]:
                origin=(1-lo1).sqrt()
                z=q(scale)
                # geo[n]=n/(4a+z*(n-4)+) - (h+h²/z)/mu
                center=1/(1+(1-hi1).sqrt())+d0/lo1
                center*=1+(t-(1-hi1).sqrt())/z
                f=[R(j)/(4*origin+max(0,j-4)*z)-center for j in range(N+2)]
                for la in (0,250,500,100,750,1200,1800):
                    v=q(la)/k0**3
                    hp=[lo(v*val) for val in f]
                    for y in (1000,0,2000):
                        wt=[S+lo(q(y)*val) for val in f]
                        r=budget(h,Q,G,big,hp,mu,low,extra,wt)
                        if r[0]:break
                    if r[0]:break
                if r[0]:break
            if not r[0]:r=first
        if not r[0]:
            return (False,freq,i,r,round(float(K),4),hi(loss),h[N+1],h[3],h[4])
        have.append(r[1])
    return (True,freq,min(have),round(float(K),4))

def default(k):
    if k<5500:return (1000,0,310,7,16,1000,1,0,1300)
    if k<6050:return (910,-350,300,7,14,1000,1,2,1300)
    return (860,-350,280,round(.54*k/1000)+5,round(.95*k/1000)+6,1000,1,1,1300)
WINDOW=[(5099,900),(5140,870),(5300,840),(5400,810),(5500,780),(5650,750),(5850,720),(5925,690),(6050,660),(6600,680),(9400,710),(10000,680),(12000,570),(16000,0)]
def cells():
    for (a,D0),(b,_) in zip(WINDOW,WINDOW[1:]):
        while a<b:
            h=min(a+(a//125 if a>=6050 else (10 if a<5500 else 12)),b)
            for s in [-1,1]: yield a,h,D0,s
            a=h
def one(f):
    a=f[0]
    step=24 if a>=6050 else 56
    return trials(f,default(a),step)
if __name__=='__main__':
    import multiprocessing as mp
    aa,bb=map(int,sys.argv[1:3]) if len(sys.argv)>1 else (0,16000)
    jobs=[v for v in cells() if aa<=v[0]<bb]
    assert len(list(cells()))==430 and jobs
    results=[]
    with mp.Pool(int(os.environ.get("PC_WORKERS","6"))) as pool:
        for r in pool.imap(one,jobs):
            results.append(r)
            print("PASS" if r[0] else "FAIL",*r[1],r[2],flush=True)
    for r in results:
        if not r[0]:print(r)
    print('done',len(results),'failed',sum(not r[0] for r in results),flush=True)
    assert all(r[0] for r in results)
    if len(results)==430:
        print("PASS 215 closed bands, both directions, 16016 mass boxes, all analytic tails")
        print("Smallest certified pair gap in 1e-10 units",min(r[2] for r in results))
