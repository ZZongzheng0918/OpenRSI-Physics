"""Continuum certificate for mixed2.md with python-flint 0.9.0."""
from flint import arb as Q, acb, arb_mat, ctx
from math import comb, factorial
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Use without optimization")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_conformal import bessel, J
ctx.prec = 144

D, M, N = 14, 50, 192
I = 10**9  # scale for all stored endpoints
MAX = 162  # 10^3 mu
CUT=16
MASS=(0,30,60,90,110,125,135,140,144,147,150,152,154,156,158,160,162)
ERR = Q(1)/10**6
TINY = I//10**6
RESERVE = 15*I//10000

F = 4
T = [Q(j)/F for j in range(F+1)]
INTERP = arb_mat([[comb(F,i)*x**i*(1-x)**(F-i) for i in range(F+1)]
                   for x in T]).inv()
RAD = arb_mat([[Q(comb(k,i))/comb(32,i) for i in range(D+1)] for k in range(33)])
assert max(sum(abs(INTERP[i,j]) for j in range(F+1)) for i in range(F+1)) < 20
assert 1000*(Q(1)/56)**(F+1)*factorial(F)/F**(F+1)+20*Q(1)/10**8 < ERR
assert 2*(Q(22)/4)**(D+1)/factorial(D+1)**2 < Q(1)/10**10
assert Q(N).log() < Q(55)/10


def ceil(a,b):
    return -((-a)//b)


def low(x):
    return int((x*I).lower().floor().unique_fmpz())


def high(x):
    return -low(-x)


def response(w):
    return bessel(2,J*w)/(8*bessel(0,J*w))



MIX=Q(MAX)/1000
def features(w,theta,d,c):
    s,co=(theta/2).sin_cos()
    h=bessel(0,J*w)
    assert abs(h)>1
    z=acb(co,s)/h
    f=[z*(J*w/4)**i/factorial(i)**2 for i in range(D+1)]
    W,V=[y.real for y in f],[y.imag for y in f]
    X=[u+w*d[i]/2 for i,u in enumerate(W)]
    Y=[u+w*d[i] for i,u in enumerate(W)]
    E=[w*x for x in c]
    Z=[x-y for x,y in zip(W,E)]
    def bump(A):
        return [x+MIX*y for x,y in zip(A,E)]
    def prod(a,b):
        return [x*y for x in a for y in b]
    def pair(a,b):
        u,v=bump(a),bump(b)
        return [prod(a,b),[(x+y)/2 for x,y in zip(prod(u,b),prod(a,v))],prod(u,v)]
    return [[X,bump(X),Y,bump(Y),Z,bump(Z)],
            pair(X,X),pair(Z,Y),pair(Z,Z),pair(Y,Y),pair(X,Y),
            [[x/w for x in prod(W,V)]],[V]]


def kernel(i,j,l):
    return [Q(1)/(4*(i+a)*(j+b)*(l+a+b)) for a in range(D+1) for b in range(D+1)]


modes=[1]+list(range(3,N+1))
A_MAT=arb_mat([[2*n*x for x in kernel(n,n,n+1)] for n in modes])
C_MAT=arb_mat([[n*x for x in kernel(1,n,n+1)] for n in modes])
B_MAT=arb_mat([kernel(1,1,2)])
L_MAT=arb_mat([[2*((Q(n)/(n+i+j) if n>1 else 1)-Q(1)/(i+j+1))
                for i in range(D+1) for j in range(D+1)] for n in modes])
PAIRS=[(m,n) for m in range(3,M+1) for n in range(m,M+1)]
G_MAT=arb_mat([[2*m*n*(m+n-1)*(x+y)
                for x,y in zip(kernel(m,m+n-1,m+n),kernel(n,m+n-1,m+n))]
               for m,n in PAIRS])


def q_matrix(ratio):
    rows=[]
    for m,n in PAIRS:
        l=m+n
        coeff={}
        for p in range(3,l-2):
            q=l-p
            i,j=max(m,p),max(n,q)
            w=Q(p*q)/2*ratio**((p==3)+(q==3)-(m==3)-(n==3))
            coeff[i]=coeff.get(i,0)+w*i/j
            coeff[j]=coeff.get(j,0)+w*j/i
        rows.append([sum(t/(4*(i+a)*(i+b)*(l+a+b)) for i,t in coeff.items())
                     for a in range(D+1) for b in range(D+1)])
    return arb_mat(rows)



def trial(v,c0,e,cap,weight):
    d=[Q(x)/1000 for x in v+[0]*(D+1-len(v))]
    c=[Q(x)/1000 for x in c0+[0]*(D+1-len(c0))]
    assert sum(v)==sum(c0)==0
    assert sum(abs(x) for x in d)<Q(1)/4 and sum(abs(x) for x in c)<Q(1)/4
    assert abs(sum(j*d[j] for j in range(4)))<=Q(1)/100
    assert 2*abs(d[2])+6*abs(d[3]) < Q(12)/100
    assert max(abs(x).upper() for x in [c[1],c[1]+c[2],c[1]+2*c[2]+3*c[3]])<Q(61)/1000
    assert weight**2+Q(3)/2**(M+4)<Q(cap)/1000 and weight>Q(7)/10
    def moment(n):
        return sum(d[i]*d[j]*i*j/(n+i+j-1) for i in range(1,4) for j in range(1,4))
    mm={j:moment(j) for j in range(1,N+3)}
    gamma,eta={},{}
    for n in modes[1:]:
        h=(1+(1/e if n>CUT else 0))*mm[n]+(1+e)*mm[n+2]
        if n<=4:
            h-=(1+e)*(mm[n+2]-mm[7])
        gamma[n]=2*n*h
        assert gamma[n]>0
        eta[n]=(2*n*mm[n]**2/e*sum((n+1-j)/mm[j] for j in range(5,n-1))
                if n<=CUT else Q(0))
    corr={(m,n):4*m*n*(m+n-1)*mm[m+n-1] for m,n in PAIRS if m+n-1<=CUT}
    qc={(3,3):18*(1+e)*(mm[5]-mm[7]),(3,4):48*(1+e)*(mm[6]-mm[7])}
    vm=arb_mat([[2*n*sum(d[j]/(n+i+j) for j in range(4)) for i in range(D+1)]
                for n in modes]+
               [[2*sum(c[j]*((Q(n)/(n+i+j) if n!=1 else Q(0))-Q(1)/(1+i+j))
                    for j in range(4)) for i in range(D+1)] for n in modes])
    grad=4*sum(c[i]*c[j]*i*j/(i+j) for i in range(1,4) for j in range(1,4))
    return d,c,gamma,eta,corr,qc,vm,grad,cap,weight


def scan(a,b,theta,shift,params):
    d,c,gamma,eta,corr,qc,vm,grad,cap,weight=params
    ff=[features(a+(b-a)*t,theta,d,c) for t in T]
    def polys(j):
        return [INTERP*arb_mat(x) for x in zip(*(y[j] for y in ff))]
    for j,x in enumerate(polys(0)):
        for idx,y in enumerate((RAD*x.transpose()).entries()):
            k=idx//(F+1)
            if j<4:
                assert y-ERR> -Q(145)/100+Q(k)/16 and y+ERR<weight, ('weight',a,theta,k,j,y)
            else:
                assert abs(y)+ERR < 2
    A,CC,B,Qm,G,L,V=([[mat*x.transpose() for x in polys(j)]
                     for j,mat in enumerate((A_MAT,C_MAT,B_MAT,QM,G_MAT,L_MAT,vm),1)])
    L,V=L[0],V[0]
    # Each row is a degree-three Bernstein lower bound in mass.
    H={}
    for i,n in enumerate(modes):
        fixed=[]
        slope=[]
        for j in range(3):
            a0=[];a1=[]
            for k in range(F+1):
                t=L[i,k]+shift
                v=V[len(modes)+i,k]-grad-B[j][0,k]
                if n!=1:
                    t+=V[i,k]-A[j][i,k]
                    v+=2*CC[j][i,k]+A[j][i,k]
                a0.append(t)
                a1.append(t+MIX*v)
            fixed.append(a0)
            slope.append(a1)
        row=[]
        for j in range(4):
            vals=[]
            for k in range(F+1):
                x=(3-j)*fixed[j][k] if j<3 else Q(0)
                if j: x+=j*slope[j-1][k]
                vals.append(low(x/3-ERR))
            row.append(min(vals))
        H[n if n!=1 else N+1]=row
    q,g={},{}
    for i,pair in enumerate(PAIRS):
        q[pair]=[max(high(qm[i,j]+ERR) for j in range(F+1)) for qm in Qm]
        g[pair]=([min(low(gs[i,j]-ERR) for j in range(F+1)) for gs in G],
                 [max(high(gs[i,j]+ERR) for j in range(F+1)) for gs in G])
    tri(H,q,g,gamma,eta,corr,qc,cap,a,theta)


def ratios(l,r):
    # Degree-2 and degree-3 Bernstein subdivision via multi-affine forms.
    def coeff(t):
        p=[1]
        for x in t:
            p=[(p[i]*(MAX-x) if i<len(p) else 0)+(p[i-1]*x if i else 0)
               for i in range(len(p)+1)]
        return p
    return tuple([coeff([l]*(n-k)+[r]*k) for k in range(n+1)] for n in (2,3))


def geo(l):
    # Lower bound for p_3/mu. The ratio increases on [0.14,0.162].
    if l<140:
        return 0,0
    lam=90000*(l-140)
    u=Q(l)/1000
    return lam,low(4-4*Q(104)/100*(Q(104)/100-(1-u).sqrt())/u)


def tri(H,Qm,G,gamma,eta,corr,qc,cap,a,theta):
    q3=high(Q(cap)/1000*(Q(5)/48+Q(1)/(12*(M+4))))
    qt=high(Q(cap)/1000*(Q(1)/8+Q(1)/(10*(M+4))))
    gm=(cap*I)//2000
    for left,right in zip(MASS,MASS[1:]):
        u=Q(right)/1000
        W2,W3=ratios(left,right)
        def top(v):
            x,y,z=v
            return ceil(max(p*x+q*y+r*z for p,q,r in W2),MAX**2)
        lam,frac=geo(left)
        offset=lam*frac//I
        Ht=[0]*(N+2)
        for n,(x,y,z,w) in H.items():
            t=min(p*x+q*y+r*z+s*w for p,q,r,s in W3)//MAX**3+offset
            if n==N+1:
                t-=high(Q(8)/(10*(N+2))+Q(15)/10000)
            else:
                t-=high(gamma[n]/(1-u)+eta[n]*u/(1-u)**2)
                if n==3:t-=lam
            Ht[n]=t
        assert min(Ht[3:])>0,('modes',a,theta,left,min(Ht[3:]))
        q,g={},{}
        for pair in PAIRS:
            q[pair]=top(Qm[pair])
            if pair in qc:
                q[pair]+=high(qc[pair]/(1-u)**2)
            A,B=G[pair]
            if pair in corr:
                p=low(corr[pair]/(1-Q(left)/1000)**2)
                r=high(corr[pair]/(1-u)**2)
            else:
                p=r=0
            g[pair]=max(top(B)-p,top([-x for x in A])+r)
        Ht[N+1]-=RESERVE
        minimum=I
        for l in range(5,N+1):
            budget=0
            for m in range(3,(l+1)//2+1):
                n=l+1-m
                if n<=M:
                    qmn=q[m,n]
                    gmn=g[m,n]
                else:
                    qmn=q3 if m==3 else qt
                    gmn=gm
                gap=(Ht[m]+Ht[n])//2-ceil(right*qmn,1000)-TINY
                if gap<=0:
                    raise ArithmeticError(('pair',a,theta,left,m,n,gap,Ht[m],Ht[n]))
                up=(1 if m==n else 2)*right*(1000-right)*gmn**2
                den=4*10**6*m*n*l*gap
                budget+=(up+den-1)//den
            Ht[l]-=budget
        # l>N forces n>=N/2+1>M after ordering.
        ht=min(Ht[N//2+1:])
        minimum=min((ht+Ht[3])//2-ceil(right*q3,1000),
                    (ht+min(Ht[4:]))//2-ceil(right*qt,1000))-TINY
        assert minimum>0,('tail gap',a,theta,left,minimum)
        assert right*(1000-right)*cap*cap*5*I**2<=10**12*8*minimum*(N+1)*(N+2)*RESERVE, ('tail',a,theta,left,minimum)


if __name__=='__main__':
    far=trial([-53,90,-30,-7],[14,-48,-1,35],Q(79)/100,866,Q(93)/100)
    near=trial([-57,97,-32,-8],[19,-60,12,29],Q(53)/100,731,Q(854)/1000)
    QM=q_matrix(Q(6)/5)
    print('PASS interpolation, trial bounds and kernels',flush=True)
    for whole in (21,20,19,18,17):
        for k in reversed(range(8)):
            a,b=Q(whole)+Q(k)/8,Q(whole)+Q(k+1)/8
            theta=-response((a+b)/2).arg()
            eps=(b-a)/(2*a)
            assert eps<Q(5)/1000 and 0<theta-Q(4)/10<(a*abs(response(a))).asin()
            assert (b*100/578).atan()+eps < theta+Q(16)/100
            assert 2*(Q(36)/1000).sin()*(Q(364)/1000-eps).sin()>Q(25)/1000
            shift=(Q(25)/MAX)*abs(response(b))
            for direction,s,params in ((theta-Q(4)/10,shift,far),
                                        (theta-Q(41)/1000,Q(0),near),
                                        (theta+Q(8)/100,Q(0),near)):
                scan(a,b,direction,s,params)
        print('PASS',whole,whole+1,'8 blocks, 3 angles,',len(MASS)-1,'mass intervals',flush=True)
    print('PASS 17 through 22 for all convex sections')
