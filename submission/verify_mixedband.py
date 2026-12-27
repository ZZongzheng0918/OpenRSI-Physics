"""Continuum certificate for mixedband.md with python-flint 0.9.0."""
from flint import arb as Q, acb, arb_mat, ctx
from math import comb, factorial
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Use without optimization")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_conformal import bessel, J
ctx.prec = 144

D, M, N = 12, 26, 112
I = 10**9  # scale for all stored endpoints
MAX = 162  # 10^3 mu
PARTS = 27
ERR = Q(1)/10**6
TINY = I//10**6
RESERVE = 3*I//1000
C = 922  # upper weight product, in thousandths
F = 4
T = [Q(j)/F for j in range(F+1)]
INTERP = arb_mat([[comb(F,i)*x**i*(1-x)**(F-i) for i in range(F+1)]
                   for x in T]).inv()
RAD = arb_mat([[Q(comb(k,i))/comb(32,i) for i in range(D+1)] for k in range(33)])
assert max(sum(abs(INTERP[i,j]) for j in range(F+1)) for i in range(F+1)) < 20
assert 1000*(Q(1)/56)**(F+1)*factorial(F)/F**(F+1)+20*Q(1)/10**8 < ERR
assert 2*(Q(17)/4)**(D+1)/factorial(D+1)**2 < Q(1)/10**10
assert Q(112).log() < Q(48)/10


def low(x):
    return int((x*I).lower().floor().unique_fmpz())


def high(x):
    return -low(-x)


def response(w):
    return bessel(2,J*w)/(8*bessel(0,J*w))


def features(w,theta,d):
    s,c=(theta/2).sin_cos()
    h=bessel(0,J*w)
    assert abs(h)>1
    z=acb(c,s)/h
    f=[z*(J*w/4)**i/factorial(i)**2 for i in range(D+1)]
    W,V=[y.real for y in f],[y.imag for y in f]
    A=[u+w*d[i]/2 for i,u in enumerate(W)]
    B=[u+w*d[i] for i,u in enumerate(W)]
    def products(a,b):
        return [x*y for x in a for y in b]
    return [A,B,products(A,A),products(W,B),products(W,W),products(B,B),
            products(A,B),[x/w for x in products(W,V)],V]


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


def trial(data,e,ratio):
    d=[Q(x)/1000 for x in data+[0]*(D+1-len(data))]
    assert sum(data)==0 and sum(abs(x) for x in d)<Q(1)/4
    assert abs(sum(j*d[j] for j in range(4)))<Q(1)/100
    assert 2*abs(d[2])+6*abs(d[3]) < Q(12)/100
    def moment(n):
        return sum(d[i]*d[j]*i*j/(n+i+j-1) for i in range(1,4) for j in range(1,4))
    gamma={n:2*n*((1+(1/e if n>=7 else 0))*moment(n)+(1+e)*moment(n+2))
           for n in modes}
    corr={(m,n):4*m*n*(m+n-1)*moment(m+n-1) for m,n in PAIRS if m+n<=7}
    vm=arb_mat([[2*n*sum(d[j]/(n+i+j) for j in range(4)) for i in range(D+1)]
                for n in modes])
    return d,gamma,corr,vm,q_matrix(ratio),ratio


def scan(a,b,theta,shift,params):
    d,gamma,corr,vm,qm,ratio=params
    feat=[INTERP*arb_mat(x) for x in zip(*(features(a+(b-a)*t,theta,d) for t in T))]
    for x in feat[:2]:
        assert max(abs(y).upper() for y in (RAD*x.transpose()).entries())+ERR < Q(96)/100, ('weight',a,theta)
    A,CC,B,Qm,G,L,V=[mat*x.transpose() for mat,x in zip(
        [A_MAT,C_MAT,B_MAT,qm,G_MAT,L_MAT,vm],feat[2:])]
    h=[]
    for mu in (Q(0),Q(MAX)/1000):
        h0=[0]*(N+2)
        for i,n in enumerate(modes):
            vals=[]
            for j in range(F+1):
                v=L[i,j]-mu*B[0,j]
                if n!=1:
                    v+=mu*2*CC[i,j]-(1-mu)*A[i,j]+V[i,j]-gamma[n]/(1-mu)
                vals.append(low(v+shift-ERR))
            if n==1:
                h0[N+1]=min(vals)-low(Q(2)/1000)-1-low(Q(6)/(10*(N+1)))-1
            else:
                h0[n]=min(vals)
        h.append(h0)
    q,g,extra={},{},{}
    for i,pair in enumerate(PAIRS):
        q[pair]=max(high(Qm[i,j]+ERR) for j in range(F+1))
        if pair in corr:
            extra[pair]=([G[i,j] for j in range(F+1)],corr[pair])
        else:
            g[pair]=max(high(abs(G[i,j])+ERR) for j in range(F+1))
    tri(h,q,g,extra,ratio,a,theta)


def tri(h,q,g,extra,ratio,a,theta):
    # Integer lower bounds for d_mn and upper bounds for b_l, in units 1/I.
    q3=high(Q(C)/1000*(1/(8*ratio)+(1-1/ratio)/(2*(M+4))))
    qt=high(Q(C)/1000*(Q(1)/8+(ratio-1)/(2*(M+4))))
    for m in range(3,N+1):
        for n in range(max(m,M+1),N+1):
            q[m,n]=q3 if m==3 else qt
            g[m,n]=(C*I)//2000
    qt=q[N,N]
    for step in range(PARTS):
        left,right=step*(MAX//PARTS),(step+1)*(MAX//PARTS)
        for pair,(vals,c) in extra.items():
            g[pair]=max(high(abs(v-c/(1-Q(t)/1000)**2)+ERR)
                        for v in vals for t in (left,right))
        x,y=([((PARTS-j)*u+j*v)//PARTS for u,v in zip(*h)]
             for j in (step,step+1))
        B=[0]*(N+2)
        B[N+1]=RESERVE
        minimum=I
        for l in range(5,2*N):
            budget=0
            for m in range(max(3,l+1-N),(l+1)//2+1):
                n=l+1-m
                qmn=q[m,n]
                gap=min((x[m]+x[n])*500-left*qmn,
                        (y[m]+y[n])*500-right*qmn)//1000-(B[m]+B[n]+1)//2-TINY
                if gap<=0:
                    raise ArithmeticError(('pair',a,theta,step,m,n,gap))
                if l>N:
                    minimum=min(minimum,gap)
                else:
                    up=(1 if m==n else 2)*right*(1000-right)*g[m,n]**2
                    den=4*10**6*m*n*l*gap
                    budget+=(up+den-1)//den
            if l<=N:
                B[l]=budget
        for z,t in ((x,left),(y,right)):
            ht=z[N+1]-RESERVE
            mm=min(v-u for v,u in zip(z[4:],B[4:]))
            minimum=min(minimum,(ht+z[3])//2-(t*q3+999)//1000-TINY)
            minimum=min(minimum,(ht+mm)//2-(t*qt+999)//1000-TINY)
        assert minimum>0,('tail gap',a,theta,step,minimum)
        # D9. Here 4.3 >= log N - 1/2.
        assert right*(1000-right)*C*C*43*I**2 <= 10**12*80*minimum*(N+1)*(N+2)*RESERVE, ('tail',a,theta,step,minimum)


if __name__=='__main__':
    far=trial([-47,74,-12,-15],Q(1)/2,Q(6)/5)
    near=trial([-49,87,-31,-7],Q(2)/5,Q(13)/10)
    print('PASS analytic error, trial bounds, kernels ready',flush=True)
    for whole in (16,15,14):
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
        print('PASS',whole,whole+1,'8 blocks, three directions, 27 mass intervals',flush=True)
    print('PASS 14 through 17 including all higher modes')
