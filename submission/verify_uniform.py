"""General resonances. Core radial quadrature and interpolation adapted from
verify_lowmodes.py, Zongzheng Zhang, PC-90962. Requires python-flint 0.9.0.
No symmetry or support hypotheses in the checks below.
"""
from math import comb, factorial, isqrt
from flint import acb, arb as Q, arb_mat, ctx

ctx.prec = 176
J, MU, K3, K4 = acb(0, 1), Q(1)/28, Q(138)/1000, Q(38)/100
D, F, H, N, M = 60, 14, 8, 128, 32
S = N
MODES = [1]+list(range(3, N+1))
SUP = Q(13)/10
ERR = Q(1)/10**9
NE = Q(0, Q(1)/10**24)
RANGE = (14, 784)


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def matber(deg, end):
    return arb_mat([[Q(comb(k,i))/comb(deg,i) if i <= k else Q(0)
                     for i in range(end+1)] for k in range(deg+1)])


def interpolate():
    x = [Q(i)/F for i in range(F+1)]
    mat = arb_mat([[comb(F,j)*t**j*(1-t)**(F-j) for j in range(F+1)]
                   for t in x]).inv()
    check(all(sum(abs(mat[i,j]) for j in range(F+1)) < 10**10
              for i in range(F+1)), 'interpolation conditioning')
    cost = 10**9*Q(16)/15*(Q(2)/15)**(F+1)*factorial(F)/F**(F+1)
    check(cost+Q(1)/10**14 < ERR, 'interpolation')
    a = Q(RANGE[1])/4
    check(a**(D+1)/factorial(D+1)**2/(1-a/(D+2)**2) < Q(1)/10**27,
          'Bessel remainder')
    return mat


def bessel(j, w):
    v = acb(1)
    for k in range(D, 0, -1):
        v = 1+v*J*w/(4*k*(k+j))
    e = Q(0, Q(1)/10**27)
    return v+acb(e,e)


def response(w):
    return bessel(2,w)/bessel(0,w)/8


def scalars(theta,w):
    sn,cs = (theta/2).sin_cos()
    h0 = bessel(0,w)
    check(abs(h0) > 1, ('Bessel denominator',w))
    xi = acb(cs,sn)/h0
    z = [xi]
    for i in range(1,D+1):
        z.append(z[-1]*J*w/(4*i*i))
    return xi,[v.real for v in z],[v.imag for v in z]


def trial(theta,w):
    # A rational trial. Its choice does not require optimality.
    _,W,V = scalars(theta,w)
    b,A = [],[]
    for j in range(H+1):
        v = Q(0)
        for i in range(D+1):
            v += 6*V[i]/(w*(3+i+j))
            v -= (1-MU)*6*W[i]/(4*(3+i)*(3+j)*(4+i+j))
            v += MU*6*W[i]/(4*(1+i)*(3+j)*(4+i+j))
            v -= MU*18*W[i]/(4*(3+i)*(3+j)*(6+i+j))
        b.append(v)
        A.append([(1-MU)*3/(8*(3+i)*(3+j)*(4+i+j))
                  +9*MU/(4*(3+i)*(3+j)*(6+i+j))
                  +6*i*j/(w*w*(1-MU))*(Q(1)/(2+i+j)+K3/(4+i+j))
                  for i in range(H+1)])
    mat = arb_mat([[2*(A[i][j]-A[i][0]-A[0][j]+A[0][0])
                    for j in range(1,H+1)] for i in range(1,H+1)])
    v = mat.solve(arb_mat([[b[j]-b[0]] for j in range(1,H+1)]))
    u = [round(float(x)*10**12) for x in v.entries()]
    return [Q(x)/10**12 for x in [-sum(u)]+u]


def matrices():
    # Common basis for the pure W, mixed W P, and pure P terms.
    B = 2*D+1
    inv = [Q(1)/factorial(i)**2 for i in range(D+1)]
    raw = [(i,j,i+j,inv[i]*inv[j],(1,0,-1,0)[(i-j)%4])
           for i in range(D+1) for j in range(D+1)]
    square = [sum(v for i,j,k,v,_ in raw if k == l) for l in range(B)]

    def zrow(c,i,j,L,r,s):
        # c Z_{ijL}(W+rP,W+sP)
        row = [Q(0) for _ in range(2*B)]
        for a,b,k,v,e in raw:
            u = v*c/(8*(i+a)*(j+b)*(L+k))
            row[k] += u
            row[k+B] += u*e
        row.extend(c*(r/((i+b)*(j+a))+s/((i+a)*(j+b)))/(4*(L+a+b))
                   for a in range(D+1) for b in range(H+1))
        row.extend(c*r*s/(4*(i+a)*(j+b)*(L+a+b))
                   for a in range(H+1) for b in range(H+1))
        return row

    z = []
    lin = []
    for n in MODES:
        ell = [v*(Q(n)/(n+k) if n != 1 else Q(1)) - v/(k+1)
               for k,v in enumerate(square)]
        ell += [Q(2*n)/(n+k) if n != 1 else Q(0) for k in range(H+D+1)]
        ell += [2*Q(1)/(n+k+1) if n != 1 else Q(0)
                for k in range(2*H-1)]
        lin.append(ell)
        if n == 1:
            z.append(zrow(1,1,1,2,Q(0),Q(0)))
        else:
            z.append(zrow(2*n,n,n,n+1,Q(1)/2,Q(1)/2))
            z.append(zrow(n,1,n,n+1,Q(0),Q(1)))
    for n in range(3,S+1):
        z.append(zrow(n*n,n,n,n+1,Q(1),Q(1)))
    return arb_mat(z),arb_mat(lin)


def features(w,theta,P):
    xi,W,V = scalars(theta,w)
    z = xi*xi
    norm = abs(xi)**2
    real = [z.real,-z.imag,-z.real,z.imag]
    imag = [z.imag,z.real,-z.imag,-z.real]
    powers = [Q(1)]
    for _ in range(2*D):
        powers.append(powers[-1]*w/4)
    Z = [v*real[k%4] for k,v in enumerate(powers)] + [v*norm for v in powers]
    Z.extend(x*y for x in W for y in P)
    Z.extend(x*y for x in P for y in P)
    L = [v*imag[k%4]/w for k,v in enumerate(powers)]
    VP = [Q(0)]*(D+H+1)
    for i,x in enumerate(V):
        for j,y in enumerate(P):
            VP[i+j] += x*y
    L.extend(v/w for v in VP)
    grad = [Q(0)]*(2*H-1)
    for i in range(1,H+1):
        for j in range(1,H+1):
            grad[i+j-2] += i*j*P[i]*P[j]
    G = [Q(0)]*len(L)+[x/(w*w) for x in grad]
    L.extend([Q(0)]*len(grad))
    R = [x+(P[i] if i<=H else 0) for i,x in enumerate(W)]
    return Z,L,G,R


def block_inputs(a,b):
    c = (a+b)/2
    check(14 <= a and a < b and b <= RANGE[1] and 16*(b-a) <= c, 'width')
    angle = -response(c).arg()
    eps = (b-a)/(2*a)
    floor = a*abs(response(a))
    far = angle-Q(8)/10
    low = angle-eps-Q(2)/100
    high = (angle+eps+(b*100/578).atan())/2
    check(far > 0 and far < floor.asin() and far < low and low < high
          and high < Q.pi()/2, ('directions',a))
    check(2*(Q(2)/100).sin()*(Q(78)/100-eps).sin() > Q(2)/100,
          'angle improvement')
    for theta in (far,low,high):
        if theta is far:
            P = [Q(0)]*(H+1)
            shift = (Q(2)/100)*floor/b
        else:
            P = trial(theta,c)
            shift = Q(0)
        yield theta, P, shift



# Accumulate with upward / downward rounding to multiples of 1/T.
T = 10**15
U = 10**7
def down(x):
    return int((T*x).lower().floor().unique_fmpz())
def up(x):
    return -down(-x)
def ceil(a,b):
    return -((-a)//b)

def radial(a,b,theta,P,shift):
    def sup(mat):
        return max(abs(x).upper() for x in mat.entries())
    check(sup(PMAT*arb_mat([[p] for p in P])) < 10, 'trial bound')
    derivative = [Q(0)]*(N//4)+[j*P[j]/a for j in range(1,H+1)]
    B = sup(DMAT*arb_mat([[p] for p in derivative]))
    zp,lp,gp,rp = zip(*(features(a+(b-a)*k/F,theta,P) for k in range(F+1)))
    R = INTP*arb_mat(rp)*RMAT.transpose()
    K = max(Q(1), (sup(R)+ERR).upper())
    check(K < SUP or K == 1, 'radial bound')
    Z = INTP*arb_mat(zp)*KERN.transpose()
    L = INTP*arb_mat(lp)*LINEAR.transpose()
    G = INTP*arb_mat(gp)*LINEAR.transpose()
    aa,bb,hh,cc,gg = {},{},{},{},{}
    for i,n in enumerate(MODES):
        if n == 1:
            j = N+1
            hh[j] = down(min(u.lower() for u in [L[k,i] for k in range(F+1)])-ERR
               -2*Q(2).sqrt()/((2*j+1)*a.sqrt())-K*K/(2*j*(j+1))-2*B/(j-N//4+1))
            cc[j] = down(-max(Z[k,0].upper() for k in range(F+1))-ERR-K/(2*(j+1)))
            gg[j] = up(16*B*B)
        else:
            hh[n] = down(min((L[k,i]-Z[k,2*i-1]).lower() for k in range(F+1))-ERR)
            cc[n] = down(min((2*Z[k,2*i]+Z[k,2*i-1]-Z[k,0]).lower() for k in range(F+1))-ERR)
            gg[n] = max(0,up(max(G[k,i].upper() for k in range(F+1))+ERR))
            aa[n] = up((max(Z[k,2*i-1].upper() for k in range(F+1))+ERR).sqrt())
            bb[n] = up((max(Z[k,1+2*(N-2)+n-3].upper() for k in range(F+1))+ERR).sqrt())
    cap = up(K*K)
    qs,gs = {},{}
    for m in range(3,N+1):
        for n in range(m,N+1):
            l=m+n-1
            q = ceil(cap*(m*n-6),8*m*n)
            if n<=M:
                L0=m+n
                q=min(q,sum(ceil(bb[max(m,p)]*bb[max(n,L0-p)]*p*(L0-p),
                     T*max(m,p)*max(n,L0-p)) for p in range(3,L0-2)))
            qs[m,n]=q
            if l<=N:
                g2=ceil(cap*cap,4*m*n*l)
                f=1+isqrt(n*aa[m]**2)+1+isqrt(m*aa[n]**2)
                gs[m,n]=min(g2,ceil(2*bb[l]**2*f*f,l*T*T))
    return hh,cc,gg,qs,gs,cap,down(shift)

def test(data,u,detail=False):
    hh,cc,gg,qs,gs,cap,shift=data
    Rlast=0
    delta={}
    for n in range(3,N+1):
        R=T
        if n>=5:
            e=1+isqrt((n-1)**2*u*T*T//(8*(U-u)))
            R=4*T if e>=T//2 else ceil(T**3,(T-e)**2)
        delta[n]=R-Rlast
        Rlast=R
    # The tail norm multiplier jumps to 4 at N+1.
    val=(4*T-Rlast)*gg[N]
    h={}
    for n in range(N,2,-1):
        val+=delta[n]*gg[n]
        loss=ceil(n*(val+Rlast*gg[n]),T) # Rlast here is R_(n-1)
        h[n]=hh[n]+min(0,cc[n]*u//U)+shift*U//u-ceil(loss*U,U-u)
        if h[n]<=0:return (False,('mode',n,h[n]/T))
        if n>3:Rlast-=delta[n-1]
    j=N+1
    tail=hh[j]+min(0,cc[j]*u//U)+shift*U//u-ceil(gg[j]*U,U-u)
    if tail<=0:return False,('tail',tail/T)
    # D8 with slack of 1/T.
    for l in range(5,N+1):
        b=0
        for m in range(3,(l+1)//2+1):
            n=l+1-m
            d=(h[m]+h[n])//2-ceil(u*qs[m,n],U)-1
            if d<=0:return False,('d',m,n,d/T)
            b+=(1 if n==m else 2)*ceil(u*gs[m,n],4*U*d)
        h[l]-=b
        if h[l]<=0:return False,('budget',l,h[l]/T)
    for (m,n),q in qs.items():
        if (h[m]+h[n])//2-ceil(u*q,U)<=1:return False,('quartic',m,n)
    ht=tail//2
    low=min(ht,min(h.values()))
    dmin=(min(ht,min(h[n] for n in range((N+2)//2,N+1)))+low)//2-ceil(u*cap,8*U)-1
    if dmin<=0:return False,('td',dmin/T)
    if ht*8*U*dmin*(N+1)*(N+2)<u*cap*cap*5:return False,('D9',ht/T)
    return True,('ok',low/T)

if __name__=='__main__':
    INTP=interpolate()
    PMAT,DMAT,RMAT=matber(100,H),matber(100,N//4+H-1),matber(100,D)
    KERN,LINEAR=matrices()
    print('PASS matrices ready',flush=True)
    count=0
    for start,end,steps in [(14,28,12),(28,56,12),(56,112,12),(112,224,12),
                            (224,448,12),(448,784,11)]:
        for k in range(steps):
            a=Q(start)*(Q(end)/start)**(Q(k)/steps) if k else Q(start)
            b=Q(start)*(Q(end)/start)**(Q(k+1)/steps) if k+1<steps else Q(end)
            u=int((Q(U)*18/(100*a)).upper().ceil().unique_fmpz())
            for idx,args in enumerate(block_inputs(a,b)):
                good,why=test(radial(a,b,*args),u)
                check(good,(a,b,idx,why))
            count+=1
        print('PASS',start,end,steps,'blocks',flush=True)
    print('PASS general convex sections with omega * mu <= 0.18 through 784,',count,'blocks, 3 directions, 128 modes and full tail')
