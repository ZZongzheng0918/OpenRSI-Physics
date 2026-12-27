"""Arb certificate for lowmodes.md. Python 3 + python-flint 0.9.0."""
from math import comb, factorial
from flint import acb, arb as Q, arb_mat, ctx

ctx.prec = 176
J, MU, K3, K4 = acb(0, 1), Q(1)/28, Q(138)/1000, Q(38)/100
D, F, H, N, M = 60, 14, 8, 128, 32
S = 2*M-4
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
        kappa = K3 if n == 3 else K4
        ell += [2*n*(Q(1)/(n+k+1)+kappa/(n+k+3)) if n != 1 else Q(0)
                for k in range(2*H-1)]
        lin.append(ell)
        if n == 1:
            z.append(zrow(1,1,1,2,Q(0),Q(0)))
        else:
            z.append(zrow(2*n,n,n,n+1,Q(1)/2,Q(1)/2))
            z.append(zrow(n,1,n,n+1,Q(0),Q(1)))
    for n in range(3,S+1):
        z.append(zrow(n*n,n,n,n+3,Q(1),Q(1)))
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
    low = angle-eps-Q(4)/100
    high = (angle+eps+(b*100/578).atan())/2
    check(far > 0 and far < floor.asin() and far < low and low < high
          and high < Q.pi()/2, ('directions',a))
    check(2*(Q(4)/100).sin()*(Q(76)/100-eps).sin() > Q(4)/100,
          'angle improvement')
    for theta in (far,low,high):
        if theta is far:
            P = [Q(0)]*(H+1)
            shift = (Q(4)/100)*floor/(b*MU)
        else:
            P = trial(theta,c)
            shift = Q(0)
        yield theta, P, shift


def check_pairs(h,diag):
    # q_mn via diagonal Z integrals and the cardinality bound.
    for m in range(3,M+1):
        for n in range(m,M+1):
            L = m+n
            if m == 3:
                q = diag[3]*diag[n]
                if n != 3:
                    q += Q(3)/n*diag[n]**2
            else:
                q = Q(0)
                for p in range(4,L-3):
                    i,j = max(m,p),max(n,L-p)
                    q += diag[i]*diag[j]*p*(L-p)/(i*j)
            bound = (n**3+1)*h[m]+(m**3+1)*h[n]
            check(bound > 2*q, ('pair',m,n,bound,2*q))
    for m in range(3,M+1):
        check((1+(M+1)**3)*h[m] > (m-1)*SUP**2/(2*(m+M+1)),
              ('one large',m,h[m]))
    check(2*(1+(M+1)**3)*min(v for i,v in h.items() if i>M) > SUP**2/4, 'two large')


def verify(a,b,theta,P,shift):
    def sup(mat):
        return max(abs(x).upper() for x in mat.entries())
    check(sup(PMAT*arb_mat([[p] for p in P])) < 10, 'trial bound')
    derivative = [Q(0)]*(N//4)+[j*P[j]/a for j in range(1,H+1)]
    B = sup(DMAT*arb_mat([[p] for p in derivative]))
    zp,lp,gp,rp = zip(*(features(a+(b-a)*k/F,theta,P) for k in range(F+1)))
    R = INTP*arb_mat(rp)*RMAT.transpose()
    check(sup(R)+ERR < SUP, ('radial envelope',a,theta,sup(R)))
    Z = INTP*arb_mat(zp)*KERN.transpose()
    L = INTP*arb_mat(lp)*LINEAR.transpose()
    G = INTP*arb_mat(gp)*LINEAR.transpose()
    h = {}
    for i,n in enumerate(MODES):
        vals = []
        for k in range(F+1):
            for mu in (Q(0),MU):
                v = L[k,i]-mu*Z[k,0]
                if n != 1:
                    v += 2*mu*Z[k,2*i]-(1-mu)*Z[k,2*i-1]-G[k,i]/(1-mu)
                vals.append(v.lower())
        hn = (min(vals)+shift-ERR).lower()
        if n == 1:
            n = N+1
            loss = (2*Q(2).sqrt()/((2*n+1)*a.sqrt())+SUP**2/(2*n*(n+1))
                    +MU*SUP/(2*(n+1))+2*B/(n-N//4+1)+4*B*B*(1+K4)/(1-MU))
            hn = (hn-loss).lower()
        check(hn > 0, ('mode',a,theta,n,hn))
        h[n] = hn
    diag = {}
    for n in range(3,S+1):
        z = max(Z[k,1+2*(N-2)+n-3].upper() for k in range(F+1))
        diag[n] = (z+ERR).sqrt().upper()
    check_pairs(h,diag)


if __name__ == '__main__':
    check((119*K3*9/144-1) > 0 and (119*K4*16/144-1) > 0 and
          (119*(16*K3+9*K4)/144-Q(14)/3)**2 <
          4*(119*K3*9/144-1)*(119*K4*16/144-1), 'angular form')
    INTP = interpolate()
    PMAT,DMAT,RMAT = matber(100,H),matber(100,N//4+H-1),matber(100,D)
    KERN,LINEAR = matrices()
    print('PASS series, interpolation, angular form, matrices ready',flush=True)
    count = 0
    for lo,hi,blocks in [(14,28,12),(28,56,12),(56,112,12),(112,224,12),
                         (224,448,12),(448,784,11)]:
        for k in range(blocks):
            a = Q(lo)*(Q(hi)/lo)**(Q(k)/blocks) if k else Q(lo)
            b = Q(lo)*(Q(hi)/lo)**(Q(k+1)/blocks) if k+1<blocks else Q(hi)
            for args in block_inputs(a,b):
                verify(a,b,*args)
            count += 1
        print('PASS [%s, %s], %d blocks, 3 angles each'%(lo,hi,blocks),flush=True)
    print('PASS comparison for all admissible supports on',RANGE,
          'blocks',count,'modes through',N,'and infinite tail')
