"""Ball-arithmetic checks for the uniform multimode estimate, python-flint 0.9.0."""
from flint import arb as R, acb as C,ctx
ctx.prec=100
I=C(0,1)
def box(a,b):
    return R((a+b)/2,(b-a)/2)
# endpoint, H, G, sufficient bound on mu
rows=[
 (10,'0.0106','0.23','0.0055'),
 (16,'0.0037','0.11','0.0014'),
 (25,'0.00165','0.045','0.0004'),
 (36,'0.00109','0.017','0.00016'),
 (49,'0.00075','0.0074','0.000067'),
 (64,'0.00052','0.0035','0.000028'),
 (100,'0.00028','0.00098','0.0000055'),
 (144,'0.000165','0.00031','0.0000012'),
 (256,'0.000073','0.000052','0.00000011')]
N=112
def alpha(w,n):
    return R(1)/2+w*(2*n+1)/(4*n*(n+1)*(n+2))
def test(w,H,G):
    d=[None]*N
    # Start at 144. Extend the last disk by the continued fraction error bound.
    j=144
    e=R(0,w.upper()/(2*j+2))
    u=C(j+e,e)
    for i in range(j-1,0,-1):
        u=i+I*w/(u+i+1)
        if i<N:d[i]=u
    A=(d[2]+2)/(d[1]+1)
    delta=1/abs((d[2]+2)*(d[1]+1))
    for n in range(3,N):
        b=A*(d[n-1]-d[1])/n
        penalty=G*alpha(w,n)**2*(n-4)/n if n>=5 else R(0)
        if not (abs(b)<2 and delta*b.real>H+penalty):return False
    tail=abs(A)*(abs(d[1]+1)+w/(2*N))/N
    return abs(A)+tail<2 and delta*(A.real-tail)>H+G*alpha(w,N)**2
def certify(l,h,H,G,depth=0):
    if test(box(l,h),H,G): return 1
    if depth>=25:raise RuntimeError((l,h,H,G))
    mid=(l+h)/2
    return certify(l,mid,H,G,depth+1)+certify(mid,h,H,G,depth+1)
def main():
    left=R(29)/4
    total=0
    for endpoint,h,g,t in rows:
        w,H,G,mu=map(R,(endpoint,h,g,t))
        K=(1/R(2).sqrt()+w*(1/R(840).sqrt()+mu.sqrt()/(9*R(2).sqrt())))**2
        K+=w*(R(1)/81+R(1)/720)+R(1)/24+R(1)/4
        if not H>mu*(K+1/(36*G)):raise RuntimeError(('nonlinear check',w,H,G,mu))
        n=certify(left,w,H,G)
        total+=n
        print('PASS through',endpoint,'mu <=',t,'new intervals',n,flush=True)
        left=w
    print('PASS intervals',total,'n=3..111 and full tail')
if __name__=="__main__":main()
