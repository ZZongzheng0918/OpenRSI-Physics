"""Independent exact divisibility checks on the contact proof's finite integral tables.

The verifier uses two successive fixed-point approximations in the quartic
kernel. Here common denominators are cleared before multiplication instead.
No reference coefficients are obtained by evaluating a floating-point formula.
"""
from math import lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_contact4 import kernels,pairs,D,M,N,A
from flint import fmpz_mat
if not __debug__:raise RuntimeError("Enable assertions")

def main():
    assert (D,M,N,A)==(34,44,140,10**23)
    assert pairs==[(m,n) for m in range(3,45) for n in range(m,45)]
    xx,zy,zz,cubic,quartic,moment=kernels()
    full=[(i,j) for i in range(D+1) for j in range(D+1)]
    tri=[(i,j) for i,j in full if j<=i]
    count=0
    # Affine and radial terms, allowing the difference of rounded moments.
    for i in range(2*D+1):
        for n in range(1,N+1):
            num=n*(1+i)-(n+i)
            den=(n+i)*(1+i)
            assert abs(int(moment[n-1,i])*den-A*num)<den
        assert abs(int(moment[N,i])*(1+i)+A)<1+i
        count+=N+1
    for col,(i,j) in enumerate(full):
        assert int(zz[0,col])==A//(4*(1+i)*(1+j)*(2+i+j))
        for n in range(1,N+1):
            d=4*(n+j)*(n+1+i+j)
            assert int(xx[n-1,col])==A*2*n//(d*(n+i))
            assert int(zy[n-1,col])==A*2*n//(d*(1+i))
        count+=2*N+1
    print('PASS',count,'radial and diagonal entries')
    # Add the two rational Poisson pairings before the final division.
    for row,(m,n) in enumerate(pairs):
        L=m+n
        ell=L-1
        for col,(i,j) in enumerate(full):
            first=4*(m+i)*(ell+j)*(L+i+j)
            second=4*(n+i)*(ell+j)*(L+i+j)
            num=2*m*n*ell*(first+second)
            den=first*second
            assert int(cubic[row,col])==A*num//den
    print('PASS',len(pairs)*len(full),'signed cubic kernel entries')
    # Clear all small denominators at once. This multiplication uses only
    # exact integers, without the verifier's intermediate rounding.
    tau=lambda n:13 if n==3 else 10
    B=lcm(*range(1,2*M+D+1))
    total=0
    worst=0
    for L in range(6,2*M+1):
        ids=[r for r,(m,n) in enumerate(pairs) if m+n==L]
        inputs=range(3,L-2)
        weights=[]
        for row in ids:
            m,n=pairs[row]
            c={i:0 for i in inputs}
            for p in inputs:
                q=L-p
                i,j=max(m,p),max(n,q)
                weight=p*q*tau(p)*tau(q)
                c[i]+=weight*i*(B//j)
                c[j]+=weight*j*(B//i)
            weights.append([c[i] for i in inputs])
        C=fmpz_mat([[ (B//(k+i))*(B//(k+j)) for i,j in tri ] for k in inputs])
        Z=fmpz_mat(weights)*C
        for r,row in enumerate(ids):
            m,n=pairs[row]
            base=8*tau(m)*tau(n)*B**3
            for col,(i,j) in enumerate(tri):
                den=base*(L+i+j)
                err=A*int(Z[r,col])-int(quartic[row,col])*den
                assert 0<=err<=544100*den
                worst=max(worst,(err+den-1)//den)
                total+=1
    print('PASS',total,'quartic entries, largest ceiling of error times 10^23:',worst)
    print('PASS all',count+len(pairs)*len(full)+total,'entries, verified by exact integer comparisons')
if __name__=='__main__':main()
