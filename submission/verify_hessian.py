"""Finite part of the Hessian proof for PC-90962. Python 3.10+, integers only.
S is the fixed-point scale. The interval index i represents omega in
[i/4,(i+1)/4]. A complex disk is represented by two coordinates and radius.
No numerical Bessel function or floating-point arithmetic is used.
"""
if not __debug__:
    raise RuntimeError("Use Python without -O")
S=10**15
N=160
LAST=99
STEPS=4
LIMIT=48**2


def up(n,d):
    assert n>=0 and d>0
    return (n+d-1)//d


def enclose(i):
    # omega0 = W/H. Start with D_N=N+error.
    W=2*i+1
    H=2*STEPS
    x,y,r=N*S,0,up(S*W,H*(2*N+2))
    results=[None]*(LAST+1)
    for j in range(N-1,0,-1):
        # d_{j+1}=D_{j+1}+j+1. Use D_j=j+i omega0/d_{j+1}.
        a=x+(j+1)*S
        b=y
        norm2=a*a+b*b
        den=norm2-r*(abs(a)+abs(b))
        assert den>0
        x=j*S+(W*S*S*b)//(H*norm2)
        y=(W*S*S*a)//(H*norm2)
        r=2+up(W*S*S*r,H*den)
        if j<=LAST:
            # Extend from center to entire interval. The Cauchy-Schwarz
            # estimate gives errors delta/(2j+2) and delta*Im D_j/(omega0-delta).
            extra=up(S,H*(2*j+2))
            if W>1:
                extra=min(extra,up(y+r,W-1))
            results[j]=(x,y,r+extra)
    return results


def check(i):
    data=enclose(i)
    x,y,r=data[1]
    a,b,t=data[2]
    assert (x+r)**2+(y+r)**2<(51*S)**2 and x>=0 and y>=0
    assert a>=0 and b>=0
    # D_1+1 = X+iY, D_2+2 = U+iV.
    X,Y=x+S,y
    U,V=a+2*S,b
    err=r*(U+V)+t*(X+Y)+r*t
    real=U*X+V*Y-err
    imag=abs(V*X-U*Y)+err
    assert real>2*imag,(i,"phase")
    assert 2*real>(X+r)**2+(Y+r)**2,(i,"scale")
    for m in range(2,LAST+1):
        f,g,h=data[m]
        # Test Re(D_m-D_1) - |Im(D_m-D_1)|/2 > 0
        assert 2*(f-x-h-r)>abs(g-y)+h+r,(i,m,"gap")


if __name__=="__main__":
    for i in range(LIMIT*STEPS):
        check(i)
    print("PASS omega in [0,2304] on 9216 closed intervals, m=2..99")
    print("PASS |D_1|<51, Re(A)>1/2, |Im(A)|<Re(A)/2")
    print("PASS all 903168 Hessian sector tests")
