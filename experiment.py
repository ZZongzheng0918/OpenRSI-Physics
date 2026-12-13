"""Independent direct RK4 tests of the original rolling dynamics. Floating-point only."""
from math import pi, sqrt, cos, sin

I=(1.,0.,0.,0.,1.,0.,0.,0.,1.)
def mm(a,b):
    return tuple(sum(a[3*i+k]*b[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def tr(a):
    return tuple(a[i+3*j] for i in range(3) for j in range(3))
def power(a,n):
    w=I
    while n:
        if n%2: w=mm(w,a)
        a=mm(a,a)
        n//=2
    return w
def rot(j,t):
    a,b=cos(t),sin(t)
    return ((1.,0.,0.,0.,a,-b,0.,b,a),(a,0.,b,0.,1.,0.,-b,0.,a),(a,-b,0.,b,a,0.,0.,0.,1.))[j-1]
def norm(a):
    return sqrt(sum(x*x for x in a))
def diff(a,b):
    return norm([x-y for x,y in zip(a,b)])
def rk(control,end,steps):
    # (p_x, p_y, length, row-major R)
    state=(0.,0.,0.)+I
    h=end/steps
    def rhs(t,y):
        x,z=control(t)
        omega=(0.,0.,-x,0.,0.,-z,x,z,0.)
        return (x,z,sqrt(x*x+z*z))+mm(y[3:],omega)
    def shift(y,v,k):
        return tuple(a+k*b for a,b in zip(y,v))
    for i in range(steps):
        t=i*h
        a=rhs(t,state)
        b=rhs(t+h/2,shift(state,a,h/2))
        c=rhs(t+h/2,shift(state,b,h/2))
        d=rhs(t+h,shift(state,c,h))
        state=tuple(y+h*(aa+2*bb+2*cc+dd)/6 for y,aa,bb,cc,dd in zip(state,a,b,c,d))
    return state

def semicircles():
    goal=(0.,2*sqrt(3),pi*sqrt(3),-1.,0.,0.,0.,-1.,0.,0.,0.,1.)
    for n in [256,1024,4096]:
        left,right=[rk(lambda t:(s*cos(t/sqrt(3)),sin(t/sqrt(3))),pi*sqrt(3),n) for s in (1,-1)]
        print("semicircles",n,"max position error %.4g"%max(diff(y[:2],goal[:2]) for y in (left,right)),
              "max rotation error %.4g"%max(diff(y[3:],goal[3:]) for y in (left,right)),
              "mutual rotation error %.4g"%diff(left[3:],right[3:]))
    if max(diff(y,goal) for y in (left,right))>1e-9: raise ValueError("pose")
def steering():
    # Integrate one physical period, then use periodicity and matrix powers.
    # At rho=16*pi*N the trivial carrier rotation is identity.
    n=4096
    def block(j,a):
        y=rk(lambda t:(1.,a*(cos(t) if j==1 else sin(t))/(pi*n)),2*pi,2048)
        return power(y[3:],n),n*y[1],n*(y[2]-2*pi)
    goal=I
    init=I
    transverse=cost=0.
    for j,a in [(1,1.2),(3,-2.3),(1,0.7)]:
        goal=mm(goal,rot(j,a))
        q,y,d=block(j,a)
        init=mm(init,q)
        transverse+=y
        cost+=d
    pre=block(3,pi/2)
    post=block(3,-pi/2)
    s=(0.,0.,0.)
    for trial in range(4):
        p=init
        y,d=transverse,cost
        for q,u,v in (block(1,s[0]),pre,block(1,s[1]),post,block(3,s[2])):
            p=mm(p,q)
            y+=u
            d+=v
        H=mm(tr(goal),p)
        k=((H[7]-H[5])/2,(H[2]-H[6])/2,(H[3]-H[1])/2)
        print("eight blocks",trial,"rotation error %.4g"%diff(p,goal),"lateral error %.4g"%abs(y),
              "length excess %.7g"%d,"control correction %.5g"%norm(s))
        if norm(s)>.25 or d>16*pi/n or abs(y)>1e-8: raise ValueError("steering")
        s=tuple(a-b for a,b in zip(s,k))
    if diff(p,goal)>1e-6: raise ValueError("orientation")
if __name__=="__main__":
    semicircles()
    steering()
    print("Numerical diagnostics only. The proof uses Brouwer existence, not convergence of this iteration.")
