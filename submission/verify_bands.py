"""PC-90962, two-band energy proof. Python 3.10+, python-flint 0.9.0."""
from flint import arb,ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128
def q(x):
    return arb(x)/1000

ROWS=[
    (1840,940,960,940),
    (1640,500,660,420),
    (1610,595,650,90),
    (1420,620,620,40),
    (1100,680,590,40),
    (840,780,800,20),
    (0,1740,1740,870)]
def check_mode(i):
    # x in [i/1000, (i+1)/1000]
    x=arb(2*i+1,1)/2000
    a=1/arb(2).sqrt()
    r=q(708)
    v=(x**4+1).sqrt()
    b=((x*x+v)/2).sqrt()
    c=(a+b)/((r+b)**2+(a+1/(2*b))**2)-q(62)
    if i<325:
        assert c>q(290),(i,c)
        return
    assert c>0
    L=max((c*(x*x-arb(1)/4096)).lower(),
          (q(999)*(b-q(1560)/64)-q(722)).lower(),
          (q(999)*x-q(722)).lower())
    assert L>0
    R=L.sqrt()
    Y=x*min(q(730).upper(),(1/(2*x)).upper()).sqrt()/R
    T=x*x/(((a+b)**2+(1/(2*r)+1/(2*b))**2)*2*a*b*(a+b)*L).sqrt()
    U=T*((r*v+b*q(1001))/(a+b)).sqrt()+q(3250)/(64*R)
    Z=T+q(4230)/(64*R)
    M=q(870)/(64*R)
    row=2+int(i>=800)+int(i>=1200)+int(i>=3000)
    for j,val in enumerate([Y,U,Z,M]):
        assert val<q(ROWS[row][j]),(i,j,val,ROWS[row][j])
def check_cost():
    d=q(226)
    s=q(271)/10
    H=q(32)
    K=arb(2).sqrt()/(1-d)
    h=2*H*(2*H).exp()
    a,b,c,u,v,t=map(q,[85,90,800,220,140,70])
    A=1+1/a+K*(1+(1+1/b)*d*d)
    B=K*(1+b)
    C=(h+K*h*h)*(1+c)
    D=(h+K*h*h)/c+K*h*h
    m=(4*s*s*(1+1/v),(1+v)*d*d,0)
    n=(4*s*s*(1+1/u)*(1+t),(1+u)*d*d,s*s*(1+1/u)*(1+1/t))
    cost=[]
    for i,values in enumerate(ROWS):
        Y,U,Z,M=map(q,values)
        j=0 if i==0 else (2 if i==6 else 1)
        cost.append((a+B*m[j])*Y**2+A*n[j]*U**2+C*Z**2+D*M**2)
    for i,p in enumerate(cost[:-1]):
        total=p+q(15)/10*cost[-1]
        assert total<q(940),(i,total)
        print("row",i+1,"cost incl. mean, upper / 1e6:",
              (10**6*total).upper().ceil().unique_fmpz())
if __name__=='__main__':
    for i in range(6000):
        check_mode(i)
    print("PASS 6000 closed mode intervals from 0 to 6")
    check_cost()
    print("PASS simultaneous cost < 0.940 for all mixtures")
