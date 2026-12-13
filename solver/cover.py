"""Global LOWER test. Never trusts a user-provided radius, root count, or determinant."""
from fractions import Fraction as F
from rigor import (B, Mat, dot, ball, rot, expq, norm, n2, integrate, require, Unknown)

def bound(T,target):
    p,q=target[:2]
    length=norm(p)
    if length>0:
        straight=rot(expq([p[1],-p[0],B(0)]))
    else:
        # ||exp(Ap)-I|| <= |p| also when the axis is indeterminate.
        straight=[[B(int(i==j),length.upper()) for j in range(3)] for i in range(3)]
    goal=rot(q)
    gap=max((goal[i][j]-straight[i][j]).abs_lower() for i in range(3) for j in range(3))
    require(gap>0,'straight rolling not separated')
    # Apply (5) to unscaled (a,b) then rescale by T. Search coordinates
    # (v1(0),v2(0),a1,a2,b3). The first two are bounded by T itself.
    D=T*(4+400*(1+T)**4/(gap*gap))
    require(D.is_finite(),'multiplier enclosure')
    return int(T.upper().ceil().fmpz())+1,int(D.upper().ceil().fmpz())+1

def enclose(box):
    return [ball(l)+ball(r-l)*B('0.5','0.5') for l,r in box]

def local_test(x0,target,bits,degree,maxsteps=None):
    h=F(1,2**bits)
    center=[F(str(x.mid().fmpq())) for x in x0]
    box=[(a-h,a+h) for a in center]
    require(all(ball(l)<a and a<ball(r) for a,(l,r) in zip(x0,box)),'center containment')
    p,q,_,columns=integrate(enclose(box),degree,jac=True,maxsteps=maxsteps)
    require(dot(q,target[1])>0,'lift on local box')
    J=Mat(columns).transpose()  # 6 by 5
    C=J.mid()
    try: M=(C.transpose()*C).inv()*C.transpose()
    except (ValueError,ZeroDivisionError): raise Unknown('no left inverse')
    Y=M*J
    rows=[sum((Y[i,j]-int(i==j)).abs_upper() for j in range(5)).upper()
          for i in range(5)]
    require(all(w.is_finite() for w in rows),'matrix enclosure')
    contraction=max(rows)
    require(contraction<1,'local injectivity')
    return box,contraction

def separated(T,target,box,degree,maxsteps):
    x=enclose(box)
    require(all(z.is_finite() for z in x),'nonfinite box')
    if n2(x[:2])>T*T: return 'speed'
    # Necessary vertical-momentum equality at the endpoint.
    # m3(1) = x4 + a2*p1 - a1*p2 = (R_*^t b)_3
    u,v,a,b,c=x
    p,q=target[:2]
    R=rot(q)
    m=R[0][2]*(v-b)+R[1][2]*(a-u)+R[2][2]*c
    if not (m-c-b*p[0]+a*p[1]).contains(0): return 'momentum'
    try: d,s=integrate(x,degree,maxsteps=maxsteps)[:2]
    except Unknown: return None
    if any(not y.overlaps(z) for y,z in zip(d,p)): return 'position'
    if all(any(not y.overlaps(sign*z) for y,z in zip(s,q)) for sign in (-1,1)):
        return 'rotation'
    return None

def tile(T,target,root,local,degree,limit,maxsteps=None):
    stack=[root]
    counts={'visited':0,'local':0,'speed':0,'position':0,'rotation':0,'momentum':0}
    while stack:
        require(counts['visited']<limit,'global box budget')
        box=stack.pop()
        counts['visited']+=1
        if all(a<l and r<b for (l,r),(a,b) in zip(box,local)):
            counts['local']+=1
            continue
        why=separated(T,target,box,degree,maxsteps)
        if why:
            counts[why]+=1
            continue
        j=max(range(5),key=lambda k: box[k][1]-box[k][0])
        l,r=box[j]
        mid=(l+r)/2
        for interval in [(l,mid),(mid,r)]:
            sub=box.copy()
            sub[j]=interval
            stack.append(sub)
    return counts

def global_cover(data,T,x,target,item,degree,maxsteps=None):
    U,D=bound(T,target)
    root=[(-F(q),F(q)) for q in [U,U,D,D,D]]
    local,k=local_test(x,target,item['local_bits'],degree,maxsteps)
    counts=tile(T,target,root,local,degree,item['nodes'],maxsteps)
    counts.update(speed_box=U,multiplier_box=D,contraction=str(k))
    return counts
