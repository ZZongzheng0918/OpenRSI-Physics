"""Replay finite certificates with exact rational inputs and validated Arb integration."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from rigor import (ctx, B, Unknown, require, ball, rat, classify, ray, integrate, same_lift,
                   opposite, norm, check_short, polygon, n2, multiplier)

def proof_at(data,item,degree,maxsteps=None):
    T=ball(item['time'])
    require(T>0,'nonpositive time')
    x=ray(data,T)
    test=item['test']
    if test=='short':
        require(norm(multiplier(x))<2,'short arc test')
        return 'lower', {'method':'relative rotation'}
    if test=='sphere':
        same_lift(x)
        require(T<B.pi(),'opposite lift')
        return 'lower', {'method':'two lift tests'}
    if test=='six':
        # Section 8, closedness gives strict loss before 2*pi.
        require(rat(data['r'])==25 and rat(data['c0'])==0 and
                0<abs(rat(data['theta0']))<=F(1,10000) and T>2*B.pi(),'six modes')
        return 'upper', {'method':'six modes'}
    target=integrate(x,degree,maxsteps=maxsteps)
    if test=='cover':
        from cover import global_cover
        return 'lower',global_cover(data,T,x,target,item,degree,maxsteps)
    if test in ('dual','correction'):
        y=list(map(ball,item['x']))
        require(len(y)==5,'dimension')
        if test=='dual':
            same_lift(x)
            path=integrate(y,degree,maxsteps=maxsteps)
            return 'lower',opposite(T,target,y,path)
        m=int(item['m'])
        require(m>0,'invalid mesh')
        path=integrate(y,degree,m,maxsteps=maxsteps)
        return 'upper',check_short(T,target,path,norm(y[:2]))
    if test=='polygon':
        v=[list(map(ball,row)) for row in item['velocities']]
        require(len(v)>0 and all(len(row)==2 for row in v),'invalid polygon')
        speed=(sum(n2(row) for row in v)/len(v)).sqrt()
        count=item.get('m',len(v))
        require(type(count)==int and 3<=count<=len(v) and len(v)%count==0,'sample count')
        p,q,nodes,_=polygon(v)
        path=p,q,nodes[::len(v)//count],[]
        return 'upper',check_short(T,target,path,speed)
    raise ValueError('unrecognized proof')

def at(data,item,maxsteps=None):
    degree=item.get('degree',40)
    precision=item.get('bits',192)
    require(type(degree)==int and type(precision)==int and degree>=4 and precision>=64,'precision')
    ctx.prec=precision
    if item['test']=='steer':
        t0=ball(item['prefix'])
        N=item['N']
        require(t0>0 and type(N)==int and N>=4096,'parameters')
        p=integrate(ray(data,t0),degree,maxsteps=maxsteps)[0]
        require(t0-norm(p)>16*B.pi()/N,'straight excess')
        t=ball(item['time'])
        require(t>t0 and t>(32*N+B(16)/N)*B.pi(),'time bound')
        return 'upper',{'method':'eight-block construction','N':N}
    return proof_at(data,item,degree,maxsteps)

def verify(cert):
    if cert['schema']!='PC-90033/v1': raise ValueError('schema')
    d=cert['inputs']
    ctx.prec=192
    kind=classify(d)
    tol=rat(cert['tolerance'])
    require(tol>0,'tolerance')
    if cert['method']=='equilibrium':
        require(kind=='infinite','equilibrium condition')
        return {'result':'infinite'}
    lo,hi=rat(cert['lower']['time']),rat(cert['upper']['time'])
    require(0<lo<hi and hi-lo<tol,'invalid width')
    if kind=='infinite': raise ValueError('finite certificate on a straight trajectory')
    if cert['method']=='semicircle':
        require(kind=='semicircle','semicircle parameters')
        ctx.prec=cert['bits']
        exact=B.pi()*B(3).sqrt()
        require(ball(lo)<exact and exact<ball(hi),'analytic interval')
        a=b={'method':'pi*sqrt(3)'}
    else:
        require(cert['method']=='pair','method')
        l,a=at(d,cert['lower'])
        h,b=at(d,cert['upper'])
        require((l,h)==('lower','upper'),'certificate roles')
    return {'result':'bracket','lower':str(lo),'upper':str(hi),'width':str(hi-lo),
            'lower_details':a,'upper_details':b}

if __name__=='__main__':
    if len(sys.argv)==1: raise SystemExit('usage: python -I certify.py PATH [PATH ...]')
    for f in sys.argv[1:]:
        try:
            c=json.loads(Path(f).read_text(encoding='utf-8'))
            print(Path(f).name,'PASS',json.dumps(verify(c)))
        except (Unknown, ValueError, KeyError, TypeError, ArithmeticError) as exc:
            raise SystemExit('REJECTED OR INCONCLUSIVE: '+str(exc))
