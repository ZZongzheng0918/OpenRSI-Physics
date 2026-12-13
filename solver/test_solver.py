"""Regression and rejection tests. Each local cover test states the domain it checks."""
import sys,unittest,json
from pathlib import Path
from fractions import Fraction as F
from copy import deepcopy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from rigor import B,ctx,ray,integrate,rot,Unknown,norm,expq,mul,ball,polygon,check_short
from certify import verify,at
from search import solve, schedule, vectors, horizon
from cover import bound,local_test,tile,separated

def cert(name):
    return json.loads((here.parent/'certificates'/(name+'.json')).read_text())
def box(x,h):
    return [(v-h,v+h) for v in map(F,x)]
class Tests(unittest.TestCase):
    def setUp(self):
        ctx.prec=192

    def test_analytic_limits(self):
        for d in (dict(r='0',theta0='5',c0='0'),dict(r=25,theta0='pi*-3',c0=0)):
            self.assertEqual(verify(solve(d,F(1,100)))['result'],'infinite')
        for s in ('1/sqrt3','-1/sqrt3'):
            d=dict(r=0,theta0='pi*1/4',alpha='-1',c0=s)
            self.assertEqual(verify(solve(d,'1e-34'))['result'],'bracket')

    def test_rotation_and_curvature_convention(self):
        # Independent closed form for generic r=0, nonzero curvature.
        for sign in (-1,1):
            k=sign*B(3)/4
            T=B(3)
            state=ray(dict(r=0,theta0=0,c0=str(F(sign*3,4))),T)
            p,q=integrate(state,30)[:2]
            expected=mul(expq([B(0),-T,T*k]),expq([B(0),B(0),-T*k]))
            self.assertTrue(all(a.overlaps(b) for a,b in zip(q,expected)))
            self.assertTrue(p[0].overlaps((k*T).sin()/k))
            self.assertTrue(p[1].overlaps((1-(k*T).cos())/k))
            self.assertTrue(all(z.rad()<B('1e-14') for z in p+q))

    def test_box_and_momentum(self):
        T=B(2)
        x=ray(dict(r='0.008',theta0='0.1',c0='0.55'),T)
        target=integrate(x,26)
        U,D=bound(T,target)
        self.assertTrue(U>=2 and D>U)
        V,k=local_test(x,target,24,26)
        self.assertTrue(0<k<1)
        # A subdomain containing the actual known root. The full D box is
        # intentionally not certified by this unit test.
        small=[((3*l+h)/4,(l+3*h)/4) for l,h in V]
        self.assertEqual(tile(T,target,small,V,26,2)['local'],1)
        h=F(1,10**7)
        outside=box([3,0,0,0,0],h)
        self.assertEqual(tile(T,target,outside,V,26,2)['speed'],1)
        other=box([0,0,0,0,1],h)
        self.assertEqual(tile(T,target,other,V,26,2)['momentum'],1)
        other=box([0,0,0,0,0],h)
        self.assertEqual(tile(T,target,other,V,26,2)['position'],1)
        self.assertIsNone(separated(T,target,small,26,100))
        with self.assertRaises(Unknown):
            at(dict(r='0.008',theta0='.1',c0='.55'),
               dict(test='cover',time='2',local_bits=24,nodes=3,degree=26),100)

    def test_rotation_exclusion_and_lift(self):
        goal=([B(1),B(0)],[B(1),B(0),B(0),B(0)])
        a=box([1,0,0,0,0],F(1,10**12))
        self.assertEqual(separated(B(2),goal,a,24,100),'rotation')
        x=list(map(B,[1,0,0,0,0]))
        p,q=integrate(x,24)[:2]
        self.assertIsNone(separated(B(2),(p,[-z for z in q]),a,24,100))

    def test_zero_residual_and_singular(self):
        v=[[B(1),B(0)],[B(0),B(1)],[B(-1),B(0)],[B(0),B(-1)]]
        A=polygon(v)
        self.assertTrue(check_short(B(2),A,A,B(1)))
        line=polygon([[B(1),B(0)]]*8)
        with self.assertRaises(Unknown): check_short(B(2),line,line,B(1))

    def test_scheduler_and_bounded_failure(self):
        # Independent inverse encodings for some small dyadics.
        self.assertEqual(horizon(4),F(3))
        self.assertEqual(horizon(3),F(1,4))
        self.assertEqual(vectors(0),[['0','0']]*3)
        d=dict(r='1',theta0='0.02',c0='0')
        s=solve(d,'1e-6',starts=(),trials=0)
        self.assertEqual(s['method'],'unresolved')
        with self.assertRaises((ValueError,Unknown,TypeError)): verify(s)

    def test_polygon_schedule(self):
        s=solve(dict(r='0',theta0='0',c0='0.75'),'22',starts=(),trials=None)
        self.assertEqual(s['upper']['test'],'polygon')
        self.assertEqual(verify(s)['result'],'bracket')

    def test_independent_mesh(self):
        c=cert('loop')
        item=c['upper']
        original=item['velocities']
        item['velocities']=[v for v in original for _ in range(2)]
        item['m']=len(original)
        self.assertEqual(verify(c)['result'],'bracket')
        item['m']=7
        with self.assertRaises(Unknown): verify(c)

    def test_eight_block_bound(self):
        side,info=at(dict(r='0',theta0='0',c0='1'),
                     dict(test='steer',prefix='1',time='420000',N=4096))
        self.assertEqual(side,'upper')
        with self.assertRaises(Unknown):
            at(dict(r='0',theta0='0',c0='1'),
               dict(test='steer',prefix='1',time='2',N=4096))

    def test_tampering(self):
        a=cert('tight')
        bad=[]
        for side in ('lower','upper'):
            s=deepcopy(a);s[side]['x']=['1','0','0','0','0'];bad.append(s)
        s=deepcopy(a);s['upper']['m']=1;bad.append(s)
        s=deepcopy(a);s['tolerance']='1e-19';bad.append(s)
        s=deepcopy(a);s['lower']['time']=a['upper']['time'];bad.append(s)
        s=cert('straight');s['inputs']['c0']='1e-30';bad.append(s)
        s=cert('near');s['inputs']['theta0']='0';bad.append(s)
        s=cert('semicircle');s['inputs']['r']='0.1';bad.append(s)
        for c in bad:
            with self.assertRaises((Unknown,ValueError,ZeroDivisionError)):
                verify(c)

if __name__=='__main__': unittest.main(verbosity=2)
