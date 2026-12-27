"""Cross-check the interfaces of the PC-90962 finite certificates, using saved records.

Run after replay.py. This file uses no third-party libraries or verifier imports.
All k endpoints are integers in thousandths, D in thousandths, d in millionths.
"""
import ast
import json
from pathlib import Path
import re
if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
def log(stem):
    b=(root/('verify_'+stem+'-output.txt')).read_bytes()
    return b.decode('utf-16' if b[:2] in (b'\xff\xfe',b'\xfe\xff') else 'utf-8-sig').replace('\r','')
def rows(text,pattern):
    return [tuple(map(int,m.groups())) for m in re.finditer(pattern,text,re.M)]
def cover(data,a,b):
    assert data
    for x,y,*_ in data:
        assert x==a<y,(x,y,a)
        a=y
    assert a==b
def run():
    bounds={}
    for block in log('outer4').split('Certificate ')[1:]:
        name=block.splitlines()[0]
        a=rows(block,r'^PASS thousandths k (\d+) (\d+) D (\d+) rows')
        assert a==[tuple(z[:3]) for z in json.loads((root/name).read_bytes())]
        bounds[name]=a
    for name in ('outer4.json','outer4_left.json','outer4_right.json'):
        cover(bounds[name],5090,25500)
        assert max(r[2] for r in bounds[name])<=(1020 if name=='outer4.json' else 0)
    caps=sum((bounds['outer4_'+k+'.json'] for k in ['low','high','end']),[])
    cover(caps,5090,33500)
    assert max(d for l,r,d in caps if l<25500)<=900
    def bound(a,b):
        return max(d for l,r,d in caps if a<r and b>l)
    assert 'PASS 22 through 26' in log('mixed3')
    cover(sorted(rows(log('mixed3'),r'^PASS (\d+) (\d+) 8 blocks')),22,26)
    assert 5099**2<26*10**6 and 33500**2>1100*10**6
    directions=rows(log('contact4'),r'^PASS (\d+) (\d+) (\d+) (-?1) (\d+)$')
    assert len(directions)==430
    bands=[]
    for i in range(0,len(directions),2):
        l,r,d,s,g=directions[i]
        a,b,e,t,h=directions[i+1]
        assert (l,r,d)==(a,b,e) and (s,t)==(-1,1)
        assert min(g,h)>0 and bound(l,r)<=d
        assert (l<6050 and r<=6050) or l>=6050
        bands.append((l,r))
    cover(bands,5099,16000)
    masses=sum(56 if a<6050 else 24 for a,*_ in directions)
    assert masses==16016
    print('PASS 215 contiguous frequency cells, signed directions and outer bounds,',masses,'mass tests')
    print('Smallest pair gap row in recorded units',min(directions,key=lambda r:r[-1]))
    inner=rows(log('inner4'),r'^(\d+) (\d+) (\d+) \d+ graph .*?cells (\d+) worst \((\d+),')
    cover(inner,5092,33200)
    profiles=json.loads((root/'inner4_profiles.json').read_bytes())
    cover(profiles,4690,33200)
    for a,b,d,n,w in inner:
        sample=[row for row in profiles if a<=row[0]<b]
        cover(sample,a,b)
        assert len(sample)==n and w<100000
    assert (16000,22000,2100) in [z[:3] for z in inner]
    for a,b,t in [(16000,22000,2100),(22000,25500,1000),(25500,33500,1000)]:
        # d < (D/1000)/(a/1000)^2 < t/10^6
        assert bound(a,b)*10**9<t*a*a
    print('PASS curvature table and perimeter handoffs at 16, 22 and 25.5')
    triples=rows(log('triples'),r'^PASS k/0.001 (\d+) (\d+) cells (\d+)')
    cover(triples,4690,67500)
    assert sum(r[2] for r in triples)==327
    joint=rows(log('joint'),r'^(\d+) (\d+) \((\d+),')
    assert [r[:2] for r in joint]==[r[:2] for r in triples]
    assert all(r[2]<10**6 for r in joint)
    source=ast.parse((root/'verify_joint.py').read_text(encoding='utf-8-sig'))
    tables=[ast.literal_eval(n.value) for n in source.body if isinstance(n,ast.Assign) and getattr(n.targets[0],'id',None)=='TABLE']
    assert len(tables)==1 and len(tables[0])==4
    prof=[s.split(' ',2) for s in log('profiles').strip().splitlines()]
    assert [(int(a),int(b)) for a,b,v in prof]==[r[:2] for r in joint[:4]]
    assert [json.loads(v) for a,b,v in prof]==tables[0]
    print('PASS four profile transfers, cubic and joint grids, overlap with analytic frequency range')
    print('PASS interfaces only. See contact4.md for analytic implications.')
if __name__=='__main__':run()
