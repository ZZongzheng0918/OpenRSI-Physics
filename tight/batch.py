"""Regenerate each requested cover from scratch. Requires compiled cover program."""
import concurrent.futures as cf, hashlib,json,subprocess,sys,re,time,os
from pathlib import Path
p=Path(__file__).resolve().parent
def run(args):
    case,goal,region,i,j=args
    cmd=[str(p/('cover.exe' if os.name=='nt' else 'cover')),*map(str,args)]
    t=time.monotonic()
    r=subprocess.run(cmd,cwd=p,capture_output=True,text=True)
    flag=f'PASS case={case} goal={goal} region={region} blocks=[{i},{j}) '
    out=r.stdout.strip()
    ok=(r.returncode==0 and out.split('\n')[-1].startswith(flag) and
        list(map(int,re.findall('block ([0-9]+) cumulative ',out)))==list(range(i,j)))
    print(ok,out.split('\n')[-1] if out else r.stderr[:200],round(time.monotonic()-t,2),flush=True)
    return dict(args=args,ok=ok,exit=r.returncode,stdout=out,stderr=r.stderr)
def main():
    goals=list(map(int,sys.argv[1:3]))
    jobs=int(sys.argv[3])
    tasks=[(c,g,r,i,j) for c,g in enumerate(goals) if g for r,i,j in
        [(0,0,1),(0,1,3),(0,3,6),(0,6,10),(0,10,16),(1,0,16),(2,0,16)]]
    assert len(goals)==2 and tasks
    t=time.monotonic()
    with cf.ThreadPoolExecutor(max_workers=jobs) as pool: rec=list(pool.map(run,tasks))
    dig={f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in
         ('case020.inc','case022.inc','inputs.py','table.h','cover.cpp','batch.py')}
    allok=True
    for c,g in enumerate(goals):
        if not g:continue
        rows=[v for v in rec if v['args'][0]==c]
        ok=all(v['ok'] for v in rows)
        leaves=sum(int(re.search(r'leaves=(\d+)',v['stdout'])[1]) for v in rows if v['ok'])
        data=dict(case=c,goal=g,all_verified=ok,leaves=leaves,sha256=dig,runs=rows)
        (p/f'proof-{c}-{g}.json').write_text(json.dumps(data,indent=2)+'\n')
        print('VERIFIED' if ok else 'INCONCLUSIVE',c,g,leaves,round(time.monotonic()-t,3))
        allok=ok and allok
    if not allok:raise SystemExit(1)
if __name__=='__main__':main()
