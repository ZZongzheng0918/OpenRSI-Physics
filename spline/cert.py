"""Run the continuum flux integrator across every complete knot cell. Standard library."""
from fractions import Fraction
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,struct,sys,subprocess,os,hashlib,time
p=Path(__file__).resolve().parent
def execute(f,code,target,tol,base,depth,jobs,exe='integrate',label='check'):
    start=time.monotonic()
    n=int((p/f).read_text().splitlines()[0])
    program=str(p/(exe+('.exe' if os.name=='nt' else '')))
    def run(i):
        j=min(n,i+16)
        cmd=[program,f,str(code),str(target),str(tol),str(base),str(depth),str(i),str(j)]
        r=subprocess.run(cmd,cwd=p,capture_output=True,text=True,check=True)
        line=r.stdout.strip().splitlines()[-1];a=line.split()
        if len(a)!=15 or a[0]!='RESULT' or list(map(int,a[1:6]))!=[code,target,i,j,n]:raise ArithmeticError(line)
        return line
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows=list(pool.map(run,range(0,n,16)))
    low=sum(Fraction.from_float(struct.unpack(">d",bytes.fromhex(r.split()[14]))[0]) for r in rows)
    stats=[sum(float(r.split()[k]) for r in rows) for k in range(6,14)]
    print(code,target,'seconds',round(time.monotonic()-start,2),'counts and totals',stats,flush=True)
    print('certified positive' if low>0 else 'inconclusive',low,flush=True)
    data=dict(case=code,goal=target,table=f,tolerance=tol,base=base,depth=depth,
              table_sha256=hashlib.sha256((p/f).read_bytes()).hexdigest(),cells=n,
              positive=low>0,lower=str(low),leaves=int(stats[0]),blocks=rows)
    if label:(p/f'{label}{code}.json').write_text(json.dumps(data,indent=2)+'\n')
    return low>0
if __name__=='__main__':
    if not execute(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),*sys.argv[8:]):
        raise SystemExit(1)
