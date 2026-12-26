"""Check the pinned files and reproduce all deterministic outputs."""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
SRC=ROOT/'submission'
if not __debug__:
    raise RuntimeError('Keep assertions enabled')
for line in (ROOT/'SHA256SUMS').read_text(encoding='utf8').splitlines():
    digest,path=line.split('  ',1)
    if hashlib.sha256((ROOT/path).read_bytes()).hexdigest()!=digest:
        raise ValueError('Content changed: '+path)

names='hessian stronger curvature conformal low modes mixture gaps heat_extra coupling inverse tail angles'.split()
for name in names:
    p='verify_'+name
    print('Running',p,flush=True)
    run=subprocess.run([sys.executable,'-I','-B',p+'.py'],cwd=SRC,
                       capture_output=True,text=True,encoding='utf-8')
    if run.returncode:
        raise RuntimeError(run.stderr)
    target=(SRC/(p+'-output.txt')).read_text(encoding='utf-8-sig')
    if run.stdout.strip()!=target.strip():
        print(run.stdout)
        raise ValueError('Output differs from record: '+p)
    print(run.stdout.strip(),flush=True)
print('Matched all',len(names),'deterministic outputs. Review the written arguments separately.')
