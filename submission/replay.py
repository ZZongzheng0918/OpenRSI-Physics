"""Replay the finite certificates in a private temporary copy of the proof."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version

BASE=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
JOBS="conformal stronger curvature heat_extra coupling inverse angles tail contact mixedband mixed2 mixed3 hessian innerband outer2 outer3 cylinder bands extension triples profiles joint inner4_profiles inner4_g inner4 outer4".split()
def check_files():
    for s in (BASE/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        expected,name=s.split('  ',1)
        p=(BASE/name).resolve()
        if p.parent!=BASE or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:
            raise ValueError(name)
    print("PASS integrity of the proof package",flush=True)
def normal(b):
    # Some old records were produced with the Windows UTF-16 redirection.
    enc="utf-16" if b[:2] in (b'\xff\xfe',b'\xfe\xff') else "utf-8-sig"
    return b.decode(enc).replace("\r\n","\n").strip()
def run(root,job):
    stem='verify_'+job
    p=subprocess.run([sys.executable,'-I','-X','utf8','-B',stem+'.py'],cwd=root,capture_output=True)
    out=normal(p.stdout)
    if p.returncode:
        print(job,out[-500:],normal(p.stderr)[-800:],flush=True)
        raise RuntimeError(job)
    if job=='inner4_profiles':
        f='inner4_profiles.json'
        assert json.loads((root/f).read_bytes())==json.loads((BASE/f).read_bytes())
    recorded=normal((BASE/(stem+'-output.txt')).read_bytes())
    if out!=recorded:
        first=next(((a,b) for a,b in zip(out.splitlines(),recorded.splitlines()) if a!=b),None)
        print('RECORD DIFFERENCE',job,first, len(out),len(recorded),flush=True)
        raise AssertionError(job)
    print('PASS',stem,flush=True)

def main():
    print('Python',sys.version.split()[0],'python-flint',version('python-flint'),'numpy',version('numpy'),flush=True)
    check_files()
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        for p in BASE.iterdir():
            if p.suffix in ('.py','.json') and (p.name.startswith('verify_') or p.suffix=='.json'):
                shutil.copyfile(p,root/p.name)
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures=[pool.submit(run,root,j) for j in JOBS if j!='inner4']
            for f in futures:f.result()
        run(root,'inner4')
        run(root,'contact4')
    print('PASS all',len(JOBS)+1,'replays including profile regeneration')
if __name__=='__main__': main()
