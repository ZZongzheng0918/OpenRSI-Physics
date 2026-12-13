"""Offline reproduction. No SciPy or NumPy is needed to verify the archived witnesses."""
from pathlib import Path
import sys, subprocess, hashlib
ROOT=Path(__file__).resolve().parent

def run(name,*args):
    print('$ python -I -B',name,*args,flush=True)
    job=subprocess.run([sys.executable,'-I','-B',name,*args],cwd=ROOT,
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding='utf-8')
    print(job.stdout.rstrip(),flush=True)
    job.check_returncode()
    return job.stdout

def main():
    import flint
    print('Python',sys.version.split()[0],'python-flint',flint.__version__,flush=True)
    files=sorted(str(f.relative_to(ROOT).as_posix()) for f in (ROOT/'certificates').glob('*.json'))
    if not files: raise ValueError('missing certificates')
    for f in files: print(hashlib.sha256((ROOT/f).read_bytes()).hexdigest(),f)
    run('solver/certify.py',*files)
    run('solver/integer_check.py','certificates/tight.json','certificates/pendulum.json')
    run('solver/test_solver.py')
    if run('checks.py').strip()!=(ROOT/'checks.txt').read_text().strip():
        raise ValueError('exact diagnostic mismatch')
    run('experiment.py')
    print('REPLAY PASS',len(files),'certificates')

if __name__=='__main__': main()
