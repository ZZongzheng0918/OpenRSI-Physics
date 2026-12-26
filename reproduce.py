"""Run from an extracted copy. Uses no network or external data."""
from pathlib import Path
import hashlib
import subprocess
import sys

root = Path(__file__).resolve().parent
lines = (root/'SHA256SUMS').read_text(encoding='utf-8').splitlines()
for line in lines:
    expected, name = line.split('  ',1)
    path = (root / name).resolve()
    if root not in path.parents or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError('invalid file: '+name)
print(f'Checksums verified for {len(lines)} files',flush=True)
for file in ('algebra','source_test','warm_wave','adversarial','delay','waterbag'):
    out = subprocess.run([sys.executable,'-I','-B',str(root/'checks'/(file+'.py'))],
                         cwd=root, text=True, capture_output=True)
    if out.returncode or not out.stdout.strip().endswith('PASS'):
        raise SystemExit(out.stdout+'\n'+out.stderr)
    print(file, 'PASS')
    for item in out.stdout.splitlines():
        if item.startswith(('last rates','maximum','Exact','Warm','Ball')):
            print(' ',item)
print('All six checks passed. No official checker exists for this expert task.')
