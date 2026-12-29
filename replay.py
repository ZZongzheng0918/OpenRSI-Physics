"""Run verification from this directory without Python optimization flags."""
from pathlib import Path
import sys
import subprocess

root = Path(__file__).resolve().parent
checks = ["large_check.py","unified9_check.py","unified9_aux.py","unified12_check.py","uniform13_check.py","uniform14_check.py","uniform15_check.py","uniform16_check.py","advance18_check.py"]
output = []
for check in checks:
    proc = subprocess.run([sys.executable, '-I', '-B', check],
                          cwd=root, stdout=subprocess.PIPE, check=True)
    output.append('## '+check+'\n'+proc.stdout.decode('utf-8').replace('\r\n','\n').rstrip())
report = '\n\n'.join(output)+'\n'
if sys.argv[1:] == ['--record']:
    (root/'check_output.txt').write_text(report, encoding='utf-8', newline='\n')
elif sys.argv[1:]:
    raise SystemExit('usage: python -I -B replay.py')
elif report != (root/'check_output.txt').read_text(encoding='utf-8'):
    print(report)
    raise SystemExit('output differs from check_output.txt')
print('PASS', len(checks), 'verification scripts')
