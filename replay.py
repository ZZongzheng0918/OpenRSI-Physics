"""Local reproduction of the proof of PC-91313. Run with Python 3.12 and Node.js."""
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
for name in ('domino10_center.py', 'profile11_net.py', 'domino10_center_link.py',
             'profile11_check.js', 'profile11_crosscheck.py', 'profile12_dynamics.py'):
    if name == 'profile11_net.py' and not (here/'profile11_net.json').is_file():
        raise FileNotFoundError("missing initial net")
    command = ['node', name] if name.endswith('.js') else [sys.executable, '-I', '-B', name]
    print('Checking', name, flush=True)
    output = subprocess.check_output(command, cwd=here, text=True, encoding='utf-8')
    print(output.strip())
    expected = (here/Path(name).with_suffix('.txt')).read_text(encoding='utf-8')
    if output.strip() != expected.strip():
        raise ArithmeticError('transcript mismatch in ' + name)
print('PASS six local proof checks and transcript comparisons')
