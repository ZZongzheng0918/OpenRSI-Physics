"""Run the independent PC-91296 certificate checks in dependency order."""
from pathlib import Path
import subprocess
import sys

CHECKS = (
    'verify', 'model_check', 'endpoint_check', 'angle_check', 'trial_check',
    'pure_check', 'pure_modes', 'trial_energy_cal', 'trial_energy_rho',
    'return_check', 'return_velocity',
    'ratio96_check', 'pure_el', 'trial_energy_check',
)

def main():
    root = Path(__file__).resolve().parent
    for check in CHECKS:
        print('\n=== ' + check + '.py ===', flush=True)
        subprocess.run([sys.executable, '-I', '-B', str(root / (check + '.py'))],
                       cwd=str(root), check=True)
    print('\nPASS: all 13 main PC-91296 checks and 1 supplementary check')

if __name__ == '__main__':
    main()
