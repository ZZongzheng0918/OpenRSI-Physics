"""Optional regression checks for side results in the appended research notes."""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parent))
from replay import run,BASE
JOBS="bridge gapbounds uniform gaps low lowmodes mixture modes".split()
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=4) as pool:
        for f in [pool.submit(run,BASE,j) for j in JOBS]: f.result()
    print('PASS eight historical auxiliary checks')
