"""Optional check of coefficient provenance. Verification proper reads only submission/mu*.json."""
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
for code,goal in [('020','4.3050'),('022','4.1690')]:
    def modes(path):return json.loads((root/path).read_bytes())['modes']
    ctrl=modes(f'study/control{code}.json')
    lifted=modes(f'study/lift{code}_{goal}.json')
    cert=modes(f'submission/mu{code}.json')
    if (len(ctrl),len(lifted),len(cert))!=(375,495,495):raise ArithmeticError('counts')
    for i,(a,b) in enumerate(zip(lifted,cert)):
        d=ctrl[i] if i<375 else dict(a,coeff=0.)
        if dict(d,coeff=0)!=dict(a,coeff=0):raise ArithmeticError('index')
        c=a['coeff']*.92+d['coeff']*.08
        if dict(a,coeff=c)!=b:raise ArithmeticError((code,i,c,b['coeff']))
    print(code,'all 495 amplitudes agree')
