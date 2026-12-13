"""Extract exact integer indices and nearest binary64 coefficients from the frozen submissions."""
import hashlib,json,sys
from decimal import Decimal
from pathlib import Path
root=Path(__file__).resolve().parents[1]
for id,sha in [('020','f1d711747cd975f6c6543a274d4f7759b9fc58531b7ea02e48855a8f97f9781b'),
               ('022','870bee720725752b26b2f5aa4c141b54c6ab39852e4da32f3ddbb79d1fbfb70d')]:
    buf=(root/'submission'/('mu'+id+'.json')).read_bytes()
    if hashlib.sha256(buf).hexdigest()!=sha: raise ValueError("wrong witness")
    q=json.loads(buf,parse_float=Decimal)
    if q['instance']!='H3D-SD-mu'+id or len(q['modes'])!=495:raise ValueError("wrong case")
    def enc(n):
        n=Decimal(n)
        f=float(n)
        if abs(Decimal.from_float(f)-n)>abs(n)*Decimal('1e-15'):raise ValueError(n)
        return f.hex()
    lines=[]
    for o in q['modes']:
        if not (o['beta2']==o['z0']==0 and 0<=o['p']<=2 and 0<=o['q']<=2 and
            0<=o['y0']<=Decimal('1.2') and Decimal('.55')<=o['alpha']<=48 and
            Decimal('1.4')<=o['beta1']<=82 and abs(o['coeff'])<=100000):
            raise ValueError(o)
        lines.append('{%d,%d,%d,%s,%s,%s,%s},'%(
            ['rxx','phi','psi'].index(o['kind']),o['p'],o['q'],
            enc(o['alpha']),enc(o['y0']),enc(o['beta1']),enc(o['coeff'])))
    (root/'tight'/('case'+id+'.inc')).write_text('\n'.join(lines)+'\n',encoding='ascii')
    print(id,sha,len(lines))
