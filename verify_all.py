"""Replay both mathematical bounds in a clean temporary tree, using only source and witnesses."""
from fractions import Fraction
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

base=Path(__file__).resolve().parent
args=argparse.ArgumentParser(description=__doc__)
args.add_argument('--zig',help='path to Zig (tested with 0.13.0)')
args.add_argument('--cxx',default='c++',help='alternative C++ compiler if --zig is omitted')
args.add_argument('--jobs',type=int,default=3)
args.add_argument('--side',choices=('both','upper','lower'),default='both')
args.add_argument('--opt',choices=('2','3'),default='3')
args.add_argument('--records',type=Path,help='optional new output directory for fresh records')
cfg=args.parse_args()
if cfg.records:cfg.records.mkdir(parents=True,exist_ok=False)
if not 1<=cfg.jobs<=14:raise ValueError('jobs must be in 1..14')
goals=[43044,41682]
upper=[431730,418070]
vf_hash=['51cd27f98f185754ad448d4794f6494c2c3f4ec4700908020c71413c5ab3cd15','8f18e541bee8a094466442612d541927ac92830aa5facaa6bbddd97f54d46fef']
py=[sys.executable,'-I','-B','-u']

def launch(work,cmd):
    print('running',Path(cmd[0]).name,*cmd[1:],flush=True)
    r=subprocess.run(cmd,cwd=work,stdout=subprocess.PIPE,text=True,check=True)
    print(r.stdout.strip(),flush=True)
    return r.stdout

def builds(work,src='cover'):
    flags=['-std=c++17','-O'+cfg.opt,'-ffp-contract=off','-fno-fast-math',
           '-fno-rtti','-fno-exceptions','-fno-threadsafe-statics']
    binary=src+('.exe' if os.name=='nt' else '')
    if cfg.zig:
        zig=shutil.which(cfg.zig)
        if not zig:raise FileNotFoundError(cfg.zig)
        zig=str(Path(zig).resolve())
        launch(work,[zig,'cc','-x','c++',*flags,'-c',src+'.cpp','-o',src+'.o'])
        launch(work,[zig,'cc',src+'.o','-o',binary])
    else:
        launch(work,[cfg.cxx,*flags,src+'.cpp','-o',binary])

def lower_run(tmp):
    shutil.copytree(base/'submission',tmp/'submission')
    dest=tmp/'tight'
    dest.mkdir()
    for f in ('inputs.py','batch.py','cover.cpp','table.h'):
        shutil.copyfile(base/'tight'/f,dest/f)
    launch(dest,[*py,'inputs.py'])
    builds(dest)
    launch(dest,[*py,'batch.py',*map(str,goals),str(cfg.jobs)])
    for c,g in enumerate(goals):
        record=json.loads((dest/f'proof-{c}-{g}.json').read_text())
        blocks=[]
        for item in record['runs']:
            ident,val,reg,left,right=item['args']
            if ident!=c or val!=g or not item['ok'] or item['exit']!=0:
                raise ArithmeticError('unsuccessful box replay')
            blocks.extend((reg,b) for b in range(left,right))
        if sorted(blocks)!=[(r,b) for r in range(3) for b in range(16)]:
            raise ArithmeticError('missing or overlapping strips')
        if not record['all_verified']:raise ArithmeticError('coverage failure')
        if cfg.records:shutil.copyfile(dest/f'proof-{c}-{g}.json',cfg.records/f'lower{c}.json')
        print('LOWER PASS',c,g/10000,record['leaves'],'leaves',flush=True)


def upper_run(tmp):
    dest=tmp/'spline'
    dest.mkdir()
    for f in ('expand.py','integrate.cpp','cert.py','b020.json','b022.json'):
        shutil.copyfile(base/'spline'/f,dest/f)
    builds(dest,'integrate')
    for c,code in enumerate((20,22)):
        if hashlib.sha256((dest/f'b0{code}.json').read_bytes()).hexdigest()!=vf_hash[c]:
            raise ArithmeticError('changed weak test')
        table=f'upper0{code}.txt'
        launch(dest,[*py,'expand.py',f'b0{code}.json',table])
        launch(dest,[*py,'cert.py',table,str(code),str(upper[c]),'0.000155','0.5','26',str(cfg.jobs)])
        path=dest/f'check{code}.json'
        record=json.loads(path.read_text())
        rows=[s.split() for s in record['blocks']]
        if record['cells']!=504 or sorted(i for row in rows for i in range(int(row[3]),int(row[4])))!=list(range(504)):
            raise ArithmeticError('incomplete upper certificate')
        if not record['positive'] or Fraction(record['lower'])<=0 or record['goal']!=upper[c]:
            raise ArithmeticError('no separation')
        if cfg.records:shutil.copyfile(path,cfg.records/f'upper{c}.json')
        print('UPPER PASS',code,upper[c]/100000,record['leaves'],'leaves',flush=True)

if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='h3d-') as temp:
        if cfg.side!='upper':lower_run(Path(temp))
        if cfg.side!='lower':upper_run(Path(temp))
    if cfg.side=='both':
        for lower,up in zip(goals,upper):
            if not 10*lower<up or 1000*up>1003*10*lower:raise ArithmeticError('gap')
            print('BRACKET',lower/10000,up/100000,'relative width',Fraction(up-10*lower,10*lower))
    print('REPLAY COMPLETE',cfg.side)
