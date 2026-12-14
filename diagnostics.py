"""Optional diagnostic checks. Requires the pinned check.py in reference/ and SciPy."""
import argparse,hashlib,os,sys,subprocess,tempfile,shutil
from pathlib import Path
base=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
compiler=parser.add_mutually_exclusive_group()
compiler.add_argument('--zig',help='Zig executable (default when --cxx is omitted)')
compiler.add_argument('--cxx',help='C++17 compiler driver, for example g++ or clang++')
parser.add_argument('--reference',type=Path,default=base/'reference')
cfg=parser.parse_args()
driver=cfg.cxx or cfg.zig or 'zig'
found=shutil.which(driver)
if not found:
    parser.error(f'compiler {driver!r} was not found. Use --cxx g++ or --zig /path/to/zig')
# Preserve the driver's basename (clang++ may be a symlink to clang).
compiler_path=os.path.abspath(found)
py=[sys.executable,'-I','-B','-u']
def cmd(p,x,expected=0):
    r=subprocess.run(x,cwd=p,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if r.returncode!=expected:
        print(r.stdout[-600:],r.stderr[-600:])
        raise ArithmeticError((x[1:],r.returncode))
    return r.stdout
def compile_one(folder,name):
    flags=['-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
           '-fno-rtti','-fno-exceptions','-fno-threadsafe-statics']
    binary=name+('.exe' if os.name=='nt' else '')
    if cfg.cxx:
        cmd(folder,[compiler_path,*flags,name+'.cpp','-o',binary])
    else:
        cmd(folder,[compiler_path,'cc','-x','c++',*flags,'-c',name+'.cpp','-o',name+'.o'])
        cmd(folder,[compiler_path,'cc',name+'.o','-o',binary])
with tempfile.TemporaryDirectory(prefix='h3d-test-') as work:
    q=Path(work)
    for tree in ['submission','spline','tight']:
        shutil.copytree(base/tree,q/tree,ignore=shutil.ignore_patterns('*.exe','*.o','*.pdb','__pycache__'))
    src=cfg.reference/'check.py'
    if hashlib.sha256(src.read_bytes()).hexdigest()!='9e1fee98b73671fca057739ff40b91b28276e3aa3deaa5eb00385d48f15961a0':
        raise ArithmeticError('pinned checker digest')
    (q/'reference').mkdir()
    shutil.copyfile(src,q/'reference/check.py')
    t=q/'tight'
    a=q/'spline'
    cmd(t,[*py,'inputs.py'])
    compile_one(t,'probe')
    print(cmd(t,[*py,'check_components.py']),flush=True)
    data=q/'submission/mu020.json'
    data.write_bytes(data.read_bytes()+b' ')
    cmd(t,[*py,'inputs.py'],1)
    print('Changed primal input rejected',flush=True)
    for code in ['020','022']:cmd(a,[*py,'expand.py','b'+code+'.json','upper'+code+'.txt'])
    compile_one(a,'audit')
    print(cmd(a,[*py,'audit.py']),flush=True)
    compile_one(a,'integrate')
    for code,bad in [(20,425000),(22,410000)]:
        # Each proposed upper endpoint lies strictly below a verified lower endpoint.
        text=cmd(a,[*py,'cert.py',f'upper0{code}.txt',str(code),str(bad),'0.003','0.5','20','3'],1)
        if 'inconclusive' not in text:raise ArithmeticError('expected nonpositive sum')
        print(code,'upper control rejected',bad/100000,text.splitlines()[-1],flush=True)
print('DIAGNOSTICS COMPLETE')
