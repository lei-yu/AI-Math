"""Check the shared compression proof with the three-cube lower section profile."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess,tempfile
if not __debug__:raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
def run(cwd,cmd):
    s=subprocess.run(cmd,cwd=cwd,capture_output=True,text=True)
    if s.returncode:raise RuntimeError((cmd,s.stdout,s.stderr[-1000:]))
    return s.stdout
with tempfile.TemporaryDirectory() as cwd:
    for name in ['mass','compress']:
        cmd=[os.getenv('CXX','c++'),'-std=c++20','-DLOWER_DIM','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',str(base/(name+'.cpp')),'-o',name]
        print('+',' '.join(cmd),flush=True)
        subprocess.run(cmd,cwd=cwd,check=True)
    print(run(cwd,['./mass']),end='',flush=True)
    def check(lr):
        l,r=lr
        cmd=['./compress',str(l),str(r),str(l//3),str((r-l)//50+1)]
        return ' '.join(cmd)+' '+run(cwd,cmd).strip()
    cuts=list(range(50000,66700,500))+[66700]
    with ThreadPoolExecutor(int(os.getenv('JOBS','4'))) as pool:
        for line in pool.map(check,zip(cuts,cuts[1:])):
            print(line,flush=True)
print('PASS. Compression with sections of dimension two or three at b.')
