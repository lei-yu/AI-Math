from pathlib import Path
import os,sys,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
if not __debug__ or os.getenv('PYTHONOPTIMIZE'):raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
sandbox=tempfile.TemporaryDirectory()
import shutil
shutil.copytree(base,sandbox.name,dirs_exist_ok=True)
base=Path(sandbox.name)
def verify(name):
    def call(args):
        return subprocess.check_output(args,cwd=base,text=True)
    with tempfile.TemporaryDirectory() as out:
        if name.endswith('.py'):
            return name+'\n'+call([sys.executable,'-B',name])
        exe=Path(out)/'program'
        call([os.getenv('CXX','c++'),'-std=c++20','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',name,'-o',str(exe)])
        return name+'\n'+call([str(exe)])

print(verify('envelope.py'),flush=True)
with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS','3'))) as pool:
    for result in pool.map(verify,['verify.py','strip.py','chord5.cpp','anisotropic5.cpp','capsingle.cpp','chord.cpp','singlefast.cpp','doubleall.cpp','nested.cpp']):
        print(result,flush=True)
sandbox.cleanup()
print('PASS. Remaining three-, one- and two-face tests at a.')
