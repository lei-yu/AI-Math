from pathlib import Path
import os,sys,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
if not __debug__ or os.getenv('PYTHONOPTIMIZE'):raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
def verify(name):
    def call(args):
        return subprocess.check_output(args,cwd=base,text=True)
    with tempfile.TemporaryDirectory() as out:
        if name.endswith('.py'):
            return name+'\n'+call([sys.executable,'-B',name])
        exe=Path(out)/'program'
        call([os.getenv('CXX','c++'),'-std=c++20','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',name,'-o',str(exe)])
        return name+'\n'+call([str(exe)])
with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS','3'))) as pool:
    for result in pool.map(verify,['check_B4.cpp','mass.cpp','trace.cpp','elastic4.cpp']):
        print(result,flush=True)
print('PASS. Four-ball branch and moment and flux restrictions at a.')
