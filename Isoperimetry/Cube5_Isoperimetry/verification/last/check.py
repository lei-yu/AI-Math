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
    for result in pool.map(verify,['constants.py','check_B2.cpp','final5/small.py','final5/cuts.cpp','final5/project.cpp','final5/endpoint.cpp','pde/height.cpp','pair/ends.cpp','pair/last_flux.cpp']):
        print(result,flush=True)
print('PASS. Single-axis, trace and nested-section tests on the last branch.')
