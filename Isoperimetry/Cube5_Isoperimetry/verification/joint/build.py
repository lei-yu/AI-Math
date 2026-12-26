import os, sys, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def build(name):
    cmd=[os.getenv('CXX','c++'), '-std=c++20', '-O3', '-fsanitize=undefined','-fno-sanitize-recover=all', str(Path(__file__).resolve().parent/(name+'.cpp')), '-o',name]
    subprocess.run(cmd,check=True)
    return ' '.join(cmd)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS','4'))) as pool:
        for log in pool.map(build,sys.argv[1:]):print(log,flush=True)
