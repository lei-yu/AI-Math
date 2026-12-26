"""Finite proof at the B3-B2 crossing. No optimizer is required."""
import sys, os, subprocess, tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import build, tables, caps
def run(command):
    print('+',' '.join(map(str,command)),flush=True)
    subprocess.run(list(map(str,command)),check=True)
def high():
    run(['./large',500,667,100000,125,280,100000,75,18000])
    run(['./large',580,615,100000,145,280,100000,65,18000,90])
def low():
    run(['./none','prices.tab',550,667,100000,200000])
    for l,r,t,T,step,cut in [(500,575,0,75,100000,60000),(575,580,0,75,50000,35000),(615,667,0,75,100000,60000),
                              (580,615,0,44,100000,60000),(580,615,44,75,50000,35000)]:
        run(['./small',l,r,step,t,T,step,100000,step,cut])
def main():
    if not __debug__:raise RuntimeError('Assertions required')
    print(sys.version,flush=True)
    run([os.getenv('CXX','c++'),'--version'])
    with tempfile.TemporaryDirectory() as tmp:
        current=os.getcwd()
        try:
            os.chdir(tmp)
            with ThreadPoolExecutor(int(os.getenv('JOBS','4'))) as pool:
                for line in pool.map(build.build,['mass','compress','gen3','genord','linesy','gen4','none','large','small']):
                    print(line,flush=True)
                run(['./mass'])
                run([sys.executable,Path(__file__).resolve().parent/'tiny.py'])
                caps.allcaps()
                tables.tables(pool)
                high()
                low()
        finally: os.chdir(current)
    print('PASS. All finite checks in the joint comparison succeeded.')
if __name__=='__main__':main()
