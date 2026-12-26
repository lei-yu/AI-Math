from pathlib import Path
import os,sys,subprocess
if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
    raise RuntimeError('Enable assertions')
for src in ['check_radial','branch','initial','slices','fibers','radial','monotone']:
    print('Checking',src,flush=True)
    subprocess.run([sys.executable,'-B',str(Path(__file__).with_name(src+'.py'))],check=True)
print('PASS. Disk fibers at b and on the three-ball branch.')
