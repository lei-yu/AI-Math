import os,subprocess,sys
from pathlib import Path
if not __debug__ or os.getenv('PYTHONOPTIMIZE'):raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
for name in ['check_first.py','check_first5.py']:
    print(name,flush=True)
    subprocess.run([sys.executable,'-B',name],check=True,cwd=base)
print("PASS. Smallest crossing for n = 4, 5.")
