"""Reproduce all finite inequalities used in the four-cube manuscript."""
import os
import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parent
tests = """
first/check_first.py
multislice/certify.py
angle/check_angle.cpp
mid/check_middle.py
cusp/check_cusp.py
multislice/heat_check.py
radial/verify_radial.py
cross/edges.cpp
multislice/weighted_check.py
mid/endpoint_trace.cpp
cusp/check_last.py
multislice/projection.cpp
cusp/trace_control.py
finalgap/last_flux.cpp
""".split()

def check(item):
    src = root / item
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    with TemporaryDirectory() as work:
        if src.suffix == ".py":
            cmd=[sys.executable, str(src)]
        else:
            exe = str(Path(work) / "test")
            flags = ["-std=c++17","-O3","-fsanitize=undefined","-fno-sanitize-recover=all"]
            if item.startswith("finalgap/") and os.getenv("USE_OMP") == "1":
                flags.append("-fopenmp")
                env.setdefault("OMP_NUM_THREADS", "3")
            subprocess.run([os.getenv("CXX","g++"),*flags,str(src),"-o",exe],check=True,env=env)
            cmd=[exe]
        run = subprocess.run(cmd,cwd=src.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                             text=True,env=env)
        if run.returncode:
            raise RuntimeError(item+" failed\n"+run.stdout)
        return "=== "+item+" ===\n"+run.stdout.strip()+"\nPASS\n"

if __name__ == "__main__":
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        raise SystemExit("Rerun without Python optimization. Assertions are needed.")
    import numpy
    print("Python",sys.version.split()[0]," NumPy",numpy.__version__,flush=True)
    print(subprocess.check_output([os.getenv("CXX","g++"),"--version"],text=True).splitlines()[0],flush=True)
    with ThreadPoolExecutor(max_workers=int(os.getenv("JOBS","2"))) as pool:
        for result in pool.map(check,tests):
            print(result,flush=True)
    print("All",len(tests),"checks passed.")
