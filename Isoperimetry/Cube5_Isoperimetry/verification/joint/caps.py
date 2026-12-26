from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,os
# Endpoints and excluded moment thresholds in units 1/1000.
zones=[(500,510,150),(510,520,160),(520,530,166),(530,538,170),(538,545,174),(545,550,199),(550,561,233),(561,565,240),(565,570,250),(570,575,255),(575,580,262),(580,583,260),(583,586,262)]
vals=[262,263,264,265,266,267,267,268,269,270,270,271,271,272,273,273,274,274,274,275,275,276,276,276,277,277,278,278,279]
zones+=[(586+i,587+i,k)for i,k in enumerate(vals)]
zones+=[(615,625,280)]+[(q,q+1,280) for q in range(625,639)]+[(639,667,280)]
def run(z):
 l,r,c=z
 cmd=['./compress',str(l*100),str(r*100),str(c*100),str(max(2,(r-l)*2))]
 res=subprocess.run(cmd,text=True,capture_output=True)
 if res.returncode:raise ArithmeticError((cmd,res.stdout[:500],res.stderr[-500:]))
 return ' '.join(cmd)+' '+res.stdout.strip()
def allcaps():
 assert zones[0][0]==500 and zones[-1][1]==667 and all(b==d for (_,b,_),(d,_,_) in zip(zones,zones[1:]))
 with ThreadPoolExecutor(int(os.getenv('JOBS','4'))) as pool:
  for result in pool.map(run,zones):print(result,flush=True)
if __name__=='__main__':allcaps()
