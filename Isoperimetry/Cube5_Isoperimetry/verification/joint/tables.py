"""Recreate the supporting polygons. Run in a fresh scratch directory."""
from pathlib import Path
import subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
here=Path(__file__).resolve().parent
data=here/'data'
families={2:(32,32),3:(24,48)}
scales=(2,4,6,8,10,12,14,16,20,24)
keys=(224,203,232,344,324,225,242,214,304,213,303,315)
Q=10**8
def charges(f,k):
    return [round(Fraction(w*k*10**6,24)) for w in families[f]]
def table(p):
    w=list(map(int,Path(p).read_text().split()))
    assert len(w)==401
    return w
def command(cmd):
    path=Path.cwd()/cmd[0]
    result=subprocess.run([str(path),*map(str,cmd[1:])],check=True,stdout=subprocess.PIPE,text=True)
    if result.stdout: return result.stdout.strip()
    return 'OK'
def verify3(item):
    f,k=item
    name=f'{f}_{k}'
    a,b=charges(f,k)
    cmds=[['gen3',a,b,30000,data/'trial'/name,Path('raw')/name]]
    if k in (4,6,8,10,12,14):
        for m in (1,2):
            nm=f'{m}_{name}'
            cmds.append(['genord',a,b,3-2*m,22000,data/'otrial'/nm,Path('ordered')/nm])
    log=[command(row) for row in cmds]
    proposals=table(data/'p3'/name)
    assert proposals[0]==0 and min(proposals)>=0
    assert all(2*y>=x+z for x,y,z in zip(proposals,proposals[1:],proposals[2:]))
    checked=[table(cmd[-1]) for cmd in cmds]
    for i in range(400):
        assert any(row[i]>=proposals[i] and row[i+1]>=proposals[i+1] for row in checked),(name,i)
    (Path('p3')/name).write_text(''.join(f'{y}\n' for y in proposals))
    return '\n'.join([name,*log,'400 segments certified'])
def verify4(item):
    key,k=item
    f,j=divmod(key,100)
    name=f'{f}{k:02d}_L_{j:02d}'
    a,b=charges(f,k)
    w,v=round(Fraction((j//10)*a,4)),round(Fraction((j%10)*b,4))
    folder,tol=('ask4',6600) if (data/'ask4'/name).exists() else ('tar4',8200)
    out=Path('q4')/name
    log=command(['gen4',f,k,w,v,1,tol,'p3',data/folder/name,out])
    return name+' '+log,' '.join(map(str,[name,a,b,w,v]+table(out)))
def rays(k):
    fil=Path('ldy')/f'3_{k}'
    command(['linesy',3,k,3200,160,fil])
    return f'{fil} 3200 verified lines'
def tables(pool):
    for d in ('p3','raw','ordered','q4','ldy'): Path(d).mkdir(exist_ok=True)
    for result in pool.map(verify3,[(f,k) for f in families for k in scales]):print(result,flush=True)
    for result in pool.map(rays,scales): print(result,flush=True)
    with open('prices.tab','w') as f:
        for log,row in pool.map(verify4,[(key,k) for key in keys for k in (8,6,4)]):
            print(log,flush=True)
            print(row,file=f)
if __name__=='__main__':
    assert __debug__
    with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS','4'))) as pool:
        tables(pool)
