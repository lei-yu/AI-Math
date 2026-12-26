"""Independent verification of the radial dual certificates using exact arithmetic."""
from fractions import Fraction as F
from math import isqrt,comb,lcm,factorial
import json
from pathlib import Path
if not __debug__:raise RuntimeError("Run with assertions enabled")
pi=F(31415926535,10**10)
def sqrtlow(x):return F(isqrt(int(x*10**24)),10**12)
def read():
 raw=json.loads(Path(__file__).with_name('weights.json').read_text())
 assert len(raw)>0
 for group in raw:
  assert len(group)==2
  for line in group:
   assert len(line)==2
   for row in line:
    assert len(row)==12 and all(type(a)==int for a in row) and min(row[0],row[2])>=0
 return [[[[F(a,10**10) for a in row] for row in line] for line in group] for group in raw]
class Poly:
 def __init__(self,c):
  self.c=c if isinstance(c,dict) else {(0,0):F(c)}
 def __add__(self,b):
  if not isinstance(b,Poly): b=Poly(b)
  c=self.c.copy()
  for k,v in b.c.items(): c[k]=c.get(k,0)+v
  return Poly(c)
 __radd__=__add__
 def __neg__(self): return Poly({k:-v for k,v in self.c.items()})
 def __sub__(self,b):return self+(-b)
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  if not isinstance(b,Poly):b=Poly(b)
  c={}
  for (i,j),v in self.c.items():
   for (a,d),w in b.c.items():c[i+a,j+d]=c.get((i+a,j+d),0)+v*w
  return Poly(c)
 __rmul__=__mul__
 def __pow__(self,n):
  assert type(n)==int and n>=0
  a=Poly(1)
  for _ in range(n):a=a*self
  return a
 def xd(self):return Poly({(i,j):v*i for (i,j),v in self.c.items()})
 def bern(self,n,m):
  assert all(i<=n and j<=m for i,j in self.c)
  den=lcm(*(v.denominator for v in self.c.values()))
  C=[[0]*(m+1) for i in range(n+1)]
  for (i,j),v in self.c.items():
   C[i][j]=int(den*v)*(factorial(n)//comb(n,i))*(factorial(m)//comb(m,j))
  A=[[sum(comb(a,i)*C[i][j] for i in range(a+1)) for j in range(m+1)] for a in range(n+1)]
  B=[[sum(comb(b,j)*A[i][j] for j in range(b+1)) for b in range(m+1)] for i in range(n+1)]
  return B,den*factorial(n)*factorial(m)
X=Poly({(1,0):F(1)});Y=Poly({(0,1):F(1)})
def split(row):
 l=[];r=[]
 for j in range(len(row)-1,-1,-1):
  l.append(row[0]<<j);r.append(row[-1]<<j)
  row=[a+b for a,b in zip(row,row[1:])]
 return l,r[::-1]
def pos(B,depth=0):
 if min(map(min,B))>=0:return 1
 assert min(B[0][0],B[0][-1],B[-1][0],B[-1][-1])>=0 and depth<50,depth
 left,right=zip(*(split(row) for row in B))
 return pos(list(zip(*left)),depth+1)+pos(list(zip(*right)),depth+1)
D0=F(18,100);D1=F(223,1000);T=F(7,10)
def point(row,D,theta):
 z=F(307,100)*X;y=z+(4-z)*Y;s=F(1,4)*z**2
 V=s+F(9,20)*s**2-F(1,10)*s**3
 G=1+F(9,10)*s-F(3,10)*s**2
 p=[Poly(1),F(307,150)*X-1]
 for _ in range(6):p.append(2*(F(307,150)*X-1)*p[-1]-p[-2])
 C=[y**2,y,Poly(1),z**2*y]
 C+=[v*(2*y**2-z**2-z**2*y)+v.xd()*(y**2-z**2) for v in p]
 assert len(C)==len(row)
 B=sum(a*b for a,b in zip(C,row))-D*G**2*y*(y**2-z**2)-y*(2*theta*V-V**2)
 return pos(B.bern(13,3)[0])
def cert(group,l,r,x,y,offset,extra):
 h=l+(r-l)*X;U=x+(y-x)*Y
 p=(1-Y)*sqrtlow(pi*(1-x))+Y*sqrtlow(pi*(1-y))+extra
 D=(offset+F(7,10)*(U-F(71,100)))*(F(81,64)/pi**2)*h**2
 t=(D-D0)* (1/(D1-D0))
 terms=[h**2,U*h,U*h-F(4,9)*p,h**3]
 def L(j):
  c=[(1-t)*group[0][j][k]+t*group[1][j][k] for k in range(4)]
  return sum(a*b for a,b in zip(c,terms))
 G=L(0)
 B=(L(1)-G)*(1/T)
 gr,gd=G.bern(5,2);br,bd=B.bern(5,2)
 # At each Bernstein index the final quadratic in the mean
 # is upper bounded by its unrestricted maximum.
 return max(F(gr[i][j],gd)+F(br[i][j],bd)**2/(4*(l+(r-l)*F(i,5))) for i in range(6) for j in range(3))
def cover(groups,x,y,off,delta):
 x=F(x,1000);y=F(y,1000);off=F(off,1000);delta=F(delta,1000)
 def scaling(h,u):return (off+F(7,10)*(u-F(71,100)))*F(81,64)*h*h/pi**2
 l=F(130,100) if y<=F(72,100) else F(128,100);r=F(4,3)
 assert D0<=scaling(l,x)<=scaling(r,y)<=D1
 intervals=[]
 def rec(l,r,x,y,dep=0):
  v,k=min((cert(w,l,r,x,y,off,delta),i) for i,w in enumerate(groups))
  if v<-F(1,20000):
   intervals.append((l,r,x,y,k,v))
   return
  assert dep<18,(l,r,x,y,k,float(v))
  if r-l>y-x:
   m=(l+r)/2; rec(l,m,x,y,dep+1);rec(m,r,x,y,dep+1)
  else:
   m=(x+y)/2; rec(l,r,x,m,dep+1);rec(l,r,m,y,dep+1)
 rec(l,r,x,y)
 gap=-max(w[-1] for w in intervals)
 print('parameter range',x,y,off,delta,'leaves',len(intervals),'groups',[sum(row[-2]==k for row in intervals) for k in range(len(groups))],'margin times 10^9 rounded down',int(gap*10**9),flush=True)
 return intervals

if __name__=='__main__':
 groups=read()
 for k,w in enumerate(groups):
  print('pointwise group',k+1,'leaves',[point(w[i][j],D,theta) for i,D in enumerate([D0,D1]) for j,theta in enumerate([F(0),T])],flush=True)
 cover(groups,684,690,885,0)
 cover(groups,690,700,882,0)
 cover(groups,700,720,881,0)
 cover(groups,720,740,881,0)
 cover(groups,684,720,902,5)
 cover(groups,720,740,902,5)
 cover(groups,740,750,902,0)
 cover(groups,684,720,914,8)
 cover(groups,720,750,914,8)
 cover(groups,750,800,914,0)
