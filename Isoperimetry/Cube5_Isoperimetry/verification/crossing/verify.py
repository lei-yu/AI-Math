"""Five-cube radial support estimate. Run with assertions enabled."""
from math import isqrt,comb,factorial
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from json import loads
if not __debug__:raise ValueError("Assertions must be enabled")
N0=10000;B=10**12
def sqrtlo(x):return F(isqrt((B*B*x.numerator)//x.denominator),B)
def sqrthi(x):return sqrtlo(x)+F(1,B)
# Heat bound
pi=F(314159,10**5);P=F(986,100);z=F(952,1000);m=20
assert pi**2>P and z*(1+P/200+(P/200)**2/2+(P/200)**3/6)>1
assert F(1862,1000)**2/(400*pi)<F(53,1000)**2
assert F(27*27,32**2)*F(113,355)>F(476,1000)**2
assert F(27*113,16*355)>max(F(537,1000),F(1000,1862))
T=sum(z**(i*i+j*j)/(i*i+j*j) for i in range(1-m,m) for j in range(1-m,m) if i or j)
assert (T+8*z**(m*m)/(m*(1-z)))/(2*P)<F(723,1000)**2
def heat(r,u,K):
 if not K:return
 M=F(u,r)
 C=F(53,1000)+F(723,1000)*sqrthi(F(3,2)*(1-M))
 D=F(537,1000)**2*P/(1+sqrthi(1+(F(537,1000)*P*C)**2))
 assert D*(1-F(1288,1000)*(1-M))>=F(K,1000)
def pos(a,b,c):
 return c>=0 and a+b+c>=0 and (a<=0 or b>=0 or -b>=2*a or 4*a*c>=b*b)
@lru_cache(None)
def powers(n,i,j):
 return tuple(sum(comb(k,l)*i**(k-l)*comb(j,l)*(factorial(n)//comb(n,l))
                     for l in range(min(k,j)+1)) for k in range(n+1))
def verify(row):
 l,r,u,v,N,K,C=row
 assert all(type(e) is int for e in [l,r,u,v,N,K,*C]) and 0<u<v<=N0 and l<r and N>0
 al,be,mu,d,ah,*cs=C
 assert mu>=0 and d>=0 and K>=0
 heat(r,u,K)
 n=len(cs)+1;assert n>=4
 zz=10**15
 for H in [l,r]:
  h=F(H,N0)
  for O in [u,v]:
   U=F(O,N0)
   g=(al+ah*(h-1)-mu*h)*U+be+mu*F(476,1000)*sqrtlo(1-U)+d*F(K,1000)*(1-U)-B
   assert g>0 or g==0 and H==O==N0, (l,r,u,v,H,O,float(g/B))
   if g>0:zz=min(zz,int(g))
  for i in range((1862*N+999)//1000):
   for j in range(n+1):
    x=[q*N**(n-k) for k,q in enumerate(powers(n,i,j))]
    a=N0*(mu*x[0]+sum(c*(k-2)*x[k] for k,c in enumerate(cs,1)))
    b=-(al*N0+ah*(H-N0))*x[1]-be*N0*x[4]+d*(N0*x[1]+10*K*(x[3]-2*x[2]+x[1]))+2*H*sum(c*x[k+1] for k,c in enumerate(cs,1))
    c=N0*(B*x[3]-d*x[1]-sum(c*k*x[k] for k,c in enumerate(cs,1)))
    assert pos(a,b,c),(l,r,u,v,H,i,j,a,b,c)
 return zz
rows=loads(Path(__file__).with_name('cert.json').read_text())
hs=sorted(set([10000,10860,11250]+[n for r in rows for n in r[:2]]))
os=sorted(set([3600,8500,10000]+[n for r in rows for n in r[2:4]]))
for l,r in zip(hs,hs[1:]):
 for u,v in zip(os,os[1:]):
  if r<=10860 or u>=8500:assert any(a<=l and b>=r and c<=u and d>=v for a,b,c,d,*_ in rows)
print('Radial boxes',len(rows),'minimum positive corner margin in units 1e-12',min(map(verify,rows)))
