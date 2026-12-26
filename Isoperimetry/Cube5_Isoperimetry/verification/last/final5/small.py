from math import isqrt
B=10**8
V=31830989
def up(a,b):return (a+b-1)//b
def cb(x):
 a,b=0,100*B
 while b-a>1:
  t=(a+b)//2
  if t**3<=x:a=t
  else:b=t
 return a
v=31830988
L4=isqrt(isqrt(8*v*B**3))
lim=13000
M=19*B//10
n=10_000
table=[]
for k in range(11750):
 a=k*B//n
 b=a+B//n
 if a**4>=M*B**3:break
 j=min(L4,cb(9*v*B**3//(2*b)),B**2//b,B**4//b**3)
 h=B-a**4//(B**2*M)
 table.append((a,b,j,h))
r=[(k,k+100) for k in range(0,1000,100)]+[(k,k+1000) for k in range(1000,10000,1000)]+[(k,k+10000) for k in range(10000,100000,10000)]+[(k,k+100000) for k in range(100000,1500000,100000)]
worst=B
for l,u in r:
 area=0
 for a,b,j,h in table:
  if 10*b**4<=13*l*B**3:continue
  d=up(10*b,13)
  if a:d=min(d,up(u*B**3,a**3))
  e=j-d-up(b,2)
  assert e>0
  area+=up(4*h*B,e)
 L=B-up(B**2,M)-up(V*100*area,333*n*B)
 area=0
 for k in range(lim):
  z=k*B//n
  den=L4*isqrt(isqrt(z**3*B))//B
  top=(isqrt(isqrt(u*B**3))+1)*(2*B+z)
  ratio=B if not den else min(B,up(top,2*den))
  area+=B-isqrt(B**2-ratio**2)
 K=up(area*V,n*B)
 E=10_000*B*L-13000*u*L-5662*u*B
 worst=min(worst,(E-10_000*B*K)//(10_000*B))
 print(l,u,L,K,worst)
 assert E>10_000*B*K
