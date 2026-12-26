from fractions import Fraction as f
from itertools import product
u=f(7,30)
k=f(3,100)
def g(t):
 if t<=k:return -f(24,10000)
 return min(f(32,100)*(t-k),f(11,1000),f(72,1000)-f(32,100)*t)
for n,s in [(3,f(2,3)),(4,f(2,3)),(5,f(1))]:
 A=[]
 for p in product((0,k,u),repeat=n-1):
  t=s-sum(p)
  if 0<=t<=u:
   A.append((sum(map(g,p))+g(t),p,t))
 print(n,min(A))
 assert min(A)[0]>0
