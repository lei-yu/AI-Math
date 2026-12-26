"""Two-dimensional slice estimates. Integer arithmetic throughout; no dependencies."""
from math import isqrt
if not __debug__: raise RuntimeError("Run with assertions enabled")
S=10**10
L=31415926535
P=31415926536
def f(x):return x*S//1000
def prof(x):return min(S,isqrt(L*min(x,S-x)))
def ceil(a,b):return -((-a)//b)
def min_gap(k,l,h):
 # bound k*m -sqrt(pi*m), k scaled by S, m in [l/S,h/S].
 if k<=0 or 4*k*k*h<=P*S*S: v=h
 elif 4*k*k*l>=P*S*S:v=l
 else:return -(P*S//(4*k)+1)
 return k*v//S-isqrt(P*v)-1
def line(x,y,A,B):
 # A,B scaled by S. An exact affine function, downward round intercept & slope.
 assert 0<=A<=prof(x) and 0<=B<=prof(y) and x<y
 return (A*y-B*x)//(y-x), (B-A)*S//(y-x)
def integ(x,y,A,B,l,h,n):
 # integral lower sum on [l,h] for line through (x,A),(y,B)
 if h<=l: return 0
 assert 0<=x<=l<h<=y<=S
 d=y-x
 def at(z):
  den=prof(z)*d
  if not den:return 0
  q=ceil((A*(y-z)+B*(z-x))*S,den)
  return isqrt(max(0,S*S-q*q))
 # ratio on each subinterval is at most larger of endpoint ratios
 Z=l;t=at(Z);sum0=0
 for j in range(1,n+1):
  W=l+(h-l)*j//n;w=at(W)
  sum0+=(W-Z)*min(t,w)
  Z=W;t=w
 return sum0//S
def single(x,X,y,Y,l,h,limit,res):
 # x<=a<=X, y<=b<=Y
 if y-X>isqrt(h*P)+1+limit:return y-X-(isqrt(h*P)+1+limit)
 opts=[(1000,1000),(950,1000),(1000,950),(850,1000),(1000,850),(980,1000),(1000,980),(750,1000),(950,950),(850,950),(950,850),(1000,650),(650,1000)]
 best=-10*S
 for ax,by in opts:
  A=prof(x)*ax//1000;B=prof(Y)*by//1000
  e,k=line(x,Y,A,B)
  base=e+max(min_gap(k,l,h)-limit,min(k*l,k*h)//S-9994*S//10000)
  if base+y-X<=0:continue
  v=base+integ(x,Y,A,B,X,y,res)
  if v>0:return v
  best=max(best,v)
 return best
def double(x,X,y,Y,l,h,t,res):
 # x<=w<=X, y<=b<=Y. T>=t. Ignore endpoint a<=.004.
 assert 0<x<=X<y<=Y
 best=-10*S
 opts=[(750,975),(850,940),(920,900),(950,800),(700,995),(600,1000),(820,975),(700,950),(850,880),(900,850),(980,770),(995,700),(970,600),(980,500),(975,300),(980,0),(800,1000),(1000,900),(650,985),(550,980),(800,950),(950,950)]
 for r,b in opts:
  C=prof(X)*r//1000
  A=prof(x)*r//1000
  B=prof(Y)*b//1000
  e1,k1=line(0,X,0,C)
  e2,k2=line(x,Y,A,B)
  if k1<k2:continue
  v=(3*e1+7*e2)//10+(k1-k2)*t//S+min_gap(k2,l,h)-f(5)
  if v+x-f(4)+y-X<=0: continue
  v+=integ(0,X,0,C,f(4),x,res)+integ(x,Y,A,B,X,y,res)
  if v>0:return v
  best=max(best,v)
 return best
def test(fun,a,A,b,B,l,h,t):
 num=0;gap=S
 def rec(x,X,y,Y,dep=0):
  nonlocal num,gap
  res=24 if dep<10 else 64 if dep<15 else 160 if dep<20 else 512
  z=fun(x,X,y,Y,f(l),f(h),f(t),res)
  if z>0:
   num+=1;gap=min(gap,z);return
  assert dep<34,(fun.__name__,l,h,x,X,y,Y,z)
  if X-x>=Y-y:
   w=(x+X)//2
   rec(x,w,y,Y,dep+1);rec(w,X,y,Y,dep+1)
  else:
   w=(y+Y)//2
   rec(x,X,y,w,dep+1);rec(x,X,w,Y,dep+1)
 rec(f(a),f(A),f(b),f(B))
 print(fun.__name__,a,A,b,B,l,h,t,'leaves',num,'minimum integer gap',gap,flush=True)

if __name__=='__main__':
 test(single,0,316,840,1000,200,312,8)
 test(single,0,316,840,1000,312,316,8)
 test(single,0,310,800,840,260,310,5)
 test(single,0,300,780,800,260,300,5)
 test(single,4,316,615,840,310,316,5)
 test(single,4,310,596,800,260,310,5)
 test(double,60,452,615,840,310,316,18)
 test(double,60,443,596,800,300,310,18)
 test(double,40,429,596,780,260,300,12)
