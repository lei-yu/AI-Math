"""Rational check of the one-variable majorants, with directed rounding."""
from math import factorial
from functools import lru_cache
if not __debug__:raise RuntimeError("Run with assertions enabled")
S=10**10
pi=31415926535
def ceil(x,y):return -((-x)//y)
@lru_cache(None)
def hl(d):
 # h(d)=d-sin(2pi*d)/(2pi). Use an upper bound on sin.
 a=min(d,S-d)
 x=2*pi*a//S
 n=13 if d*2<=S else 15
 poly=sum((-1)**(k//2)*x**k*S**(n-k)*(factorial(n)//factorial(k)) for k in range(1,n+1,2))
 sn=ceil(poly*(1 if n==13 else -1),factorial(n)*S**(n-1))+3
 return max(0,d-ceil(sn*S,2*pi if sn>=0 else 2*(pi+1)))
def phi(d,al):
 h=hl(d)
 return ceil(2*(S-h)*S,4*al-2*S+h)
def verify(lo,hi,al,Y,T):
 p=phi(0,al)
 gap=S//5000
 if T:
  k=(225 if lo<690*S//1000 else 227)*S//100-4*(lo-700*S//1000)
  q=191*S//100
  E=((S-gap)*S-(S-Y)*p+k*(S-hi)-q*T)//Y
  M=0
  stop=S
 else:
  k=q=0
  M=((S-gap)*S-(S-Y)*p)//(Y-S+hi)
  E=M
  stop=S//2
  # d>=1/2 gives h>=d
  assert M*(4*al-2*S+S//2)>=2*S*S
 assert E>=p and k>=q
 def rec(l,r,dep=0):
  # upper bound left side at l, lower bound right side at r
  rhs=E*S-(k+M)*r+q*max(0,r-7*S//10)
  if phi(l,al)*S<=rhs:return 1
  assert dep<24,(lo,hi,l,r,E,k,q,T)
  b=(l+r)//2
  return rec(l,b,dep+1)+rec(b,r,dep+1)
 return rec(0,stop)
def test(base,end,y,t=0,start=704):
 n=0
 for i in range(2*start,2*end):
  lo=i*S//2000;hi=lo+S//2000
  al=base*S//1000+7*(lo-710*S//1000)//10
  n+=verify(lo,hi,al,y*S//1000,t*S//1000)
 print('base',base,'range',start,end,'b cap',y,'T cap',t,'leaves',n)

if __name__=='__main__':
 test(914,800,1000,0,684)
 test(902,750,840,0,684)
 test(885,690,615,0,684)
 test(882,700,596,0,690)
 test(881,740,596,0,700)
 test(885,690,840,18,684)
 test(882,700,800,18,690)
 test(881,740,780,12,700)
