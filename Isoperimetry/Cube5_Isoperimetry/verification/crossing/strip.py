"""Integer verification for the one-dimensional strip estimate."""
from math import comb,isqrt,lcm
from fractions import Fraction as F
if not __debug__:raise ValueError('Enable assertions')
# H = A B as a polynomial in (t,y).
A={(0,1):1,(1,0):2,(2,0):1,(2,1):-1}
B={(0,3):1,(0,2):1,(1,1):2,(1,2):2,(1,3):-2,(2,0):2,(2,1):3,(2,2):-3,(3,0):2,(3,2):-4,(3,3):2,(4,0):2,(4,1):-5,(4,2):4,(4,3):-1}
def mul(a,b):
 d={}
 for (j,k),v in a.items():
  for (r,s),w in b.items(): d[j+r,k+s]=d.get((j+r,k+s),0)+v*w
 return {p:q for p,q in d.items() if q}
def add(*ps):
 d={}
 for a in ps:
  for p,v in a.items():d[p]=d.get(p,0)+v
 return {p:q for p,q in d.items() if q}
def scale(a,k):return {p:q*k for p,q in a.items()}
def powp(a,k):
 v={(0,0):1}
 for _ in range(k):v=mul(v,a)
 return v
def basis(n,k,l=0,u=1,d=1):
 # binomial n powers, after t=(l+(u-l)r)/d
 S=lcm(*(comb(n,i) for i in range(k+1)))
 return S*d**k,[[d**(k-m)*sum(comb(m,b)*l**(m-b)*(u-l)**b*comb(i,b)*(S//comb(n,b)) for b in range(m+1)) for m in range(k+1)] for i in range(n+1)]
def bern(p,n,m,l=0,u=1,d=1):
 K,a=basis(n,max(i for i,j in p),l,u,d);L,b=basis(m,max(j for i,j in p))
 return K*L,[[sum(v*r[i]*s[j] for (i,j),v in p.items()) for s in b] for r in a]
H=mul(A,B)
O={(0,0):1}; t={(1,0):1};y={(0,1):1}
P={(0,1):10,(0,2):10,(1,0):20,(1,1):20,(1,2):-10,(2,0):67,(2,1):-100,(2,2):60,(2,3):-20,(3,0):12,(3,1):-10}
p=add(scale(mul(H,add(O,y)),100),scale(mul(y,powp(P,2)),-1))
assert min(j for j,k in p)==2
assert min(map(min,bern({(j-2,k):v for (j,k),v in p.items()},4,7)[1]))>=0
pi=F(355,113)
assert F(553*16,30)/pi-F(227*16,40)>=F(308,100)
assert F(28*16,15)/pi-F(11*16,20)>=F(70,100)
# Bernstein and Jensen on 1/4<=t<=1
def large(n,m):
 G,hh=bern(H,n,m,1,4,4)
 L,bb=bern({(0,0):100,(1,0):300,(2,0):355,(3,0):90},n,0,1,4,4)
 # Beta integral m!/(j!*(m-j)!) Beta(j+3/2,m-j+3/2)
 W=[(2*j+1)*comb(2*j,j)*(2*(m-j)+1)*comb(2*(m-j),m-j) for j in range(m+1)]
 V=sum(W);S=10**11
 for i in range(n+1):
  if min(hh[i])<0:return False
  a=sum(isqrt((c*S*S)//G)*w for c,w in zip(hh[i],W))
  if a*200*L<V*S*bb[i][0]:
   print('failed',i,n,m,a/V/S,bb[i][0]/(200*L));return False
 return True
if __name__=='__main__':assert large(100,180)
def split(c):
 v=list(c);l=[];r=[];n=len(c)
 for j in range(n):
  l.append(v[0]<<(n-1-j));r.append(v[-1]<<(n-1-j))
  v=[a+b for a,b in zip(v,v[1:])]
 return l,r[::-1]
def test(C,i=0):
 if min(map(min,C))>=0:return 1
 if i>24:raise ValueError('Insufficient subdivision')
 D=[split(v) for v in zip(*C)]
 return sum(test([v[j] for v in D],i+1) for j in (0,1))
def run():
 D=add(O,t,powp(t,2))
 # L=sqrt(1.1), .05 .027 .04
 assert 10488**2<=110000000<=10489**2
 assert F(10488,10000)*F(1069,1000)>(1+F(27,1000)*F(1069,1000))**4
 assert F(918,1000)*(1+F(27,1000)*F(1069,1000))**3<=1
 assert F(40,1000)/F(10489,10000)>=F(381,10000)
 for l,u,b,c in [(0,1,308,70),(1,4,355,90)]:
  W=scale(mul(powp(add(O,scale(t,-1)),2),{(0,0):100,(1,0):300,(2,0):b,(3,0):c}),F(27,25600))
  # D times E/L >= W + .0381 t^3 D
  E=add(W,scale(mul(D,powp(t,3)),F(381,10000)))
  # E*L>=.027
  lower=add(scale(E,F(10488,10000)),scale(D,F(-27,1000)))
  def make(p):
   f=lcm(*(v.denominator for v in p.values()))
   return test(bern({z:int(v*f) for z,v in p.items()},5,4,l,u,4)[1])
  T=scale(mul(powp(add(O,scale(t,-1)),2),mul(powp(add(t,scale(O,2)),2),powp(add(O,scale(t,2)),2))),F(27,1024))
  G=add(mul(W,powp(add(O,t),3)),scale(mul(T,D),-1))
  m=max(i for i,j in G);assert min(map(min,bern(G,m,0,l,u,4)[1]))>=0
  print('slope',l,u,make(lower))
  for a,e in [(F(918,1000),E)]:
   p=add(mul(add(O,t),powp(y,4)),scale(mul(D,powp(y,3)),-1),scale(mul(powp(t,2),y),a),e)
   print('quartic',l,u,a,make(p))
if __name__=='__main__':run()
