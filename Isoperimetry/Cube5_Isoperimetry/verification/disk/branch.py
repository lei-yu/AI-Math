"""Coarse radial bounds when q=2/3 and a<=V<=b."""
from check_radial import S, sq, cb, certify, F, loads, Path
if not __debug__:raise RuntimeError('Enable assertions')
def prof(u):
 x=1-u
 return min(F(1),sq(F(314159,100000)*x),cb(F(9,2)*F(314159,100000)*x*x))
C=loads(Path(__file__).with_name('wide.json').read_text())
D=[tuple(F(x,S) for x in c[:3]) for c in C]
for c in C:
 # Only the pointwise bound for z<=3.750075 is needed here.
 certify([12800,16667,6816,9999,96,c])
 assert c[0]>=c[2]>=0 and 0<=4*c[1]<3*S
def exc(W,L,l,r=F(1),dep=0):
 # Given w<=W and lambda<=L, rule out U in [l,r].
 x=prof(l);y=prof(r)
 for a,b,m in D:
  p=(F(3,4)-b)*16*L*L/9
  if (a-m)*l/W+m*x/(3*L)>p and (a-m)*r/W+m*y/(3*L)>p:return 1
 assert dep<18,(l,W,L)
 z=(l+r)/2
 return exc(W,L,l,z,dep+1)+exc(W,L,z,r,dep+1)
if __name__=='__main__':
 print('coarse polynomials',len(C))
 print('w<=.979, leaves',exc(F('.979'),F(1),F('.68169')))
 print('lambda<=.99, leaves',exc(F(1),F('.99'),F('.68169')))
 w=F('.979')
 assert 3/w<F('3.07') and 1/w<F('1.022')
 for W,u in ((984,740),(988,755),(993,767),(1000,780)):
  W=F(W,1000);u=F(u,1000)
  leaves=exc(W,F(1),u)
  assert (F('.914')+F('.7')*(u-F('.710')))*F(9,4)/(F('3.14159')*w)**2 < F('.223')
  print('w in',w,W,'U>=',u,'leaves',leaves)
  w=W
 assert w==1
