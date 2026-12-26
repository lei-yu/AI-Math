"""Two extra projection checks. The file check_radial.py supplies the common polynomial checker."""
from check_radial import B,F,S,sq,certify
if not __debug__:raise RuntimeError("Run with assertions enabled")
def check(box, extended=False):
 # certify() asserts the pointwise claim and returns the margin of
 # a coarser comparison. Use the cubic comparison below in its place.
 certify(box,122800 if extended else None)
 l,r,x,y,n,C=box
 a,b,c=[F(i,S) for i in C[:3]]
 assert a>=c>0
 L=F(l,B);R=F(r,B)
 W=[]
 for u in [F(x,B),F(y,B)]:
  def gap(h):return 9*(h*h-b*h**3-(a-c)*u*h)/(4*c)-min(1,sq(F(314159,100000)*(1-u)))
  def slope(h):return 9*(2*h-3*b*h*h-(a-c)*u)/(4*c)
  W.extend([gap(L),gap(R),gap(L)+slope(L)*(R-L)/3,gap(R)-slope(R)*(R-L)/3])
 assert max(W)<0
 print('projection',l,r,x,y,'margin times 10^8 rounded down',int(-max(W)*10**8))
if __name__=="__main__":
 check([12800,13334,6800,6840,480,[2137927792964,285730570660,1809696381341,-538180507,188246061996,-15751670357,38161070829,-54662407955,51848204976,-31617344648,11964637055,-2556759369,235728404]],True)
 check([12800,13000,6840,7200,240,[1984975612843,289134621590,1542946574906,-725509508,186094967242,-21084460175,51020457251,-73752166431,70545826494,-43510459311,16702186781,-3630562858,341378489]])
