"""Strict decrease of all integrated majorants as the inverse scale increases."""
from radial import *
def mono(group,k,x=F('.684'),y=F('.800'),l=F('1.28'),r=F(4,3),off=F('.914'),p=F('.78')):
 h=l+(r-l)*X; U=x+(y-x)*Y; c=F(81,64)/pi**2*(off+F('.7')*(U-F('.710')))*h**2
 L=F(1);R=F('1.022')
 tms=[h*h,0*h,-F(4,9)*p,h**3]
 scale=[0*h,U*h,U*h,0*h]
 def coef(j):
  a=group[0][j][:4];b=group[1][j][:4]
  d=[(v-u)/(D1-D0) for u,v in zip(a,b)]
  e=[u-v*D0 for u,v in zip(a,d)]
  prod=lambda v,q:sum(a*b for a,b in zip(v,q))
  # k-th Bernstein coefficient of the derivative, degree 2 in inverse scale.
  return prod(e,scale)+2*(L,(L+R)/2,R)[k]*c*prod(d,tms)+3*(L*L,L*R,R*R)[k]*c*prod(d,scale)
 G=coef(0);B=(coef(1)-G)*(1/T)
 gr,gd=G.bern(5,2);br,bd=B.bern(5,2)
 def val(g,b,f):
  m=max(F(0),min(T,b/(2*f)))
  return g+b*m-f*m*m
 return max(val(F(gr[i][j],gd),F(br[i][j],bd),l+(r-l)*F(i,5)) for i in range(6) for j in range(3))
if __name__=='__main__':
 for i,w in enumerate(read()):
  m=max(mono(w,k,off=a,p=p) for k in range(3) for a in (F('.881'),F('.914')) for p in (F('.78'),F(1)))
  assert m<-F(9,100)
  print('inverse-scale derivative, group',i+1,'upper (in units of 10^-9)',-int(-m*10**9))
