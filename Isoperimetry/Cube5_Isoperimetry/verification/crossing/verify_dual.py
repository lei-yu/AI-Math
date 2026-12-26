"""Exact certificate for the two missing upper traces at b. Run with Python 3.9+."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
from json import loads
from functools import lru_cache
S = 10**12
B = 10000

def pos(a,b,c):
    # a t^2 + b t + c >=0 for 0<=t<=1
    return c>=0 and a+b+c>=0 and (not (a>0 and -2*a<b<0) or 4*a*c>=b*b)

@lru_cache(None)
def powers(n,i,j):
    # Bernstein coefficient index j of (i+t)^k, multiplied by n!
    return tuple(sum(comb(k,l)*i**(k-l)*comb(j,l)*(factorial(n)//comb(n,l))
                     for l in range(min(k,j)+1)) for k in range(n+1))

def certify(C,r=13334,N=88):
    assert len(C)>=11 and all(type(j) is int for j in C)
    al,be,mu,*cs=C
    assert be>=0 and mu>=0
    n=len(cs)+1
    assert n>=3
    # Bound the z interval by 0<=z<=9r/(4B).
    scale=[(9*r)**k*(4*B*N)**(n-k) for k in range(n+1)]
    for i in range(N):
        for j in range(n+1):
            Z=[a*b for a,b in zip(scale,powers(n,i,j))]
            a=mu*Z[0]+sum(c*(k-1)*Z[k] for k,c in enumerate(cs,1))
            b=-al*Z[1]-be*Z[3]+sum(c*Z[k+1] for k,c in enumerate(cs,1))
            d=S*Z[2]-sum(c*k*Z[k] for k,c in enumerate(cs,1))
            assert pos(a,b,d),(i,j,a,b,d)

def sq(z):return F(isqrt(int(S*S*z)),S)

def J(u):return min(F(1),sq(F(314159,100000)*(1-u)))
def test(c,x,y,u,v,a,b,k):
 al,be,m=(F(i,S) for i in c[:3])
 if 4*m/9<k*y*y:return False
 for w in [u,v]:
  d=(al-m)*w
  def p(z):return (be+b)*z**3-a*z*z+d*z+4*m*J(w)/9
  def dp(z):return 3*(be+b)*z*z-2*a*z+d
  if min(p(x),p(x)+(y-x)*dp(x)/3,p(y)-(y-x)*dp(y)/3,p(y))<=0:return False
 return True

tasks=[('0.68','0.8','1.10154','.08','.19'),('.68','.8','1.16655','.13','.19'),('.68','.6839','1','0','0'),('.783','.8','1','0','0')]

def cover(t,x,y,u,v,a,b,k):
    if type(t)==int:
        assert 0<=t<len(C)
        assert test(C[t],x,y,u,v,a,b,k)
        return 1
    tag,L,R=t
    assert tag in ('h','u')
    if tag=='h':
        z=(x+y)/2
        return cover(L,x,z,u,v,a,b,k)+cover(R,z,y,u,v,a,b,k)
    z=(u+v)/2
    return cover(L,x,y,u,z,a,b,k)+cover(R,x,y,z,v,a,b,k)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    C,T=loads(Path(__file__).with_name('dual.json').read_text())
    assert len(T)==4
    for c in C:certify(c)
    print("Verified",len(C),"polynomials on 88 intervals each")
    for t,args in zip(T,tasks):
        count=cover(t,F("1.28"),F(4,3),*map(F,args))
        print(args,count,"leaves passed")
    assert F("1.10154")/(1+F(".08")*4/3)>F(".99536")
    assert F(".16655")/F(".26")>F(".64057")
    assert (1+F(".08")*4/3-F("1.10154"))/F(".19")<F(".02699")
    print("PASS")
