"""Exact integer verification of the radial moment certificates.
Requires Python 3.8+ and radial5.json in the same directory.
"""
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

def certify(box, radius=None):
    l,r,u,v,N,C=box
    assert all(type(j) is int for j in [l,r,u,v,N,*C])
    al,be,mu,*cs=C
    assert 0<l<r and 0<u<v<=B and N>0 and be>=0 and mu>=0
    n=len(cs)+1
    assert n>=3
    # Bound the z interval by 0<=z<=9r/(4B).
    if radius is None:radius=9*r
    scale=[radius**k*(4*B*N)**(n-k) for k in range(n+1)]
    for i in range(N):
        for j in range(n+1):
            Z=[a*b for a,b in zip(scale,powers(n,i,j))]
            a=mu*Z[0]+sum(c*(k-1)*Z[k] for k,c in enumerate(cs,1))
            b=-al*Z[1]-be*Z[3]+sum(c*Z[k+1] for k,c in enumerate(cs,1))
            d=S*Z[2]-sum(c*k*Z[k] for k,c in enumerate(cs,1))
            assert pos(a,b,d),(box,i,j,a,b,d)
    return coarse_bound(box)

def coarse_bound(box):
    l,r,u,v,N,C=box
    al,be,mu=C[:3]
    L,R=F(l,B),F(r,B)
    margins=[]
    for U in (F(u,B),F(v,B)):
        root=F(4,9)*min(F(1),sq(F(314159,100000)*(1-U)),cb(F(9,2)*F(314159,100000)*(1-U)**2))
        for h in (L,R):
            margins.append(((al-mu)*U+mu*root/R+be*((L+R)*h-(L+R)**2/4))/S-h)
    return min(margins)

def covers(boxes,L,R,U,V):
    xs=sorted({L,R}|{x for b in boxes for x in b[:2] if L<x<R})
    for x,y in zip(xs,xs[1:]):
        z=U
        for p,q in sorted((b[2],b[3]) for b in boxes if b[0]<=x and y<=b[1]):
            if p<=z:z=max(z,q)
        assert z>=V,(x,y,z,V)

def sq(z):
    return F(isqrt(int(S*S*z)),S)

def cb(z):
    l,r=0,3*S
    while r-l>1:
        k=(l+r)//2
        if k**3<=int(z*S**3):l=k
        else:r=k
    return F(l,S)

def heat():
    p=F(314159,100000)
    r=F(744,1000)
    x=3*p*p/100
    assert r*sum(x**k/factorial(k) for k in range(8))>1
    assert F(9,4)**2*3/100 < F(22,100)**2*p
    q=r*r
    assert (F(11,10)**2)*q**21 < F(1,2)
    assert 400*q**99<F(1,10**12)
    total=0
    N=400
    for j in range(1,N+1):
        z=(r*j/N)**2
        A=1+2*sum(z**(k*k) for k in range(1,10))+F(1,10**12)
        B=2*sum(k*k*z**(k*k-1) for k in range(1,10))+F(1,10**12)
        total+=A*(sq(B)+F(1,S))
    upper=r*total/(N*p)
    assert upper<F(1,2)
    print('Heat integral <',int(upper*S)+1,'units of 1e-12')
    c=F(22,100)+(sq(1-F(999,1105)**2)+F(1,S))/2
    assert 2*c<1
    assert F(8,9)-4/p**2/(1+sq(1-4*c*c))>F(61,100)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    heat()
    boxes=loads(Path(__file__).with_name('radial5.json').read_text())
    margins=[certify(b) for b in boxes]
    margin=min(margins)
    if margin<=0:
        for b,d in zip(boxes,margins):
            if d<=0:print(b[:4],float(d))
    assert margin>0
    covers(boxes,10000,12800,6800,9990)
    covers(boxes,11050,12800,6800,10000)
    covers(boxes,12700,13334,8000,10000)
    covers(boxes,12700,12900,6800,7200)
    print(len(boxes),'rectangles certified. Minimum margin times 1e8 rounded down:',int(margin*10**8))
