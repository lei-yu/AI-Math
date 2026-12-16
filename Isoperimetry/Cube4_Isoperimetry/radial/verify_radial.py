"""Exact integer verification of the radial moment certificates.
Requires Python 3.8+ and radial_duals.json in the same directory.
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

def certify(box):
    l,r,u,v,N,C=box
    assert all(type(j) is int for j in [l,r,u,v,N,*C])
    al,be,mu,*cs=C
    assert 0<l<r and 0<u<v<=B and N>0 and be>=0 and mu>=0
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
            assert pos(a,b,d),(box,i,j,a,b,d)
    L,R=F(l,B),F(r,B)
    margins=[]
    for U in (F(u,B),F(v,B)):
        root=F(78775,100000)*F(isqrt(int(S*S*(1-U))),S)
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

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without the -O switch.")
    assert 16*F(314159,100000)>81*F(78775,100000)**2
    boxes=loads(Path(__file__).with_name('radial_duals.json').read_text())
    margin=min(map(certify,boxes))
    assert margin>0
    covers(boxes,11300,12800,6800,10000)
    covers(boxes,12700,13334,8000,10000)
    covers(boxes,12700,12900,6800,7200)
    print(len(boxes),'rectangles certified. Minimum margin times 1e8 rounded down:',int(margin*10**8))
