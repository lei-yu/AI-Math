"""Rational arithmetic verification of the middle interval. Python 3.8+."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O.")
S=1_000_000
N=800
n=N**3
L=11*N//8

def cbrt_floor(k):
    l=0
    r=1
    while r**3<=k:r*=2
    while r>l+1:
        m=(l+r)//2
        if m**3<=k:l=m
        else:r=m
    return l

def floor(r):return r.numerator//r.denominator

def mesh_at(v):
    pi=F(31415927,10**7)
    p=isqrt(floor(S*S*v/pi))
    d=cbrt_floor(9*S*S*p//2)
    j0=floor(p/v)
    assert F(31415,10000)*(1-v*F(11,8)**3)>1
    assert F(9,10)*v>4*pi/81 and F(11,10)*v*pi<1
    assert p>230000
    tab=[]
    for i in range(1,L+1):
        denom=min(d*i*i*N//S, isqrt(i**3*n), n*j0//S)
        tab.append((i**3-n,denom,6*i*i-8*i+3,6*i*i-4*i+1))
    print('fixed-point coefficients',p,d,j0)
    return p,tab

def mass(x,w0,w1,mesh):
    """Lower integral multiplied by 4*N**3*S, for x,w0,w1 scaled by S."""
    assert x+w1<=S and 0<=w0<=w1
    total = prev = 0
    offset = (S-x)*n
    for shift,denom,lc,rc in mesh:
        t = offset + (w0 if shift < 0 else w1)*shift
        q = (t + denom-1)//denom
        cur = isqrt(S*S-q*q) if q<S else 0
        if prev and cur:
            total += lc*prev + rc*cur
        prev = cur
    return total

def check(data,init,slope=False):
    p,tab=data
    boxes=[init]
    count=0
    while boxes:
        l,h,a,b=boxes.pop()
        if slope and h<a-500000:continue
        if l+a>S:continue
        if mass(l,a,min(b,S-l),tab)*p > h*S*4*n:
            count += 1
            continue
        if 20*(h-l)>=7*(b-a) and h-l>1 or b-a==1:
            assert h-l>1,(l,h,a,b)
            k=(l+h)//2
            boxes.extend([(l,k,a,b),(k,h,a,b)])
        else:
            k=(a+b)//2
            boxes.extend([(l,h,a,k),(l,h,k,b)])
    print('mass boxes',init,count,flush=True)

if __name__=='__main__':
    left=mesh_at(F(176,1000))
    check(left,(300,333334,500000,666667),True)
    check(left,(300,250000,666666,750000))
    right=mesh_at(F(259,1000))
    check(right,(300,250000,0,400000))
    check(right,(300,250000,450000,500000))
    check(right,(300,160000,400000,450000))
    check(right,(250000,520000,400000,450000))
