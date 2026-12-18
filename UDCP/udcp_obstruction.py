"""A finite interval proof for the averaged projection tests. Standard library.
All input endpoints are rationals. All returned function values are lower
bounds, in units of 1/M using the fixed-point logarithm of udcp_upper.
"""
from fractions import Fraction as F
from functools import lru_cache
from udcp_upper import M, E, lg
assert __debug__
R = F(1438,1000)
D = 2-R
def log(x):
    return lg(x.numerator,x.denominator)
@lru_cache(None)
def cost(x):
    # min_{gamma >= 0} (Z_gamma + gamma*x)
    z=min(x,F(1,3))
    v=(1+z)/2
    return int(-v*log(v/2)-(1-v)*log(1-v))-E
@lru_cache(None)
def first(z):
    return log(3-z)-E
@lru_cache(None)
def second(z):
    return max(0,(-log(1-z*z))//2-E)
def verify():
    stack=[(F(0),F(1),F(0),F(1),0)]
    count=0
    maxdepth=0
    while stack:
        a,b,c,d,depth=stack.pop()
        count+=1
        maxdepth=max(maxdepth,depth)
        A=cost(D*a*c)
        B=first(d)+D*a*second(c)
        if min((1-a)*A+a*B,(1-b)*A+b*B)>M*R:
            continue
        assert depth<40
        if b-a>=d-c:
            m=(a+b)/2
            stack.extend([(a,m,c,d,depth+1),(m,b,c,d,depth+1)])
        else:
            m=(c+d)/2
            stack.extend([(a,b,c,m,depth+1),(a,b,m,d,depth+1)])
    print("Averaged tests verified at rate",R,"boxes",count,"maximum depth",maxdepth)
    assert count==26197 and maxdepth==26
    # Auxiliary-history test, exponentiated after multiplying by 4000.
    assert 9**1686 * 16**186 * 8**2314 * 9**938 < 2**5632 * 4**1686 * 7**186 * 3**2314 * 8**938
    print("Auxiliary-history test gives a bound below 1.408.")
if __name__=="__main__":
    verify()
