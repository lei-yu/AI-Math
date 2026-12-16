"""Rational checks for the 4/9 radius. Run with Python 3.8+."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")

S=10**10
P=F(314159,100000)
def sqdown(z):
    assert z>=0
    return F(isqrt((z.numerator*S*S)//z.denominator),S)
def squp(z):
    return sqdown(z)+F(1,S)

def heat_tail():
    r=F(822,1000)
    x=P*P/50
    assert r*(1+x+x*x/2+x**3/6+x**4/24)>1
    assert F(9,4)**2 < F(18,100)**2*50*P
    q=r*r
    assert (F(11,10)**2)*q**21 < F(1,2)
    assert 400*q**99<F(1,10**12)
    total=0
    for j in range(1,201):
        z=(r*j/200)**2
        A=1+2*sum(z**(k*k) for k in range(1,10))+F(1,10**12)
        B=2*sum(k*k*z**(k*k-1) for k in range(1,10))+F(1,10**12)
        total+=squp(A*B)
    upper=r*total/(200*P)
    assert upper<F(1,2)
    print('Heat integral <',int(upper*S)+1,'units of 1e-10')

@lru_cache(None)
def lowerC(m):
    c=F(18,100)+squp(1-m*m)/2
    def val(b):
        assert b*c<1
        return 4*b/9-b*b/(P*P*(1+sqdown(1-(b*c)**2)))
    out=val(F(2))
    if m>=F(9,10):
        out=max(out,val(F(9,4)))
    return out

def boxes():
    H=F(113,100)
    a=F(787,1000)
    M=F(9,4)
    assert a*a< F(16,81)*P
    assert (F(95,100)*F(18,100))**2<a*a/20
    assert lowerC(F(84,100))>F(3,5)
    assert 11**2<F(1,200)**(-1)*a*a
    todo=[(F(84,100),F(1),F(95,100),F(995,1000),0)]
    stats=[0,0,0]
    while todo:
        l,r,u,v,depth=todo.pop()
        if depth>65: raise ArithmeticError((l,r,u,v))
        h0=max(F(1),(u+lowerC(l)*(1-r*r))/r)
        h1=min(H,2-l*l)
        if h0>h1 or l*l>v:
            stats[0]+=1
            continue
        v1=2-h0-l*l
        v2=h1*v-a*sqdown(1-v)-u*u
        if v2<0:
            stats[1]+=1
            continue
        V0=max(0,1-r*r/u)
        V1=1-l*l/v
        T=M*V1+(1-l)*(M-l/v)**2
        if V0**2>T*(squp(v1)+r/u*squp(v2))**2:
            stats[2]+=1
            continue
        if r-l>v-u:
            m=(l+r)/2
            todo.extend([(l,m,u,v,depth+1),(m,r,u,v,depth+1)])
        else:
            w=(u+v)/2
            todo.extend([(l,r,u,w,depth+1),(l,r,w,v,depth+1)])
    print('Moment boxes',stats,'total',sum(stats))

if __name__=='__main__':
    heat_tail()
    boxes()
