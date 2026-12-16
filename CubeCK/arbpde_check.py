"""Curvature factors for the off-center heat comparison. Exact rationals."""
from fractions import Fraction as Q
from math import factorial
if not __debug__: raise RuntimeError("Keep assertions enabled")
k,d = Q('9.84'), Q('.0865')
N = 200
def grid():
    for i in range(100):
        z = Q(i,N)
        terms = [(-k*z*z/2)**r / factorial(r) for r in range(18)]
        j = sum(terms)
        assert j > 0
        v = d + z*sum(t/(2*r+1) for r,t in enumerate(terms))
        # Replace v by a lower and j^(-2) by an upper rational.
        h = 10**10
        yield Q((v*h)//1,h),Q(-((-h)//(j*j)),h)
def M(delta):
    last = d
    cost = (delta*delta-(delta-d)**2)/2
    g = iter(grid())
    a,b=next(g)
    assert a==d and b==1
    for u,v in g:
        assert a<u and b<v
        c=(v-b)/(u-a)
        w=min(delta,u)-a
        cost+=b*(delta-a)*w+((delta-a)*c-b)*w*w/2-c*w**3/3
        if u>=delta:
            return 2*cost/(delta*delta)
        a,b=u,v
    raise ArithmeticError('short grid')
def exp_up(x):
    assert 0<x<1
    return sum(x**i/factorial(i) for i in range(25))+2*x**25/factorial(25)
def test():
    pi=Q('3.14159')
    assert Q('2.25676')**2*pi>16
    for m,upper in [('0.30','1.002'),('0.40','1.008'),('0.50','1.021'),
                    ('0.60','1.045'),('0.70','1.086'),('0.72','1.097'),('0.73','1.103'),('0.80','1.156')]:
        x=M(Q(m)/2)
        assert x<Q(upper)
        print('M upper at |m| =',m,'<',upper)
    for t,ent,u,v in [('.044',1,'.230','.242'),('.06',0,'.340','.359'),('.085',0,'.415','.438'),
                        ('.061',1,'.275','.290'),('.105',0,'.471','.497')]:
        s=Q(t)/(pi*pi)
        S=Q('1.8064') if ent else Q('2.25676')
        for M0,upper in [('1.045',u),('1.103',v)]:
            B=Q(M0)*S*(exp_up(2*k*s)-1)/8
            assert B**2<2*s*Q(upper)**2
            print('J' if ent else 'Q',t,'M',M0,'coefficient below',upper)
if __name__=='__main__':test()
