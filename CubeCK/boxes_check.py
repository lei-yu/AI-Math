"""Rational bounds used for Cartesian products. Run with python3."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Keep Python assertions enabled")

def normal(x):
    # Enclose phi(x) and Phi(-x), 0 <= x <= 4, by alternating tails.
    assert 0 <= x <= 4
    l,u=F("0.39894228040"),F("0.39894228041")
    v=F(1)
    p=q=F(0)
    for j in range(61):
        p+=v
        q+=v/(2*j+1)
        v*=(-x*x/2)/(j+1)
    return l*(p+v),u*p,F(1,2)-u*x*q,F(1,2)-l*x*(q+v/123)

def low():
    k=64
    grid=[normal(F(i,k)) for i in range(4*k+1)]
    total=0
    for (_,p,_,_),(_,_,q,_) in zip(grid,grid[1:]):
        assert 0<q<F(1,2)
        total+=int(10**9*p*p/(q*(1-q)))+1
    _,p,_,q=grid[-1]
    assert F(total,10**9*k)+p+2*q < F(".93")
    for d,c in [(12,57),(17,68),(21,73),(20,72),(29,78)]:
        z=F(d,14)
        _,p,q,_=normal(z)
        assert 2*(F(".39894228040")-p+z*q)>F(c,100)+F(".001")
    print("Gaussian integral < 0.93 and five truncated moment bounds passed.")

def upper(l,u,r):
    def cos2(x):
        assert 0<=x<=F("1.571")
        return (1-x*x/2+x**4/24)**2
    x=F("3.14")*(l-F(1,2))
    z=F("6.28")*max(0,F(3,4)-u,l-F(3,4))
    return F(".2027")*(cos2(x)+r**3*cos2(z)/4+r**8/(9*(1-r**7)))

def high():
    for r,limit in [(F(0),F(".382")),(F(".68"),F(".447"))]:
        for i in range(629,708):
            l,u=F(i,1000),F(i+1,1000)
            a,b=upper(l,u,r),upper(1/(2*u),1/(2*l),r)
            assert 4*F(".6932")*(a/(4*l*l)+b*u*u+r*a*b)<limit
    print("Two endpoint checks on each of 79 intervals passed.")

if __name__=="__main__":
    low()
    high()
