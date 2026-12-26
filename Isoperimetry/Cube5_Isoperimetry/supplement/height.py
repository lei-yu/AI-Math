"""Independent short certificate for extra height in Section 12.
All inequalities before the display conversion are exact rational comparisons.
Run with CPython 3.10+ and assertions enabled. No paper code is imported.
"""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Assertions required")

def fl(x,scale=1000):
    return (x*scale)//1

q0,q1=F(".7245"),F(".725")
d0,d1=(4-5*q1)/3-F(".005"),(4-5*q0)/3
assert d0==F(".12") and d1<F(".126")
assert (2*q1-1)/3+F(".005")==F(".155")
assert F(".394")**2>F(".155") and F(".16")+F(".394")/F(".179")<F(5,2)
# Here the upper bound 5/2 is also intrinsic: the first node gives z<.16,
# and the projection inequality gives X-z<=lambda*sqrt(gamma)/tau.
# The coefficient increases in q, decreases in s, increases in d
# (its logarithmic derivative in d is >= 1/d - 2/(q+d) > 0).
c=d0*((q0+d0*F(2,5))/(q0+d0))**2
assert q0>d1 and c>F(".10")
print("Tangent remainder coefficient >=",c," > 1/10")
pi=F("3.14159")
assert F(9,16)/F("3.14160")>F(".179")
def flux(x):
    return F(".126")+q1*x
def verify_ratio(x,r):
    # F/J <= sqrt(1-r^2) using the three terms in J at a.
    assert 0<r<1
    b=flux(x)**2/(1-r*r)
    assert b*b<=x**3 and b**3<=x**4 and b<=32*pi*x/81
def penalty(x,y):
    z=min(max(F(1),x),y)
    v=(z-1)/flux(z)
    return min(F(1,2),v*v/10)
def good(a,r,g):
    # (1-a)y + a/y >= g for y >= r, via nonnegative quadratic.
    return g*g<=4*a*(1-a) or (2*(1-a)*r>=g and (1-a)*r*r+a>=g*r)
def bestint(ok,m=1000):
    l,h=0,m+1
    while h>l+1:
        k=(l+h)//2
        if ok(F(k,m)):l=k
        else:h=k
    return l
steps=[16,30,42,65,100,128,152,174,199]
rs=[291,530,564,525,447,370,283,59]
summary=[]
print("left/100 right/100 R/1000 a/10000 G/1000 (a and G rounded downward)")
for l,h,k in zip(steps,steps[1:],rs):
    r=F(k,1000)
    x,y=F(l,100),F(h,100)
    for t in x,y:verify_ratio(t,r)
    a=F(fl(penalty(x,y),10000),10000)
    g=bestint(lambda t:good(a,r,t))
    assert good(a,r,F(g,1000))
    summary.append((l,h,k,fl(a,10000),g))
    print(l,h,k,fl(a,10000),g)
area=sum(F((y-x)*g,100000) for x,y,_,_,g in summary)
bound=F(".179")*area
assert bound>F(".165") and area==F(46487,50000)
assert summary[0][0]==16 and summary[-1][1]==199 and len(summary)==8
print("Integral >=", area, "; with prefactor >=",bound,"=",float(bound))
extra=bound-F(".155")
print("Height reserve >=",extra,"=",float(extra)," > 0.010.")
print("PASS")
