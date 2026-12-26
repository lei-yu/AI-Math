"""Rational checks on endpoint constants, with a Machin enclosure for pi."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError("No -O")
def bounds(b):
    x=F(1,b)
    y=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(11))
    return y-x**23/23,y
a5,b5=bounds(5);a239,b239=bounds(239)
l=16*a5-4*b239; h=16*b5-4*a239
assert F("3.14159265358979") < l < h < F("3.14159265358980")
assert l>F(".785398163397")*4
print("Machin: 3.14159265358979 < pi < 3.14159265358980")
def inside(name,x,y,L,H):
    assert F(L)<x<=y<F(H),name
    print(name,"in",L,H)
a1,a2=F(6561,8192)/h**2,F(6561,8192)/l**2
A1,A2=F(729,512)/h,F(729,512)/l
b1,b2=4*l/81,4*h/81
B1,B2=2*l/9,2*h/9
t1,t2=F(9,16)/h,F(9,16)/l
inside("a",a1,a2,".08114847",".08114848")
inside("B_4(a)",A1,A2,".45321856",".45321857")
inside("b",b1,b2,".15514037",".15514038")
inside("A_0",B1,B2,".69813170",".69813171")
inside("tau_a",t1,t2,".17904931",".17904932")
assert F(".22222222")<F(2,9)<F(".22222223")
assert F(333,100)**2 < (11+5*F("2.236"))/2 and F("2.236")**2<5
# Section 4.
assert B1>F(".693") and B2**2/2<F(1,4)
assert (h*2/3)**2<3*F("1.211")**2 and 1/(F("4.5")*F(".667"))>F(".33")
assert 3*h/2-2 < F("2.713")
assert F("1.73205")**2<3 and F("1.73205")/4+l/6>F(".9566")
assert F(".987")*B1*(1-F(".667")-F(".28"))>F("2.713")*F(".01")
assert B1*(1-F(".667")-F(".28"))>0
assert F("4.5")*F(".5")*F(".5")>1
print("4.3-4.4 graph, edge, support and projection cutoffs OK")
# 5 and 7 common small-tail estimates.
assert 32*l*F(".9")/81 > F("1.027")**4
assert F("1.027")**12*F(".0225")<1
assert F(3,2)**3>16*F(".015") and 9/(2*h)>F("1.415")
assert F("2.1")**2>F("1.415")**3 and F("2.1")>F("1.415")**2
assert F("2.1")**3>F("1.415")**4
assert b1*(F(2,3)/F(".77"))**3>F(".10068")>a2
assert b1*F(".864")**3>F(".10006")>a2
assert F(81,32)/h>F(".8057")
# The K_p floor uses ceil(2/3) when the computed kappa lower bound is smaller.
Q=10**8;r=66666667
assert r-Q+4*Q**3//(27*r*r)==0
assert b2*3<F(1,2)
print("5.2, 5.6, 7.1 branch limits, tiny-tail profile, rounded conjugate OK")
# 10,12: branch coefficient, secant, cap and lift thresholds.
assert F("1.114057")**2<32*l/81
assert F(".895")**4>(1-F(".809")*F(".105"))**5
assert F(".1536")<F(".17")<t1
assert a2*F(4,3)**4<1/h
assert F(".45321857")*(1-5*F(".69")/4+3*F(".0045")) < F(".069")
assert F(".715")/F(".179049310")<4
assert F(".069")+4*a2 < A1
assert F(".74352")+F("2.565")*F(".005")+F(".143")*F(".011")<F(".78")
assert F(".736")*F(".2")/t1<3 and F(".667")*F(".2")/F(".22222222")<3
print("10.1, 10.3, 12.1-2 secant and physical volume checks OK")
print("PASS")
