"""Rational comparisons used in the last branch estimates."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('Enable assertions')
def atan_part(n,last):
    return sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(last+1))
pl=F('3.14159265358')
ph=F('3.14159265360')
assert pl<16*atan_part(5,9)-4*atan_part(239,10)
assert 16*atan_part(5,10)-4*atan_part(239,9)<ph
L=F('.7')
d=F('.84')
q=F('.475')
assert 2*ph/9<L<d<1
for t in [F('.170'),F('.250')]:
    X=d*d*(1-q)+t/d**2+L*L*(q-t)
    R=d*(1-F('.9')/2-X/F('1.8'))
    Y=1-q-t+ph*q*R+F('.02')
    assert 0<R<1/ph
    assert 0<Y<1 and Y**2<pl*R and 2*Y**3<9*pl*R**2 and Y**4<8*pl**2*R**3
assert F('.8')*F('.072')>F('.02')*(3*ph/2-2)
assert F('.4')**4 <= F('.25')**2*(F('.5')**2+F('.4')**2)
k=F(4,5)
for h,m,rho in [('2.82','1.08',F(2,9)),('2.92','1.16',F(2,9)),('2.62','1.19',F('.267'))]:
    r=k/F(m)
    Lsq=F(16,9)*rho**2*r*(1-F('.045')*r)
    assert k*F(h)-1-4*k**3/(27*Lsq)>0
assert F('.84')*(1+F('.1')*F('1.41422'))<1
assert F('.84')*(1-F('.1')*F('1.41422'))>2*ph/9
assert F('1.41421')**2<2<F('1.41422')**2
assert (1+F('4.61'))**3*F('.01')<pl**2 and ph**4<F('4.61')**3
print('PASS. Pi bounds, contractions and small moment constants.')
