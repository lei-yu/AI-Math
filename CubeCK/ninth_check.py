"""Comparison for compressed fibers using the energy_check.py quadrature."""
import energy_check as ec
from energy_check import R, exp, pi
if not __debug__:
    raise RuntimeError('Assertions required')

def check():
    alpha,C,B,b=map(R,'.617 6.52 9.86 10.143'.split())
    ec.angular(alpha,C,B,b)
    t0,s,j0,q0=map(R,'.061 .105 .49378 .67361'.split())
    lo,hi=map(R,'.86 .9'.split())
    q,u=map(R,'.47 .18'.split())
    c=R('.95')
    K=8/pi**2
    assert 2*K*R('.8')*(1-u-R('.2')/9)+K*u>1
    assert 1-K+u*K-R('.044')>16*K*R('.2')/9
    w=K*c*c+(1-c)*(1+u*K*c)
    w9=K*c*c/9
    z=exp(-2*s)
    def A(d):
        return B*alpha**2*(C-d)/(B+d-C)
    assert hi<exp(-t0) and b>8
    assert A(4)>0 and A(7)<0
    for d in range(5,7):
        assert A(d)*exp(2*(d-4)*(s-t0))<A(4)
    X=exp(2*t0)
    assert A(1)*X**3>A(4)/z**3
    for d,h in ((2,q),(3,u)):
        assert 3*h*A(1)*X**(d-1)>(4-d)*A(d)
        assert h*A(1)*X**3-A(d)*X**(4-d)+A(4)*(z**(d-1)-h)/z**3>0
    assert -A(9)/X**8+A(4)*z**5/X**3<R('.2')*(A(1)-A(4)/(X*z)**3)
    c0=A(1)*w/(b-2)
    c6=A(4)*(q0-z*w-z**9*w9)/(z**4*(b-8))
    c16=A(9)*w9/(b-18)
    cb=exp(b*t0)*(j0-c0*exp(-2*t0)-c6*exp(-8*t0)-c16*exp(-18*t0))
    assert c0>0 and c6>0 and c16>0 and cb>0
    print('Coefficients',c0,c6,c16,cb,flush=True)
    def prove(l,r):
        m=ec.slab(l)
        rhs=c0+c6*r**6+c16*r**16+cb*r**(b-2)
        if m>rhs+R('.00005'): return 1
        assert r-l>R('.0000001'),(l,r,m,rhs)
        mid=(l+r)/2
        return prove(l,mid)+prove(mid,r)
    print('Correlation intervals',prove(lo,hi),flush=True)

if __name__=='__main__':
    ec.cs=ec.coeffs()
    check()
    print('Compressed fiber check passed')
