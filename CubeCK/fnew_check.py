"""Run with Python 3 (mpmath 1.3.0) and assertions enabled.
Place alongside energy_check.py and anchor_check.py.
"""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from mpmath import iv
import energy_check
import anchor_check
if not __debug__:
    raise RuntimeError('Assertions must remain enabled')
iv.dps=40
R,pi,exp,ln,sqrt=iv.mpf,iv.pi,iv.exp,iv.ln,iv.sqrt
K=8/pi**2
def block(d):
    x=Q('2.4')
    a=[Q((-1)**k,4**k*factorial(k)**2) for k in range(d+1)]
    J=sum(c*x**(2*i) for i,c in enumerate(a))
    D=sum(c*(2*i)*x**(2*i-1) for i,c in enumerate(a))
    return J,D,a
def bessel():
    j,d,a=block(5)
    h,b,_=block(6)
    x=Q('2.4')
    assert 0<j<h and d<b<0
    # J0 is positive up to 2.4 by J1(x)>=x/2-x^3/16
    assert 2*x*x<16
    assert x*((1+1/(4*x*x))*h*h+max(abs(d+j/(2*x)),abs(b+h/(2*x)))**2)<Q('.65')
    assert ln(R('2.4')/R('.65')) < R('2.4')**2/2
    y=2*x
    w=[Q(1)]
    for _ in range(4):
        v=[Q(0)]*(len(w)+5)
        for i,c in enumerate(a):
            for k,s in enumerate(w):
                v[i+k]+=s*c/4**i
        w=v
    value=1/y-sum(c*y**(2*i-1)/(2*i-1) for i,c in enumerate(w) if i)+Q('1.3')**2/(3*y**3)
    assert Q('.8106')*value**2<Q('.666')
    assert K<R('.8106') and K*R('.45')**2<R('.666')/4
    print('Bessel bound',float(value))
def masses():
    for t,h,bound in (('.044',True,'.523211'),('.06',False,'.751764'),('.085',False,'.705415')):
        y=anchor_check.certify(R(t),h)
        print('Heat bound at',t,y,flush=True)
        assert y<R(bound)
    N=anchor_check.N
    z=ln(R(2))
    for i in range(1,5*N+1):
        p=anchor_check.Q(i)
        z+= -2*p*ln(p)-2*(1-p)*ln(1-p)
    assert anchor_check.Q(5*N)>exp(-R(16))
    assert anchor_check.norm*exp(-R('.5'))<R('.25')
    total=z/N+2*anchor_check.norm*exp(-R('12.5'))+R(50)/(8*N**2)
    assert total<R('1.8064')
    print('Entropy integral',total)
def coarse():
    q,u,lam,mu=map(R,['.512','.201','.235','.45'])
    assert 1-K+u*K-2*(q-u)+1-q>16*K*lam*mu/9
    for c in map(R,['.45','.90']):
        assert K*c**2+(1-c)*(1+u*K*c)-lam*K/9*(2*mu*c-mu**2)<R('.766')
    print('Intermediate coefficient comparison passed')
angles={2:'.632 7.64 11.78 12.0885',4:'.68 8.3 13.7 13.7838',5:'.68 8.3 13.7 13.7838'}
rows=[(2,'.90 .93 .666'),
      (4,'.90 .93 .766 .512 .201 0 .235 0 0'),
      (5,'.90 .915 .7842 .568 .292 .115 .139 .089 .039'),
      (5,'.915 .925 .7821 .574 .298 .118 .155 .108 .049'),
      (5,'.925 .93 .7804 .576 .301 .120 .166 .122 .058')]
def weights(base,row):
    alpha,C,B,b=map(R,angles[base].split())
    lo,hi,T,*coeffs=map(R,row.split())
    if base==2:
        s,Q0=R('.085'),R('.705415')
    else:
        s,Q0=R('.06'),R('.751764')
    t0=R('.044')
    J0=R('.523211')
    # Coefficients of exp(-dt) and sqrt(2t) for the endpoint checks
    def A(i): return B*alpha**2*(C-i)/(B+i-C)
    assert A(base)>0 and A(9)<0 and t0 < -ln(hi)
    def I(i):
        a=A(i)/(b-2*i)
        return {2*i:a,'b':-a*exp((b-2*i)*t0)}
    def mult(u,c):
        return {i:x*c for i,x in u.items()}
    def add(*ds):
        v={}
        for d in ds:
            for i,x in d.items(): v[i]=v.get(i,R(0))+x
        return v
    P=mult(I(base),exp(2*base*s))
    H=lambda i:add(I(i),mult(P,-exp(-2*i*s)))
    D=add(mult(P,Q0),{'b':J0*exp(b*t0)})
    tests=[H(1),add({0:ln(R(2)),'s':-R('1.8064')/pi},mult(D,-1),mult(H(1),-T),{0:-R('.000001')})]
    for i in range(base+1,9):tests.append(mult(H(i),-1))
    if base>2:
        for i,c in zip((2,3,4,9,17,25),coeffs):
            if i!=base and (i<base or c>0):
                tests.append(add(mult(H(1),c if i<base else -c),mult(H(i),-1)))
    left=-ln(hi);right=-ln(lo)
    def eval0(i,t):
        if i=='s':return sqrt(2*t)
        return exp((-b if i=='b' else -i)*t)
    D2=lambda i:(2*left)**R('-1.5') if i=='s' else (b if i=='b' else i)**2*eval0(i,left)
    errs=[sum(abs(x)*D2(i) for i,x in d.items())/8 for d in tests]
    @lru_cache(None)
    def gaps(j,n):
        t=left+(right-left)*j/n
        tab={i:eval0(i,t) for d in tests for i in d}
        return [sum(x*tab[i] for i,x in d.items()) for d in tests]
    def visit(j,n,a,b):
        length2=((right-left)/n)**2
        assert all(x>0 for x in a+b),(row,j,n,[str(z) for z in a+b if not z>0])
        if all(x>e*length2 and y>e*length2 for x,y,e in zip(a,b,errs)):return 1
        assert n<2**20
        m=gaps(2*j+1,2*n)
        return visit(2*j,2*n,a,m)+visit(2*j+1,2*n,m,b)
    print('Weights',base, row,visit(0,1,gaps(0,1),gaps(1,1)),'terminal intervals',flush=True)
if __name__=='__main__':
    bessel();coarse()
    for key in [2,5]:
        energy_check.angular(*map(R,angles[key].split()))
    for base,r in rows:weights(base,r)
    masses()
    print('Extended comparisons passed')
