"""Run with Python 3, mpmath 1.3.0, and assertions enabled."""
from functools import lru_cache
from mpmath import iv
if not __debug__:
    raise RuntimeError('Assertions required')
iv.dps = 35
R, pi, exp, ln, sqrt = iv.mpf, iv.pi, iv.exp, iv.ln, iv.sqrt
L = ln(R(2))
def h(x):
    return -x*ln(x)-(1-x)*ln(1-x)

def angular(a,C,B,b):
    # On [0,.02], use psi<=x^2/2, sinc >=1-x^2/6.
    assert C-B*(1-a+a/15000)**2 > b/2
    def P(x):
        u=iv.sin(x)
        return C*x*x-B*(x-a*u)**2
    def gap(x):
        return P(x)-b*(L-h((1-iv.sin(x))/2))
    # |gap''|<140 up to x=1.56. Interpolate with error <= 140 d^2/8.
    def verify(l,r,fl,fr):
        assert fl>0 and fr>0
        if fl>18*(r-l)**2 and fr>18*(r-l)**2: return 1
        m=(l+r)/2
        fm=gap(m)
        return verify(l,m,fl,fm)+verify(m,r,fm,fr)
    lo,hi=R('.02'),R('1.56')
    n=verify(lo,hi,gap(lo),gap(hi))
    # Endpoint strip, only use psi<=log 2.
    for j in range(110):
        x=R([15600+j,15601+j])/10000
        assert P(x)>b*L
    print('Angular interpolation intervals',n)

# Midpoint quadrature, exact for the trigonometric polynomial.
U=10**14
N=2048
K=144
freq=[1,3,5,7,9,11,13]
def floor(x): return int(x.a)-1
def coeffs():
    a=[]
    for j in range(N//2):
        x=pi*(2*j+1)/(2*N)
        values=[U*4*(-1)**(m//2)*iv.cos(m*x)/(pi*m) for m in freq]
        row=[floor(value) for value in values]
        assert all(t<=v and v<=t+2 for t,v in zip(row,values))
        a.append(row)
    return a
@lru_cache(None)
def slab(r):
    assert r<=R('.901')
    # Tail error in normalized profile.
    eps=int((U*4*r**224/(15*pi*(1-r**32))).b)+2
    powers=[int((U*r**(m*m-1)).a) for m in freq]
    assert all((U*r**(m*m-1)).b<p+2 for m,p in zip(freq,powers))
    q=floor(U*r*r)
    assert q>=0
    total=0
    for c in cs:
        z=max(0,sum(v*w for v,w in zip(c,powers))//U-35)
        y=z*z//U
        v=y*q//U
        term=y
        for k in range(1,K+1):
            total+=term//(2*k*(2*k-1))
            term=term*v//U
    return R(2)*total/(N*U)-R(225)*eps/U

def check(row):
    a,C,B,b,W,lo,hi=map(R,row.split())
    angular(a,C,B,b)
    t0,s,j0,q0=map(R,'.061 .105 .49378 .67361'.split())
    def A(d):
        return B*a**2*(C-d)/(B+d-C)
    assert A(1)>A(2)*exp(2*(s-t0)) and A(2)>0 and A(6)<0
    for d in range(3,6):
        assert A(d)*exp(2*(d-2)*(s-t0))<A(2)
    assert hi<exp(-t0) and b>4
    c=A(1)*W/(b-2)
    d=A(2)*exp(4*s)*(q0-W*exp(-2*s))/(b-4)
    e=exp(b*t0)*(j0-c*exp(-2*t0)-d*exp(-4*t0))
    assert c>0 and d>0 and e>0
    print('J0, Q0 upper bounds',j0,q0)
    print('Coefficients',c,d,e)
    # M(r)/r^2 is nondecreasing by sharp logarithmic Sobolev.
    def prove(l,u):
        m=slab(l) if l>0 else 4/pi**2
        if m>c+d*u*u+e*u**(b-2)+R('.00005'): return 1
        assert u-l>R('.0000001'),(l,u,m,c+d*u*u+e*u**(b-2))
        mid=(l+u)/2
        return prove(l,mid)+prove(mid,u)
    print('Correlation intervals',prove(lo,hi))

rows=['.48 4.2 5.4 5.479 .7391 0 .72',
      '.58 5.85 8.44 8.719 .7391 .72 .86',
      '.58 5.85 8.44 8.719 .7045 .86 .9']
if __name__=='__main__':
    cs=coeffs()
    for row in rows: check(row)
    print('Energy checks passed')
