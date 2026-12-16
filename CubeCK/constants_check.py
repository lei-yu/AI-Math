"""Additional checks of particular constants in the text, using mpmath.iv and rationals."""
from math import comb
from fractions import Fraction as Q
from mpmath import iv
from boxes_check import normal

if not __debug__:
    raise RuntimeError("Keep Python assertions enabled")
iv.dps=40
R,pi,exp,ln,sqrt=iv.mpf,iv.pi,iv.exp,iv.ln,iv.sqrt

def first():
    for k in (2,4):
        d=9+k
        P=[Q(1),Q(1,4),Q(1,64),Q(1,256),Q(25,16384),Q('.0022')]
        u=[Q(0)]*(d+1)
        if k==2: u[0],u[2]=Q('.30'),Q(1)
        else: u[0],u[2],u[4]=Q('.029'),Q(1,4),Q(1)
        for i,b in enumerate(P): u[2*i+k-1]-=b
        for j in range(6):
            a=[sum(u[h]*comb(h,i)*j**(h-i)/6**h for h in range(i,d+1)) for i in range(d+1)]
            for l in range(d+1):
                v=sum(a[i]*comb(l,i)/comb(d,i) for i in range(l+1))
                assert v>(Q('.001') if k==2 else Q('.00009'))
    assert 8/pi**2 < R('.8106')
    k=Q('.8106')
    s=Q('2.42')
    p=(2*s*s-8)/3
    assert (-10+s**4-s*s*p+3*p*p+p*p*(s*s+p))/(2*s**3*p)<Q('.92675')
    assert Q('.92675')**2*k<Q('.697')
    for c in [Q('.46'),Q('.7')]:
        assert k*(c*c+Q('1.2')*(1-c))<Q('.697')
    l=Q('.7')
    for r,y,w in zip(*[list(map(Q,row.split())) for row in
        ('.75 .80 .82 .86 .87 .88 .89 .90 .91 .92 .93 .94',
         '1.23 1.32 1.38 1.52 1.57 1.62 1.68 1.75 1.83 1.93 2.04 2.18',
         '.697 .7045 .711 .726 .730 .7342 .7391 .745 .750 .756 .7612 .768')],strict=True):
        for c in (l,r):
            assert k*(c*c+(y*(1-c)+1/(4*y)+Q('.058')/y**3)**2)<w
        l=r
    print('First coefficient polynomial and threshold checks passed.')

def local():
    s=pi/2
    z=R('.24')
    m=R('1.13')
    assert 2/sqrt(pi)<m
    assert iv.cos(R('.15'))<R('.99')
    dens,_,_,tail=normal(Q('3.72'))
    assert tail<Q('.0001') and dens>Q('.000394')
    assert sqrt(2/(pi/2+z*z))>R('1.108')
    assert 1/(1+2*z*z/pi)>iv.cos(R('.27'))
    assert 1/iv.cos(R('.135'))**2<R('1.03')
    assert sqrt(2/pi)*R('1.108')*R('3.94')*(1-R('1.03')*R('3.72')**2*R('.27')**2/24)>R('3.30')
    r=R('.15')
    c=R('.76')
    assert 1+1/(1+c/(m*z))<R('1.27')
    assert R('.05')*2*(1-z*z/2)/pi**2>R('.008')
    def w(x):return (2+x*x)*exp(-x*x/2)
    def L(x):return (1+2/x**2)*exp(-x*x/2)
    def B(v,cap=False):
        f=v-r; g=f-c/2 if cap else f*f/(2*c)
        return R('.95')*(R('3.3')*g-m*(R('1.27') if cap else 2*g/c))
    a=R('.5')-R('.55')/pi
    assert R('1.001')*(w(pi*a/z)/a+2*w(s/z))/(pi*z)**2<R('.014')
    for l,h,b,u in [('.55','.9','.032','.03'),('.9','1.02','.114','.101')]:
        assert R('1.001')*(L((s-R(h))/z)+s/z*L(s/z))<R(u)
        assert B(R(l))>R(b)
    assert 2*(R('1.02')-r-c/2)/c>R('1.27') and B(s,True)>R('1.89')
    t=R('.46')
    assert exp(-t*t/2)<R('.9')
    assert (1-R('.3')**2/(24*t*t))/(2*sqrt(pi)*t)>R('.55')
    assert 4*ln(R(10))*(R('.5')-t**4/24)>R('4.58')
    R0=s-r
    for x in [z,t]:
        assert 2*(1-exp(-R('4.58')*x*x))*(R0-m*x)/(x*R0**2)>R('1.09')
    assert pi*t<R('1.45') and R('1.1')/pi>R('.35')
    q=R('.25')
    D=ln(R(2))+q*ln(q)+(1-q)*ln(1-q)
    assert D*R('1.45')<R('.19') and D/(s/2)**2<R('.213')
    assert 1/(1/R('.35')+R('1.45')/R('1.06'))>R('.23')
    a=2*R('1.63')/s
    assert R('.19')+a*(r-s/2)+a*a/(4*R('1.06'))<0
    assert R('.0603')<sqrt(R(1)/275)
    assert R('.0603')*(ln(R(2))*sqrt(1-t*t/2)-1/sqrt(R(3)))>R('.004')
    print('Exceptional fiber and Gaussian gap constants passed.')

if __name__=='__main__':
    first()
    local()
