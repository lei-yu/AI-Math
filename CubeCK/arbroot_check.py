"""Angular estimate, short bridge and normalized deficit for rho <= 0.73."""
from math import comb
from integer_bounds import iv
import energy_check as ec
if not __debug__: raise RuntimeError('Assertions required')
R=iv.mpf
b,L,D,V=map(R,'6.42 1.77 2.26 3.21025'.split())
B=(L+D)**2/(D+2*L-V)
C=B-D
alpha=(L+D)/B
s,t0,J,Q,w,k=map(R,'.105 .061 .49378 .67361 .7391 .81056'.split())
def A(i): return V-i+(L-i)**2/(D+i)
def bridge(r,j,q):
    e=iv.exp(b*t0)*r**b
    def I(i):return A(i)*(r**(2*i)-e*iv.exp(-2*i*t0))/(b-2*i)
    U=I(2)*iv.exp(4*s)
    H=I(1)-U*iv.exp(-2*s)
    assert U>0 and H>0
    return (e*J+U*Q+w*H)/r**2,(I(0)-R('.5')+e*j-(1-q)*U-k*H)/r**2
def lower(r):
    return sum(comb(2*i,i)*(4/iv.pi**2)**i/(2*i*(2*i-1))*r**(2*i-2)*(1-R(2*i*(i-1))/(3*(i+1))*r**8) for i in range(1,11))
S=R('.69')
def short(l,h):
    r=R([l,h])
    a,x=bridge(r,R('.290'),R('.497'))
    if a+3*r**2*max(R(0),x.b)**2<lower(r)-R('.001'):return 1
    assert h-l>R('.0000001'),(l,h,a,x,lower(r))
    m=(l+h)/2
    return short(l,m)+short(m,h)
def early(l,h):
    r=R([l,h])
    y=w/2+(R('.4555')-w/2)*r/S-R('.073')*w**2*r*(S-r)
    if y<lower(r)-R('.0002'):return 1
    assert h-l>R('.0000001'),(l,h,y,lower(r))
    m=(l+h)/2
    return early(l,m)+early(m,h)
if __name__=='__main__':
    assert B>C>4 and C<5 and B<7 and 0<alpha<1 and 6<b<7
    assert A(1)>A(2)*iv.exp(2*(s-t0)) and A(2)>0
    for i in [3,4]:assert A(i)*iv.exp(2*(i-2)*(s-t0))<A(2)
    # Run same mesh proof directly with integer enclosures.
    ec.iv=iv
    ec.R=iv.mpf
    ec.L=iv.ln(R(2))
    ec.ln=iv.ln
    ec.angular(alpha,C,B,b)
    for j,q,c in [('.275','.471','.0246'),('.290','.497','.034')]:
        a,x=bridge(S,R(j),R(q))
        print('Anchor at .69',a,x)
        assert a<R('.45451') and x<R(c)
    assert 1/(12*S**2)>R('.175')
    assert R('.45451')+R('.0246')**2/R('.700')<R('.4555')
    assert R('.034')<R('.175')*R('.36')
    assert (k-w)/2>R('.073')*S**2*k**2
    assert (w-k/4)*(R('.5')-R('.05')*S**2*(w-k/4))*4/3<w*(R('.5')-R('.073')*S**2*w)
    print('Short bridge cells',short(S,R('.73')))
    print('Remaining cells',early(R(0),S))
    print('Centered dissipation checks passed.')
