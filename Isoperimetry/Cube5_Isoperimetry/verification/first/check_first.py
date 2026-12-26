"""Exact certificate for the first transition. Requires Python 3.8 or newer."""
import math
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("This certificate requires assertions. Run without -O.")

S = 1_000_000
N = 600
L = 7*N//5
n = N**3
mesh = []
for i in range(1,L+1):
    power = i**3
    denom = min(i*i*N, math.isqrt((1114**2*power*n)//10**6))
    mesh.append((power-n,denom,6*i*i-8*i+3,6*i*i-4*i+1))


def mass(x,w0,w1):
    """Lower integral multiplied by 4*N**3*S, for x,w0,w1 scaled by S."""
    total = prev = 0
    offset = (S-x)*n
    for shift,denom,lc,rc in mesh:
        t = offset + (w0 if shift < 0 else w1)*shift
        q = (t + denom-1)//denom
        cur = math.isqrt(S*S-q*q) if q<S else 0
        if prev and cur:
            total += lc*prev + rc*cur
        prev = cur
    return total


def check_mass():
    boxes = [(300,250000,0,750000)]
    count = 0
    while boxes:
        l,h,a,b=boxes.pop()
        # Only x<=.22 or x+w<=.92 needs testing
        if l>=220000 and l+a>=920000:continue
        if mass(l,a,b)*179 > h*1000*4*n:
            count += 1
            continue
        if 20*(h-l)>=7*(b-a) and h-l>1 or b-a==1:
            assert h-l>1,(l,h,a,b)
            k=(l+h)//2
            boxes.extend([(l,k,a,b),(k,h,a,b)])
        else:
            k=(a+b)//2
            boxes.extend([(l,h,a,k),(l,h,k,b)])
    print('mass boxes',count)



def check_ratio():
    for x in range(220000,250000,5000):
        for a in range(670000,750000,5000):
            assert mass(x,a,a+5000)*179 > 950*(x+5000)*4*n
    print('ratio boxes',6*16)


def cbrt_floor(n):
    l,r=0,1
    while r**3<=n:r*=2
    while r-l>1:
        p=(l+r)//2
        if p**3>n:r=p
        else:l=p
    return l

def check_length():
    intervals=[0,1,2]+list(range(5,81,5))
    B=F(41,20)
    rho=F(1791,10000)
    K=F(333,100)
    k=F(3,5)
    Xtail=rho*k/(F(95,100)*(1-k*F(9,100)))
    assert F(1791,10000)>F(9,16)/F(31415,10000)
    assert F(76,100)**4*(1-k*F(8,100))>F(3,4)**4
    Nbins=1000
    scale=10**11
    maxima=0
    for a,b in zip(intervals,intervals[1:]):
        l,h=F(a,1000),F(b,1000)
        X=k*(l if l else h)
        U=Xtail+1/B
        if l==0:
            y=F(85,1000)
            assert X<=y**3 and (F(3,4)+1/k)*y<1
            U+=3*rho*y/(K*(1-(F(3,4)+1/k)*y))
        def floor(q):return q.numerator//q.denominator
        def gap(z):
            j=min(cbrt_floor(floor(z**2*scale**3)),
                  math.isqrt(floor(F(1114,1000)**2*z*scale**2)))
            q=F(3,4)*z+h if h<=F(3,100) else F(78,100)*z+max(l*(1-z),h*(1-z))
            return F(j,scale)-q
        dx=(B-X)/Nbins
        y=gap(X)
        for i in range(Nbins):
            z=X+dx*i
            w=gap(z+dx)
            assert min(y,w)>0
            U+=F(1+floor(scale*rho*dx*(1-z/B)/(K*min(y,w))),scale)
            y=w
        maxima=max(maxima,U)
        assert U<F(99,100),(l,h,U)
    print('length boxes',len(intervals)-1,'rounded up by 1e-6',1+floor(maxima*10**6))
if __name__=='__main__':
    check_mass()
    check_ratio()
    check_length()
