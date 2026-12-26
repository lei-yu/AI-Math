"""Rational certificate for the five-dimensional first transition. Python 3.8+."""
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions to run this certificate.")

def ceildiv(x,y):return (x+y-1)//y

def icbrt(x):
    a,b=0,1
    while b**3<=x:b*=2
    while b>a+1:
        m=(a+b)//2
        if m**3<=x:a=m
        else:b=m
    return a

S=10**6
rho=F(96,625)
K=F(3,2)
B=F(21,10)
d=F(10524,10000)
assert d**3*F(355,113)*512 < 1875
assert F(3,32)**4 < F(101,1000)**4*F(95,100)**5
assert rho**2*F(31415,20000)**2*F(185,100) > F(101,1000)
assert F(4,5)**5 < F(82,100)**5*(1-K*F(7,100))

@lru_cache(None)
def mesh(N):
    assert N%3==0
    n=N**4
    out=[]
    for i in range(1,4*N//3+1):
        # den <= n min(t^3, d*t^(8/3)), at t=i/N.
        den=min(i**3*N,icbrt(int(d**3*i**8*n)))
        left=10*i**3-20*i*i+15*i-4
        right=10*i**3-10*i*i+5*i-1
        assert left+right==5*(i**4-(i-1)**4)
        ratio=max(S,1+icbrt(int(F(S**3*i,N)/d**3)))
        h=max(0,S-(10*S*(i-1)**4)//(21*n))
        out.append((i**4-n,den,left,right,ratio,h))
    return out

def cost(l,a,b,N):
    """R lower sum integrated against 4*t^3."""
    total=prev=0
    n=N**4
    offset=(S-l)*n
    for y,den,left,right,_,_ in mesh(N):
        v=ceildiv(offset+(a if y<0 else b)*y,den)
        cur=isqrt(S*S-v*v) if v<S else 0
        if prev and cur:
            total+=prev*left+cur*right
        prev=cur
    return rho*F(total,5*n*S)

@lru_cache(None)
def tail_nodes(N):
    return [1+isqrt(isqrt(S**4*N**3//(i**3))) for i in range(1,3*N//2)]

def tail(c,b,N):
    """Upper bound for T by a left sum in z."""
    ct=1+isqrt(isqrt(c*S**3))
    tot=3*N//2*S
    den=N*S**2
    for i,y in enumerate(tail_nodes(N),start=1):
        v=ceildiv(ct*y*(S*N+b*i),den)
        if v<S:tot-=isqrt(S*S-v*v)
    return rho*F(tot,N*S)

def height(l,h,a,b,N):
    """Upper bound for G or None if the angular test cannot be certified."""
    n=N**4
    c0=S-h-b
    offset=(S-l)*n
    v=S
    total=0
    for i,(y,den,_,_,r,H) in enumerate(mesh(N),start=1):
        if H==0:break
        prev=v
        v=ceildiv(offset+(a if y<0 else b)*y,den)
        if 2*S*(n+y)<3*c0*n:continue
        alpha=max(prev,v)
        if i<=N:alpha=min(alpha,ceildiv(i*(2*S+3*b),3*N))
        if alpha>=S:return None
        rs=S*S-alpha*alpha
        Q=c0+a*(i-1)**4//n
        if H*(alpha*alpha+S*alpha-S*S)>10*Q*rs:return None
        total+=ceildiv(H*r*alpha,S*isqrt(rs))
    return 4*rho*F(total,N*S)

def certify():
    boxes=[(60,200000,0,800000)]
    numbers={}
    worst=0
    while boxes:
        l,h,a,b=boxes.pop()
        N=1200 if l<500 else 300
        close=l>=165000 and a>=730000 and l+a>=930000
        ok=False
        for n in ([N,900,1800] if close else [N]):
            D=cost(l,a,b,n)
            if D>F(h,S):
                key=('mass',n)
                ok=True
                break
            if not close:break
            G=height(l,h,a,b,n)
            if G is None:continue
            T=tail(S-l-a,b,n)
            U=1/B+G+10*(F(h,S)-D)+T/(1-K*(F(82,100)-F(a,S)))
            if U<F(998,1000):
                key=('height',n)
                worst=max(worst,U)
                ok=True
                break
            if (h-l)+(b-a)>5000:break
        if ok:
            numbers[key]=numbers.get(key,0)+1
            continue
        if 20*(h-l)>=7*(b-a) and h-l>1 or b-a<=1:
            assert h-l>1,(l,h,a,b,D,locals().get('G'),locals().get('U'))
            k=(l+h)//2
            boxes.extend([(l,k,a,b),(k,h,a,b)])
        else:
            k=(a+b)//2
            boxes.extend([(l,h,a,k),(l,h,k,b)])
    print('Leaves',numbers,'total',sum(numbers.values()))
    print('Largest height bound, units of 1e-9 rounded up',ceildiv(worst.numerator*10**9,worst.denominator))
if __name__=='__main__':certify()
