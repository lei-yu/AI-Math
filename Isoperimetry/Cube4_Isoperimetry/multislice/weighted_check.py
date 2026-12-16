"""Integer and rational certificate for the weighted edge inequality."""
from fractions import Fraction as F
from math import comb, isqrt
import numpy as np
if not __debug__:
    raise RuntimeError("Run without -O")

def polynomials():
    # Interpolate using n+1 rational values, then pass to Bernstein coefficients.
    r=F(128,125)
    z0=2*r**3/9
    eta=(r-1)/z0
    slope=F(3,2)/r**2
    assert eta>F(1,10)
    def d(t):
        return (1-t)**2*(F(2,3)+(F(157,100)-F(2,3))*t)+(1+t)*t*t/8
    def disc(t,z):
        b=-(1+t)*(1+eta*z)
        c=t
        q=z*d(t)
        return -(18*b*c*q-4*b**3*q+b*b*c*c-4*c**3-27*q*q)
    def ab(t):
        return (d(t)+t*(1+t)*slope)**2-F(2,3)*(1+t)**3*d(t)
    for fn in (lambda t:disc(t,z0),lambda t:disc(t,F(1,2)),ab):
        n=6
        for i in range(32):
            # Coefficients of fn((i+t)/32) in the monomial basis
            a=[0]*(n+1)
            for j in range(n+1):
                b=[F(1)]
                for k in range(n+1):
                    if k!=j:
                        b=[(n*x-k*y)/(j-k) for x,y in zip([0]+b,b+[0])]
                a=[x+y*fn(F(i*n+j,n*32)) for x,y in zip(a,b)]
            # Convert the monomial basis to Bernstein via t^k.
            for j in range(n+1):
                assert sum(a[k]*F(comb(j,k),comb(n,k)) for k in range(j+1))>=0
    print("Three degree-six polynomial checks passed.")

S=10**7
N=3000
n=N**3
M=N*127//100
ii=np.arange(1,M+1,dtype=np.int64)
x=ii**3
bp=np.array([min(i*i*N,isqrt(i**3*n)) for i in range(1,M+1)],dtype=np.int64)
wp=np.array([min(i*i*N,isqrt(i**3*n)+i**3//45) for i in range(1,M+1)],dtype=np.int64)
cn=(6*ii**2-8*ii+3)[1:]
cp=(6*ii**2-4*ii+1)[1:]

def lower(a,b,l):
    t=(S-l)*n+np.where(x<n,a,b)*(x-n)
    ok=t<=bp*S
    q=np.minimum(S,(t+wp-1)//wp)
    f=S*S-q*q
    y=np.sqrt(f).astype(np.int64)
    assert np.all((0<=y)&(y<=S)&(y*y<=f))
    z=np.where(ok,y,0)
    total=np.where(ok[1:]&ok[:-1],cn*z[:-1]+cp*z[1:],0)
    return int(total.sum())

def upper(a,h):
    # x=y^3, y scaled by S, y^2 <= 2-3a+h+a y^3
    l,r=0,S
    while r>l+1:
        m=(l+r)//2
        if m*m*S*S<=(2*S-3*a+h)*S**3+a*m**3: l=m
        else: r=m
    return r

def check():
    todo=[(6400000,6666667,1400000,2222223)]
    visited=accepted=0
    while todo:
        a,b,l,h=todo.pop()
        l=max(l,a-S//2)
        h=min(h,(b+2)//3)
        if h<l:continue
        visited+=1
        J=lower(a,b,l)
        r=upper(a,h)
        # 2/9 * integral > h/S + (1/36)*(r/S)^3
        if 2*J*S*S>(36*h*S*S+r**3)*n:
            accepted+=1
            continue
        if b-a>=2*(h-l) and b-a>1:
            k=(a+b)//2
            todo.extend([(a,k,l,h),(k,b,l,h)])
        elif h-l>1:
            k=(l+h)//2
            todo.extend([(a,b,l,k),(a,b,k,h)])
        else: raise AssertionError((a,b,l,h,J,r))
    print("Visited",visited,"accepted",accepted)

if __name__=='__main__':
    polynomials()
    check()
