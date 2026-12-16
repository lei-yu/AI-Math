"""Integer bounds for the exponent 2/3 in the 4-dimensional cube."""
from math import isqrt
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled (omit -O).")

Q = 10**9
def ceildiv(n,d):
    assert d>0
    return -(-n//d)

def icbrt(n):
    a,b=0,1
    while b*b*b<=n: b*=2
    while b>a+1:
        m=(a+b)//2
        if m*m*m<=n: a=m
        else: b=m
    return a

def coslow(n,d):
    """floor(Q sqrt((1-(n/d)^2)_+))."""
    if n>=d: return 0
    return isqrt((Q**2*(d*d-n*n))//(d*d))

def clipping(t,d,j0=0):
    """tau<=t/9000, j0/1000<=delta<=d/1000. Bound K/D, height and stretching."""
    N=2000
    # Integrand of K/D decreases on 0<=y<=3/2. The argument of H is
    # delta^(1/3) (1+2y/3) / y^(2/3).
    k=0
    for i in range(3*N//2):
        v=icbrt(Q**3*1000*i*i//(d*N*N))
        k+=Q-coslow(Q*(3*N+2*i),3*N*v)
    K=ceildiv(t*k,9000*N)
    # Integral from max(3 delta/2,0) to 2. Split at 1.
    I=0
    for j in range(j0,d):
        # j/1000<=delta<=(j+1)/1000.
        I2=0
        for i in range(N,2*N):
            den=min(icbrt(Q**3*i*i//(N*N)),isqrt(Q**2*i*2000//(N*t)))-ceildiv(Q*2*(i+1),3*N)-(j+1)*Q//1000
            I2+=ceildiv(Q**2*(2*N-i),2*N*den)
        I1=0
        for i in range(N):
            if 2000*(i+1)**3<3*j*N**3: continue
            # x=z^3, i/N<=z<=(i+1)/N; delta/z^2<=2z/3.
            u=ceildiv(2*Q*(i+1),3*N)
            e=min(u,ceildiv((j+1)*N*N*Q,1000*i*i)) if i else u
            den=Q-u-e
            I1+=ceildiv(3*Q**2*(2*N**3-i**3),2*N**3*den)
        I=max(I,I1+I2)
    L=Q//2-ceildiv(t*100*I,9000*333*N)
    # l(1-3delta/2) - 3delta*l^2/8 > K/D, increasing in l.
    lower=L-ceildiv(3*d*L,2000)-ceildiv(3*d*L**2,8000*Q)
    print('clipping',t,d,'K upper',K,'L lower',L,'margin',lower-K,flush=True)
    assert lower>K

# Cost inequality. tau=tau_numerator/T; d=d_numerator/C.
T=9000*64
C=3000*128
N=1500
base=[icbrt(Q**3*i*i//(N*N)) for i in range(3*N+1)]
@lru_cache(None)
def profile(t):
    # pi<=355/113. Return lower bounds on I3(Vx)/J.
    cap=(2*113*Q*T*T)//(9*355*t*t)
    return [min(base[i],isqrt((Q**2*2*i*T)//(9*N*t)),cap) for i in range(3*N+1)]

count=0
clearance=Q
def prove(t0,t1,d0,d1):
    global count,clearance
    count+=1
    # Each positive integrand has its minimum at an endpoint on each
    # subinterval by convexity of the superlevel sets.
    p=profile(t1)
    s,last=0,0
    A,B,D=Q*d1*3*N,2*Q*C,3*N*C
    for i in range(1,3*N+1):
        z=coslow(A+B*i,D*p[i])
        s+=min(last,z)
        last=z
    lower=s*t0//(N*T) - ceildiv(Q*(C//3-d0),C)
    if lower>0:
        clearance=min(clearance,lower)
        return
    if (t1-t0)*C>=(d1-d0)*T and t1-t0>1:
        m=(t0+t1)//2
        prove(t0,m,d0,d1)
        prove(m,t1,d0,d1)
    elif d1-d0>1:
        m=(d0+d1)//2
        prove(t0,t1,d0,m)
        prove(t0,t1,m,d1)
    else:
        raise AssertionError((t0,t1,d0,d1,lower))

if __name__=='__main__':
    clipping(1836,72)
    clipping(2000,30)
    clipping(2000,56,30)
    prove(1611*64,1836*64,72*C//1000,C//6)
    print('cost1',count,clearance,flush=True)
    prove(1836*64,2000*64,56*C//1000,C//6)
    print('cost2 cumulative',count,clearance,flush=True)
