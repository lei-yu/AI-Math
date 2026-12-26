from math import isqrt
from functools import lru_cache
Q=10**9
N=3000
def ceildiv(n,d):
    assert d>0
    return -(-n//d)
def icbrt(v):
    l,r=0,5*Q
    while r>l+1:
        m=(l+r)//2
        if m**3<=v:l=m
        else:r=m
    return l
def coslow(n,d):
    if n>=d:return 0
    return isqrt(Q**2*(d*d-n*n)//(d*d))

def clipping(j0,d):
    # k<=tau integral from 0 to 1.5 of 1-coslow((1+2x/3)*delta^.25 /(c*x^.75)).
    k=0
    for i in range(3*N//2):
        v=isqrt(isqrt(Q**4*1000*i**3//(d*N**3)))
        k+=Q-coslow(Q*10000*(3*N+2*i),3*N*v*10000)
    K=ceildiv(2*k,10*N)
    # M=2.1
    cap=9*113*Q//710
    I=0
    for j in range(j0,d):
        I2=0
        for i in range(N,21*N//10):
            den=min(isqrt(Q**2*i//N),cap)-ceildiv(Q*2*(i+1),3*N)-(j+1)*Q//1000
            assert den>0
            I2+=ceildiv(Q**2*(21*N-10*i),21*N*den)
        I1=0
        for i in range(N):
            if 2000*(i+1)**4<3*j*N**4:continue
            u=ceildiv(2*Q*(i+1),3*N)
            e=min(u,ceildiv((j+1)*N**3*Q,1000*i**3)) if i else u
            den=min(10000*Q//10000,icbrt(Q**3*N//(i+1)))-u-e
            assert den>0
            I1+=ceildiv(4*Q**2*(21*N**4-10*i**4),21*N**4*den)
        I=max(I,I1+I2)
    L=11*Q//21-ceildiv(200*I,10*333*N)
    lower=L-ceildiv(3*d*L,2000)-ceildiv(9*d*L**2,16000*Q)
    print('clipping',j0,d,'K upper',K,'L lower',L,'margin',lower-K,flush=True)
    assert L>0 and lower>K

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    clipping(0,1)
    clipping(1,3)
    clipping(3,9)
    clipping(9,12)
    clipping(12,15)
