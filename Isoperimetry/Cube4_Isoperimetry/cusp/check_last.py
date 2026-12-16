"""Check the final transition inequality by integer arithmetic."""
from math import isqrt
from collections import Counter
import numpy as np

S=10_000_000
TH=65*S//100
RH=3183100
RL=3183098
CUT=124
GAMMA=30*S//1000

def up(n,d):
    return (n+d-1)//d

def sqrtlo(z):
    y=np.sqrt(z).astype(np.int64)
    if not ((y>=0)&(y*y<=z)).all():
        raise RuntimeError('noncertified square root')
    return y

class Mesh:
    def __init__(self,N):
        self.N=N
        u=np.arange(128*N//100+1,dtype=np.int64)
        self.lc=6*u[1:]**2-8*u[1:]+3
        self.rc=6*u[1:]**2-4*u[1:]+1
        self.x=u**3*S//N**3
        self.B=np.minimum(np.minimum(u*u*(11270*S//10000)//N**2,sqrtlo(self.x*S)),S)
        # For x_i at least 1/N^3 and N<=1200, the exact scaled
        # denominator is at least S/N^2 > 1. At i=0 we want R=0.
        self.B=np.maximum(self.B,1)
        self.W=up(up(u**2*S,N**2)*S,self.B)
        self.H=4*N**3

    def check(self,q0,q1,d0,d1,pr=False):
        g=S-q0-d0
        Q=d1+up(q1*(self.x+1),S)
        A=np.minimum(S,up(Q*S,self.B))
        R=sqrtlo(S*S-A*A)
        W=np.where((R[:-1]>0)&(R[1:]>0),self.lc*R[:-1]+self.rc*R[1:],0)
        # The weights are the integrals of the linear interpolant
        # times 3*z^2 after x=z^3, using the lower factor 1/pi.
        D=(int(W.sum())//self.H)*RL//S
        if D>g:
            return 'mass'
        if d0<GAMMA or D==0:
            return None
        # All bounds on each accepted rectangle are outward rounded.
        # L0,L1 denote U below. L denotes the lower bound on height.
        M0=min(206*S//100,(99*S//100-d1)*S//q1)
        M1=min(206*S//100,up((99*S//100-d0)*S,q0))
        L0=CUT*d0//100
        L1=up(CUT*d1,100)
        a=int(np.searchsorted(self.x,L0,side='left'))-1
        b=int(np.searchsorted(self.x,M1))
        if b>=len(R) or M0<14*S//10 or np.any(R[a:b+1]==0):
            return None
        h=S-self.x[a:b]*S//M1
        r=np.minimum(R[a:b],R[a+1:b+1])
        m=np.maximum(A[a:b],A[a+1:b+1])
        Q0=d0+q0*self.x[a:b]//S
        if np.any((r*r//S)*Q0<up(TH*h,S)*np.maximum(0,up(m*m,S)+m-S)):
            return None
        phi=up(A[a:b+1]*S,R[a:b+1])
        if np.max(phi)>12*S or np.max(self.W[a+1:b+1])>2*S:
            return None
        G=up(3*RH*int((up(self.W[a+1:b+1]*h,S)*(phi[:-1]+phi[1:])).sum()), 2*self.N*S*S)
        if G*TH>D*S:
            return None
        L=S-up(S*S,M0)-G-up((g-D)*S,TH)
        if L<=0:
            return None
        ell=L*M1//(M1-L0)
        if ell>S:
            raise RuntimeError('inconsistent lower height')
        # Bound K at q1,d1. The final partial interval uses the
        # smaller of the endpoint values as a constant minorant.
        t=int(np.searchsorted(self.x,L1,side='left'))-1
        W0=int(W[:t].sum())//self.H
        W0+=max(0,L1-int(self.x[t])-1)*int(min(R[t],R[t+1]))//S
        # L1 is an upper bound for U. W0 integrates R up to L1
        # in scaled units, so L1 - W0 bounds the needed integral.
        k=up((L1-W0)*RH,d1)
        k=up(k*g,D)
        y=up(ell*L1,S)
        # Substitute ell into min over y of the lower objective.
        z=isqrt(S*(S-y))
        loss=up((S-z)*S-q0*y,d0)
        err=min(L,ell-loss)-k
        if pr:
            print('D g M G L ell k err',D,g,M0,G,L,ell,k,err)
        if err>0:
            return 'stretch'
        return None

def verify():
    stat=Counter()
    todo=[(33*S//100,S//2,GAMMA,243*S//1000)]
    meshes=[Mesh(n) for n in (160,480,1200)]
    count=0
    while todo:
        box=todo.pop()
        q0,q1,d0,d1=box
        if d0+q0>573*S//1000:
            continue
        count+=1
        size=max(q1-q0,d1-d0)
        result=None
        for m in meshes:
            result=m.check(*box)
            if result or size*m.N>2*S:break
        if result:
            stat[result,m.N]+=1
            continue
        if size<100:
            m.check(*box,pr=True)
            raise RuntimeError(box)
        if q1-q0>=d1-d0:
            mid=(q1+q0)//2
            todo.extend([(q0,mid,d0,d1),(mid,q1,d0,d1)])
        else:
            mid=(d1+d0)//2
            todo.extend([(q0,q1,d0,mid),(q0,q1,mid,d1)])
    print(count,stat)

def small():
    # z=x^(1/3), step 1/10000. Bound the height integral from above.
    N=10_000
    L0=S
    for A,D in [(i,i+1) for i in range(10)]+[(i,i+10) for i in range(10,100,10)]+[(i,i+100) for i in range(100,3000,100)]:
        total=0
        M=189*S//100
        for i in range(12400):
            a,b=i*S//N,(i+1)*S//N
            if b**3*1000000 <=13*A*S**3:continue
            j=min(1127*S//1000,isqrt(S**3//b),S**3//(b*b))
            s=up(10*b,13)
            if a: s=min(s,up(D*S**3,100000*a*a))
            den=j-s-up(b,2)
            if den<=0:raise RuntimeError(i)
            h=max(0,S-a**3//(S*M))
            total+=up(3*S*h,den)
        L=S-up(S*S,M)-up(RH*total*100,S*N*333)
        if L <= (115 if A<100 else 138)*S//1000:raise RuntimeError((A,D,L))
        L0=min(L0,L)
    L=L0
    total=0
    for i in range(13000):
        t=i*S//N
        lo,hi=0,2*S
        while hi-lo>1:
            m=(lo+hi)//2
            if m**3<=S*t*t:lo=m
            else:hi=m
        ratio=S if not lo else min(S,up(311*(2*S+t)*S,2*1127*lo))
        total+=S-isqrt(S*S-ratio*ratio)
    K=up(RH*total,S*N)
    print('Small d bounds scaled by S',L,K)
    if L<=115*S//1000 or K>=113*S//1000:
        raise RuntimeError((L,K))

if __name__=='__main__':
    small()
    verify()
