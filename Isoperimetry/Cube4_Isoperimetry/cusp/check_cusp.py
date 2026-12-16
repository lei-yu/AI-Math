"""Check the middle transition inequality by integer arithmetic."""
from math import isqrt
from collections import Counter
import numpy as np

S=10_000_000
TH=S//4
CUT=138
GAMMA=56*S//1000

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
        u=np.arange(3*N//2+1,dtype=np.int64)
        self.lc=6*u[1:]**2-8*u[1:]+3
        self.rc=6*u[1:]**2-4*u[1:]+1
        self.x=u**3*S//N**3
        self.B=np.minimum(np.minimum(u*u*S//N**2,sqrtlo(self.x*S)),9*113*S//710)
        # For x_i at least 1/N^3 and N<=1200, the exact scaled
        # denominator is at least S/N^2 > 1. At i=0 we want R=0.
        self.B=np.maximum(self.B,1)
        self.W=up(up(u**2*S,N**2)*S,self.B)
        self.H=18*N**3

    def check(self,q0,q1,d0,d1,pr=False):
        g=S-q0-d0
        Q=d1+up(q1*(self.x+1),S)
        A=np.minimum(S,up(Q*S,self.B))
        R=sqrtlo(S*S-A*A)
        W=np.where((R[:-1]>0)&(R[1:]>0),self.lc*R[:-1]+self.rc*R[1:],0)
        # The weights are the integrals of the linear interpolant
        # times 3*z^2 after x=z^3, including the factor 2/9.
        D=int(W.sum())//self.H
        if D>g:
            return 'mass'
        if d0<GAMMA or D==0:
            return None
        # All bounds on each accepted rectangle are outward rounded.
        # L0,L1 denote U below. L denotes the lower bound on height.
        M0=(142*S//100-d1)*S//q1
        M1=up((142*S//100-d0)*S,q0)
        L0=CUT*d0//100
        L1=up(CUT*d1,100)
        a=int(np.searchsorted(self.x,L0,side='left'))-1
        b=int(np.searchsorted(self.x,M1))
        if b>=len(R) or M0<2*S or np.any(R[a:b+1]==0):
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
        G=up(int((up(self.W[a+1:b+1]*h,S)*(phi[:-1]+phi[1:])).sum()), 3*self.N*S)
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
        W0+=2*max(0,L1-int(self.x[t])-1)*int(min(R[t],R[t+1]))//(9*S)
        # L1 is an upper bound for U. W0 integrates R up to L1
        # in scaled units, so 2*L1/9 - W0 bounds the needed integral.
        k=up((up(2*L1,9)-W0)*S,d1)
        k=up(k*g,D)
        if k>S//2 or S-L1-g*L1**2//(d0*S)<=1:
            return None
        y=ell*L0//S
        err=ell*(S-L1)//S-up(g*ell**2*L1**2,2*d0*S**3)-up(k*(2*S*S-2*y*S+y*y),2*S*S)
        if pr:
            print('D g M G L ell k err',D,g,M0,G,L,ell,k,err)
        if err>0:
            return 'stretch'
        return None

def verify():
    stat=Counter()
    todo=[(S//2,up(2*S,3),GAMMA,up(S,3))]
    meshes=[Mesh(n) for n in (160,480,1200)]
    count=0
    while todo:
        box=todo.pop()
        q0,q1,d0,d1=box
        if 3*d0+4*q0>3*S:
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
        if size<10:
            m.check(*box,pr=True)
            raise RuntimeError(box)
        if q1-q0>=d1-d0:
            mid=(q1+q0)//2
            todo.extend([(q0,mid,d0,d1),(mid,q1,d0,d1)])
        else:
            mid=(d1+d0)//2
            todo.extend([(q0,q1,d0,mid),(q0,q1,mid,d1)])
    print(count,stat)

if __name__=='__main__':verify()
