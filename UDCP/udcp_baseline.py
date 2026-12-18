"""Rational certificate for the paired full and projected coupling converse.
Run with Python 3.9+ and assertions enabled. Only the standard library is used.
All divisions on integers round down. Printed rates are rounded up.
"""
from math import isqrt
M = 10**32
E = 10**13  # 10^-19 in real units, including all elementary errors
U = 10**6
G = 500
Q = 2500
K = 214011
N = 80
SHIFTS = [
    (2, 2713209, 9562), (3, 2808890, 8514), (4, 2808890, 8639),
    (5, 2808890, 7163), (6, 2907945, 6161), (7, 2907945, 6889),
    (10, 3010493, 1855), (11, 3116658, 1195), (12, 3116658, 3575),
    (13, 3116658, 4938), (14, 3226567, 6282), (15, 3226567, 8120),
    (16, 3340352, 9978), (17, 3340352, 12236), (18, 3458149, 15163),
    (19, 3458149, 16889), (20, 3580100, 16628),
]
TABLE = [
    (2479073, 271444), (2490023, 258685), (2497283, 252703), (2501780, 250407),
    (2504659, 250469), (2508084, 249278), (2512330, 248754), (2515275, 250168),
    (2529462, 243288), (2548943, 235072), (2568128, 227642), (2590101, 215206),
    (2608419, 204491), (2630838, 190415), (2651385, 175747), (2671384, 155353),
    (2693115, 132631), (2714931, 106633), (2740264, 73127), (2755599, 36843),
    (2774870,0),
]
WIDTH = [1]*20 + [20]
def reduced(a,b):
    assert 0 < b <= a <= 2*b
    r,s = a-b,a+b
    x = M*r//s
    v = 0
    for j in range(40):
        v += 2*x//(2*j+1)
        x = x*r*r//(s*s)
    return v
LN2 = reduced(2,1)
def lg(a,b=M):
    assert a > 0 and b > 0
    k = a.bit_length()-b.bit_length()
    if (a<<max(0,-k)) < (b<<max(0,k)):
        k -= 1
    return k*M + M*reduced(a<<max(0,-k),b<<max(0,k))//LN2
def h(p):
    if p in (0,M): return 0
    assert 0 < p < M
    return -(p*lg(p)+(M-p)*lg(M-p))//M
def cost(W):
    return lg(2*U+W,U)-lg(W,U)//2 + E
def f(W,z):
    # F_beta(z) = Phi_beta(0,sqrt(1-z)).
    a,b = W*W+U*U,W*W-U*U
    beta = lg(W,U)//2
    p = (M-isqrt(M*(M-z)))//2
    t = (M*a-isqrt(M*M*a*a-M*z*b*b))//(2*b)
    assert 0<=t<=p and p+t<=M
    return (h(p-t)+h(p+t))//2 + 2*beta*t//M - h(p)
assert M%(G**8)==0 and M%(2*G*G)==0 and M%Q==0
P=[i*i*M//(2*G*G) for i in range(G+1)]
X=[h(p) for p in P]
V=[4*p*(M-p)//M for p in P]
def grid():
    rows=[]
    for i,p in enumerate(P):
        row=[]
        for j,q in enumerate(P[:i+1]):
            assert (2*p*q)%M==0 and V[i]*V[j]%M==0
            e=(X[i]+X[j]-h(p+q-2*p*q//M))//2-E
            a,r=divmod(Q*(V[i]*V[j]//M),M)
            row.append((j,e,a,r))
        rows.append(row)
    return rows
def certify():
    assert __debug__ and N == 2*sum(WIDTH) and 0 <= K <= U
    assert len(WIDTH)==len(TABLE)
    assert all(0<l<=N//2 and U<W<4*U and w>0 for l,W,w in SHIFTS)
    L=sum(w for l,W,w in SHIFTS)
    assert L<=U
    rows=grid()
    F={W:[f(W,v) for v in V] for l,W,w in SHIFTS}
    # Each entry is in units of 1/(M*U).
    shallow=[sum(w*F[W][i] for l,W,w in SHIFTS) for i in range(G+1)]
    total=mu=left=0
    for m,(W,A) in enumerate(TABLE):
        assert 0<=A<=U and U<W<4*U
        right=left+WIDTH[m]
        assert not any(left<l<right for l,_,_ in SHIFTS)
        deep=[sum(w*F[W][i] for l,W,w in SHIFTS if left>=l) for i in range(G+1)]
        tail=sum(width*a for width,(_,a) in zip(WIDTH[m+1:],TABLE[m+1:]))
        Y=[f(W,i*(M//Q)) for i in range(Q+1)]
        slope=[0]+[max(0,Y[i]-Y[i-1]-2*E) for i in range(1,Q+1)]
        C=[-5*M]*(G+1)
        for i,row in enumerate(rows):
            for j,e,a,r in row:
                Fmin=Y[a]-E+slope[a]*r//M
                Z=K*(X[i]+X[j])-U*Fmin
                C[i]=max(C[i],(Z-shallow[j]-deep[i])//U+5*E)
                C[j]=max(C[j],(Z-shallow[i]-deep[j])//U+5*E)
        total += 2*WIDTH[m]*cost(W)
        I=8 if A else 1
        for b in range(I+1):
            t=I*left+WIDTH[m]*b
            factor=1 if b in (0,I) else 2
            w=I*tail+(I*right-t)*A
            val=max(C[i]+C[j]-(w*(X[i]+X[j])+A*(N*I-t)*e)//(N*U*I)
                    for i,row in enumerate(rows) for j,e,_,_ in row)
            total += WIDTH[m]*factor*(val//(2*I)+5*E)
            mu += WIDTH[m]*A*left if b==0 else (WIDTH[m]*A*right if b==I else 0)
        left=right
    loss=(2*K*6*M+5*U*G*G-1)//(5*U*G*G)
    project=sum(w*(l*(lg(3,1)+E)+(N-l)*(cost(W)+F[W][-1]+E)) for l,W,w in SHIFTS)
    num=2*N*(U*(total+N*loss)+project)
    den=M*(2*N*N*(U+K+L)-mu)
    print("Number of projected inequalities:",len(SHIFTS))
    print("Interpolation allowance in units of 1e-12:",(loss*10**12+M-1)//M)
    print("Numerator:",num)
    print("Denominator:",den)
    print("Capacity upper bound in units of 1e-12:",(num*10**12+den-1)//den)
    assert den>0 and num*10**12<=den*1458385441370
if __name__ == '__main__':
    certify()
