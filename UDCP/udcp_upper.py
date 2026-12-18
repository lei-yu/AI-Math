"""Rational certificate for the paired full and projected coupling converse.
Run with Python 3.9+ and assertions enabled. Only the standard library is used.
All divisions on integers round down. Printed rates are rounded up.
"""
from math import isqrt
M = 10**32
E = 10**13  # 10^-19 in real units, including all elementary errors
U = 10**6
G = 500
Q = 1250
K = 247314
N = 48
B = 8
SHIFTS = [
    (2, 2789487, 6808), (5, 2989698, 4412), (6, 3095130, 10983),
    (7, 3095130, 14759), (8, 3204280, 19108), (9, 3317278, 26176),
    (10, 3317278, 36074), (11, 3434262, 52417), (12, 3555371, 47513),
]
TABLE = [
    ([2698480, 2383813, 2214927, 2088895, 2026110, 2000000, 2000000, 2000000], 446599),
    ([2728406, 2490546, 2370162, 2238121, 2141824, 2018322, 2000000, 2000000], 410496),
    ([2816165, 2655562, 2454423, 2359636, 2259232, 2093670, 2000000, 2000000], 389818),
    ([2836922, 2730405, 2518529, 2447558, 2350556, 2171565, 2055251, 2000000], 374044),
    ([2836915, 2831619, 2567486, 2508191, 2433561, 2238288, 2122932, 2013681], 363051),
    ([2836918, 2836916, 2638518, 2557060, 2517649, 2297221, 2182878, 2071321], 353403),
    ([2727576, 2836920, 2759835, 2593358, 2554828, 2347445, 2228851, 2131102], 344458),
    ([2591858, 2836913, 2822610, 2636933, 2623996, 2396802, 2277578, 2193116], 329864),
    ([2539225, 2836912, 2836921, 2676895, 2655979, 2435593, 2315424, 2293339], 316109),
    ([2441893, 2619223, 2836954, 2740929, 2694677, 2501401, 2378930, 2404609], 270756),
    ([2324704, 2540547, 2836962, 2791127, 2741631, 2573506, 2449386, 2530248], 203851),
    ([2227206, 2395582, 2596488, 2818423, 2808570, 2638710, 2539075, 2701884], 99115),
    ([2134174, 2325926, 2498351, 2836925, 2836919, 2683722, 2617950, 2836913], 0),
]
WIDTH = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 12]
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
    # At each probability node pick a distribution on the B parameters.
    # Interpolate between consecutive parameter indices using scaled h.
    choice=[]
    for x in X:
        y=min((B-1)*M,max(0,(B-1)*x))
        b=min(B-2,y//M)
        choice.append((b,y-b*M))
    for m,(Ws,A) in enumerate(TABLE):
        assert 0<=A<=U and len(Ws)==B and all(U<W<4*U for W in Ws)
        right=left+WIDTH[m]
        assert not any(left<l<right for l,_,_ in SHIFTS)
        deep=[sum(w*F[W][i] for l,W,w in SHIFTS if left>=l) for i in range(G+1)]
        tail=sum(width*a for width,(_,a) in zip(WIDTH[m+1:],TABLE[m+1:]))
        allC=[]
        for W in Ws:
            Y=[f(W,i*(M//Q)) for i in range(Q+1)]
            slope=[0]+[max(0,Y[i]-Y[i-1]-2*E) for i in range(1,Q+1)]
            C=[-5*M]*(G+1)
            for i,row in enumerate(rows):
                for j,e,a,r in row:
                    Fmin=Y[a]-E+slope[a]*r//M
                    Z=K*(X[i]+X[j])-U*Fmin
                    C[i]=max(C[i],(Z-shallow[j]-deep[i])//U+5*E)
                    C[j]=max(C[j],(Z-shallow[i]-deep[j])//U+5*E)
            c=cost(W)
            allC.append([v+c for v in C])
        def averaged(i,j):
            b,r=choice[j]
            return (allC[b][i]*(M-r)+allC[b+1][i]*r+M-1)//M
        pairs=[(averaged(i,j)+averaged(j,i),X[i]+X[j],e)
               for i,row in enumerate(rows) for j,e,_,_ in row]
        I=16 if A else 1
        for b in range(I+1):
            t=I*left+WIDTH[m]*b
            factor=1 if b in (0,I) else 2
            w=I*tail+(I*right-t)*A
            val=max(c-(w*x+A*(N*I-t)*e)//(N*U*I) for c,x,e in pairs)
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
    assert den>0 and num*10**12<=den*1457822219752
if __name__ == '__main__':
    certify()
