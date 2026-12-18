"""Exact integer checks for the six-bit seed and its global pentagon pairing.
Run with Python 3.10 or later, with assertions enabled. No external packages.
"""
from itertools import product, combinations
from math import isqrt

A = (0, 3, 5, 10, 20, 24, 39, 43, 53, 58, 60, 63)
D = (0, 13, 14, 19, 22, 25, 31, 32, 38, 41, 44, 45, 46, 49, 50, 51, 54, 57)
Z = (29, 15, 30, 23, 27)
B = D + Z
def tern(x):
    return sum(((x >> i) & 1) * 3**i for i in range(6))
def flip(b):
    return b if b.bit_count() % 2 else 63-b
def f(a):
    return a.bit_count()-3
def g(b):
    if b == 0:
        return -3
    return 0 if b.bit_count() % 2 else 1

def verify_letters():
    for alphabet in (A,B):
        assert len(set(alphabet)) == len(alphabet)
        assert all(0 <= x < 64 for x in alphabet)
    assert len(A) == 12 and len(D) == 18 and len(Z) == 5
    assert set(B).intersection(map(flip,B)) == {b for b in B if b.bit_count()%2}
    assert sorted(map(f,A)) == [-3]+[-1]*5+[1]*5+[3]
    assert sorted(map(g,D)) == [-3]+[0]*12+[1]*5
    assert set(map(g,Z)) == {1}
    diff = {tern(a)-tern(c) for a,c in product(A,repeat=2)}
    cycle = {frozenset((b,Z[i-1])) for i,b in enumerate(Z)}
    for rho in (lambda b:b,flip):
        edges = {frozenset((b,d)) for b,d in combinations(B,2)
                 if tern(rho(b))-tern(rho(d)) in diff}
        assert edges == cycle
    for i,j in combinations(range(5),2):
        assert (i-j)%5 in (2,3) or (2*i-2*j)%5 in (2,3)
    # Witnesses for the exact filling-capacity result.
    for i in range(5):
        for wt in (2,4):
            assert any(tern(a)+tern(Z[i]) == tern(c)+tern(Z[(i+1)%5])
                       for a,c in product(A,repeat=2)
                       if a.bit_count() == wt == c.bit_count())
    cross = 0
    for a,c,b,d in product(A,A,B,B):
        if tern(a)+tern(b) == tern(c)+tern(flip(d)):
            assert f(c)-f(a) == g(b)+g(d)
            cross += 1
    print("Seed graphs and all",cross,"mixed collisions checked.")

def counts(m=200):
    from math import comb
    Acount = [1]
    for _ in range(m):
        out = [0]*(len(Acount)+3)
        for i,x in enumerate(Acount):
            for j,w in enumerate((1,5,5,1)):
                out[i+j] += w*x
        Acount = out
    assert sum(Acount) == 12**m
    a = sum(x for i,x in enumerate(Acount) if abs(2*i-3*m)<=28)
    # p[j] represents (5 + sqrt(5))**j in the integer basis 1,sqrt(5).
    p = [(1,0)]
    for j in range(m):
        x,y = p[-1]
        p.append((5*x+5*y,x+5*y))
    u,v = 0,0
    for e in range(m+1):
        l,r = ((28,32),(29,29),(30,30),(27,31))[e%4]
        assert l+r>56
        for z in range(e+1):
            s = e-4*z
            multiplicity = int(s>=l)+int(s>=r)
            if not multiplicity:
                continue
            w = comb(m,e)*12**(m-e)*comb(e,z)*multiplicity
            x,y = p[e-z]
            u += w*x
            v += w*y
    return a,u,v

def lower_log(n):
    # Return an integer lower bound on 2^64 log_2 n, by repeated squaring.
    e = n.bit_length()-1
    x = (n<<100)>>e
    for _ in range(64):
        x = (x*x)>>100
        bit = int(x >= 2<<100)
        x >>= bit
        e = 2*e+bit
        assert 1<<100 <= x < 2<<100
    return e

def verify_rate():
    a,u,v = counts()
    assert min(a,u,v)>0
    n = 6*200
    e = lower_log(a*(u+isqrt(5*v*v)))
    assert e*10**15 > (1321073058280929*n)<<64
    print("Asymptotic lower bound in units of 10^-15:", e*10**15//(n<<64))
    x,y = 1,0
    for j in range(1,65):
        x,y = u*x+5*v*y,u*y+v*x
        if j in (1,2,4,8,16,32,64):
            e = lower_log(a**j*(x+2*y))
            print("Length",j*n,"lower bound in units of 10^-15:",e*10**15//((n*j)<<64))
            if j==1:
                assert e*1000 > (1321*n)<<64
            if j==64:
                assert e*10**6 > (1321072*n*j)<<64

if __name__=='__main__':
    verify_letters()
    verify_rate()
