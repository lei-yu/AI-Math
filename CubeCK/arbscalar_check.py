"""Six degree-twelve polynomials in the centered angular inequality."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

def mul(x,y):
    a=[Q(0)]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            a[i+j]+=u*v
    return a
def lin(x,y,b):
    assert len(x)==len(y)
    return [u+b*v for u,v in zip(x,y)]

def check(a,C,S,i):
    assert 0<S and S**2<1-a*a
    d=[Q(1),Q(1)]
    X=[a*i/2,a*(i+1)/2]
    D,Z=mul(d,d),mul(X,X)
    L=mul(lin(D,Z,-1),lin(D,Z,-Q(1,2)))
    L=mul(L,lin(Z,D,12*C-a*a/10))
    phi=lin([S*x for x in mul(mul(D,D),D)],L,-1)
    v=lin([x*(2*S+a*a/2) for x in D],Z,-Q(1,2))
    for _ in range(3): phi=mul(phi,v)
    Ad=[a,a]
    p=lin(Ad,X,-1)
    for _ in range(3): p=mul(p,lin(Ad,X,1))
    for _ in range(4): p=mul(p,D)
    f=lin(phi,p,-1)
    assert len(f)==13 and min(f)>Q('.033')
    print("Centered angular polynomial passed",a,C,i)
if __name__=='__main__':
    for a,C,S in [('.73','.05','.6834'),('.50','.073','.866'),('.32','.079','.9474')]:
        for i in range(2):
            check(Q(a),Q(C),Q(S),i)
