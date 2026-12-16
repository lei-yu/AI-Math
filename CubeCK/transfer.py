"""Pipe the output of transfer.cpp to this program. Requires mpmath 1.3.0."""
import sys
from mpmath import iv
if not __debug__: raise RuntimeError('Assertions required')
iv.dps=35
R=iv.mpf
K=R('1.8064')
U=10**16
tag,area=input().split()
assert tag=='slab'
deficit=R('.42')*(K-R(area)/U)/iv.pi
print('Slab correction at most',deficit,flush=True)
assert deficit<R('.00004')
v=R(0)
for i in range(120,840):
    j,l=map(int,input().split())
    assert i==j and 0<l<2*U
    x,y=R(i)/2000,R(i+1)/2000
    if i<360:
        h,eps=R(2),R(0)
    else:
        h,eps=R('1.87'),R('.0000033')
        if i==360: v*=x**(2-h)
    D=((h-1)*K-R(l)/U)/iv.pi+eps/x
    if D.b>0:
        v+=R(D.b)*(y-x)/x**h
    if (i+1)%40==0:
        print(i+1,float(y.a),float((v*y**h).b))
assert v*y**h<R('.000475')
print('Total deficit at most',v*y**h+deficit,flush=True)
assert v*y**h+deficit<R('.000515')
assert not sys.stdin.read().strip()
