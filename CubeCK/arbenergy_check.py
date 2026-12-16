"""Corrections to the balanced spectral estimates at arbitrary means.
Run together with the original energy_check.py and integer_bounds.py.
"""
if not __debug__: raise RuntimeError('Keep assertions enabled')
import energy_check as ec
from integer_bounds import iv
R,exp=iv.mpf,iv.exp
rows=[
('.58 5.85 8.44 8.719 .061 .105 2 .290 .497 .81056 .73 .745 .0085'),
('.58 5.85 8.44 8.719 .061 .105 2 .290 .497 .81056 .745 .86 0'),
('.58 5.85 8.44 8.719 .061 .105 2 .290 .497 0 .84 .86 0'),
('.58 5.85 8.44 8.719 .061 .105 2 .290 .497 0 .86 .90 0'),
('.617 6.52 9.86 10.143 .061 .105 4 .290 .497 .47 .86 .90 0'),
('.632 7.64 11.78 12.0885 .044 .085 2 .243 .44 0 .90 .93 0'),
('.68 8.3 13.7 13.7838 .044 .06 4 .243 .36 0 .90 .93 0'),
('.68 8.3 13.7 13.7838 .044 .06 5 .243 .36 0 .90 .93 0')]
def check(row):
    a,C,B,b,t0,s,p,j,q,k,lo,hi,limit=map(R,row.split())
    p=int(p)
    def A(d): return B*a**2*(C-d)/(B+d-C)
    def evals(x):
        e=exp(b*t0)*x**b
        def I(d):
            return A(d)*(x**(2*d)-e*exp(-2*d*t0))/(b-2*d)
        U=I(p)*exp(2*p*s)
        H=I(1)-U*exp(-2*s)
        T=I(0)-R('.5')+e*j-(1-q)*U-k*H
        return T,U,H
    def test(l,r):
        x=R([l,r])
        T,U,H=evals(x)
        if T<limit and U>0 and H>0:return 1
        assert r-l>R('1e-8'),(row,l,r,T)
        h=(l+r)/2
        return test(l,h)+test(h,r)
    print(row,test(lo,hi),'terminal intervals')
    if p==2 and lo<R('.8'):
        ph=R('.75')
        T,U,H=evals(ph)
        e=exp(b*t0)*ph**b
        c=(R('.49378')*e+R('.67361')*U+R('.7391')*H)/ph**2
        assert c<R('.472714315')
        assert T/ph**2 < -R('.00918239')
        assert R('.2163550819')<H/ph**2<R('.216355082')
def short():
    # Use the original interval arithmetic and slab lower bound.
    S=ec.R
    a,C,B,b,t0,s,j0,q0,w=map(S,'.58 5.85 8.44 8.719 .061 .105 .49378 .67361 .7391'.split())
    def A(d): return B*a**2*(C-d)/(B+d-C)
    c=A(1)*w/(b-2)
    d=A(2)*ec.exp(4*s)*(q0-w*ec.exp(-2*s))/(b-4)
    e=ec.exp(b*t0)*(j0-c*ec.exp(-2*t0)-d*ec.exp(-4*t0))
    assert c>0 and d>0 and e>0
    assert S('.00055')-3*S('.0085')**2/S('.73')**2>S('.00005')
    ec.cs=ec.coeffs()
    def test(l,r):
        if ec.slab(l)>c+d*r**2+e*r**(b-2)+S('.00055'): return 1
        assert r-l>S('.0000001')
        h=(l+r)/2
        return test(l,h)+test(h,r)
    print('Short extra margin',test(S('.73'),S('.745')),'terminal intervals')
if __name__=='__main__':
    for row in rows: check(row)
    short()
    print('Arbitrary-mean spectral correction checks passed.')
