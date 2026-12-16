"""Two fixed-time quantitative gaps. Run after fnew_check.py."""
from fnew_check import angles,R,pi,exp,ln,sqrt
if not __debug__:
    raise RuntimeError('Assertions required')

def check(sig,gap,base,row):
    T,*coeffs=map(R,row.split())
    alpha,C,B,b=map(R,angles[base].split())
    s,Q0=(R('.085'),R('.705415')) if base==2 else (R('.06'),R('.751764'))
    t=R(sig)**2/2
    t0=R('.044')
    J0=R('.523211')
    def I(i):
        A=B*alpha**2*(C-i)/(B+i-C)
        return A*(exp(-2*i*t)-exp(-b*(t-t0)-2*i*t0))/(b-2*i)
    P=I(base)*exp(2*base*s)
    H=lambda i:I(i)-P*exp(-2*i*s)
    D=J0*exp(-b*(t-t0))+P*Q0
    L=ln(R(2))-R('1.8064')*R(sig)/pi
    assert t>t0 and P>0 and H(1)>0 and C<9
    assert L-D-T*H(1)>R(gap)
    for i in range(base+1,9):assert H(i)<0
    if base>2:
        for i,c in zip((2,3,4,9,17,25),coeffs,strict=True):
            if i!=base:
                assert H(i)<(c if i<base else -c)*H(1)
    print('Fixed time sigma',sig,'pivot',base,'gap >',gap,flush=True)

if __name__=='__main__':
    for sig,gap,row in [('.42','.00054','.7808 .5681 .2924 .1146 .1559 .109 .0499'),
                        ('.45','.00063','.7818 .5612 .2855 .1106 .1431 .094 .0412')]:
        for base,r in [(2,'.666'),(4,'.766 .512 .201 0 .235 0 0'),(5,row)]:
            check(sig,gap,base,r)
