"""C3 exact Fourier and lattice checks. No third-party dependencies."""
from fractions import Fraction as F
from itertools import product
assert __debug__
# a+b*zeta, zeta^2=-1-zeta
def multiply(x,y):
    a,b=x
    c,d=y
    return (a*c-b*d,a*d+b*c-b*d)
def conj(x):
    a,b=x
    return a-b,-b
def coeff(d,x):
    a,b=x
    c=(d-a-b)/3
    return (a+c,b+c,c)
def integral(v):return all(x.denominator==1 for x in v)
def conv(x,y):return tuple(sum(x[j]*y[(i-j)%3] for j in range(3)) for i in range(3))
def v7(n):
    v=0
    while n%7==0:
        n//=7
        v+=1
    return v
pi=(3,1)
assert multiply(pi,conj(pi))==(7,0)
u=tuple(F(x,7) for x in multiply(pi,pi))
w=(1,0)
count=0
for k in range(1,101):
    w=multiply(w,u)
    assert multiply(w,conj(w))==(1,0)
    for n in [1,2,3,7,14,49,343,7**k]:
        r=(k+v7(n))//(1+v7(n))
        for R in sorted({0,1,2,r-1,r,r+1,max(2,r)}):
            a=(10*n)**R
            z=tuple((7*n)**R*x for x in w)
            v=coeff(a,z)
            t=coeff(a,conj(z))
            assert integral(v)==integral(t)==(R>=r)
            if R>=2: assert min(v+t)>0
            assert conv(v,t)==coeff(a*a,(F((7*n)**(2*R)),F(0)))
            if n==7**k and R==2:assert integral(v) and min(v+t)>0
            count+=1
print(count,'exact C3 cases passed, k=1..100')
