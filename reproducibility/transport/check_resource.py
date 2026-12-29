"""Finite independent controls for the resource bounds. Python 3.10+."""
from itertools import product
from fractions import Fraction as F
from math import gcd, lcm, prod
assert __debug__

def val(n,p):
    assert n>0
    b=0
    while n%p==0:
        n//=p
        b+=1
    return b

def ceil(a,b):
    return (a+b-1)//b

# Compare the optimization formulas with brute force over actual matrix
# dimensions and divisibility of numerator/denominator after blocking.
A=0
for d,primes in [(2,(2,)),(6,(2,3)),(12,(2,3)),(30,(2,3,5))]:
    for exps in product(range(-4,5),repeat=len(primes)):
        I=prod(F(p)**a for p,a in zip(primes,exps))
        div=lcm(I.numerator,I.denominator)
        best=10**6
        minima=[prod(p**max(0,ceil(abs(a),R)-val(d,p)) for p,a in zip(primes,exps)) for R in range(1,5)]
        for n in range(1,81):
            r=next(r for r in range(5) if (d*n)**r%div==0)
            assert r==max(ceil(abs(a),val(d*n,p)) for p,a in zip(primes,exps))
            best=min(best,r)
            assert best==(0 if I==1 else next(i+1 for i,t in enumerate(minima) if t<=n))
            for R,t in enumerate(minima,1):
                assert (r<=R)==(n%t==0)
            A+=1
print('matrix index and budget comparisons',A)

# Residual denominators from 2x2 integer actions with a nontrivial
# nilpotent reduction, including oblique and mixed-prime directions.
def apply(M,v):
    a,b,c,d=M
    x,y=v
    return (a*x+b*y,c*x+d*y)
def inv(M):
    a,b,c,d=M
    return tuple(F(t,a*d-b*c) for t in (d,-b,-c,a))
def den(v):
    return lcm(*(t.denominator for t in v))
B=0
for M in [(0,2,1,0),(2,1,0,2),(6,1,0,12),(2,1,1,5),(7,3,0,2),(1,2,3,1),(3,1,0,3)]:
    T=inv(M)
    c=den(T)
    primes=[p for p in (2,3,5,7) if c%p==0]
    assert prod(p**val(c,p) for p in primes)==c
    for X in [(1,0),(0,1),(3,-2),(6,9)]:
        u=X
        for j in range(1,26):
            u=apply(T,u)
            a=u
            ds=[]
            for m in range(1,j+1):
                a=apply(M,a)
                ds.append(den(a))
            assert ds[-1]==1
            bp={p:next(i for i,t in enumerate(ds,1) if t%p) for p in primes}
            for m,D in enumerate(ds,1):
                for p in primes:
                    v=val(D,p)
                    assert max(0,bp[p]-m)<=2*v
                    assert v<=val(c,p)*max(0,bp[p]-m)
            b=ds.index(1)+1
            for n in range(1,51):
                H=next(i for i,t in enumerate(ds,1) if n**i%t==0)
                assert max(ceil(bp[p],1+2*val(n,p)) for p in primes)<=H
                assert H<=max(ceil(val(c,p)*bp[p],val(c,p)+val(n,p)) for p in primes)
                for m,D in enumerate(ds,1):
                    t=prod(p**ceil(val(D,p),m) for p in primes)
                    assert (n%t==0)==(m>=H)
                B+=1
            for j0 in range(4):
                m=ceil(b,1+j0)
                assert c**(j0*m)%ds[m-1]==0
print('mixed denominator profile comparisons',B)

# Cyclic three-grade example: exact denominators and two equal-size
# spectator families. A stack has coefficient content equal to the
# product of the contents, so no exponentially large tensor is needed.
def conv(x,y):
    return tuple(sum(x[i]*y[(j-i)%len(x)] for i in range(len(x))) for j in range(len(x)))
def power(x,m):
    v=(1,)+(0,)*(len(x)-1)
    for _ in range(m):v=conv(v,x)
    return v
u=(F(1),F(0),F(0))
# pi^2/7=(8+5*zeta)/7, Fourier coordinates (1,pi/bar_pi).
w=(F(6,7),F(3,7),F(-2,7))
assert conv(w,(w[0],w[2],w[1]))==(1,0,0)
C=0
for k in range(1,41):
    u=conv(u,w)
    a=u
    for m in range(1,k+3):
        a=conv(a,(8,1,1))
        assert den(a)==7**max(0,k-m)
        if m>=2: assert min(a)>0
        y=power((4,3),m)
        assert sum(y)**k==7**(m*k) and y[0]-y[1]==1
        assert gcd(*y)**k==1
        assert (gcd(*y)**k%den(a)==0)==(m>=k)
        assert 7**(m*k)%den(a)==0
        C+=1
print('equal-dimension spectator comparisons',C)
