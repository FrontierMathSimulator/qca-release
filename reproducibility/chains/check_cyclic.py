"""Checks on phases, arithmetic and the finite recurrence. Python 3.10+, no packages."""
from itertools import product
from math import gcd
from random import Random
from indices import cyclic, same_cyclic

if not __debug__:
    raise RuntimeError("Use python without -O")
def divs(n):
    return [i for i in range(1,n+1) if n%i==0]

def primes(n):
    return [p for p in divs(n) if p>1 and len(divs(p))==2]

def paired(n,t,h):
    if t%h: return False
    return gcd(n//h,h,t//h)==1

def classes(n,t,b):
    # Evaluate by all possible kernel orders, using only explicit mixed phases.
    ss=set()
    for h in divs(b):
        if t%h: continue
        m=n//h
        l=t//h
        if any(gcd(l+j*m,h)==1 for j in range(h)):
            ss.add(tuple(p for p in primes(h) if order(h,p)%2))
    return ss

def order(h,p):
    a=0
    while h%p==0:
        a+=1
        h//=p
    return a

def predicted(n,t,b):
    g=gcd(n,t)
    base=[p for p in primes(g) if order(g,p)%2 and b%p**order(g,p)==0]
    return {tuple(p for p,k in zip(base,pattern) if k)
            for pattern in product((0,1),repeat=len(base))}

def phases(n,h):
    # Exponents in units 1/n. l=1 suffices by linearity in t=h*l.
    m=n//h
    L=[(a,b) for a in range(n) for b in range(n) if (b-a)%m==0]
    def plus(A,B): return ((A[0]+B[0])%n,(A[1]+B[1])%n)
    def mu(A,B): return A[0]*((B[1]-B[0])//m)
    def omega(a,b,c): return h*a*((b+c)//n)
    for A,B,C in product(L,repeat=3):
        cob=mu(B,C)+mu(A,plus(B,C))-mu(plus(A,B),C)-mu(A,B)
        goal=omega(A[0],B[0],C[0])-omega(A[1],B[1],C[1])
        assert (cob-goal)%n==0
    # Paired kernel generators and the H^2 shifts in the same units.
    a,b=(m%n,0),(0,m%n)
    for l,j in product(range(m),range(h)):
        val=(l+j*m)*(mu(a,b)-mu(b,a))
        assert (val-(l+j*m)*m)%n==0
    return len(L)**3

def product_vec(a,b):
    n=len(a)
    return tuple(sum(a[j]*b[(i-j)%n] for j in range(n)) for i in range(n))

def example():
    x=(0,1,1)*3
    assert sum(x)==6 and all(product_vec(x,x))
    H=[j for j in range(9) if x[j:]+x[:j]==x]
    assert H==[0,3,6]
    assert cyclic(0,x)==(3,[2,3],{})
    assert cyclic(3,x)==(3,[2,3],{3:3})
    assert not same_cyclic(0,x,3,x)
    assert same_cyclic(3,x,3,x)
    assert classes(9,0,3)=={()}
    assert classes(9,3,3)=={(),(3,)}
    print('C9 self-dual site',x,'period',H,'twists 0 and 3 verified')

def arithmetic():
    count=0
    for n in range(2,101):
        for t in range(n):
            for h in divs(n):
                assert paired(n,t,h)==(gcd(n,t)%h==0 and gcd(h,gcd(n,t)//h)==1)
                assert classes(n,t,h)==predicted(n,t,h)
                count+=1
    print(count,'(n,t,period) tests through order 100')
    for n in range(2,31):
        for h in divs(n):
            x=tuple(1+int(i%(n//h)==0) for i in range(n))
            for t in range(n):
                b,_,roots=cyclic(t,x)
                assert b==h
                assert tuple(sorted(roots)) in classes(n,t,h)
                assert 2**len(roots)==len(classes(n,t,h))
    print('calculator cross-check through order 30 passed')

def recurrence():
    # Noncommutative test of word order using rectangular integer matrices.
    # A cycle of rectangular factors Yi: 2x3, Zi: 3x2 with constant
    # Yi Zi=U and Zi Yi+1=V, including nonstationary Yi.
    def mm(x,y):
        return tuple(tuple(sum(a*b for a,b in zip(r,c)) for c in zip(*y)) for r in x)
    def power(x,n):
        v=tuple(tuple(int(i==j) for j in range(len(x))) for i in range(len(x)))
        for _ in range(n):
            v=mm(v,x)
        return v
    # Coordinate switching by an involution on the first two columns.
    swap=((0,1),(1,0))
    seed=Random(411)
    count=0
    for _ in range(500):
        a,b,c,d,e,f=[seed.randrange(1,30) for _ in range(6)]
        if a==b or d==e: continue
        y=((a,b,c),(b,a,c))
        z=((d,e),(e,d),(f,f))
        y1=mm(swap,y)
        z1=mm(z,swap)
        U,V=mm(y,z),mm(z,y1)
        assert U==mm(y1,z1) and V==mm(z1,y)
        assert mm(z,y)!=V
        zz=mm(z,U)
        assert mm(y,zz)==power(U,2) and mm(zz,y)==power(V,2)
        count+=1
    print(count,'nonstationary rectangular two-step recurrence examples')

if __name__=='__main__':
    arithmetic()
    print(sum(phases(n,h) for n in range(2,13) for h in divs(n)),
          'normalized cochain identities through order 12')
    example()
    recurrence()
