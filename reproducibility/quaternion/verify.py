"""Exact checks for the Q8 boundary note. Run with Python 3.10+ without -O."""
from itertools import product, combinations_with_replacement
from math import isqrt, prod
from collections import Counter
import sys

if not __debug__:
    raise RuntimeError("Checks require assertions enabled")

# Ordered basis e,c,i,ci,j,cj,k,ck. The sign bit is the low bit.
def times(i,j):
    a,b=i//2,j//2
    return i ^ j ^ int(bool(a and b and (a==b or b%3+1==a)))

T=[[times(i,j) for j in range(8)] for i in range(8)]
assert all(T[T[i][j]][k]==T[i][T[j][k]] for i,j,k in product(range(8), repeat=3))
assert T[2][4]==6 and T[4][2]==7 and T[2][2]==1
def mul(a,b):
    c=[0]*8
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[T[i][j]]+=x*y
    return tuple(c)

H=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))
def had(v):
    return tuple(sum(a*b for a,b in zip(row,v)) for row in H)
def split(a):
    return (had([a[i]+a[i+1] for i in range(0,8,2)]),
            tuple(a[i]-a[i+1] for i in range(0,8,2)))
def join(L,B):
    w=had(L)
    c=tuple(x+4*s*y for x,y in zip(w,B) for s in (1,-1))
    assert all(t%8==0 for t in c)
    return tuple(t//8 for t in c)
def primes(n):
    n=abs(n)
    assert n
    f=[]
    p=2
    while p*p<=n:
        if n%p==0:
            f.append(p)
            while n%p==0:
                n//=p
        p+=1
    return f+([n] if n>1 else [])
def four(p):
    v=next(w for w in combinations_with_replacement(range(isqrt(p)+1),4)
           if sum(i*i for i in w)==p)
    return tuple(sorted(v,key=lambda i:i%2))

def signed_lift(q,mode,j,p):
    # q is positive. The common sign is undone before taking positive tails.
    sign=1 if q%8 in (1,5) else -1
    L=[sign*q,1,1,1]
    B=(1,0,0,0)
    if mode=='linear':
        L[j]=p if p%8==5 else -p
    if mode=='quaternion':
        B=four(p)
    return tuple(sign*x for x in join(L,B))

def witness(x,q,mode,j=0,p=1):
    d=sum(x)
    if mode=='even':
        # Shift the regular part only. An odd prime need not divide a power coefficientwise.
        a=tuple(t+(q-1)*d**3//8 for t in mul(mul(x,x),x))
    else:
        a=signed_lift(q,mode,j,p)
    assert sum(a)==q*(d**3 if mode=="even" else 1)
    L,B=split(a)
    X,C=split(x)
    norm=sum(b*b for b in B)
    assert mode=="even" or (norm and all(L))
    if mode!='quaternion':
        assert B[1:]==(0,0,0)
    v=(1,0,0,0,0,0,0,0)
    for n in range(1,201):
        v=mul(v,x)
        if mode=='even':
            if n!=7:
                continue
            b=tuple(t-(q-1)*d**4//(8*q) for t in mul(mul(x,x),mul(x,x)))
        else:
            if any(t**n%u for t,u in zip(X,L)) or C[0]**n%norm:
                continue
            b=join([t**n//u for t,u in zip(X,L)],
                   [C[0]**n//norm*t for t in (B[0],-B[1],-B[2],-B[3])])
        assert mul(a,b)==mul(b,a)==v
        for k in range(201):
            if min(a)>=0 and min(b)>=0:
                assert mul(a,b)==mul(b,a)==v
                assert sum(a)==q*d**(k+(3 if mode=="even" else 0))
                return n+2*k
            a,b=mul(a,x),mul(b,x)
            v=mul(mul(v,x),x)
        raise AssertionError("tail search exhausted")
    raise AssertionError("denominator search exhausted")

def run(limit):
    counts=Counter()
    maxblock=0
    for u,v,i,j,k in product(range(limit+1),repeat=5):
        x=(u,v,i,i,j,j,k,k)
        # Test primitivity by reaching full support, detecting a cycle otherwise.
        mask=tuple(int(bool(t)) for t in x)
        past=set()
        while not all(mask) and mask not in past:
            past.add(mask)
            mask=tuple(int(bool(t)) for t in mul(mask,x))
        if not all(mask):
            continue
        L,B=split(x)
        assert join(L,B)==x
        d=L[0]
        good=[p for p in primes(d) if p%8 in (1,7)]
        bad=[p for p in primes(d) if p%8 in (3,5)]
        if d%2==0:
            counts['even']+=1
            for p in primes(d):
                maxblock=max(maxblock,witness(x,p,'even'))
            continue
        linear=[(j,p) for j in (1,2,3) for p in primes(L[j]) if p%8 in (3,5)]
        quat=[p for p in primes(B[0]) if p%4==3]
        mode='linear' if linear else 'quaternion' if quat else 'restricted'
        counts[mode if bad else 'automatic']+=1
        # A basis of the parity kernel: good primes, square of a pivot, and
        # products with the pivot. Where unlocked, also test individual primes.
        for q in good+[bad[0]*p for p in bad]:
            maxblock=max(maxblock,witness(x,q,'regular'))
        for q in bad:
            for h,p in linear:
                maxblock=max(maxblock,witness(x,q,'linear',h,p))
            for p in quat:
                maxblock=max(maxblock,witness(x,q,'quaternion',0,p))
    print('primitive sites:',sum(counts.values()),dict(counts))
    print('largest block length used (not minimized):',maxblock)
    # Independent congruence on arbitrary noncentral integral inputs mod 4.
    # Adding 4 to a coefficient flips all four chi8 values, preserving product.
    checked=0
    for a in product(range(4),repeat=8):
        if sum(a)%2==0:
            continue
        L,B=split(a)
        assert prod(1 if u%8 in (1,7) else -1 for u in L)==(
            1 if sum(t*t for t in B)%4==1 else -1)
        checked+=1
    print('odd coefficient classes checked mod 4:',checked)
    for n in range(1001):
        m=2+3*n
        y=(0,0,1,0,1,0,1,0)
        z=tuple(t+n+int(h<2) for h,t in enumerate(y))
        x=(m-2,m+1)+(m,)*6
        assert mul(y,z)==mul(z,y)==x and sum(y)==3
        assert sum(x)==8*m-1 and all(mul(x,x))
    print('paired family identities checked: 1001')
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 5)
