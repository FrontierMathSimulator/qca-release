"""Independent finite checks for the extensions. Standard library, Python 3.10+.
Run python -B frontier_checks.py. Values are integers, including threshold tests.
"""
from collections import Counter, defaultdict
from itertools import product
from math import comb
from verify import split, join, mul, primes

def site(u,v,a,b,c):
    return (u,v,a,a,b,b,c,c)

def kind(x):
    L,B=split(x)
    d=L[0]
    if d%2==0 or not any(p%8 in (3,5) for p in primes(d)):
        return 'F'
    if any(p%8 in (3,5) for l in L[1:] for p in primes(l)):
        return 'F'
    if any(p%4==3 for p in primes(B[0])):
        return 'Q'
    return 'R'

def spectrum(x):
    L,B=split(x)
    return tuple(sorted(abs(s) for s in L+(B[0],)*4))

def support(x):
    return tuple(sorted(tuple(primes(s)) for s in spectrum(x) if s))
def profile(s):
    return s[0],tuple(sorted(s[1:4])),s[4]
def canonical(x,support_only=False):
    L,B=split(x)
    def tag(s):
        if s==0:
            return (-1,)
        return tuple(primes(s)) if support_only else (abs(s),)
    return profile([tag(s) for s in L+(B[0],)])
def trigger(d):
    return d%8 in (1,7) and any(p%8 in (3,5) for p in primes(d))
def triple(d):
    # Full-support representatives of the three alternatives.
    assert trigger(d) and d>=15
    s=1 if d==15 else (d-1)//8 if d%8==1 else (d+1)//8
    w=d-6*s
    a=site((w+1)//2,(w-1)//2,s,s,s)
    b=site((w+3)//2,(w-3)//2,s,s,s)
    h=(d-(5 if d%8==1 else 3))//4
    f=site(1,d-2*(1+h)-1,1,1,h-1)
    return a,b,f

def sweep(limit):
    counts=Counter()
    seen={}
    af={}
    for d in range(1,limit+1):
        types=set()
        for a in range(d//2+1):
            for b in range((d-2*a)//2+1):
                for c in range((d-2*a-2*b)//2+1):
                    w=d-2*(a+b+c)
                    if sum(t>0 for t in (w,a,b,c))<3:
                        continue
                    for u in range(w+1):
                        x=site(u,w-u,a,b,c)
                        k=kind(x)
                        depth=1 if min(x) else 2
                        assert all(mul(x,x))
                        types.add((k,depth))
                        counts[k,depth]+=1
                        key=spectrum(x)
                        label=canonical(x)
                        assert seen.setdefault(key,label)==label
                        afkey=tuple(primes(d)),support(x)
                        aflabel=canonical(x,True),k
                        assert af.setdefault(afkey,aflabel)==aflabel
        for full,first in [(1,8),(2,5)]:
            got={k for k,depth in types if depth==full}
            if d<first:
                want=set()
            elif not trigger(d):
                want={'F'}
            elif d==9 and full==1:
                want={'R'}
            else:
                want={'F','R','Q'}
            if want!=got:
                raise AssertionError((d,full,got,want))
    print("exhaustive dimensions 1..",limit,":",sum(counts.values()),"sites",dict(counts))
    print("spectra:",len(seen),"AF profiles:",len(af))
    for d in range(15,5001):
        if trigger(d):
            cases=triple(d)
            assert all(sum(x)==d and min(x)>0 for x in cases)
            assert tuple(map(kind,cases))==('R','Q','F')

def family(p):
    d=p+8
    assert p%24==7 and primes(p)==[p]
    x=site((p+5)//2,(p-1)//2,1,1,1)
    assert split(x)==((d,p,p,p),(3,0,0,0))
    n=1
    while d**n<9*p**n:
        n+=1
    y=(0,0,1,0,1,0,1,0)
    z=join((d**n//3,)+(-p**n,)*3,(0,)+(-3**(n-1),)*3)
    assert min(z)>=0
    assert mul(y,z)==mul(z,y)==join((d**n,)+(p**n,)*3,(3**n,0,0,0))
    # Exhaust every possible nonnegative shift and linear-lane exponent
    # below the threshold using integer comparisons.
    for r in range(n-1):
        assert 3*d**r<p**(r+1)
        assert d**(n-1-r)<9*p**(n-1-r)
    return n

def compositions(m,k):
    if k==1:
        yield (m,)
    else:
        for j in range(m+1):
            for w in compositions(m-j,k-1):
                yield (j,)+w

def small_minimum():
    # Search all directed factorizations for x=(6,3,1,...), N=1,2
    # by enumerating the smaller factor and solving in rational coordinates.
    x=site(6,3,1,1,1)
    for n in [1,2]:
        for r in range(n):
            m=min(3*15**r,15**(n-r)//3)
            for a in compositions(m,8):
                L,B=split(a)
                M=sum(t*t for t in B)
                X=(15**n,)+(7**n,)*3
                if any(t%s for t,s in zip(X,L)) or 3**n%M and any(
                        (3**n*b)%M for b in B):
                    continue
                try:
                    b=join(tuple(t//s for t,s in zip(X,L)),
                           tuple(3**n*t//M for t in (B[0],-B[1],-B[2],-B[3])))
                except AssertionError:
                    continue
                assert min(b)<0
    assert family(7)==3
    print("dimension 15: minimum shifted block 3, exhaustive through length 2")
    a=site(1,0,2,2,0)
    b=site(3,0,1,1,1)
    y=(0,0,1,0,1,0,1,0)
    z=(0,0,0,1,0,1,0,1)
    assert kind(a)=='R' and kind(b)=='Q' and mul(y,z)==mul(z,y)==b
    assert min(mul(a,a)) and min(mul(b,b))
    print("dimension 9: depth-two pair and index-three witness verified")

if __name__=='__main__':
    small_minimum()
    sweep(36)
    rows=[(p,family(p)) for p in range(7,2001,24) if primes(p)==[p]]
    print("prime family:",len(rows),"cases",rows)
