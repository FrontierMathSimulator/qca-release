"""Exact arithmetic for the quaternion boundary and spectral rigidity papers. No external packages.
Examples: python -B calculator.py 6 3 1 1 1 --index 3 --shortest
          python -B calculator.py 18 15 1 1 1 --compare 30 3 1 1 1
Use small inputs for general shortest-block search. Search cost can grow rapidly.
"""
import argparse
from fractions import Fraction
from math import isqrt
from verify import mul, split, join, primes
from frontier_checks import site, kind, spectrum, canonical, family

def valid(x):
    if not isinstance(x,(tuple,list)) or len(x)!=8 or any(type(t) is not int or t<0 for t in x):
        raise ValueError("Expected eight nonnegative integer multiplicities in group order.")
    if x[2::2]!=x[3::2]:
        raise ValueError("Expected a self-dual site with equal multiplicities on inverse pairs.")
    if not all(mul(x,x)):
        raise ValueError("Expected a nonnegative primitive site (at least three occupied quotient classes).")

def member(x,q):
    valid(x)
    q=Fraction(q)
    if q<=0:
        return False
    ps=primes(sum(x))
    if any(p not in ps for p in primes(q.numerator)+primes(q.denominator)):
        return False
    return kind(x)!='R' or q.numerator*q.denominator%8 in (1,7)

def divisors_of_power(t,n):
    result=[1]
    for p in primes(t):
        e=0
        while t%p==0:
            t//=p
            e+=1
        result=[v*p**a for v in result for a in range(e*n+1)]
    return result

def lines(t,n,m,l):
    # L(y) L(z)=t^n. Mass and character value have equal parity.
    if not t:
        if l%2==0:
            for u in range(-m,m+1,2):
                yield u,0
        if m%2==0:
            for v in range(-l,l+1,2):
                if v:
                    yield 0,v
        return
    product=t**n
    for u in divisors_of_power(abs(t),n):
        v=product//u
        if u<=m and abs(v)<=l and (u-m)%2==0 and (v-l)%2==0:
            yield u,v
            yield -u,-v

def pair_sums(levels,m,l,j=0,A=None,B=None):
    if j==0:
        A=(m,)*4
        B=(l,)*4
    if j==3:
        if min(A+B)>=0 and all(v%4==0 for v in A+B):
            yield tuple(v//4 for v in A),tuple(v//4 for v in B)
        return
    from verify import H
    for u,v in levels[j]():
        row=H[j+1]
        a=tuple(a+u*s for a,s in zip(A,row))
        b=tuple(b+v*s for b,s in zip(B,row))
        if min(a)>=-(2-j)*m and min(b)>=-(2-j)*l:
            yield from pair_sums(levels,m,l,j+1,a,b)

def four_bounded(h,cap,parity,j=0):
    if h<0 or h>sum(c*c for c in cap[j:]):
        return
    hi=min(cap[j],isqrt(h))
    if j==3:
        if hi*hi==h and (parity[j] is None or hi%2==parity[j]):
            yield (hi,)
        return
    for v in range(parity[j] or 0,hi+1,1 if parity[j] is None else 2):
        for tail in four_bounded(h-v*v,cap,parity,j+1):
            yield (v,)+tail

def quats(t,n,A,B):
    # Nonzero quaternion product scalar => vectors kW, l conjugate(W).
    if not t:
        if not any(u%2 for u in A):
            yield (0,)*4,tuple(v%2 for v in B)
        if not any(v%2 for v in B):
            yield tuple(u%2 for u in A),(0,)*4
        return
    ds=divisors_of_power(abs(t),n)
    for k in ds:
        if k>max(A):
            continue
        for l in ds:
            if l>max(B) or t**n%(k*l):
                continue
            h=abs(t)**n//(k*l)
            cap=[min(a//k,b//l) for a,b in zip(A,B)]
            parity=[]
            for a,b in zip(A,B):
                choices=[v for v in (0,1) if (k*v-a)%2==0 and (l*v-b)%2==0]
                if not choices:
                    break
                parity.append(None if len(choices)==2 else choices[0])
            else:
                for W in four_bounded(h,cap,parity):
                    sign=-1 if t**n<0 else 1
                    yield tuple(k*v for v in W),tuple(sign*l*v*(1 if j==0 else -1)
                                                      for j,v in enumerate(W))

def pack(A,C):
    return tuple((a+s*c)//2 for a,c in zip(A,C) for s in (1,-1))

def solve(x,n,m):
    """Return a commuting pair of masses m and d^n/m, or None."""
    valid(x)
    if type(n) is not int or n<1:
        raise ValueError('Block length must be a positive integer.')
    L,B=split(x)
    if type(m) is not int or m<=0 or L[0]**n%m:
        return None
    l=L[0]**n//m
    levels=[lambda t=t: lines(t,n,m,l) for t in L[1:]]
    for A,D in pair_sums(levels,m,l):
        for U,V in quats(B[0],n,A,D):
            return pack(A,U),pack(D,V)
    return None

def verify(x,q,n,r,y,z):
    L,B=split(x)
    power=join([v**n for v in L],(B[0]**n,0,0,0))
    assert mul(y,z)==mul(z,y)==power and min(y+z)>=0
    assert Fraction(sum(y),1)/Fraction(sum(x))**r==q
    return n,r,y,z

def shortest(x,q,limit=None):
    if limit is not None and (type(limit) is not int or limit<1):
        raise ValueError('Search limit must be a positive integer.')
    q=Fraction(q)
    if not member(x,q):
        raise ValueError('Index excluded by the classification.')
    d=sum(x)
    p=d-8
    if q<1:
        inverse=shortest(x,1/q,limit)
        if inverse is None:
            return None
        n,r,y,z=inverse
        return verify(x,q,n,n-r,z,y)
    if (q==3 and p>0 and p%24==19 and primes(p)==[p] and
        x==site((p+3)//2,(p+1)//2,1,1,1)):
        h=0
        while 3*d**h<p**(h+1):
            h+=1
        if limit is not None and h+1>limit:
            return None
        a=join((3*d**h,)+(p**(h+1),)*3,(1,0,0,0))
        b=join((d//3,1,1,1),(1,0,0,0))
        return verify(x,q,h+1,h,a,b)
    if (q==3 and p>0 and p%24==7 and primes(p)==[p] and
        x==site((p+5)//2,(p-1)//2,1,1,1)):
        n=family(p)
        if limit is not None and n>limit:
            return None
        return verify(x,q,n,0,(0,0,1,0,1,0,1,0),
                      join((d**n//3,)+(-p**n,)*3,(0,)+(-3**(n-1),)*3))
    m=q
    r=0
    while m>=d:
        m/=d
        r-=1
    while m<1:
        m*=d
        r+=1
    n=1
    while limit is None or n<=limit:
        a=m
        shift=r
        while a<=d**n:
            if a.denominator==1:
                ans=solve(x,n,int(a))
                if ans:
                    return verify(x,q,n,shift,*ans)
            a*=d
            shift+=1
        n+=1
    return None

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('site',type=int,nargs=5,metavar='MULT')
    ap.add_argument('--index',type=Fraction)
    ap.add_argument('--compare',type=int,nargs=5)
    ap.add_argument('--shortest',action='store_true')
    ap.add_argument('--limit',type=int)
    args=ap.parse_args()
    if args.limit is not None and args.limit<1:
        ap.error('--limit must be positive')
    try:
        valid(site(*args.site))
        if args.compare:
            valid(site(*args.compare))
    except ValueError as error:
        ap.error(str(error))
    x=site(*args.site)
    print('basis (e,c,i,ci,j,cj,k,ck):',x)
    print('dimension:',sum(x),'depth:',1 if min(x) else 2)
    print('linear and quaternion coordinates:',split(x))
    print('scalar primes:',primes(sum(x)),'type:',kind(x),
          {'Q':'full, forced non-self-dual outside kernel','F':'full via self-dual factors',
           'R':'mod-eight kernel only'}[kind(x)])
    print('interval dimensions:',[sum(t**(2*n) for t in spectrum(x))//8 for n in range(1,9)])
    if args.compare:
        y=site(*args.compare)
        print('isomorphic unital AF algebras:',canonical(x,True)==canonical(y,True))
        print('bounded-spread isomorphism exists:',spectrum(x)==spectrum(y))
    if args.index is not None:
        q=args.index
        ok=member(x,q)
        print('index',q,'admissible:',ok)
        if ok:
            print('both cut factors forced non-self-dual:',kind(x)=='Q' and q.numerator*q.denominator%8 in (3,5))
        if args.shortest and ok:
            ans=shortest(x,q,args.limit)
            if ans:
                n,r,y,z=ans
                print('shortest shifted single block:',n,'r:',r,'y:',y,'z:',z)
                print('spread upper bound:',2*n-1+min(abs(r),abs(n-r)))
            else:
                print('no witness through limit; larger lengths not excluded')
    elif args.shortest:
        ap.error('use --index with --shortest')
if __name__=='__main__':
    main()
