"""Exact evaluation of the index formulas, Python 3.10+, standard library.
See reproducibility/README.md for examples. Trial division is for small research examples.
"""
from math import gcd,isqrt
from argparse import ArgumentParser

def factors(d):
    result={}
    i=2
    while i*i<=d:
        while d%i==0:
            result[i]=result.get(i,0)+1
            d//=i
        i+=1
    if d>1:
        result[d]=1
    return result

def check(x):
    if not x or any(type(a) is not int or a<0 for a in x):
        raise ValueError('Expected nonnegative integer multiplicities.')

def rank_five(x):
    check(x)
    if len(x)!=5 or not any(x[1:]):
        raise ValueError('Use a primitive site in order 1,A,B,C,D.')
    e,a,b,c,d=x
    delta=(e+a+b,a+b+2*c+d,c+d)
    beta=(e-b+c-d,a-b)
    j,k=beta
    norm=j*j-j*k+2*k*k
    if norm==0:
        image='S union sqrt(1+u+u^2) S'
    elif norm%7==0 or any(p%7 not in (1,6) for p in factors(norm)):
        image='S'
    else:
        image='index-three subgroup of S, residues +/-1 at u=2 mod 7'
    return delta,beta,image

def same_rank_five(x,y):
    d,(a,b),_=rank_five(x)
    e,v,_=rank_five(y)
    return d==e and v in {(a,b),(-a,-b),(a-b,-b),(b-a,b)}

def cyclic(t,x):
    check(x)
    n=len(x)
    supp=[j for j,a in enumerate(x) if a]
    if n<2 or not supp or gcd(n,*(i-supp[0] for i in supp))!=1:
        raise ValueError('Use n>=2 and a support whose differences generate C_n.')
    period=sum(all(x[i]==x[(i+j)%n] for i in range(n)) for j in range(n))
    possible={p:p**a for p,a in factors(gcd(n,t)).items() if period%(p**a)==0}
    roots={p:k for p,k in possible.items() if k!=isqrt(k)**2}
    return period,sorted(factors(sum(x))),roots

def power(x,m):
    n=len(x)
    def mul(y,z):
        return [sum(y[i]*z[(j-i)%n] for i in range(n)) for j in range(n)]
    v=[1]+[0]*(n-1)
    while m:
        if m%2: v=mul(v,x)
        m//=2
        if m: x=mul(x,x)
    return v

def same_cyclic(t,x,v,y):
    cyclic(t,x)
    cyclic(v,y)
    n=len(x)
    if len(y)!=n or sum(x)!=sum(y):
        return []
    a,b=power(x,2*n),power(y,2*n)
    return [s for s in range(1,n) if gcd(s,n)==1 and (t-s*s*v)%n==0
            and all(a[i]==b[s*i%n] for i in range(n))]

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('family',choices=['rank5','cyclic'])
    parser.add_argument('site',nargs='+',type=int)
    parser.add_argument('--twist',type=int,default=0)
    parser.add_argument('--compare',nargs='+',type=int)
    parser.add_argument('--other-twist',type=int)
    args=parser.parse_args()
    x,y=args.site,args.compare
    try:
        if args.family=='rank5':
            if args.twist or args.other_twist is not None:
                parser.error('Twists apply to cyclic chains only.')
            d,b,image=rank_five(x)
            print('delta in basis 1,u,u^2:',d,'beta in basis 1,eta:',b)
            print('S = positive units of Z[u,1/delta]. Index image:',image)
            if y:
                print('bounded-spread isomorphic:',same_rank_five(x,y))
        else:
            t=args.twist
            if args.other_twist is not None and not y:
                parser.error('--other-twist needs --compare')
            p,primes,roots=cyclic(t,x)
            print('period order:',p,'rational prime generators:',primes)
            print('additional sqrt(prime) generators:',sorted(roots))
            print('spread-one square-root radicands for those generators:',list(roots.values()))
            if y:
                w=t if args.other_twist is None else args.other_twist
                lifts=same_cyclic(t,x,w,y)
                print('bounded-spread isomorphic:',bool(lifts),'unit relabelings:',lifts)
    except ValueError as err:
        parser.error(str(err))

if __name__=='__main__':
    main()
