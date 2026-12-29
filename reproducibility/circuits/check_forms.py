"""Enumerate all trilinear twists in small dimensions, test symmetric splittings."""
from itertools import combinations,product,permutations
from collections import Counter

def rank(rows,p,n):
    basis={}
    for r in rows:
        for i in range(n):
            if not r[i]: continue
            if i not in basis:
                basis[i]=[(a*pow(r[i],-1,p))%p for a in r]
                break
            r=[(a-r[i]*b)%p for a,b in zip(r,basis[i])]
    return len(basis)

def contraction(n,p,terms):
    pairs=list(combinations(range(n),2))
    rows=[[0]*n for _ in pairs]
    for (i,j,k),v in terms:
        for a,b,c,t in [(j,k,i,v),(i,k,j,-v),(i,j,k,v)]:
            rows[pairs.index((a,b))][c]=t%p
    return rank(rows,p,n)

assert __debug__
for p,top in [(2,6),(3,5)]:
    for n in range(1,top+1):
        triples=list(combinations(range(n),3))
        hist=Counter(contraction(n,p,zip(triples,vs)) for vs in product(range(p),repeat=len(triples)))
        assert set(hist)==({0}|(set(range(3,n+1))-{4}))
        print(p,n,dict(hist))
    for n in range(3,33):
        if n==4: continue
        start=0 if n%2 else 3
        terms=[((i,i+1,n-1),1) for i in range(start,n-1,2)]
        if start: terms.append(((0,1,2),1))
        assert contraction(n,p,terms)==n
    # Check every symmetric 3x3 scalar cocycle on all pairs.
    vectors=list(product(range(p),repeat=3))
    for coeff in product(range(p),repeat=6):
        a,b,c,d,e,f=coeff
        m=((a,b,c),(b,d,e),(c,e,f))
        def B(x,y):
            return sum(x[i]*m[i][j]*y[j] for i,j in product(range(3),repeat=2))%p
        def phase(x):
            i,j,k=x
            if p==2: return (a*i+d*j+f*k+2*(b*i*j+c*i*k+e*j*k))%4
            return -pow(2,-1,p)*B(x,x)%p
        phases={x:phase(x) for x in vectors}
        for x,y in product(vectors,repeat=2):
            z=tuple((i+j)%p for i,j in zip(x,y))
            assert (phases[x]+phases[y]-phases[z]-(2 if p==2 else 1)*B(x,y))%(4 if p==2 else p)==0
print('All radical ranks and symmetric coboundaries passed')
