"""Exact checks of the character obstruction, transported units and interval sizes.
No third-party dependencies. Run with Python 3.10+ without -O.
"""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O.")

def eye(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
def tr(A):
    return tuple(zip(*A))
def row(a,B):
    return tuple(sum(x*y for x,y in zip(a,b)) for b in tr(B))
def mul(A,B):
    return tuple(row(a,B) for a in A)
def linear(a,L):
    return tuple(tuple(sum(t*M[i][j] for t,M in zip(a,L)) for j in range(len(L[0])))
                 for i in range(len(L[0])))
def comb(*pairs):
    return linear(*zip(*pairs))
def powm(M,n):
    result=eye(len(M))
    while n:
        if n%2:
            result=mul(result,M)
        n//=2
        if n:
            M=mul(M,M)
    return result

weights=[(i,j) for i in range(5) for j in range(5-i)]
F=tuple(tuple(int(w in ((i+1,j),(i-1,j+1),(i,j-1))) for w in weights)
        for i,j in weights)
cols=[weights.index(w) for w in [(0,0),(3,0),(0,3),(1,1),(2,2)]]
P=comb((1,powm(F,3)),(-2,mul(F,tr(F))),(1,eye(15)))
assert not any(P[i][j] for i in cols for j in range(15) if j not in cols)
A=tuple(tuple(P[i][j] for j in cols) for i in cols)
I=eye(5)
B=tr(A)
C=comb((1,mul(A,B)),(-1,I))
D=comb((1,mul(A,A)),(-1,B))
L=(I,A,B,C,D)
# Three cubic and two quadratic coordinates. Multiplication is in Z[u] x Z[eta].
basis=((1,0,0,1,0),(1,1,0,0,1),(1,1,0,-1,-1),(0,2,1,1,0),(0,1,1,-1,0))
def coords(M):
    return row(M[0],basis)
def ring(a,b):
    r,s,t,j,k=a
    v,w,x,m,n=b
    # u^3=1+2u-u^2, u^4=-1-u+3u^2, eta^2=-eta-2
    h=t*w+s*x
    l=t*x
    return (r*v+h-l,r*w+s*v+2*h-l,r*x+s*w+t*v-h+3*l,j*m-2*k*n,j*n+k*m-k*n)

def closed_fusion(a,b,c):
    # Bégin–Mathieu–Walton (3)–(6). Count invariant tensors with dual output.
    w=(a,b,c[::-1])
    i,j=map(sum,zip(*w))
    v,r=divmod(2*i+j,3)
    t,s=divmod(i+2*j,3)
    if r or s:
        return 0
    lo=max(max(map(sum,w)),v-min(x for x,y in w),t-min(y for x,y in w))
    return max(0,min(4,v,t)-lo+1)

def check_table():
    labels=[weights[i] for i in cols]
    for i,j,k in product(range(5),repeat=3):
        assert L[i][j][k]==closed_fusion(labels[i],labels[j],labels[k])
    print('125 fusion coefficients checked by closed threshold formula')
    for M,N in product(L,repeat=2):
        assert mul(M,N)==mul(N,M)==linear(mul(M,N)[0],L)
        assert coords(mul(M,N))==ring(coords(M),coords(N))
    Y=comb((2,I),(2,C))
    Z=comb((1,A),(1,B),(2,D))
    X=mul(Y,Z)
    assert X[0]==(0,8,8,8,12) and min(map(min,mul(X,X)))>0
    assert coords(Y)[:3]==coords(Z)[:3]
    assert coords(Y)[3:]==(4,0) and coords(Z)[3:]==(-3,0) and coords(X)[3:]==(-12,0)
    assert mul(X,X)[0]==(336,640,640,1232,784)
    print('25 Pieri products verified; site:', X[0])
    print('Characters of Y, Z and X:',*[coords(M) for M in (Y,Z,X)])
    seen=0
    for n in range(1,129):
        for R in range(n):
            chi=Q(4**(2*n),(-12)**(n-R))
            assert chi.denominator==3**(n-R)
            seen+=1
        assert Q(4**(2*n),(-12)**0).denominator==1
    for n in range(1,31):
        # A cutoff larger than n must cancel exactly from the obstruction.
        for cutoff in (n+1,2*n+7):
            W=mul(powm(X,cutoff-n),powm(Y,2*n))
            for R in range(n+1):
                E=powm(X,cutoff-R)
                assert Q(coords(W)[3],coords(E)[3])==Q(4**(2*n),(-12)**(n-R))
    print(seen,'forbidden spread pairs and 30 double-window sweeps verified')

def units():
    q=comb((1,A),(-1,C),(1,D))
    assert coords(q)==(1,0,0,-2,1)
    assert coords(A)[3:]==(0,1)
    for X,r,s,y,z in [
            (A,5,3,(6,0,3,11,0),(0,1,1,1,1)),
            (comb((1,I),(1,C)),4,3,(7,55,39,63,63),(3,8,9,14,11))]:
        Y,Z=linear(y,L),linear(z,L)
        assert mul(q,powm(X,r))==Y and mul(q,Z)==powm(X,s)
        assert mul(Y,Z)==mul(Z,Y)==powm(X,r+s)
        assert coords(Y)[:3]==coords(powm(X,r))[:3]
        print('witness of length',r+s,'verified in both orders')
    assert mul(powm(A,2),powm(B,2))==powm(comb((1,I),(1,C)),2)
    # Test the high-rank construction by building localized witnesses from
    # x=l*1+(1+D). For c=p^6 use the element 1+((c-1)/7)R, R=(0,7).
    R=comb((2,I),(-1,A),(-1,B),(2,C),(-2,D))
    assert coords(R)==(0,0,0,7,0)
    for primes in [(2,),(2,3),(2,3,5),(2,3,5,11)]:
        l=1
        for p in primes: l*=p
        X=comb((l+1,I),(1,D))
        assert coords(X)[3:]==(l,0)
        for p in primes:
            c=p**6
            assert (c-1)%7==0
            a=comb((1,I),((c-1)//7,R))
            b=comb((1,powm(X,6)),(-((c-1)//7)*(l//p)**6,R))
            assert mul(a,b)==powm(X,6)
            a0,b0=a,b
            k=0
            while min(a[0]+b[0])<0:
                k=max(1,k*2)
                if k>16384: raise AssertionError('tail test bound exceeded')
                padding=powm(X,k)
                a,b=mul(a0,padding),mul(b0,padding)
            print('  prime',p,'sufficient tail length',k)
            assert coords(a)[:3]==coords(powm(X,k))[:3]
            assert coords(a)[3]==c*l**k
            assert mul(a,b)==mul(b,a)==powm(X,6+2*k)
        print('positive representatives for rank',len(primes),'verified, l =',l)
if __name__=='__main__':
    check_table()
    units()
