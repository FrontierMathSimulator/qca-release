"""Exact finite controls for the unit criterion. Python 3.10+, no packages."""
from itertools import product, permutations
from collections import Counter
from fractions import Fraction as F
assert __debug__

G=range(8)
def w(a,b,c):
    return ((a&1)*(b>>1&1)*(c>>2&1))
def slant(g,h,k):
    return w(g,h,k)^w(h,k,g)^w(h,g,k)
for a,b,c,d in product(G,repeat=4):
    assert not (w(b,c,d)^w(a^b,c,d)^w(a,b^c,d)^w(a,b,c^d)^w(a,b,c))
def det(a,b,c):
    return sum(w(*p) for p in permutations((a,b,c)))%2
for a,b,c in product(G,repeat=3):
    assert slant(a,b,c)^slant(a,c,b)==det(a,b,c)
assert [a for a in G if all(not det(a,b,c) for b,c in product(G,repeat=2))]==[0]
print('4096 cocycle equations and 512 slant commutators passed')
# Elementary 2-group Fourier transform. Include sites with singular support.
def ft(v):
    return tuple(sum((-1)**((g&h).bit_count())*v[g] for g in G) for h in G)
def integral(v):
    return all(a%8==0 for a in ft(v))
def primitive(x):
    return x[0]>1 and all(abs(a)<x[0] for a in x[1:])
counts=Counter()
for v in product(range(3),repeat=8):
    x=ft(v)
    if not primitive(x): continue
    if any(abs(a)>1 for a in x[1:]):
        counts['infinite']+=1
        continue
    # Enumerate all possible off-augmentation signs. Compare with grades
    # acting trivially on the deleted characters. Use t times the unit
    # for direct integrality, since t acts identically off augmentation.
    support=[i for i in range(1,8) if x[i]]
    valid=set()
    for signs in product([-1,1],repeat=len(support)):
        u=[0]*8
        u[0]=1
        for i,s in zip(support,signs): u[i]=s
        if integral([a*a*b for a,b in zip(x,u)]): valid.add(tuple(u))
    grades=set()
    for g in G:
        y=ft([int(i==g) for i in G])
        if all(x[i] or y[i]==1 for i in G):
            grades.add(tuple(y[i] if x[i] else 0 for i in G))
    assert valid==grades
    counts[('full' if len(support)==7 else 'singular',len(valid))]+=1
print('primitive sites',sum(counts.values()),dict(counts))
# Noncommutative control. S3 multiplication by composition.
P=list(permutations(range(3)))
def mul(a,b):
    r=[0]*6
    for i,p in enumerate(P):
        for j,q in enumerate(P):
            r[P.index(tuple(p[h] for h in q))]+=a[i]*b[j]
    return tuple(r)
def add(a,b): return tuple(i+j for i,j in zip(a,b))
def scale(c,a): return tuple(c*i for i in a)
I,s,t=[tuple(int(i==j) for i in range(6)) for j in range(3)]
N=mul(mul(add(I,scale(-1,s)),t),add(I,s))
assert any(N) and not any(mul(N,N)) and sum(N)==0
assert mul(add(I,N),add(I,scale(-1,N)))==I
# An example where clearing the rational spectral idempotent needs
# a localization step: C2, site (3,1), t off augmentation is 4.
# Its conductor is 2, so multiplying by t clears the denominator.
for a,b in product(range(1,13),repeat=2):
    if a==b: continue
    r=(a-b)**2
    for exponent in [1,-1]:
        z=F(r)**exponent
        # t^j u is an integral C2 pair iff its Fourier entries
        # are integers of equal parity.
        j=2  # One power cancels the inverse, one more restores parity.
        top=(a+b)**(2*j)
        bot=r**j*z
        assert bot.denominator==1 and (top-bot)%2==0
print('S3 shear and 264 localized C2 forward/inverse checks passed')
