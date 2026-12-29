"""Exact controls for the kernel and rank formulas. Python 3.10+."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import gcd
assert __debug__
P=list(permutations(range(3)))
I=(1,0,0,0,0,0)
def neg(a): return tuple(-v for v in a)
def add(*xs): return tuple(map(sum,zip(*xs)))
def scale(t,a): return tuple(t*v for v in a)
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    r=[0]*6
    for i,p in enumerate(P):
        for j,q in enumerate(P):
            r[P.index(tuple(p[k] for k in q))]+=a[i]*b[j]
    return tuple(r)
def star(a): return a[:3]+(a[4],a[3],a[5])
def integral(a): return all(v.denominator==1 for v in a)
def norm2(a): return sum(v*v for v in a)
p=(Q(1,6),)*6
x=(1,1,1,1,2,2)
f=sub(scale(8,p),x)
e=add(p,f)
assert mul(f,f)==f and f!=star(f) and mul(f,x)==neg(f)
assert mul(x,x)==add(scale(64,p),f)
assert mul(f,p)==(0,)*6 and sum(x)==8
# h is the orthogonal range projection obtained by normalizing ff*.
a=mul(f,star(f))
k=mul(a,a)[0]/a[0]
h=scale(1/k,a)
assert h==star(h) and mul(h,h)==h and mul(h,f)==f and mul(f,h)==h
assert mul(x,e)==x and mul(e,x)==x
# Generate actual rank-one corner on all basis elements.
for i in range(6):
    y=I[i:]+I[:i]
    w=mul(mul(f,y),f)
    assert w==scale(w[0]/f[0],f)
assert not integral(scale(-2,f))
# Compare norm-ball enumeration with the analytical sign test.
bound=24*norm2(f)
def ball(n,B):
    if n==0:
        yield ()
        return
    i=0
    while i*i<=B:
        for v in ([i,-i] if i else [0]):
            for tail in ball(n-1,B-i*i):
                yield (v,)+tail
        i+=1
# Integral direction 3f is primitive. Avoid expensive rational products.
v=scale(3,f)
assert integral(v) and v[0]==1
zs=[z for z in ball(6,bound) if z==scale(z[0],v)]
valid=[]
for z in zs:
    b=add(f,z)
    if b[0] and integral(sub(scale(f[0]/b[0],f),f)): valid.append(z)
assert valid==[(0,)*6]
print('oblique S3 support, squared bound',bound,'corner candidates',len(zs),'units',len(valid))
x=(3,1,2,1,3,3)
F=sub(I,p)
N=sub(sub(x,scale(sum(x),p)),F)
assert sum(x)==13 and sum(N)==0 and any(N) and mul(N,N)==(0,)*6
assert mul(F,N)==N==mul(N,F)
assert integral(N) and mul(add(I,N),sub(I,N))==I
for j in range(1,61):
    assert mul(add(F,scale(j-1,N)),mul(x,F))==add(F,scale(j,N))
print('Jordan S3 full support, nonzero nilpotent and 60 powers passed')
# Determinant of multiplication by a+g in the cyclotomic basis.
def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def norm(a):
    A=[[a*(i==j)+(i==j+1)-(j==3) for j in range(4)] for i in range(4)]
    from math import prod
    return sum(sign(q)*prod(A[i][q[i]] for i in range(4)) for q in permutations(range(4)))
def cyclic(a,b):
    return tuple(sum(a[j]*b[(i-j)%5] for j in range(5)) for i in range(5))
for a,expected in [(1,1),(2,11),(4,205)]:
    assert norm(a)==expected
    X=(a,1,0,0,0)
    assert min(cyclic(cyclic(X,X),cyclic(X,X)))>0
    for j in range(5):
        g=tuple(int(i==j) for i in range(5))
        for s in [-1,1]:
            u=add(scale(s,g),(Q(1-s,5),)*5)
            assert integral(cyclic(X,u))==(s==1 or a==4)
            if a==4 and j==0 and s==-1:
                assert cyclic(X,u)==sub((2,)*5,X)
                assert cyclic(u,u)==(1,0,0,0,0)
print('C5 norms, primitive powers, 30 torsion candidates passed')

# Q8 basis: 1,i,j,k and their negatives. The four linear characters
# determine the pair sums. The integral quaternion image gives the pair
# differences. Any normalized unit has character values (1,+/-1,+/-1,+/-1)
# and quaternion norm one, so the enumeration is exhaustive.
characters=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))
grades=set()
for signs in product((-1,1),repeat=3):
    vals=(1,)+signs
    sums=[Q(sum(a*b for a,b in zip(col,vals)),4) for col in zip(*characters)]
    for diff in product((-1,0,1),repeat=4):
        if sum(v*v for v in diff)!=1:
            continue
        row=tuple((s+t*d)/2 for t in (1,-1) for s,d in zip(sums,diff))
        if integral(row):
            grades.add(row)
assert grades=={tuple(int(i==j) for i in range(8)) for j in range(8)}
# The center consists of the two scalar grades, so its orbits pair signs.
assert len({tuple(g[i]+g[i+4] for i in range(4)) for g in grades})==4
print('Q8: eight normalized units and four classes modulo scalar grades')
