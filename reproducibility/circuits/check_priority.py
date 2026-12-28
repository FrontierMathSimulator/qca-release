"""Checks for the pointed comparison in the index-one paper. No packages needed."""
from itertools import product
if not __debug__:
    raise RuntimeError("Run without -O")

def mul(x,y):
    return tuple(sum(x[j]*y[(i-j)%3] for j in range(3)) for i in range(3))

def power(x,m):
    a=(1,0,0)
    for _ in range(m):
        a=mul(a,x)
    return a

def dim(x):
    return sum(t*t for t in x)

g=(0,1,0)
z=(2,0,0)
y=mul(g,(1,1,0))
x=mul(y,z)
assert x==(0,2,2) and min(mul(x,x))>0
assert mul(x,x)==mul(mul(y,y),mul(z,z))
count=0
for m in range(1,65):
    old=dim(power(x,m))
    for n in range(1,m+1):
        new=dim(mul(power(y,m+n),power(z,m-n)))
        assert old==(16**m+2*4**m)//3
        assert new==(16**m+2*4**(m-n))//3
        assert old>new
        count+=1
        if (m,n)==(2,1):
            print("C3 example, original and shifted dimensions:",old,new)
print(count,"positive-power window comparisons")

def isometry(a,b,c,d):
    return all(((a*i+b*j)*(c*i+d*j)-i*j)%3==0 for i,j in product(range(3),repeat=2))
group=[v for v in product(range(3),repeat=4) if isometry(*v)]
assert len(group)==4
for a,b,c,d in group:
    assert tuple(i%3 for i in (a*a+b*c,b*(a+d),c*(a+d),d*d+b*c))==(1,0,0,1)
print("split orthogonal group matrices, all square to identity:",group)
