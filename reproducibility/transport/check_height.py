"""Exhaustive modular controls on the denominator bound in all-qca-growth."""
from itertools import product
from math import log2
assert __debug__

# HKH^-1 K^-1 in the reflection representation. Act rightmost first on
# (0,1), writing coordinates as (c*x,y) with c^2=48. No rounding.
def check_commutator():
    x,y=0,1
    for letter in reversed(('U','L','-U','-L','-L','-U','L','U')):
        sign=-1 if letter.startswith('-') else 1
        if letter.endswith('U'):
            x+=sign*y
        else:
            y+=sign*48*x
    assert (x,y)==(-225888,-221183)
    assert 48*x*x+y*y>25**8

check_commutator()
print('Reflection commutator norm strictly exceeds 25^4')
total=0
for D in range(1,13):
    V=list(product(range(D),repeat=2))
    depth=0
    for a,b,c,d in product(range(D),repeat=4):
        image=[((a*x+b*y)%D)*D+(c*x+d*y)%D for x,y in V]
        K={0}
        j=0
        while True:
            L={i for i,r in enumerate(image) if r in K}
            if K==L:break
            assert K<L and len(L)>=2*len(K)
            K=L
            j+=1
        assert 2**j<=D*D
        depth=max(depth,j)
        total+=1
    print(D,depth)
print(total,'matrices checked')
