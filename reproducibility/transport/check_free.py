"""Exact finite checks for the free subgroup paper. Python 3.10+, standard library.
Usage: python -B check_free.py [maximum_length]
Products i,j mean i after j. The matrices encode [[a,b*sqrt(3)],[c*sqrt(3),d]].
"""
from itertools import permutations, product
from collections import Counter
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
G=list(permutations(range(3)))
T=[[G.index(tuple(g[h[i]] for i in range(3))) for h in G] for g in G]
e=(1,0,0,0,0,0)
s=G.index((1,0,2))
t=G.index((0,2,1))
def add(a,b,n=1):
    return tuple(x+n*y for x,y in zip(a,b))
def mul(a,b):
    z=[0]*6
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[T[i][j]]+=x*y
    return tuple(z)
def square(x):
    return mul(x,x)
def elt(i):
    return tuple(int(j==i) for j in range(6))
def tr(a):
    return tuple(a[row.index(0)] for row in T)
def mat(x,y):
    a,b,c,d=x
    A,B,C,D=y
    return (a*A+3*b*C,a*B+b*D,c*A+d*C,3*c*B+d*D)
I=(1,0,0,1)
# Twice the actual group matrices, generated directly by the two reflections.
M={0:(2,0,0,2),s:(2,0,0,-2),t:(-1,1,1,1)}
for _ in range(3):
    for i,j in product(list(M),repeat=2):
        z=mat(M[i],M[j])
        assert all(v%2==0 for v in z)
        w=tuple(v//2 for v in z)
        assert M.setdefault(T[i][j],w)==w
assert len(M)==6
def rho(a):
    v=tuple(sum(a[j]*M[j][i] for j in range(6)) for i in range(4))
    assert all(k%2==0 for k in v)
    return tuple(k//2 for k in v)

b=(0,1,1,1,1,1)
site=square(b)
def plus(sign):
    return add(e,elt(s),sign)
def unit(sign):
    nil=mul(mul(plus(sign),elt(t)),plus(-sign))
    assert square(nil)==(0,)*6
    u,v=add(e,nil),add(e,nil,-1)
    assert mul(u,v)==mul(v,u)==e
    y,z=mul(b,u),mul(b,v)
    assert min(y+z)>=0 and sum(y)==sum(z)==5
    assert mul(y,z)==mul(z,y)==site
    # A basis label is (grade number, copy number).
    basis=lambda w:[(i,j) for i,k in enumerate(w) for j in range(k)]
    for p,q in ((y,z),(z,y)):
        out=sorted((T[i][k],(i,j),(k,l)) for i,j in basis(p) for k,l in basis(q))
        assert len(out)==len(set(out))==25
        assert [v[0] for v in out]==[i for i,j in basis(site)]
    print("sign",sign,"Y",y,"Z",z)
    return square(u),square(v)

def words(limit):
    if type(limit) is not int or limit<1:
        raise ValueError("Supply a positive maximum word length.")
    assert site==(5,4,4,4,4,4) and tr(site)==site and rho(site)==I
    A,a=unit(1)
    B,b_inv=unit(-1)
    assert rho(A)==(1,4,0,1) and rho(B)==(1,0,4,1)
    # Compare powers built by convolution, not just the closed form.
    power,reverse=e,e
    for j in range(1,10001):
        power=mul(power,A)
        reverse=mul(reverse,a)
        assert min(power)==min(reverse)==-2*j and mul(power,reverse)==e
        h,pad=0,e
        while 25**h<12*j+1:
            h+=1
            previous=pad
            pad=mul(pad,site)
        assert min(mul(previous,power))<0 and min(mul(previous,reverse))<0
        y,z=mul(pad,power),mul(pad,reverse)
        assert min(y+z)>=0 and mul(y,z)==mul(z,y)==square(pad)
    print('10000 two-sided power thresholds verified')
    letters=[mul(A,B),mul(b_inv,a),mul(a,b_inv),mul(B,A)]
    assert all(mul(letters[i],letters[i^1])==e for i in range(4))
    mats=[rho(v) for v in letters]
    counts=Counter()
    seen={I}
    # Upper/lower types of the two shears for H,H^-1,K,K^-1.
    types=((0,1),(1,0),(0,1),(1,0))
    def walk(n,last,w,R,merges):
        if n==limit: return
        for j in range(4):
            if j==(last^1):continue
            u=mul(w,letters[j])
            z=mat(R,mats[j])
            assert sum(u)==1 and z==rho(u)
            assert z not in seen
            seen.add(z)
            A0,B0,C0,D0=z
            assert A0*D0-3*B0*C0==1
            # Each column is the image of a coordinate unit vector.
            test=max(A0*A0+3*C0*C0,D0*D0+3*B0*B0)
            assert test>25**(n+2)
            j_next=merges+int(n>0 and types[last][1]==types[j][0])
            # The proof gives a strictly stronger bound on this column norm.
            assert test>35**(2*(n+1)-2*j_next)*12**(2*j_next)
            # T^k u = u + (25^k-1) Omega/6 for mass 1.
            assert min(u)+(25**((n+2)//2)-1)//6<0
            assert min(u)+(25**(2*(n+1))-1)//6>=0
            counts[n+1]+=1
            walk(n+1,j,u,z,j_next)
    walk(0,-1,e,I,0)
    assert 35**3*12>25**4
    comm=mul(mul(letters[0],letters[2]),mul(letters[1],letters[3]))
    assert min(comm)+(25**4-1)//6<0
    assert all(counts[i]==4*3**(i-1) for i in range(1,limit+1))
    print("number of distinct matrices, excluding identity:",len(seen)-1)
    print("by reduced length:",sorted(counts.items()))
    print("commutator [H,K] group-ring class:",mul(mul(letters[0],letters[2]),mul(letters[1],letters[3])))
    print("All exact arithmetic checks passed.")
if __name__=="__main__":
    try:
        words(int(sys.argv[1]) if len(sys.argv)>1 else 9)
    except ValueError as err:
        raise SystemExit(str(err))
