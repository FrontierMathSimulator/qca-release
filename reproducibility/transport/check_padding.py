"""Adversarial finite controls. Standard library, Python 3.10+. No imported project code."""
from fractions import Fraction as F
from itertools import product, permutations
from math import gcd, lcm, prod
if not __debug__: raise RuntimeError("assertions required")

# Raw S3 products expose a wrong use of a common origin without period rounding.
G=list(permutations(range(3)))
unit=lambda j:tuple(int(i==j) for i in range(6))
one=unit(0)
def mul(a,b):
    out=[0]*6
    for i,g in enumerate(G):
        for j,h in enumerate(G):
            out[G.index(tuple(g[k] for k in h))]+=a[i]*b[j]
    return tuple(out)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sc(c,a):return tuple(c*x for x in a)
O=(1,)*6
count=0
for i,j in permutations([1,2,5],2):
    s,t=unit(i),unit(j)
    for b in range(1,6):
        x=add(s,sc(b,O))
        xp=one
        for m in range(1,11):
            xp=mul(xp,x)
            leg=mul(t,xp)
            assert (mul(leg,leg)==mul(xp,xp))==(m%2==0)
            # Correct consecutive legs at offset m: t X^m, X^m t.
            assert mul(leg,mul(xp,t))==mul(xp,xp)
            count+=1
print(count,'period checks (half reject naive same-origin pairing)')

# Oblique projection from a primitive singular S3 site. Column order is G.
x=(1,1,1,1,2,2)
p=sc(F(1,6),O)
f=add(sc(8,p),sc(-1,x))
e=add(p,f)
assert mul(e,e)==e and mul(e,x)==mul(x,e)==x
assert e[3]!=e[4] and min(e)<0
# At gap zero the raw identity leg is positive, although support is not.
assert min(one)==0 and min(mul(mul(e,one),e))<0
# Artificial leg with hidden terms: both pads are needed for general vectors.
a=next(v for v in map(unit,range(6)) if mul(mul(x,v),e)!=mul(x,v) and mul(e,mul(v,x))!=mul(v,x))
assert mul(mul(e,mul(x,a)),e)!=mul(x,a)
assert mul(mul(e,mul(a,x)),e)!=mul(a,x)
w=mul(mul(x,a),x)
assert mul(mul(e,w),e)==w
print('oblique support and two-sided padding controls passed')

# Exact cut budget vs search in C3. Use the raw group basis, and search all
# n (not just powers of seven). Reject replacing <=N by exact N.
def cyc(x,y):
    return tuple(sum(x[i]*y[(j-i)%3] for i in range(3)) for j in range(3))
def den(x):return lcm(*(a.denominator for a in x))
def v7(n):
    a=0
    while n%7==0:a+=1;n//=7
    return a
u=(F(1),F(0),F(0))
z=(F(6,7),F(3,7),F(-2,7))
counts=0
for k in range(1,51):
    u=cyc(u,z)
    a=u
    legs=[]
    for m in range(1,k+3):
        a=cyc(a,(8,1,1))
        legs.append(a)
    if k==1:
        assert legs[0]==(7,4,-1)
    else:
        assert den(legs[0])==7**(k-1)
    h=next(i for i,v in enumerate(legs,1) if min(v)>=0)
    # reverse leg is the involution, so has identical minimum and denominator
    best=k+3
    for n in range(1,401):
        raw=next(m for m,v in enumerate(legs,1) if min(v)>=0 and n**m%den(v)==0)
        assert raw==max(h,(k+v7(n))//(1+v7(n)))
        best=min(raw,best)
        j=0
        while 7**(j+1)<=n:j+=1
        assert best==max(h,(k+j)//(j+1))
        if k>=3 and n==8:assert raw>best
        counts+=1
print(counts,'fixed vs selectable C3 cut comparisons passed')

# Acting only through physical dimension can overestimate divisibility.
# Evaluate both characters of C2 for every positive pair of weights.
counts=0
for a,b in product(range(1,16),repeat=2):
    u,v=1,0
    for j in range(1,16):
        u,v=a*u+b*v,b*u+a*v
        assert u+v==(a+b)**j and u-v==(a-b)**j
        assert gcd(u,v)*2%gcd((a+b)**j,abs(a-b)**j)==0
        assert gcd((a+b)**j,abs(a-b)**j)%gcd(u,v)==0
        if a==b:assert gcd(u,v)==(2*a)**j//2
        if abs(a-b)==1:assert gcd(u,v)==1
        counts+=1
print(counts,'spectator valuation controls passed')

# Literal real division in the odd-prime formula would give a wrong phase.
# Work modulo 6 for sixth roots of unity. B(h,l)=h*l over F3.
bad=lambda h:-(h*h%3)%6
good=lambda h:2*((-2*h*h)%3)%6
assert any((bad(h)+bad(k)-bad((h+k)%3)-2*h*k)%6 for h,k in product(range(3),repeat=2))
assert all((good(h)+good(k)-good((h+k)%3)-2*h*k)%6==0 for h,k in product(range(3),repeat=2))
print('odd characteristic phase ambiguity reproduced and field convention verified')
