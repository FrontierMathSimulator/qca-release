"""Tests independent of the solver's Fourier enumeration."""
from itertools import product
from fractions import Fraction
from calculator import solve,shortest,member,verify,site,spectrum,canonical
from frontier_checks import compositions
from verify import mul,split,join

def central(v):
    return v[2]==v[3] and v[4]==v[5] and v[6]==v[7]
def all_sites(d):
    for a,b,c in product(range(d//2+1),repeat=3):
        w=d-2*(a+b+c)
        for u in range(w+1):
            v=site(u,w-u,a,b,c)
            if min(mul(v,v)):
                yield v

def run():
    invalid=[(2,2,1,2,2,2,2,2), (1,)*7, (1,)*9, (1,)*7+(-1,),
             (1,)*7+(1.5,), (1,0,0,0,0,0,0,0)]
    for v in invalid:
        for fn, args in [(solve,(1,1)), (member,(3,)), (shortest,(3,))]:
            try:
                fn(v,*args)
            except ValueError:
                continue
            raise AssertionError((fn.__name__,v))
    print('invalid site rejection checks:',3*len(invalid))
    checked=0
    for m in range(2,5):
        for l in range(m,16//m+1):
            possible=set()
            for a in compositions(m,8):
                for b in compositions(l,8):
                    v=mul(a,b)
                    if central(v) and mul(b,a)==v:
                        possible.add(v)
            for x in all_sites(m*l):
                for mass in set((m,l)):
                    yz=solve(x,1,mass)
                    assert bool(yz)==(x in possible),(m,l,x)
                    if yz:
                        verify(x,Fraction(mass),1,0,*yz)
                    checked+=1
    print('direct convolution comparisons, length one:',checked)
    tested=0
    for d in range(5,21):
        for x in all_sites(d):
            v=(1,0,0,0,0,0,0,0)
            for n in range(1,9):
                v=mul(v,x)
                assert 8*sum(u*u for u in v)==sum(t**(2*n) for t in spectrum(x))
            tested+=1
    print('eight direct moments per site:',tested)
    three=[site((33+t)//2,(33-t)//2,1,1,1) for t in (3,9,27)]
    assert len({canonical(x,True) for x in three})==1
    assert len({spectrum(x) for x in three})==3
    assert [sum(t*t for t in x) for x in three]==[555,591,915]
    # Construct actual alternating connecting multiplicities both ways.
    for x,y in product(three,repeat=2):
        u=(1,0,0,0,0,0,0,0)
        for _ in range(4):
            u=mul(u,x)
        v=mul(y,y)
        for m in range(2,51):
            v=mul(mul(v,y),y)
            L,B=split(u)
            R,C=split(v)
            if C[0]%B[0] or any(a%b for a,b in zip(R,L)):
                continue
            w=join([a//b for a,b in zip(R,L)],(C[0]//B[0],0,0,0))
            if min(w)>=0:
                assert mul(u,w)==v
                break
        else:
            raise AssertionError((x,y))
    print('dimension 39: nine AF embedding checks')
    # A fraction in the kernel can have both numerator and denominator outside it.
    restricted=site(5,4,1,1,1)
    assert not any(member(restricted,Fraction(p)) for p in (3,5))
    for q,shift in [(Fraction(3,5),1),(Fraction(5,3),2)]:
        n,r,y,z=shortest(restricted,q)
        assert (n,r)==(3,shift)
        assert shortest(restricted,q*15**2)[0]==n
        verify(restricted,q,n,r,y,z)
    verify(restricted,Fraction(3,5),3,1,(2,)+(1,)*7,(176,175)+(4,)*6)
    for p in (19,43,67,139,163):
        x=site((p+3)//2,(p+1)//2,1,1,1)
        d=sum(x)
        n,h,y,z=shortest(x,3)
        assert h==n-1 and shortest(x,Fraction(1,3))[0]==n
        # Theorem 6 in the group basis, independent of Fourier inversion.
        P,E=p**n,3*d**h
        assert (E-P)%8==0 and (d//3-1)%8==0
        w=(E-P)//8
        printed_y=(w+(P+1)//2,w+(P-1)//2)+(w,)*6
        b=(d//3-1)//8
        printed_z=(1+b,)+(b,)*7
        assert (y,z)==(printed_y,printed_z)
        power=(1,0,0,0,0,0,0,0)
        for _ in range(n):
            power=mul(power,x)
        assert mul(printed_y,printed_z)==mul(printed_z,printed_y)==power
        assert mul((w+P,)+(w,)*7,printed_z)!=power
        if p<=67:
            for j in range(1,n):
                for r in range(j):
                    assert solve(x,j,3*d**r) is None
        verify(x,Fraction(3),n,n-1,*solve(x,n,3*d**(n-1)))
        print('logarithmic family verified:',p,n)
    for p in (7,31,79,103):
        x=site((p+5)//2,(p-1)//2,1,1,1)
        n=shortest(x,3)[0]
        for j in range(1,n):
            for r in range(j):
                assert solve(x,j,3*(p+8)**r) is None
        verify(x,Fraction(3),n,0,*solve(x,n,3))
        print('all shorter shifts excluded by general solver:',p,n)
if __name__=='__main__':
    run()
