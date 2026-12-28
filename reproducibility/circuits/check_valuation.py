"""Exact checks of the arithmetic in the group law and rank-five valuation appendix of the marked cuts paper. Standard library.
Does not establish the categorical or cut hypotheses.
"""
from fractions import Fraction as F
from itertools import product
from verify_flow import coords, comb, mul, A, B, C, D, I

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def v_int(n):
    assert n != 0
    a = 0
    while n % 3 == 0:
        n //= 3
        a += 1
    return a


def v_rat(q):
    return v_int(q.numerator) - v_int(q.denominator)


def val(x):
    return min(v_rat(c) for c in x if c)


def conjugate(x):
    a,b = x
    return a-b,-b


def prod(x,y):
    a,b = x
    c,d = y
    return a*c-2*b*d, a*d+b*c-b*d


def inverse(x):
    a,b = x
    return tuple(F(z,a*a-a*b+2*b*b) for z in conjugate(x))


def run():
    assert all((t*t+t+2)%3 for t in range(3))
    vals = [(F(a,m),F(b,m)) for a,b in product(range(-4,5),repeat=2)
            for m in (1,3,7) if a or b]
    for x in vals:
        assert val(conjugate(x))==val(x)
        assert prod(x,inverse(x))==(1,0)
        assert val(inverse(x))==-val(x)
    for x,y in product(vals,repeat=2):
        for z in (y,conjugate(y)):
            assert val(prod(x,z))==val(x)+val(y)
    print('Ordinary and conjugated products checked:',2*len(vals)**2)
    Y=comb((2,I),(2,C))
    Z=comb((1,A),(1,B),(2,D))
    assert Y==comb((2,mul(A,B)))
    assert Z==comb((1,mul(A,A)),(1,mul(B,B)))
    X=mul(Y,Z)
    assert coords(X)[3:]==(-12,0)
    ratio=prod(coords(mul(Y,Y))[3:],inverse(coords(X)[3:]))
    assert ratio==(F(-4,3),0)
    assert val(ratio)==-1
    print('Normalized quadratic value:',ratio[0], 'valuation:',val(ratio))
    for sign in (-1,1):
        t=(1,0)
        for n in range(1,129):
            t=prod(t,ratio if sign==1 else inverse(ratio))
            assert val(t)==-sign*n
            if sign==1:
                for R in range(n):
                    assert val(prod(t,((-12)**R,0)))<0
    print('256 signed powers and 8256 forbidden radii checked')


if __name__=='__main__':
    run()
