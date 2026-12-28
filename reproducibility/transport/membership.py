"""Exact marked-class membership check for supplied fusion data.
Python 3.10+, SymPy 1.14. Run python -B membership.py for regression examples.
The caller certifies a unitary linking category and the specified bases.
This is not a categorifiability or equivalence test. See the membership paper.
"""
from math import lcm
from itertools import product
import sympy as sp

def basis(n, i=0):
    return sp.eye(n)[:,i]

def matrix(f,n):
    return sp.Matrix.hstack(*(f(basis(n,i)) for i in range(n)))

def support(M):
    # Project onto stable image along generalized kernel, no numerical spectra.
    A=M**M.rows
    V=A.columnspace()
    P=sp.Matrix.hstack(*(V+A.nullspace()))
    return P*sp.diag(*([1]*len(V)+[0]*(M.rows-len(V))))*P.inv()

def period(D,u):
    """Smallest positive p with D**p u=u, or None."""
    if not any(u):
        return 1
    vectors=[]
    b=u
    while not vectors or sp.Matrix.hstack(*vectors,b).rank()>len(vectors):
        vectors.append(b)
        b=D*b
    c=sp.Matrix.hstack(*vectors).gauss_jordan_solve(b)[0]
    t=sp.Symbol('t')
    r=len(vectors)
    poly=sp.Poly(t**r-sum(a*t**j for j,a in enumerate(c)),t,domain=sp.QQ)
    p=1
    for k in range(1,2*r*r+1):
        phi=sp.Poly(sp.cyclotomic_poly(k,t),t,domain=sp.QQ)
        q,rem=poly.div(phi)
        if rem.is_zero:
            poly=q
            p=lcm(p,k)
            if poly.degree()==0:
                return p
    return None

def denominator_step(M,b):
    d=lcm(*(int(a.q) for a in b))
    if d==1: return 0
    # Each strict kernel increase has index at least two. No factorization.
    j=M.rows*(d.bit_length()-1)
    c=d*b
    for _ in range(j):
        c=(M*c).applyfunc(lambda a: a%d)
    return j if not any(c) else None

def decide(sizes, mul, x, w, u):
    """sizes = (rank 00, rank 11, rank 01, rank 10).
    mul(i,j,k,a,b) returns column class of a:i->j times b:j->k.
    The first basis vector in each diagonal is the unit.
    Sites x,w are integral and primitive of dimension >1.
    u is a rational vector in corner 01. No floating point is accepted.
    """
    l,r,m,n=sizes
    x,w,u=map(sp.Matrix,(x,w,u))
    for a,N in [(x,l),(w,r),(u,m)]:
        if a.shape!=(N,1) or not all(t.is_Rational for t in a):
            raise ValueError('Use exact rational columns of the given sizes.')
    for a in [x,w]:
        if any(t<0 or not t.is_Integer for t in a):
            raise ValueError('Sites must have nonnegative integer multiplicities.')
    X=matrix(lambda a:mul(0,0,0,x,a),l)
    W=matrix(lambda a:mul(1,1,1,w,a),r)
    for M in (X,W):
        if (M.rows==1 and M[0,0]<2) or min(M**((M.rows-1)**2+1))<=0:
            raise ValueError('Requires primitive sites of dimension greater than one.')
    E,F=support(X),support(W)
    e,f=E*basis(l),F*basis(r)
    if mul(0,1,1,mul(0,0,1,e,u),f)!=u:
        return 'outside support'
    def constraints(v):
        return sp.Matrix.vstack(mul(0,1,0,u,v),mul(1,0,1,v,u),
                                mul(1,0,0,mul(1,1,0,f,v),e)-v)
    rhs=sp.Matrix.vstack(e,f,sp.zeros(n,1))
    try:
        v,pars=matrix(constraints,n).gauss_jordan_solve(rhs)
    except ValueError:
        return 'no inverse'
    if pars.rows: raise ValueError('Data inconsistent with inverse uniqueness')
    assert constraints(v)==rhs
    wi=(W*F+sp.eye(r)-F).inv()*f
    L=matrix(lambda a:mul(0,0,1,x,a),m)
    R=matrix(lambda b:mul(1,0,0,b,x),n)
    D=L*matrix(lambda a:mul(0,1,1,a,wi),m)
    p=period(D,u)
    if p is None:
        return 'nonperiodic'
    i,j=denominator_step(L,u),denominator_step(R,v)
    if i is None: return 'forward denominator'
    if j is None: return 'reverse denominator'
    k=((max(i,j,l,r,1)+p-1)//p)*p
    y,z=L**k*u,R**k*v
    # With a supported inverse, neither Perron coefficient can vanish.
    while min(y)<=0 or min(z)<=0:
        if max(y)<0 or max(z)<0:
            return 'negative'
        k+=p
        y,z=L**p*y,R**p*z
    assert all(a.is_Integer for a in list(y)+list(z))
    assert mul(0,1,0,y,z)==X**(2*k)*basis(l)
    assert mul(1,0,1,z,y)==W**(2*k)*basis(r)
    assert mul(0,1,1,y,matrix(lambda a:mul(1,1,1,wi,a),r)**k*basis(r))==u
    return dict(period=p,shift=k,block=2*k,Y=tuple(y),Z=tuple(z))

def cyclic(n):
    def mul(i,j,k,a,b):
        return sp.Matrix([sum(a[h]*b[(s-h)%n] for h in range(n)) for s in range(n)])
    return mul

def ising(i,j,k,a,b):
    # The two diagonal copies of Vec(C2) and the odd (sigma) component
    # of an Ising category. sigma^2=1+g and g sigma=sigma g=sigma.
    if i==j==k: return cyclic(2)(i,j,k,a,b)
    if i==k: return sp.Matrix([1,1])*a[0]*b[0]
    return sp.Matrix([sum(a)*sum(b)])

def tests():
    if not __debug__: raise RuntimeError('Assertions required')
    half=sp.Rational(1,2)
    c3=(3,3,3,3),cyclic(3)
    def test(tag,expected,*args):
        out=decide(*args)
        if type(expected)==int:
            assert isinstance(out,dict) and out['period']==expected,(tag,out)
            print(tag,'period',out['period'],'block',out['block'])
        else:
            assert out==expected,(tag,out)
            print(tag,out)
    test('distinct cyclic shifts',3,*c3,[2,1,0],[0,2,1],[1,0,0])
    test('same mass unequal spectra','nonperiodic',*c3,[3,1,0],[2,1,1],[1,0,0])
    test('unequal dimensions','nonperiodic',*c3,[2,1,0],[3,1,0],[1,0,0])
    test('zero class','no inverse',*c3,[2,1,0],[2,1,0],[0,0,0])
    test('nonunit','no inverse',*c3,[2,1,0],[2,1,0],[1,1,1])
    test('negative unit','negative',*c3,[2,1,0],[2,1,0],[-1,0,0])
    c2=(2,2,2,2),cyclic(2),[1,1],[1,1]
    test('singular supported',1,*c2,[half,half])
    test('unprojected unit','outside support',*c2,[1,0])
    test('bad reverse','reverse denominator',*c2,[3*half,3*half])
    test('bad forward','forward denominator',*c2,[sp.Rational(1,6)]*2)
    test('Ising mixed',1,(2,2,1,1),ising,[1,1],[1,1],[1])
    test('Ising obstruction','no inverse',(2,2,1,1),ising,[2,1],[2,1],[1])
    from check_free import G,T,site,plus,elt,t,mul,e,add
    def s3(i,j,k,a,b): return sp.Matrix(mul(a,b))
    unit=add(e,mul(mul(plus(1),elt(t)),plus(-1)))
    test('S3 bicyclic',1,(6,)*4,s3,site,site,unit)
    ones=(1,)*6
    nil=add(unit,e,-1)
    nilsite=add(ones,nil)
    s3sizes=(6,)*4
    test('nonzero nilpotent part',1,s3sizes,s3,nilsite,nilsite,[sp.Rational(1,6)]*6)
    x=add(ones,plus(1))
    w=mul(mul(elt(t),x),elt(t))
    partial=sp.Matrix(mul(plus(1),elt(t)))/2
    test('noncentral support',1,s3sizes,s3,x,w,partial)
    test('wrong orientation','outside support',s3sizes,s3,x,w,sp.Matrix(mul(elt(t),plus(1)))/2)
    # A large denominator with over 64 bits, and one that cannot clear.
    assert denominator_step(sp.Matrix([[2]]),sp.Matrix([sp.Rational(1,2**83)]))==83
    assert denominator_step(sp.Matrix([[2]]),sp.Matrix([sp.Rational(1,2**83+1)])) is None
    # Check the period detector at a nontrivial Jordan block and at all
    # primitive cyclotomic companions through order 12.
    assert period(sp.Matrix([[1,1],[0,1]]),sp.Matrix([0,1])) is None
    for n in range(1,13):
        x=sp.Symbol('x')
        coeffs=sp.Poly(sp.cyclotomic_poly(n,x),x).all_coeffs()[1:][::-1]
        size=len(coeffs)
        M=sp.zeros(size)
        for j in range(size-1): M[j+1,j]=1
        M[:,size-1]=-sp.Matrix(coeffs)
        assert period(M,basis(size))==n
    assert denominator_step(sp.eye(2),sp.Matrix([7,11]))==0
    for entries in product(range(3),repeat=4):
        M=sp.Matrix(2,2,entries)
        for d in range(2,7):
            for a in [(1,0),(0,1),(1,1)]:
                v=sp.Matrix(a)
                seen=set()
                while tuple(v) not in seen and any(v):
                    seen.add(tuple(v))
                    v=(M*v).applyfunc(lambda t:t%d)
                assert (denominator_step(M,sp.Matrix(a)/d) is not None)==(not any(v))
    print('Jordan rejection, 12 cyclotomic periods and 1215 denominator tests passed')
if __name__=='__main__': tests()
