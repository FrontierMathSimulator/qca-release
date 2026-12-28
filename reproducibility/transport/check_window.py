"""Finite rank-five index extraction and exact tests. Standard library, Python 3.10+.
Run python -B check_window.py, or supply --matrix FILE.json --spread R.
The file must be a 5x5 matrix of inclusion multiplicities with source rows
1,A,B,C,D. Supplying a matrix does not certify its provenance from a QCA.
"""
from itertools import product, permutations
from argparse import ArgumentParser
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "circuits"))
from functools import lru_cache

def norm_at_cut(F):
    if (not isinstance(F,(tuple,list)) or len(F)!=5 or any(not isinstance(r,(tuple,list)) or len(r)!=5 for r in F)
        or any(type(x) is not int or x<0 for row in F for x in row)):
        raise ValueError("A five-by-five nonnegative integer matrix is required.")
    r=[sum(a*b for a,b in zip(F[0],row)) for row in F]
    H=r[0]-r[1]+r[3]-r[4]
    if r[1]!=r[2] or H<=0:
        raise ValueError('Inconsistent row symmetry or nonpositive norm.')
    return H

def left_quotient(F, target):
    """Solve F G = target over the rationals and check multiplicities."""
    from fractions import Fraction
    rows=[[Fraction(a) for a in tuple(r)+tuple(t)] for r,t in zip(F,target)]
    for j in range(5):
        pivot=next((i for i in range(j,5) if rows[i][j]),None)
        if pivot is None:
            raise ValueError("Singular inclusion matrix.")
        rows[j],rows[pivot]=rows[pivot],rows[j]
        rows[j]=[v/rows[j][j] for v in rows[j]]
        for i in range(5):
            if i!=j and rows[i][j]:
                rows[i]=[a-rows[i][j]*b for a,b in zip(rows[i],rows[j])]
    if any(v<0 or v.denominator!=1 for row in rows for v in row[5:]):
        raise ValueError("No nonnegative integral inclusion into the outer window.")
    return tuple(tuple(int(v) for v in row[5:]) for row in rows)

@lru_cache(maxsize=256)
def validate_columns(columns,R):
    """Check necessary conditions; column order is immaterial."""
    from verify_flow import linear, L, powm, tr
    X=linear((0,8,8,8,12),L)
    F=tr(columns)
    G=left_quotient(F,powm(X,2*R))
    # A single matching permutation must identify both edges with fusion.
    for perm in permutations(range(5)):
        first=tr([columns[i] for i in perm])
        if first!=linear(first[0],L):
            continue
        second=tuple(G[i] for i in perm)
        if second==linear(second[0],L):
            return
    raise ValueError("No simultaneous labeling of the two fusion inclusions.")

def integer_index(F,R):
    if type(R) is not int or R<0:
        raise ValueError('Spread must be a nonnegative integer.')
    H=norm_at_cut(F)
    k=0
    while H%3==0:
        H//=3
        k+=1
    if k%2 or not -R<=k//2-R<=R:
        raise ValueError('Odd norm valuation or violation of the spread bound.')
    validate_columns(tuple(sorted(zip(*F))),R)
    return k//2-R

def simulate():
    if not __debug__: raise RuntimeError('Use assertions.')
    from verify_flow import mul, linear, comb, powm, I, A, B, C, D, L, coords, tr
    Y=comb((2,I),(2,C))
    Z=comb((1,A),(1,B),(2,D))
    X=mul(Y,Z)
    assert coords(X)==(16,44,20,-12,0)
    assert powm(X,2)[0]==(336,640,640,1232,784)
    # Invalid inputs can pass the scalar valuation gate.
    def rejected(F,R):
        try:
            integer_index(F,R)
        except ValueError:
            return
        raise AssertionError((F,R))
    singular_cut=[[int(i==j==0) for j in range(5)] for i in range(5)]
    for F in (None,5,[],[None]*5,[[1]*4]*5,[[True]*5]*5,
              [[-1]*5]*5,singular_cut,linear((5,0,0,0,0),L)):
        rejected(F,0)
    rejected(I,-1)
    rejected(I,True)
    # Swapping conjugate source rows is not a negative test: that
    # transposition can be absorbed by relabeling the target columns.
    bad=list(mul(Y,Y))
    bad[3],bad[4]=bad[4],bad[3]
    rejected(bad,1)
    print('12 invalid window/shape/spread controls rejected')
    valid=singular=products=0
    for coeff in product(range(5),repeat=5):
        M=linear(coeff,L)
        j,k=coords(M)[3:]
        if j==k==0:
            singular+=1
            try: norm_at_cut(M)
            except ValueError: pass
            else: raise AssertionError('missed singular component')
            continue
        valid+=1
        H=norm_at_cut(M)
        assert H==j*j-j*k+2*k*k
        gram=mul(M,tr(M))
        a,b,c,n,q=coords(gram)
        assert (n,q)==(H,0)
        assert 7*gram[0][0]-5*a+4*b-6*c==2*H
        for W in (*L,X,Y,Z):
            assert norm_at_cut(mul(M,W))==H*norm_at_cut(W)
            products+=1
    print('nonsingular matrices:',valid,'singular controls:',singular,'products:',products)
    tests=0
    for R in range(13):
        for n in range(-R,R+1):
            cut=mul(powm(X,R-abs(n)),powm(Y if n>=0 else Z,2*abs(n)))
            complement=mul(powm(X,R-abs(n)),powm(Z if n>=0 else Y,2*abs(n)))
            assert mul(cut,complement)==powm(X,2*R)
            for perm in permutations(range(5)):
                matrix=[tuple(r[j] for j in perm) for r in cut]
                assert integer_index(matrix,R)==-n
                tests+=1
    print('signed-power, padding and column-permutation checks:',tests)
    print('alpha at radius one, rows of F:',mul(Y,Y))
    print('H and nu:',norm_at_cut(mul(Y,Y)),integer_index(mul(Y,Y),1))
    assert norm_at_cut(Y)==16
    assert integer_index(mul(X,Y),1)==0
    assert integer_index(X,1)==0
    assert integer_index(powm(X,2),1)==1

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--matrix')
    ap.add_argument('--spread',type=int)
    a=ap.parse_args()
    if not a.matrix and a.spread is None:
        simulate()
    elif not a.matrix or a.spread is None:
        ap.error('Pass --matrix and --spread together.')
    else:
        try:
            with open(a.matrix,encoding='utf-8-sig') as src:
                F=json.load(src)
            print('H:',norm_at_cut(F),'integer index:',integer_index(F,a.spread))
        except (ValueError,OSError) as err:
            ap.error(str(err))
