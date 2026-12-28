"""Algebraic checks for the pointed cut appendix. Run python -B test_cut.py.
Formal phase exponents are in the free abelian group on normalized triples.
This tests cochain identities and finite multiplicities, not operator limits.
"""
from itertools import product
from collections import Counter
from verify import mul, T

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

G=range(8)
inv=[row.index(0) for row in T]

def formal(*terms):
    row=Counter()
    for n,h,k,g in terms:
        if h and k and g:
            row[h,k,g]+=n
    return {s:v for s,v in row.items() if v}

def coboundary(a,b,c,d):
    return formal((1,b,c,d),(-1,T[a][b],c,d),(1,a,T[b][c],d),
                  (-1,a,b,T[c][d]),(1,a,b,c))

def phases():
    for h,k,g,s in product(G,repeat=4):
        u=T[inv[g]][s]
        # Actual composed reassociation exponent minus claimed ratio.
        diff=formal((-1,k,g,u),(-1,h,T[k][g],u),(1,T[h][k],g,u),
                    (-1,h,k,g),(1,h,k,s))
        assert diff=={v:-n for v,n in coboundary(h,k,g,u).items()}
    c=1
    for g in G:
        assert coboundary(c,c,c,g)==formal((1,c,c,g),(-1,c,c,T[c][g]),(1,c,c,c))
    assert coboundary(c,c,c,c)=={(c,c,c):2}
    assert all((T[i][i]==c or i==c) for i in range(1,8))
    print("4096 phase identities and central-involution specialization passed")

def mult(a):
    return [[a[T[inv[g]][s]] for s in G] for g in G]

def finite_stages():
    tail=(3,1,1,1,2,2,1,1)
    basic=[tuple(int(h==g) for h in G) for g in G]
    vectors=basic+[(0,0,1,0,1,0,1,0),(12,12,179,188,179,188,179,188),
                   (1,0,2,0,0,3,1,4),tail]
    for y,z in product(vectors,repeat=2):
        Y,Z,U=map(mult,(y,z,mul(y,z)))
        assert [[sum(Y[g][s]*Z[s][t] for s in G) for t in G] for g in G]==U
        for h,g,s in product(G,repeat=3):
            assert Y[T[h][g]][T[h][s]]==Y[g][s]
        v=tail
        for n in range(1,6):
            w=[sum(v[g]*Y[g][s] for g in G) for s in G]
            assert tuple(w)==mul(v,y)
            assert sum(w[s]*Y[g][s] for g,s in product(G,repeat=2))==sum(tail)**n*sum(y)**2
            v=mul(tail,v)
    print("144 ordered multiplicity products and 720 normalized dimension counts passed")

if __name__=="__main__":
    phases()
    finite_stages()
