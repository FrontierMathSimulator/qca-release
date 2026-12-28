"""Exact checks of the regrouping identities using monomial unitaries.
Basis labels are binary. Phases use integers modulo 101.
This is a finite test of wire order and phases, not a proof for general categories.
"""
from random import Random
from itertools import product
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
rng=Random(31017)
def gate():
    perm=list(range(4))
    rng.shuffle(perm)
    return tuple((perm[i],rng.randrange(101)) for i in range(4))
def apply(g,data):
    v,p=g[2*data[0]+data[1]]
    return (v//2,v%2),p
def inv(g):
    v=[None]*4
    for i,(j,p) in enumerate(g): v[j]=(i,-p%101)
    return tuple(v)
def parallel(g,data):
    out=()
    total=0
    for i in range(0,len(data),2):
        v,p=apply(g,data[i:i+2])
        out+=v
        total+=p
    return out,total%101

def direct(layers,U,sites,V):
    # First applied layer uses the last member of U and the first of V.
    phase=0
    for i,(l,b) in enumerate(layers):
        inner,a=parallel(l,sites)
        sites,c=parallel(b,(U[-1-i],)+inner+(V[i],))
        phase+=a+c
    return sites,phase%101

def move(layers,U,sites):
    phase=0
    out=()
    for j in range(0,len(sites),2):
        s=sites[j:j+2]
        new=()
        for i,(l,b) in enumerate(layers):
            (v,u),a=apply(l,s)
            s,c=apply(b,(U[-1-i],v))
            new=(u,)+new
            phase+=a+c
        U=new
        out+=s
    return out,U,phase%101

def L(layers,sites):
    if len(layers)==1:
        return apply(layers[0][0],sites)
    k=len(layers)-1
    split,q=L(layers[:-1],sites[:-2])
    v,u=split[:k],split[k:]
    s,u2,p=move(layers[:-1],u,sites[-2:])
    tail,a=apply(layers[-1][0],s)
    return v+tail+u2,(q+p+a)%101

def words(k):
    return list(product(range(2),repeat=k))
def check(layers):
    k=len(layers)
    B={u+v:direct(layers,u,(),v) for u in words(k) for v in words(k)}
    rev={w:(key,-p%101) for key,(w,p) in B.items()}
    assert len(rev)==4**k
    Lin={s:L(layers,s) for s in words(2*k)}
    assert len({w for w,p in Lin.values()})==4**k
    a=b=0
    for s,(vu,phase) in Lin.items():
        for u in words(k):
            o,c,p=move(layers,u,s)
            pre,q=rev[o]
            assert pre+c==u+vu and (p+q)%101==phase
            a+=1
    for data in words(2*k+4):
        u,v=data[:k],data[-k:]
        mid=data[k:-k]
        out,c,p=move(layers,u,mid)
        tail,q=B[c+v]
        assert direct(layers,u,mid,v)==(out+tail,(p+q)%101)
        b+=1
    # Compare the actual composite to the blocked translation on two full blocks.
    for _ in range(100):
        u,v,s,t=[tuple(rng.randrange(2) for _ in range(n)) for n in (k,k,2*k,2*k)]
        l,p=Lin[s]
        r,q=Lin[t]
        data=u+l+r+v
        result=()
        for i in range(0,len(data),2*k):
            z,angle=B[data[i:i+2*k]]
            p+=angle
            result+=z
        assert direct(layers,u,s+t,v)==(result,(p+q)%101)
    return a,b

def cut_formula(l,b,k):
    # Vk implements the cut of a kth power in the index-one paper.
    # Test both the forward and inverse suffix maps on every input basis state.
    def split(state,n):
        if n==0: return (),0
        w,p=parallel(inv(b),state)
        v,q=parallel(inv(l),w[1:-1])
        z,r=split(v,n-1)
        return (w[0],)+z+(w[-1],),(p+q+r)%101
    def backward(state,n):
        if n==0: return (),0
        z,p=backward(state[1:-1],n-1)
        v,q=parallel(l,z)
        result,r=parallel(b,(state[0],)+v+(state[-1],))
        return result,(p+q+r)%101
    for state in words(2*k):
        s,p=split(state,k)
        z,q=backward(s,k)
        assert state==z and (p+q)%101==0
        assert backward(s,k)==direct([(l,b)]*k,s[:k],(),s[k:])
    return 4**k

if __name__=='__main__':
    A=B=C=0
    for k in range(1,5):
        for _ in range(4):
            layers=[(gate(),gate()) for _ in range(k)]
            a,b=check(layers)
            A+=a
            B+=b
            C+=cut_formula(*layers[0],k)
    print('block identities:',A,'direct composites:',B,'suffix inverses:',C,
          'two-block comparisons:',4*4*100)
