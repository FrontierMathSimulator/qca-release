"""Exact controls for charge-complete sites, bimodule legs and finite-group index images."""
from itertools import permutations, product
from math import gcd, isqrt
assert __debug__


def mul(N, u, v):
    n = len(N)
    out = [0]*n
    for i in range(n):
        for j in range(n):
            if u[i] and v[j]:
                for k in range(n):
                    out[k] += u[i]*v[j]*N[i][j][k]
    return out


def basis(N, i):
    return [int(i == j) for j in range(len(N))]


def group_ring(elements, op):
    pos = {g: i for i, g in enumerate(elements)}
    return [[basis(elements, pos[op(g, h)]) for h in elements] for g in elements]


# Fibonacci layers. A simple is a 0/1 tuple, and t^s has multiplicity FIB in each layer.
FIB = [[[1, 0], [0, 1]], [[0, 1], [1, 1]]]


def layers(k):
    L = list(product((0, 1), repeat=k))
    def coefficient(a, b, c):
        m = 1
        for i, j, l in zip(a, b, c):
            m *= FIB[i][j][l]
        return m
    return L, [[[coefficient(a, b, c) for c in L] for b in L] for a in L]


# Z[phi]: a pair (r,s) denotes r+s*phi.
def gmul(x, y):
    return x[0]*y[0]+x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1]


def gsum(terms):
    terms = list(terms)
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def gpow(n):
    x = (1, 0)
    for _ in range(n):
        x = gmul(x, (0, 1))
    return x


def check_charge_complete(name, N, dims, sites):
    """Left and right products with the site depend only on the dimension."""
    for w in sites:
        for i in range(len(N)):
            a = basis(N, i)
            assert mul(N, a, w) == mul(N, w, a)
            for j in range(i):
                assert (mul(N, a, w) == mul(N, basis(N, j), w)) == (dims[i] == dims[j])
    print(name, "charge-complete classes", sites)


for k in (1, 2, 3):
    L, N = layers(k)
    dims = [gpow(sum(a)) for a in L]
    D = gsum(gmul(d, d) for d in dims)
    # The trace dual of Z[phi] is Z[phi]/sqrt(5). Its basis gives Fibonacci and shifted coefficients.
    first, second = [gpow(sum(a))[1] for a in L], [gpow(sum(a)+1)[1] for a in L]
    s5 = (-1, 2)
    for coefficients, scale in ((first, (1, 0)), (second, (0, 1))):
        dimension = gsum(gmul((c, 0), d) for c, d in zip(coefficients, dims))
        assert gmul(s5, dimension) == gmul(scale, D)
    positive = [x+y for x, y in zip(first, second)]
    assert min(positive) > 0
    check_charge_complete(f"Fibonacci^{k}", N, dims, [second, positive])

REP = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
       [[0, 0, 1], [0, 0, 1], [1, 1, 1]]]
check_charge_complete("Rep(S3)", REP, [1, 1, 2], [[1, 1, 2]])
S3 = list(permutations(range(3)))
VEC = group_ring(S3, lambda g, h: tuple(g[h[i]] for i in range(3)))
check_charge_complete("S3 grading", VEC, [1]*6, [[1]*6])
for n in range(2, 8):
    N = group_ring(list(range(n)), lambda g, h, n=n: (g+h) % n)
    check_charge_complete(f"cyclic {n}", N, [1]*n, [[1]*n])


def legs(k, site, bound):
    """All Y,Z in the rank-two bimodule with YZ=X^2 and coefficients below bound."""
    L, N = layers(k)
    target = mul(N, site, site)
    action = [[[1, 0], [0, 1]]]
    for _ in range(k):
        (p, q), (r, s) = action[-1]
        action.append([[q, p+q], [s, r+s]])
    found = []
    for y in product(range(bound), repeat=2):
        for z in product(range(bound), repeat=2):
            if all(sum(y[i]*action[sum(a)][i][j]*z[j] for i in range(2) for j in range(2)) == t
                   for a, t in zip(L, target)):
                found.append((y, z))
    return found


two = legs(2, [1, 0, 0, 1], 9)
assert ((1, 0), (2, 1)) in two and ((2, 1), (1, 0)) in two
L3 = list(product((0, 1), repeat=3))
three = legs(3, [int(sum(a) != 1) for a in L3], 9)
assert ((2, 1), (2, 1)) in three
# d(Y)=delta*(2+phi) with delta=2+phi, and d(X)=5*phi^2.
assert gmul((2, 1), (2, 1)) == gmul((5, 0), gpow(2))
assert gsum(gpow(sum(a)) for a in L3 if sum(a) != 1) == gmul((5, 0), gpow(2))
print("two-layer exchange legs", two)
print("three-layer permutation legs", three)

# Rank-two bimodule for S3: Y=m0+m1 and Z=3(m0+m1).
module = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 1], [1, 1]]]
assert [3*sum(map(sum, m)) for m in module] == mul(REP, [1, 1, 2], [1, 1, 2])
print("S3 duality legs verified")

# Dimension-one labels become the idempotent on a charge-complete class.
L, N = layers(2)
a, b = basis(N, L.index((1, 0))), basis(N, L.index((0, 1)))
w = [1, 0, 0, 1]
counterflow = mul(N, a, [x-y for x, y in zip(b, basis(N, 0))])
assert counterflow != basis(N, 0) and mul(N, counterflow, w) == w
e, s, t = (basis(VEC, S3.index(g)) for g in ((0, 1, 2), (1, 0, 2), (0, 2, 1)))
plus, minus = [x+y for x, y in zip(e, s)], [x-y for x, y in zip(e, s)]
nil = mul(VEC, mul(VEC, plus, t), minus)
assert any(nil) and not any(mul(VEC, nil, nil))
assert mul(VEC, [x+y for x, y in zip(e, nil)], [1]*6) == [1]*6
print("hidden labels cancel on charge-complete classes")


def autoequivalences(orders):
    """Isometries of q(g,chi)=chi(g) on A+A^*, both in cyclic coordinates."""
    k, m = len(orders), 1
    for n in orders:
        m = m*n//gcd(m, n)
    V = list(product(*(range(n) for n in orders*2)))
    q = lambda v: sum(v[i]*v[i+k]*(m//orders[i]) for i in range(k)) % m
    B = lambda u, v: sum((u[i]*v[i+k]+v[i]*u[i+k])*(m//orders[i]) for i in range(k)) % m
    G = [tuple(int(i == j) for j in range(2*k)) for i in range(2*k)]
    def extend(images):
        i = len(images)
        if i == 2*k:
            yield {v: tuple(sum(c*im[j] for c, im in zip(v, images)) % (orders*2)[j]
                            for j in range(2*k)) for v in V}
            return
        for v in V:
            if q(v) == 0 and all((orders*2)[i]*c % n == 0 for c, n in zip(v, orders*2)):
                if all(B(v, images[j]) == B(G[i], G[j]) for j in range(i)):
                    yield from extend(images+[v])
    return V, list(extend([]))


def square_class(n):
    out, prime = 1, 2
    while n > 1:
        odd = False
        while n % prime == 0:
            n //= prime
            odd = not odd
        out *= prime if odd else 1
        prime += 1
    return out


for orders in ((2,), (3,), (4,), (5,), (6,), (8,), (9,), (2, 2), (4, 2)):
    k = len(orders)
    V, maps = autoequivalences(orders)
    size = isqrt(len(V))
    flux = [v for v in V if not any(v[k:])]
    index = []
    for f in maps:
        assert len(set(f.values())) == len(V)
        image = {f[v] for v in flux}
        rank = len(image & set(flux))                       # simples of the bimodule category
        subgroup = sum(not any(v[:k]) for v in image)       # [G:H]
        # All simples have squared dimension |G|/rank = [G:H] g^2 with g a divisor of |H|.
        assert size % rank == 0 and size % subgroup == 0
        square = size//rank//subgroup
        assert size == rank*subgroup*square and isqrt(square)**2 == square
        assert (size//subgroup) % isqrt(square) == 0
        index.append(square_class(subgroup))
    keys = [tuple(f[v] for v in V) for f in maps]
    lookup = dict(zip(keys, index))
    for f, i in zip(maps, index):
        for g, j in zip(maps, index):
            assert lookup[tuple(f[g[v]] for v in V)] == square_class(i*j)
    print(orders, len(maps), "autoequivalences, square classes", sorted(set(index)))
print("PASS")
