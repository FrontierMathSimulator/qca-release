"""Controls for approximation, decoupling, the parity chain, the five-qubit code and reservoir conversions."""
from fractions import Fraction as Fr
from itertools import product
from math import gcd, log, sqrt
import random
assert __debug__

PHI = (1+sqrt(5))/2
FIB = [[[1, 0], [0, 1]], [[0, 1], [1, 1]]]
L = list(product((0, 1), repeat=2))
ONE, B, A, AB = range(4)                     # tuples (0,0), (0,1), (1,0), (1,1)
N = [[[FIB[a[0]][b[0]][c[0]]*FIB[a[1]][b[1]][c[1]] for c in L] for b in L] for a in L]
DIM = [PHI**sum(s) for s in L]


def mul(u, v):
    return [sum(u[i]*v[j]*N[i][j][k] for i in range(4) for j in range(4)) for k in range(4)]


def unit(i):
    return [int(i == j) for j in range(4)]


# Fibonacci counterflow: compare X^m u with X^m, u = a(b-1).
u = mul(unit(A), [x-y for x, y in zip(unit(B), unit(ONE))])
for name, x in (("ab", [0, 0, 0, 1]), ("1+a+b", [1, 1, 1, 0]),
                ("1+a+b+ab", [1, 1, 1, 1]), ("1+ab", [1, 0, 0, 1])):
    value = lambda s, t: x[ONE]+x[A]*s+x[B]*t+x[AB]*s*t
    # u-1 vanishes at the two characters where a and b have the same value.
    assert abs(value(-1/PHI, PHI)-value(PHI, -1/PHI)) < 1e-12
    kappa = abs(value(PHI, -1/PHI))/value(PHI, PHI)
    power, weights = unit(ONE), {}
    for m in range(1, 41):
        power = mul(power, x)
        leg = mul(power, u)
        if min(leg) < 0:
            continue
        assert (leg == power) == (name == "1+ab")
        weights[m] = sum(max(p-q, 0)*d for p, q, d in zip(power, leg, DIM))/sum(p*d for p, d in zip(power, DIM))
    if name == "1+ab":
        assert not any(weights.values()) and kappa < 1e-12
    else:
        assert abs((weights[40]/weights[20])**(1/20)-kappa) < 1e-2
    if name == "1+a+b":
        assert weights[20] < 1e-6 < weights[19]
    print(f"site {name}: factor {kappa:.4f}, unmatched weight at m=20 {weights[20]:.2e}")

# Lemma 4 on Fibonacci strands: average the projection on the last two strands over the first n.
near, previous, factors = {0: (1,), 1: (0, 1)}, None, []
for n in range(2, 20):
    paths = [1, 0]
    for _ in range(n-1):
        paths = [paths[1], paths[0]+paths[1]]
    size, error = PHI**(n+1), 0
    for a in (0, 1):
        total = sum(paths[h] for h in near[a])
        for c in near[a] if total else ():
            mean = sum(paths[h]*PHI**a/(PHI**h*PHI) for h in near[a] if h == c)/total
            error += total*PHI**c/size*(mean-PHI**-2)**2
    error = sqrt(error)
    if previous:
        factors.append(error/previous)
    previous = error
assert abs(factors[10]-PHI**-2) < 1e-4
print(f"decoupling factor per strand {factors[10]:.5f}")

rng = random.Random(7)


def extend(source, target, seed):
    """Extend a partial parity-preserving matching to a bijection."""
    f = dict(seed)
    used = set(f.values())
    assert len(used) == len(f) and all(source[i] == target[j] for i, j in f.items())
    for e in (0, 1):
        left = [i for i, p in enumerate(source) if p == e and i not in f]
        right = [j for j, p in enumerate(target) if p == e and j not in used]
        assert len(left) == len(right)
        f.update(zip(left, right))
    return [f[i] for i in range(len(source))]


def inverse(f):
    g = [0]*len(f)
    for i, j in enumerate(f):
        g[j] = i
    return g


def matching(source, target):
    f = {}
    for e in (0, 1):
        f.update(zip([i for i, p in enumerate(source) if p == e],
                     [j for j, p in enumerate(target) if p == e]))
    return f


def pairs(p, q):
    return [(a+b) % 2 for a in p for b in q]


# Parity chain with site C^4 of parities (+,+,+,-): x=3+s has character values (4,2).
# The label u has values (1,2). Central lifts are 1 and s, with values (1,1) and (1,-1).
previous = None
for m in range(2, 6):
    D = 4**m
    odd = {name: (D-second)//2 for name, second in (("V", 2**m), ("Y", 2**(m+1)), ("Z", 2**(m-1)))}
    V, Y, Z = ([0]*(D-odd[k])+[1]*odd[k] for k in "VYZ")
    second = lambda word: D-2*sum(word)
    assert second(Y)*second(Z) == second(V)**2 == 4**m
    assert second(Y) not in (second(V), -second(V))         # not a circuit, also modulo central lifts
    f, k = matching(Y, V), matching(Z, V)
    assert (D-len(f))*2**(m+1) == D and (D-len(k))*2**(m+2) == D
    YZ, ZY, VV = pairs(Y, Z), pairs(Z, Y), pairs(V, V)
    g = extend(YZ, VV, {i*D+j: f[i]*D+k[j] for i in f for j in k})
    h = extend(ZY, VV, {j*D+i: k[j]*D+f[i] for i in f for j in k})
    gi, hi = inverse(g), inverse(h)
    basis = range(D**4) if m == 2 else [rng.randrange(D**4) for _ in range(60000)]
    worst = 0
    for trial in range(3):
        gate = [0]*(D*D)
        for e in (0, 1):
            block = [i for i in range(D*D) if YZ[i] == e]
            image = block[:]
            rng.shuffle(image)
            for i, j in zip(block, image):
                gate[i] = j
        overlap = 0
        for t in basis:                                    # word Z (Y Z) Y, gate on the middle pair
            z0, r = divmod(t, D**3)
            mid, y1 = divmod(r, D)
            exact = z0*D**3+gate[mid]*D+y1
            left, right = divmod(t, D*D)
            v0, v1 = divmod(h[left], D)
            v2, v3 = divmod(h[right], D)
            w1, w2 = divmod(g[gate[gi[v1*D+v2]]], D)
            overlap += hi[v0*D+w1]*D*D+hi[w2*D+v3] == exact
        worst = max(worst, 2-2*overlap/len(basis))
    assert worst <= 144*2.0**-(m+1)
    if previous:
        assert worst < previous
    print(f"parity chain m={m}: squared distance {worst:.4f}, multiple of 2^-m {worst*2**m:.2f}")
    previous = worst

# Five-qubit code: a one-site Pauli acts on the decoded logical qubit with probability 3/4.
# Paulis are pairs (x,z) of five-bit masks.
bits = lambda word, letters: sum(1 << i for i, c in enumerate(word) if c in letters)
pauli = lambda word: (bits(word, "XY"), bits(word, "ZY"))
anti = lambda p, q: (bin(p[0] & q[1]).count("1")+bin(p[1] & q[0]).count("1")) % 2
times = lambda p, q: (p[0] ^ q[0], p[1] ^ q[1])
checks = [pauli(w) for w in ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")]
logical = [pauli("XXXXX"), pauli("ZZZZZ")]
assert not any(anti(p, q) for p in checks for q in checks+logical) and anti(*logical)
syndrome = lambda p: tuple(anti(p, c) for c in checks)
single = [pauli("I"*i+c+"I"*(4-i)) for i in range(5) for c in "XYZ"]
correction = {syndrome(p): p for p in single+[(0, 0)]}
assert len(correction) == 16
for p in single:
    flips = 0
    for s, c in correction.items():
        after = tuple(a ^ b for a, b in zip(s, syndrome(p)))
        action = times(times(correction[after], p), c)
        assert syndrome(action) == (0, 0, 0, 0)
        flips += any(anti(action, q) for q in logical)
    assert flips == 12
print("five-qubit code: logical action with probability 3/4 for all 15 one-site Paulis")


class Q5:
    """Numbers p+q*sqrt(5) with rational p,q."""
    def __init__(self, p, q=0): self.p, self.q = Fr(p), Fr(q)
    def __add__(self, o): return Q5(self.p+o.p, self.q+o.q)
    def __sub__(self, o): return Q5(self.p-o.p, self.q-o.q)
    def __mul__(self, o): return Q5(self.p*o.p+5*self.q*o.q, self.p*o.q+self.q*o.p)
    def __truediv__(self, o):
        n = o.p**2-5*o.q**2
        return self*Q5(o.p/n, -o.q/n)
    def __float__(self): return float(self.p)+float(self.q)*sqrt(5)


phi, root = Q5(Fr(1, 2), Fr(1, 2)), Q5(0, 1)
FIELD = [Q5(1), phi, phi, phi*phi]


def component(t):
    """Coefficients Tr(t d_c/sqrt 5) of an element of the dimension component."""
    return [2*(t*c/root).p for c in FIELD]


for _ in range(300):
    rows = [rng.randrange(4) for _ in range(rng.randint(1, 4))]
    cols = [rng.randrange(4) for _ in range(rng.randint(1, 4))]
    dY, dT = Q5(0), Q5(0)
    for i in rows: dY += FIELD[i]
    for j in cols: dT += FIELD[j]
    t = [[FIELD[i]*FIELD[j]/(dY*dT) for j in cols] for i in rows]
    for _ in range(3):
        if len(rows) > 1 and len(cols) > 1:
            (i, k), (j, l) = rng.sample(range(len(rows)), 2), rng.sample(range(len(cols)), 2)
            top = min(float(t[i][l]), float(t[k][j]))
            q = Q5(Fr(top*rng.random()).limit_denominator(500))
            if float(q) < top:
                t[i][j] += q; t[k][l] += q; t[i][l] -= q; t[k][j] -= q
    scale, step = Q5(1), root*phi
    while True:
        classes = [[component(scale*x/FIELD[j]) for x, j in zip(row, cols)] for row in t]
        inner = component(scale/dY)
        if min(inner) >= 0 and all(c >= 0 for row in classes for w in row for c in w):
            break
        scale = scale*step
    common = 1
    for w in [inner]+[w for row in classes for w in row]:
        for c in w:
            common = common*c.denominator//gcd(common, c.denominator)
    inner = [int(c*common) for c in inner]
    classes = [[[int(c*common) for c in w] for w in row] for row in classes]
    for i, row in zip(rows, classes):
        right = [0]*4
        for j, w in zip(cols, row):
            right = [p+q for p, q in zip(right, mul(unit(j), w))]
        assert mul(unit(i), inner) == right
    outer = [[sum(row[j][c] for row in classes) for c in range(4)] for j in range(len(cols))]
    assert all(w == outer[0] for w in outer)
    p = [rng.random() for _ in rows]
    norm = sum(x*DIM[i] for x, i in zip(p, rows))
    p = [x/norm for x in p]
    q = [sum(x*float(dY)*float(row[j]) for x, row in zip(p, t))/DIM[c] for j, c in enumerate(cols)]
    assert abs(sum(x*DIM[c] for x, c in zip(q, cols))-1) < 1e-9
    deficit = lambda s, types, size: log(float(size))+sum(x*DIM[c]*log(x) for x, c in zip(s, types))
    assert deficit(q, cols, dT) <= deficit(p, rows, dY)+1e-9
assert mul(unit(A), [1, 0, 0, 1]) == mul(unit(B), [1, 0, 0, 1])
print("300 reservoir conversions verified")
print("PASS")
