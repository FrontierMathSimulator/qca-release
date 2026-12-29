"""Checks for "Quantum phases are determined at the correlation scale". Standard library only."""
import cmath
import math
import random

rng = random.Random(7)


def norm(v):
    return math.sqrt(sum(abs(x)**2 for x in v))


def mul(a, b):
    c = list(zip(*b))
    return [[sum(x*y for x, y in zip(r, k) if x) for k in c] for r in a]


def dag(a):
    return [[x.conjugate() for x in c] for c in zip(*a)]


def eye(n):
    return [[complex(i == j) for j in range(n)] for i in range(n)]


def lin(a, b, s):
    return [[x+s*y for x, y in zip(p, q)] for p, q in zip(a, b)]


def exp(a):
    r = t = eye(len(a))
    for k in range(1, 40):
        t = [[x/k for x in row] for row in mul(t, a)]
        r = lin(r, t, 1)
        if max(abs(x) for row in t for x in row) < 1e-17:
            break
    return r


def hermitian(n, s):
    m = [[complex(rng.gauss(0, s), rng.gauss(0, s)) for _ in range(n)] for _ in range(n)]
    return lin(m, dag(m), 1)


def rows(psi, n, sites):
    """matrix of a vector: rows are the patterns on sites, columns the rest"""
    rest = [i for i in range(n) if i not in sites]
    def table(s):
        out = [0]
        for i in s:
            out = [x+b for x in out for b in (0, 1 << (n-1-i))]
        return out
    return table(sites), table(rest)


def gate(psi, n, u, sites):
    a, b = rows(psi, n, sites)
    out = psi[:]
    for y in b:
        v = [psi[x+y] for x in a]
        for x, r in zip(a, u):
            out[x+y] = sum(p*q for p, q in zip(r, v))
    return out


def chain(n, g, hs):
    psi = [0j]*2**n
    psi[0] = 1+0j
    for j, h in hs:
        psi = gate(psi, n, exp([[1j*g*x for x in r] for r in h]), [j, j+1])
    return psi


def independent(vectors, tol=1e-7):
    basis = []
    for v in vectors:
        for _ in range(2):
            for b in basis:
                c = sum(x.conjugate()*y for x, y in zip(b, v))
                v = [y-c*x for x, y in zip(b, v)]
        s = norm(v)
        if s > tol:
            basis.append([x/s for x in v])
    return basis


# 1. The correction step for a chain of 12 qubits. One qubit is a cell, and the reference is a product state.
def excited(psi, n):
    return [math.sqrt(sum(abs(psi[x])**2 for x in range(2**n) if x >> (n-1-j) & 1)) for j in range(n)]


def step(psi, n, r):
    gates = []
    for j in range(n):
        sites = [i for i in range(j-r, j+r+1) if 0 <= i < n]
        a, b = rows(psi, n, sites)
        head = [psi[y].conjugate() for y in b]
        v = []
        for x in a:
            on = [i for i in sites if x >> (n-1-i) & 1]
            v.append(sum(psi[x+y]*h for y, h in zip(b, head)) if on and on[0] == j else 0j)
        gates.append((a, b, v))
    for a, b, v in gates:
        t = norm(v)
        if t < 1e-15:
            continue
        e = [x/t for x in v]
        psi = psi[:]
        for y in b:
            c0 = psi[y]
            c1 = sum(p.conjugate()*psi[x+y] for p, x in zip(e, a) if p)
            d0, d1 = (math.cos(t)-1)*c0+math.sin(t)*c1, (math.cos(t)-1)*c1-math.sin(t)*c0
            for p, x in zip(e, a):
                if p:
                    psi[x+y] += p*d1
            psi[y] += d0
    return psi


N = 12
HS = [(j, hermitian(4, .12)) for layer in (0, 1) for j in range(layer, N-1, 2)]
print("1. correction of a state, error e per cell before and after")
for g in (.4, .2, .1):
    p = chain(N, g, HS)
    e, f = max(excited(p, N)), max(excited(step(p, N, 3), N))
    print(f"   e={e:.4f}  after={f:.2e}  ratio to e^2={f/e**2:.3f}")
    assert f < e*e

# 2. The support identity of Section 6 for the middle qubit of a window of 7 in a chain of 10.
print("2. support projection s on a window: |s P s - p s|")
for g in (.4, .2):
    p = chain(10, g, HS[:5]+HS[6:10])
    sites = list(range(2, 9))
    a, b = rows(p, 10, sites)
    basis = independent([[p[x+y] for x in a] for y in b], 1e-6)
    bit = 1 << (9-5)
    prob = sum(abs(p[x+y])**2 for x in a for y in b if not x & bit)
    gap = max(abs(sum(u[i].conjugate()*w[i] for i, x in enumerate(a) if not x & bit)-prob*(j == k))
              for j, u in enumerate(basis) for k, w in enumerate(basis))
    print(f"   p={prob:.5f}  dimension of support={len(basis)}  defect={gap:.1e}")
    assert gap < 1e-5

# 3. Lemma 3 for a corner generator of the planar toric code with 3 x 4 vertices (17 qubits) after one-site rotations.
E = sorted([(x+y, (x, y), (x+1, y)) for x in range(2) for y in range(4)]+[(x+y, (x, y), (x, y+1)) for x in range(3) for y in range(3)])
n = len(E)
lay = [e[0] for e in E]
where = {e[1:]: i for i, e in enumerate(E)}
stars = [[i for i, e in enumerate(E) if (x, y) in e[1:]] for x in range(3) for y in range(4)]
plaq = [[where[(x, y), (x+1, y)], where[(x, y), (x, y+1)], where[(x+1, y), (x+1, y+1)], where[(x, y+1), (x+1, y+1)]] for x in range(2) for y in range(3)]
mask = lambda s: sum(1 << (n-1-i) for i in s)
GENS = [("X", mask(s), s) for s in stars]+[("Z", mask(s), s) for s in plaq]


def project(psi, g):
    if g[0] == "X":
        return [(v+psi[x ^ g[1]])/2 for x, v in enumerate(psi)]
    return [0j if bin(x & g[1]).count("1") & 1 else v for x, v in enumerate(psi)]


ground = [0j]*2**n
ground[0] = 1+0j
for q in GENS:
    if q[0] == "X":
        ground = project(ground, q)
s = norm(ground)
ground = [x/s for x in ground]
assert max(norm([a-b for a, b in zip(ground, project(ground, q))]) for q in GENS) < 1e-12
AX = [hermitian(2, .5) for _ in range(n)]


def residual(psi, q):
    """distance of Q psi from operators on the inner layers applied to s_B psi, relative to e^2 and to e"""
    errs = [norm([a-b for a, b in zip(psi, project(psi, g))]) for g in GENS]
    ref = psi
    for g in GENS:
        ref = project(ref, g)
    cut = sum(1 for k in lay if k <= max(lay[i] for i in q[2])+1)
    w = 2**(n-cut)
    basis = independent([ref[k*w:(k+1)*w] for k in range(2**cut)], 1e-6)
    y = [a-b for a, b in zip(psi, project(psi, q))]
    total = 0
    for k in range(2**cut):
        r = y[k*w:(k+1)*w]
        if any(r):
            total += max(0, norm(r)**2-sum(abs(sum(x.conjugate()*z for x, z in zip(b, r)))**2 for b in basis))
    e = max(errs)
    return e, math.sqrt(total)


print("3. toric code patch, 17 qubits, corner star")
for g in (.1, .05):
    p = ground
    for i in range(n):
        p = gate(p, n, exp([[1j*g*x for x in r] for r in AX[i]]), [i])
    e, r = residual(p, GENS[0])
    print(f"   e={e:.4f}  residual={r:.2e}  ratio to e^2={r/e**2:.3f}")
    assert r < 3*e*e
path = mask([where[(x, 0), (x+1, 0)] for x in range(2)]+[where[(2, y), (2, y+1)] for y in range(3)])
p = [v*(math.cos(.1)+math.sin(.1)*(-1)**bin(x & path).count("1")) for x, v in enumerate(ground)]
s = norm(p)
e, r = residual([x/s for x in p], GENS[0])
print(f"   control, coherent pair of distant charges: e={e:.4f}  residual/e={r/e:.3f}")
assert r > .9*e

# 4. The correction step for an automaton of a chain of 5 qubits.
M = 5
PAULI = [eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]


def kron(a, b):
    return [[x*y for x in p for y in q] for p in a for q in b]


def on(a, j, k):
    return kron(kron(eye(2**j), a), eye(2**(M-j-k)))


V = [[on(p, j, 1) for p in PAULI] for j in range(M)]


def trace_out(x, j):
    t = [mul(mul(v, x), dag(v)) for v in V[j]]
    return [[sum(c)/4 for c in zip(*r)] for r in zip(*t)]


def opnorm(a):
    h, v = mul(dag(a), a), [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in a]
    s = 0
    for _ in range(60):
        v = [sum(x*y for x, y in zip(r, v)) for r in h]
        s = norm(v)
        if s < 1e-30:
            return 0
        v = [x/s for x in v]
    return math.sqrt(s)


def moved(u):
    return [[lin(mul(mul(dag(u), v), u), v, -1) for v in V[j]] for j in range(M)]


def correct(u, d):
    c = eye(2**M)
    for j in range(M):
        k = [[0j]*2**M for _ in range(2**M)]
        for v, x in zip(V[j], d[j]):
            k = lin(k, mul(x, dag(v)), .25)
        for i in range(j):
            k = trace_out(k, i)
        c = mul(c, exp([[-x/2 for x in r] for r in lin(k, dag(k), -1)]))
    return mul(u, dag(c))


HA = [(j, on(hermitian(4, .12), j, 2)) for layer in (0, 1) for j in range(layer, M-1, 2)]
print("4. correction of an automaton, two rounds")
for g in (.2, .1):
    u = eye(2**M)
    for _, h in HA:
        u = mul(exp([[1j*g*x for x in r] for r in h]), u)
    es = []
    for _ in range(3):
        d = moved(u)
        es.append(max(opnorm(x) for r in d for x in r[1:]))
        if len(es) < 3:
            u = correct(u, d)
    print(f"   e={es[0]:.4f}, {es[1]:.2e}, {es[2]:.2e}  ratios {es[1]/es[0]**2:.3f}, {es[2]/es[1]**2:.3f}")
    assert es[1] < es[0]**2 and es[2] < es[1]**2
print("PASS")
