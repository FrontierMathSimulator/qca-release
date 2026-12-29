"""Controls for circuits that conceal the nontrivial part of a quantum cellular automaton."""
from itertools import product
from math import sqrt
import random
assert __debug__
rng = random.Random(11)

# Two blocks of five qubits: words 0,1 (one bit each), data qubits 2,3, skeleton qubit 4.
SITES, SIZE = 10, 1 << 10


def bit(x, i): return x >> i & 1
def address(x, block): return int(bit(x, 5*block) > bit(x, 5*block+1))
def swapped(x, i, j): return x ^ ((1 << i | 1 << j) if bit(x, i) != bit(x, j) else 0)


V = [swapped(swapped(x, 4, 2+address(x, 0)), 9, 7+address(x, 1)) for x in range(SIZE)]
EXCHANGE = [swapped(x, 4, 9) for x in range(SIZE)]            # alpha' exchanges the skeleton qubits
G = [V[EXCHANGE[V[x]]] for x in range(SIZE)]                  # gamma = V alpha' V^-1, an involution
assert all(G[G[x]] == x for x in range(SIZE)) and any(G[x] != EXCHANGE[x] for x in range(SIZE))


def permute(p, f): return [f[y] for y in p]                    # all permutations used here are involutions
def norm2(f): return sum(abs(z)**2 for z in f)
def inner(f, g): return sum(x.conjugate()*y for x, y in zip(f, g))
def add(f, g, s=1): return [x+s*y for x, y in zip(f, g)]


def unit(n):
    v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
    s = sqrt(norm2(v))
    return [z/s for z in v]


def apply(m, i, f):
    """The one-site operator m = ((a, b), (c, d)) on site i."""
    out = f[:]
    for x in range(SIZE):
        if not bit(x, i):
            y = x | 1 << i
            out[x], out[y] = m[0][0]*f[x]+m[0][1]*f[y], m[1][0]*f[x]+m[1][1]*f[y]
    return out


def product_state():
    f = [1+0j]
    for _ in range(SITES):
        v = unit(2)
        f = [z*x for x in v for z in f]                         # later sites are higher bits
    return f


def unitary():
    a, b = unit(2)
    return ((a, -b.conjugate()), (b, a.conjugate()))


def adjoint(m): return tuple(tuple(m[j][i].conjugate() for j in range(2)) for i in range(2))
def projector(v): return tuple(tuple(x*y.conjugate() for y in v) for x in v)
def hit(f, a): return sum(abs(z)**2 for x, z in enumerate(f) if address(x, 0) == a)


# Lemma 5 for a data site: |(gamma^-1(A)-A) f|^2 <= 4 Prob(address = a).
largest = 0
for _ in range(60):
    f, A, a = product_state(), unitary(), rng.randrange(2)
    moved = permute(G, apply(A, 2+a, permute(G, f)))
    left, right = norm2(add(moved, apply(A, 2+a, f), -1)), 4*hit(f, a)
    assert left <= right+1e-12
    largest = max(largest, left/right)
print(f"Lemma 5, data site: holds on 60 product states, largest ratio {largest:.3f}")


# Lemma 6: 4 Y + 6 Pi - gamma^-1(Y) >= 0 for projections Y on one word, by power iteration.
def first(x, b): return bit(x, b) <= bit(x, 1-b)


def form(y, b, f):
    rows = zip(apply(y, b, f), f, permute(G, apply(y, b, permute(G, f))))
    return [4*p+(6*z if first(x, b) else 0)-q for x, (p, z, q) in enumerate(rows)]


lowest = 9
for trial in range(6):
    b, y, f = trial % 2, projector(unit(2)), unit(SIZE)
    assert inner(f, form(y, b, f)).real >= 0
    for _ in range(120):
        f = [10*z-w for z, w in zip(f, form(y, b, f))]
        s = sqrt(norm2(f))
        f = [z/s for z in f]
    lowest = min(lowest, inner(f, form(y, b, f)).real)
assert lowest > -1e-9
print(f"Lemma 6: smallest value of the quadratic form found {lowest:.2e}")

# Lemma 7 on random projections of rank one.
ratio = 9
for _ in range(3000):
    m, f = rng.randrange(1, 7), unit(6)
    g, sizes = f, []
    for _ in range(m):
        e, w = unit(6), rng.uniform(.5, 1)
        overlap = inner(f, e)
        e = [x-w*overlap*z for x, z in zip(e, f)]
        s = sqrt(norm2(e))
        e = [z/s for z in e]
        sizes.append(abs(inner(e, f)))
        overlap = inner(e, g)
        g = [x-overlap*z for x, z in zip(g, e)]
    ratio = min(ratio, (1+sqrt(m))*sqrt(max(0, 1-norm2(g)))/max(sizes))
assert ratio >= 1
print(f"Lemma 7: smallest ratio of the two sides {ratio:.3f}")


# Telescoped bound for c = gamma^-1 alpha, alpha = (on-site unitary)(exchange).
def everywhere(m, f):
    for i in range(SITES):
        f = apply(m, i, f)
    return f


def forward(u, concealed, f):
    f = everywhere(u, permute(EXCHANGE, f))
    return permute(G, f) if concealed else f


def backward(u, concealed, f):
    return permute(EXCHANGE, everywhere(adjoint(u), permute(G, f) if concealed else f))


largest = [0]*5
for _ in range(6):
    f, u, A, a = product_state(), unitary(), unitary(), rng.randrange(2)
    past, bound = [f, f], 0
    for t in range(1, 5):
        bound += 2*sqrt(hit(past[1], a))                       # omega_k(P_a) for k = t-1
        values = []
        for concealed in (0, 1):
            past[concealed] = backward(u, concealed, past[concealed])
            g = apply(A, 2+a, past[concealed])
            for _ in range(t):
                g = forward(u, concealed, g)
            values.append(g)
        error = sqrt(norm2(add(values[0], values[1], -1)))
        assert error <= bound+1e-10
        largest[t] = max(largest[t], error/bound)
assert largest[1] > .01
print("telescoped bound: largest ratio for t = 1..4:", " ".join(f"{x:.3f}" for x in largest[1:]))

# Theorem 4: T = 2^w uniform words; probability that the address is the first one.
for w in (2, 5, 10, 15, 20):
    T = 2**w
    p = sum((1-u/T)**(T-1) for u in range(T))/T
    assert p <= 2/T
    print(f"w={w}: block of {T*(w+1)} qubits, address probability times T {p*T:.4f}")


# Guessing two parity digits (two pairs each) of a stationary two-state chain with flip probability 0.05.
def guess(gap):
    stay, law = (1+.9**gap)/2, {}
    for z in product((0, 1), repeat=8):
        p = .5
        for x, y in zip(z, z[1:]):
            p *= stay if x == y else 1-stay
        key = (z[0] ^ z[1] ^ z[2] ^ z[3], z[4] ^ z[5] ^ z[6] ^ z[7])
        law[key] = law.get(key, 0)+p
    return max(law.values())


values = [guess(g) for g in (1, 5, 20, 80)]
assert values[0] > .5 and values[-1] < .2501
print("guessing probability at spacing 1, 5, 20, 80 (ideal 0.25):", " ".join(f"{x:.4f}" for x in values))
print("PASS")
