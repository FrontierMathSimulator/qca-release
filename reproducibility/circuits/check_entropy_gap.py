"""Checks for "Local entropy conditions imply a gapped parent Hamiltonian". Standard library only."""
import itertools
import math
import random

rng = random.Random(11)


def spectrum(a):
    """eigenvalues of a real symmetric matrix (Jacobi rotations)"""
    a = [r[:] for r in a]
    n = len(a)
    for _ in range(60):
        if sum(a[i][j]**2 for i in range(n) for j in range(i)) < 1e-26:
            break
        for p in range(n):
            for q in range(p+1, n):
                if abs(a[p][q]) < 1e-18:
                    continue
                t = (a[q][q]-a[p][p])/(2*a[p][q])
                t = (1 if t >= 0 else -1)/(abs(t)+math.sqrt(t*t+1))
                c = 1/math.sqrt(t*t+1)
                s = t*c
                for r in a:
                    r[p], r[q] = c*r[p]-s*r[q], s*r[p]+c*r[q]
                x, y = a[p], a[q]
                a[p] = [c*u-s*v for u, v in zip(x, y)]
                a[q] = [s*u+c*v for u, v in zip(x, y)]
    return [a[i][i] for i in range(n)]


def shannon(p):
    return -sum(x*math.log(x) for x in p if x > 1e-15)


# ---------- entropy inequalities, qubits of real vectors
def reduced(vectors, n, keep):
    """reduced matrix on keep of the mean of the pure states of the vectors"""
    def table(s):
        out = [0]
        for i in s:
            out = [x+b for x in out for b in (0, 1 << (n-1-i))]
        return out
    a, b = table(keep), table([i for i in range(n) if i not in keep])
    m = [[0.0]*len(a) for _ in a]
    for v in vectors:
        rows = [[v[x+y] for y in b] for x in a]
        for i, r in enumerate(rows):
            for j in range(i+1):
                m[i][j] += sum(x*y for x, y in zip(r, rows[j]))/len(vectors)
    for i in range(len(a)):
        for j in range(i):
            m[j][i] = m[i][j]
    return m


def entropy(vectors, n, keep):
    return shannon(spectrum(reduced(vectors, n, keep)))


def unit(v):
    s = math.sqrt(sum(x*x for x in v))
    return [x/s for x in v]


def brickwork(n, layers):
    """product state after layers of random real two-qubit gates"""
    v = [1.0]+[0.0]*(2**n-1)
    for k in range(layers):
        for i in range(k % 2, n-1, 2):
            g = []
            while len(g) < 4:
                r = [rng.gauss(0, 1) for _ in range(4)]
                for h in g:
                    c = sum(x*y for x, y in zip(r, h))
                    r = [x-c*y for x, y in zip(r, h)]
                g.append(unit(r))
            lo = n-2-i
            w = v[:]
            for x in range(2**n):
                if (x >> lo) & 3 == 0:
                    old = [v[x+(j << lo)] for j in range(4)]
                    for j in range(4):
                        w[x+(j << lo)] = sum(a*b for a, b in zip(g[j], old))
            v = w
    return v


def summation():
    n, region, worst = 7, [2, 3, 4], 9.0
    for layers in (1, 2, 4, 8):
        for _ in range(5):
            u, v = brickwork(n, layers), brickwork(n, layers)
            info = entropy([u, v], n, region)-(entropy([u], n, region)+entropy([v], n, region))/2
            total = sum(entropy([u, v], n, [j-1, j])-entropy([u, v], n, [j-1])
                        + entropy([u, v], n, [j, j+1])-entropy([u, v], n, [j+1]) for j in region)
            worst = min(worst, total-info)
    assert worst > -1e-9
    print(f"1. summation in Lemma 3: smallest margin {worst:.4f} over 20 pairs")


def reflection():
    """vacuum: C-d1 and d2-E entangled pairs, two spectators in a fixed state; F = S(D|C)+S(D|E)"""
    n = 6
    pair = lambda t: [math.cos(t), 0, 0, math.sin(t)]
    kron = lambda a, b: [x*y for x in a for y in b]
    core = kron(pair(.5), pair(.3))
    f = lambda vs: (entropy(vs, n, [0, 1, 2])-entropy(vs, n, [0])
                    + entropy(vs, n, [1, 2, 3])-entropy(vs, n, [3]))
    vacuum = kron(core, [1, 0, 0, 0])
    assert abs(f([vacuum])) < 1e-9
    for eta in (1e-1, 1e-2, 1e-3):
        ratio = 0
        for _ in range(12):
            r = [rng.gauss(0, 1) for _ in range(64)]
            for z in range(4):
                c = sum(core[i]*r[4*i+z] for i in range(16))
                for i in range(16):
                    r[4*i+z] -= c*core[i]
            r = unit(r)
            v = [math.sqrt(1-eta)*x+math.sqrt(eta)*y for x, y in zip(vacuum, r)]
            mirror = [math.sqrt(1-eta)*x-math.sqrt(eta)*y for x, y in zip(vacuum, r)]
            a, b = f([v]), f([v, mirror])
            assert -1e-9 < a <= 2*b+1e-9
            ratio = max(ratio, a/(eta*math.log(1/eta)))
        print(f"2. reflection in Lemma 2: eta={eta:.0e}, largest F/(eta ln 1/eta) = {ratio:.2f}")


# ---------- deformed toric code
def patch():
    """3x3 free spins in a + frame; entropy of a region from the quantum state and from Ising spins"""
    free = [(i, j) for i in range(1, 4) for j in range(1, 4)]
    edges = [(v, w) for i in range(5) for j in range(5) for v, w in
             (((i, j), (i+1, j)), ((i, j), (i, j+1))) if v in free or w in free]
    regions = [[((1, 1), (2, 1)), ((2, 1), (3, 1)), ((1, 1), (1, 2)), ((2, 1), (2, 2))],
               [((2, 1), (2, 2)), ((2, 2), (2, 3)), ((1, 2), (2, 2)), ((2, 2), (3, 2))]]
    worst = 0
    for beta in (.2, .4407, .8):
        for region in regions:
            inside = [e in region for e in edges]
            edge = [v for v in free if len({inside[k] for k, e in enumerate(edges) if v in e}) == 2]
            amp, law, total = {}, {}, 0
            for c in itertools.product((1, -1), repeat=9):
                s = dict(zip(free, c))
                d = [s.get(v, 1) != s.get(w, 1) for v, w in edges]
                p = math.exp(-2*beta*sum(d))
                total += p
                row = tuple(x for x, i in zip(d, inside) if i)
                col = tuple(x for x, i in zip(d, inside) if not i)
                amp.setdefault(col, {})[row] = math.sqrt(p)
                t = tuple(s[v] for v in edge)
                t = max(t, tuple(-x for x in t))
                law[t] = law.get(t, 0)+p
            rows = sorted({r for a in amp.values() for r in a})
            m = [[sum(a.get(x, 0)*a.get(y, 0) for a in amp.values())/total for y in rows] for x in rows]
            worst = max(worst, abs(shannon(spectrum(m))-shannon([p/total for p in law.values()])))
    assert worst < 1e-9
    print(f"3. Lemma 8 on a patch of {len(edges)} qubits: largest difference {worst:.1e}")


def ring_circuit(plus):
    """the eight vertices around the centre of the 3x3 square all have spin +"""
    need = [(0, 1), (1, 0), (1, 2), (2, 1), (0, 0), (0, 2), (2, 0), (2, 2)]
    return all(v in plus for v in need)


def screening():
    """X = centre of a 3x3 square, Y = the 16 vertices around the square, m = random vertices of the square"""
    inner = [(i, j) for i in range(3) for j in range(3)]
    outer = [(i, j) for i in range(-1, 4) for j in range(-1, 4) if (i, j) not in inner]
    bonds = [(v, w) for v in inner for w in ((v[0]+1, v[1]), (v[0], v[1]+1))]
    bonds += [(w, v) for v in inner for w in ((v[0]-1, v[1]), (v[0], v[1]-1)) if w in outer]
    def law(beta, pins, out):
        up = miss = total = 0
        for c in itertools.product((1, -1), repeat=9):
            s = dict(zip(inner, c))
            if any(s[v] != x for v, x in pins.items()):
                continue
            s.update(out)
            p = math.exp(beta*sum(s[v]*s[w] for v, w in bonds))
            total += p
            up += p*(s[1, 1] == 1)
            miss += p*(not ring_circuit({v for v in inner if s[v] == 1}))
        return up/total, miss/total
    margin = 9
    for beta in (.3, .6, 1.0):
        for _ in range(60):
            pins = {v: rng.choice((1, -1)) for v in inner if v != (1, 1) and rng.random() < .3}
            low, miss = law(beta, pins, {v: rng.choice((1, 1, 1, -1)) for v in outer})
            top, _ = law(beta, pins, {v: 1 for v in outer})
            assert low <= top+1e-12
            margin = min(margin, miss-(top-low))
    assert margin > -1e-12
    print(f"4. screening in Lemma 9: smallest margin {margin:.4f} over 180 cases")


ARCS = {"left": [(0, 1)], "left, upper left": [(0, 1), (0, 2)], "lower left, left, lower": [(0, 0), (0, 1), (1, 0)],
        "all four": [(0, 0), (0, 1), (0, 2), (1, 0)], "lower": [(1, 0)]}


def arcs():
    """F_D at w=1: cells are the vertices of a 3x3 block; spins on a 4x4 block inside a 6x6 box with + boundary"""
    block = [(i, j) for i in range(4) for j in range(4)]
    ring = ([(i, -1) for i in range(-1, 5)]+[(4, j) for j in range(0, 5)]
            + [(i, 4) for i in range(3, -2, -1)]+[(-1, j) for j in range(3, -1, -1)])
    sites = [(i, j) for i in range(3) for j in range(3)]
    def boundary(cells):
        out = []
        for i, j in block:
            f = [o in cells for o in ((i, j), (i-1, j), (i, j-1))]
            if any(f) and not all(f):
                out.append(4*i+j)
        return out
    out = {}
    for beta in (.6, .8, 1.0):
        e = [math.exp(-beta), math.exp(beta)]
        near = [[4*i+j for i, j in ((a+1, b), (a-1, b), (a, b+1), (a, b-1)) if 0 <= i < 4 and 0 <= j < 4]
                for a, b in ring]
        field = [2 if a in (-1, 4) and b in (-1, 4) else 1 for a, b in ring]
        inner = [(4*i+j, 4*i+j+k) for i in range(4) for j in range(4) for k, ok in ((4, i < 3), (1, j < 3)) if ok]
        weights = {}
        for x in range(2**12):       # outer spins of the block determine the sum over the surrounding ring
            s = {}
            for k, v in enumerate([v for v in range(16) if v not in (5, 6, 9, 10)]):
                s[v] = 1 if x >> k & 1 else -1
            h = [math.exp(beta*(f+sum(s[v] for v in nb))) for f, nb in zip(field, near)]
            tr = 0
            for first in (0, 1):
                a = [0, 0]
                a[first] = h[0] if first else 1/h[0]
                for u in h[1:]:
                    a = [(a[0]*e[1]+a[1]*e[0])/u, (a[0]*e[0]+a[1]*e[1])*u]
                tr += a[0]*e[first == 0]+a[1]*e[first == 1]
            for c in itertools.product((1, -1), repeat=4):
                t = {**s, **dict(zip((5, 6, 9, 10), c))}
                weights[tuple(t[v] for v in range(16))] = tr*math.exp(beta*sum(t[a]*t[b] for a, b in inner))
        total = sum(weights.values())
        cache = {}
        def region(cells):
            key = frozenset(cells)
            if key not in cache:
                b, law = boundary(cells), {}
                for s, p in weights.items():
                    t = tuple(s[v]*s[b[0]] for v in b)
                    law[t] = law.get(t, 0)+p
                cache[key] = shannon([p/total for p in law.values()])
            return cache[key]
        for name, c in ARCS.items():
            rest = [v for v in sites if v not in c and v != (1, 1)]
            out[name, beta] = (region(c+[(1, 1)])+region(rest+[(1, 1)])-region(c)-region(rest))
            assert out[name, beta] > 0
    print("5. F_D of the deformed toric code, w=1")
    for name in ARCS:
        print(f"   {name:24s}"+"  ".join(f"beta={b}: {out[name, b]:.2e}" for b in (.6, .8, 1.0)))
        assert out[name, .6] > out[name, .8] > out[name, 1.0]


# ---------- stabilizer states: S(R) = rank of the truncated generators - number of qubits
def rank(rows):
    pivots, r = {}, 0
    for x in rows:
        while x:
            b = x.bit_length()
            if b not in pivots:
                pivots[b] = x
                r += 1
                break
            x ^= pivots[b]
    return r


add = lambda *v: tuple(map(sum, zip(*v)))
neg = lambda v: tuple(-a for a in v)


def css(name):
    """dimension, qubits per site, X generators and Z generators as lists of (shift, qubit)"""
    if name == "Haah":
        f, g = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
        return 3, 2, [[(p, 0) for p in f]+[(p, 1) for p in g]], [[(neg(p), 0) for p in g]+[(neg(p), 1) for p in f]]
    d = 2 if name == "toric 2D" else 3
    o = (0,)*d
    u = [tuple(int(i == j) for j in range(d)) for i in range(d)]
    pairs = list(itertools.combinations(range(d), 2))
    if name == "X-cube":
        x = [[(add(o, *[u[j] for j in js]), i) for i in range(3)
              for js in ((), ((i+1) % 3,), ((i+2) % 3,), ((i+1) % 3, (i+2) % 3))]]
        return 3, 3, x, [[(o, i), (neg(u[i]), i), (o, j), (neg(u[j]), j)] for i, j in pairs]
    return d, d, [[(o, i) for i in range(d)]+[(neg(u[i]), i) for i in range(d)]], \
        [[(o, i), (u[i], j), (u[j], i), (o, j)] for i, j in pairs]


def shapes(d):
    """preceding neighbours of the central cell inside a box, for all positions of the box"""
    ring = [c for c in itertools.product((-1, 0, 1), repeat=d) if any(c)]
    found = {frozenset(c for c in ring if c < (0,)*d and all(x != -1 or low for x, low in zip(c, lows))
                       and all(x != 1 or high for x, high in zip(c, highs)))
             for lows in itertools.product((0, 1), repeat=d) for highs in itertools.product((0, 1), repeat=d)}
    return ring, sorted(found, key=sorted)


def codes(name, w):
    d, k, gx, gz = css(name)
    for a in gx:
        for b in gz:
            for s in itertools.product(range(-3, 4), repeat=d):
                assert len({(add(s, y), j) for y, j in a} & set(b)) % 2 == 0
    cache = {}
    def ent(cells):
        key = frozenset(cells)
        if key not in cache:
            index = {}
            for c in sorted(key):
                for x in itertools.product(*[range(w*a, w*a+w) for a in c]):
                    for i in range(k):
                        index[x, i] = len(index)
            t = -len(index)
            for gens in (gx, gz):
                for_rank = []
                for n, s in {(n, add(x, neg(y))) for x, i in index for n, g in enumerate(gens) for y, j in g if i == j}:
                    r = 0
                    for y, j in gens[n]:
                        q = index.get((add(s, y), j))
                        if q is not None:
                            r ^= 1 << q
                    for_rank.append(r)
                t += rank(for_rank)
            cache[key] = t
        return cache[key]
    ring, all_shapes = shapes(d)
    centre = [(0,)*d]
    values = []
    for c in all_shapes:
        rest = [x for x in ring if x not in c]
        values.append(ent(list(c)+centre)+ent(rest+centre)-ent(c)-ent(rest))
    return values


def bent(w):
    """cluster chain along the interface of two cells and then through the central cell; full shape"""
    path = [(2*w-1+x % 2, x) for x in range(-3, w+w//2)]
    row = path[-1][0]-1 if path[-1][0] == 2*w-1 else 2*w-1
    path += [(r, path[-1][1]) for r in range(row, -4, -1)]
    cell = [(r//w, x//w) for r, x in path]
    n = len(path)
    def ent(cells):
        keep = [i for i in range(n) if cell[i] in cells]
        pos = {q: i for i, q in enumerate(keep)}
        rows = []
        for i in range(n):           # generator X_i Z_(i-1) Z_(i+1) restricted to the region
            r = 1 << 2*pos[i] if i in pos else 0
            for j in (i-1, i+1):
                if j in pos:
                    r ^= 2 << 2*pos[j]
            rows.append(r)
        return rank(rows)-len(keep)
    ring = [c for c in itertools.product(range(3), repeat=2) if c != (1, 1)]
    before = [c for c in ring if c < (1, 1)]
    rest = [c for c in ring if c > (1, 1)]
    return ent(before+[(1, 1)])+ent(rest+[(1, 1)])-ent(before)-ent(rest)


def stabilizers():
    print("6. F_D/ln 2 of stabilizer states, all shapes")
    for name, scales in (("toric 2D", (2, 3)), ("toric 3D", (2, 3)), ("X-cube", (2, 3)), ("Haah", (2, 3, 4, 5, 6))):
        for w in scales:
            v = codes(name, w)
            assert (max(v) == (name == "Haah" and w in (2, 4, 5))) and min(v) == 0
            print(f"   {name}, w={w}: {len(v)} shapes, {sum(x > 0 for x in v)} nonzero, largest {max(v)}")
    v = [bent(w) for w in (2, 4, 6, 8, 12)]
    assert v == [1]*5
    print("   bent cluster chain, w=2,4,6,8,12:", v)


if __name__ == "__main__":
    summation()
    reflection()
    patch()
    screening()
    arcs()
    stabilizers()
    print("PASS")
