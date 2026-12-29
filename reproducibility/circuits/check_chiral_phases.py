"""Finite checks for gauge-invariant operators, one cleaning step and parity loops. Python standard library only."""
import cmath
import math
import random

STEP = {"z": (0, 0), "x": (1, 0), "y": (0, 1)}
PAULI = {"x": 1, "z": 2, "y": 3}


def ends(link):
    (x, y), t = link
    return (x, y, 0), (x + STEP[t][0], y + STEP[t][1], 1)


def plaquette(x, y):
    return [((x, y), "z"), ((x - 1, y), "x"), ((x - 1, y), "y"),
            ((x - 1, y + 1), "z"), ((x - 1, y + 1), "x"), ((x, y), "y")]


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            b = row.bit_length()
            if b not in pivots:
                pivots[b] = row
                break
            row ^= pivots[b]
    return len(pivots)


class Region:
    """Bit vectors for operators modulo phases: two bits per spin, then n bits per cell for the added modes."""

    def __init__(self, cells, n, hole=()):
        self.cells, self.n, self.hole = set(cells), n, set(hole)
        spins = [(x, y, s) for x, y in cells for s in (0, 1)]
        self.at = {s: 2 * i for i, s in enumerate(spins)}
        self.mode = {c: 2 * len(spins) + n * i for i, c in enumerate(cells)}
        self.size = 2 * len(spins) + n * len(cells)
        box = range(min(min(c) for c in cells) - 3, max(max(c) for c in cells) + 4)
        self.links = [((x, y), t) for x in box for y in box for t in "xyz"]
        self.loops = [plaquette(x, y) for x in box for y in box]

    def parity(self, cell):
        return ((1 << self.n) - 1) << self.mode[cell] if cell in self.mode else 0

    def product(self, links):
        v = 0
        for link in links:
            for s in ends(link):
                if s in self.at:
                    v ^= PAULI[link[1]] << self.at[s]
            if link[1] == "z":
                v ^= self.parity(link[0])
        return v

    def commutation(self, v):
        """Linear form w -> 0 or 1 that tells whether w anticommutes with the operator v, for v even in the modes."""
        form = 0
        for a in self.at.values():
            p = v >> a & 3
            form |= ((p & 1) << 1 | p >> 1) << a
        for cell, m in self.mode.items():
            if v >> m & 1:
                form |= self.parity(cell)
        return form

    def dimensions(self):
        commuting = self.size - rank([self.commutation(self.product(p)) for p in self.loops])
        inside = [self.product([l]) for l in self.links if all(s in self.at for s in ends(l))]
        for (x, y), m in self.mode.items():
            for a in range(self.n):
                inside.append(PAULI["z"] << self.at[(x, y, 0)] | 1 << m + a)
        generated = rank(inside)
        if not self.hole:
            return commuting, generated, None
        sites = {(x, y, s) for x, y in self.hole for s in (0, 1)}
        around = [l for l in self.links if any(s in sites for s in ends(l))]
        return commuting, generated, rank(inside + [self.product(around)])


def check_algebra():
    count = 0
    for n in (0, 2, 4):
        for size in (2, 3, 5):
            r = Region([(x, y) for x in range(size) for y in range(size)], n)
            commuting, generated, _ = r.dimensions()
            assert commuting == generated
            count += 1
        for size, hole in ((6, 2), (9, 3)):
            o = (size - hole) // 2
            inner = [(x, y) for x in range(o, o + hole) for y in range(o, o + hole)]
            r = Region([(x, y) for x in range(size) for y in range(size) if (x, y) not in inner], n, inner)
            commuting, generated, with_loop = r.dimensions()
            assert commuting == with_loop == generated + 1
            count += 1
        # generators around one cell have the commutation relations of their images
        r = Region([(x, y) for x in range(-3, 4) for y in range(-3, 4)], n)
        gens = [(r.product([l]), set(ends(l))) for l in r.links if all(s in r.at for s in ends(l))]
        gens += [(2 << r.at[(x, y, 0)] | 1 << r.mode[x, y] + a, {(x, y, 0), (x, y, a, "mode")})
                 for x, y in r.cells for a in range(n)]
        for v, sv in gens:
            for w, sw in gens:
                anti = 0
                for a in r.at.values():
                    p, q = v >> a & 3, w >> a & 3
                    anti ^= (p & 1) & q >> 1 ^ (p >> 1) & (q & 1)
                for m in r.mode.values():
                    p, q = v >> m & (1 << n) - 1, w >> m & (1 << n) - 1
                    anti ^= (bin(p).count("1") * bin(q).count("1") - bin(p & q).count("1")) & 1
                assert v == w or anti == len(sv & sw) % 2
    print(f"gauge-invariant operators: generators span the commutant of the plaquettes on {count} regions")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def check_cleaning(sites=10, seeds=3):
    """Constraints Z Z = 1 on a chain have two solutions, so the local order condition fails. One step squares the error."""
    dim = 1 << sites
    ratios = []
    for eps in (0.12, 0.06, 0.03):
        for seed in range(seeds):
            rng = random.Random(seed)
            psi = [0.0] * dim
            psi[0] = 1.0

            def rotate(v, i, j, gen, t):
                out, term = v[:], v[:]
                for k in range(1, 12):
                    new = [0.0] * dim
                    for idx, val in enumerate(term):
                        if val:
                            col = (idx >> i & 1) | (idx >> j & 1) << 1
                            base = idx & ~(1 << i) & ~(1 << j)
                            for row in range(4):
                                g = gen[row][col]
                                if g:
                                    new[base | (row & 1) << i | (row >> 1) << j] += g * val * t / k
                    term = new
                    out = [a + b for a, b in zip(out, term)]
                return out

            for layer in (0, 1):
                for i in range(layer, sites - 1, 2):
                    a = [[rng.gauss(0, 1) for _ in range(4)] for _ in range(4)]
                    gen = [[(a[r][c] - a[c][r]) / 4 for c in range(4)] for r in range(4)]
                    psi = rotate(psi, i, i + 1, gen, eps)
            broken = lambda idx, q: (idx >> q ^ idx >> q + 1) & 1
            error = lambda v: max(math.sqrt(sum(x * x for k, x in enumerate(v) if broken(k, q))) for q in range(sites - 1))
            e0 = error(psi)
            gates = []
            for q in range(sites - 1):
                window = [i for i in range(q - 3, q + 5) if 0 <= i < sites]
                rest = [i for i in range(sites) if i not in window]
                mask = sum(1 << i for i in window)
                fibres = [sum((r >> k & 1) << i for k, i in enumerate(rest)) for r in range(1 << len(rest))]
                inner = [k for k in range(dim) if k & ~mask == 0]
                cols = [[psi[k | f] for k in inner] for f in fibres]
                # orthonormalize the reduced vectors of the state; the same combinations of Q psi define the contraction
                basis, image = [], []
                for c in cols:
                    b = [x if broken(k, q) else 0.0 for k, x in zip(inner, c)]
                    c = c[:]
                    for _ in range(2):
                        for u, w in zip(basis, image):
                            s = dot(u, c)
                            c = [x - s * y for x, y in zip(c, u)]
                            b = [x - s * y for x, y in zip(b, w)]
                    size = math.sqrt(dot(c, c))
                    if size > 1e-7:
                        basis.append([x / size for x in c])
                        image.append([x / size for x in b])
                near = [p for p in range(max(0, q - 3), q) if p >= window[0]]
                image = [[x if not any(broken(k, p) for p in near) else 0.0 for k, x in zip(inner, w)] for w in image]
                gates.append((inner, fibres, basis, image))
            out = psi
            for inner, fibres, basis, image in gates:
                new = [0.0] * dim
                for f in fibres:
                    v = [out[k | f] for k in inner]
                    total, term = v[:], v[:]
                    for k in range(1, 10):  # exp(-(T - T*)) with T = sum |image><basis|
                        step = [0.0] * len(inner)
                        for u, w in zip(basis, image):
                            s, t = dot(u, term), dot(w, term)
                            step = [z - s * y + t * x for z, x, y in zip(step, u, w)]
                        term = [z / k for z in step]
                        total = [a + b for a, b in zip(total, term)]
                    for k, x in zip(inner, total):
                        new[k | f] = x
                out = new
            ratios.append(error(out) / e0 ** 2)
    assert max(ratios) < 3
    print(f"cleaning step: new error between {min(ratios):.2f} and {max(ratios):.2f} times the square of the old one")


def covariance(jx, jy, jz, kappa, n=36):
    table = {}
    ks = [2 * math.pi * i / n for i in range(n)]
    h = []
    for kx in ks:
        for ky in ks:
            f = 2 * (jz + jx * cmath.exp(1j * kx) + jy * cmath.exp(1j * ky))
            d = 4 * kappa * (math.sin(kx) - math.sin(ky) + math.sin(ky - kx))
            e = math.sqrt(d * d + abs(f) ** 2)
            h.append((kx, ky, d / e, 1j * f / e))

    def entry(x, y):
        if (x, y) not in table:
            same = cross = back = 0
            for kx, ky, d, f in h:
                p = cmath.exp(1j * (kx * x + ky * y))
                same += d * p
                cross += f * p
                back += f.conjugate() * p
            table[x, y] = (same / n ** 2, cross / n ** 2, back / n ** 2)
        return table[x, y]

    return entry


def log_parity(table, sites):
    m = []
    for x, y, s in sites:
        row = []
        for u, v, t in sites:
            same, cross, back = table(x - u, y - v)
            row.append((same if s == 0 else -same) if s == t else (cross if s == 0 else back))
        m.append(row)
    total, n = 0.0, len(m)
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[p] = m[p], m[i]
        total += math.log(abs(m[i][i]))
        for r in range(i + 1, n):
            c = m[r][i] / m[i][i]
            if c:
                top = m[i]
                m[r] = [a - c * b for a, b in zip(m[r], top)]
    return total / 2


def check_loops():
    def disk(r):
        return [(x, y, s) for x in range(-2 * r, 2 * r + 1) for y in range(-2 * r, 2 * r + 1)
                if math.hypot(x + y / 2, y * math.sqrt(3) / 2) <= r + 0.01 for s in (0, 1)]

    for name, args in (("chiral", (1, 1, 1, 0.2)), ("trivial", (0.4, 0.4, 1, 0.0))):
        table = covariance(*args)
        inner = disk(2)
        a, out = log_parity(table, inner), []
        for d in (1, 2, 3, 4):
            outer = disk(2 + d)
            ring = [s for s in outer if s not in set(inner)]
            out.append(abs(math.expm1(log_parity(table, ring) - a - log_parity(table, outer))))
        assert out[-1] < out[0] / 20
        print(f"parity loops, {name} fermions: relative deviation " + " ".join(f"{v:.1e}" for v in out))


if __name__ == "__main__":
    check_algebra()
    check_cleaning()
    check_loops()
    print("PASS")
