"""Controls for circuits that approximate the translation of a fermion chain."""
from math import cos, pi, sin, sqrt, exp as real_exp
from cmath import exp
import random
assert __debug__
rng = random.Random(5)


def mat(rows, cols=None): return [[0j]*(cols or rows) for _ in range(rows)]
def eye(n): return [[complex(i == j) for j in range(n)] for i in range(n)]
def dag(a): return [[a[i][j].conjugate() for i in range(len(a))] for j in range(len(a[0]))]
def add(a, b, s=1): return [[x+s*y for x, y in zip(p, q)] for p, q in zip(a, b)]


def mul(a, b):
    out = mat(len(a), len(b[0]))
    sparse = [[(k, y) for k, y in enumerate(row) if y] for row in b]
    for row, target in zip(a, out):
        for x, entries in zip(row, sparse):
            if x:
                for k, y in entries:
                    target[k] += x*y
    return out


def norm(a, steps=150):
    """Operator norm by power iteration on a* a (a lower bound that converges upward)."""
    h, v = mul(dag(a), a), [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in a]
    value = 0
    for _ in range(steps):
        v = [sum(x*y for x, y in zip(row, v) if x) for row in h]
        value = sqrt(sum(abs(x)**2 for x in v))
        if value < 1e-28:
            return 0.0
        v = [x/value for x in v]
    return sqrt(value)


# One-particle circuits on a ring of blocks: c = T beta^-1 = P (s W^-1 s^-1) W.
def profile(n, smooth):
    w = [real_exp(-n*n/(4*(i+.5)*(n-i-.5))) if smooth else 1.0 for i in range(n)]
    s = sqrt(sum(x*x for x in w))
    return [x/s for x in w]


def householder(v):
    """Real symmetric unitary exchanging the unit vector v and the last basis vector."""
    n = len(v)
    w = [x-(i == n-1) for i, x in enumerate(v)]
    q = sum(x*x for x in w)
    return [[(i == j)-2*w[i]*w[j]/q for j in range(n)] for i in range(n)]


def one_particle(n, blocks, smooth=False):
    size = n*blocks
    shift = [[complex(i == (j+1) % size) for j in range(size)] for i in range(size)]
    psi = [[(-1)**(b*n+i)*x for i, x in enumerate(profile(n, smooth))] for b in range(blocks)]
    W, P, s = mat(size), mat(size), mat(size)
    for b in range(blocks):
        small = householder(psi[b])
        for i in range(n):
            for j in range(n):
                W[b*n+i][b*n+j] = complex(small[i][j])
            P[b*n+(i+1) % n][b*n+i] = 1+0j
            s[((b+1) % blocks)*n+i if i == n-1 else b*n+i][b*n+i] = 1+0j
    beta = eye(size)
    for b in range(blocks):
        for i in range(n):
            for j in range(n):
                beta[b*n+i][b*n+j] -= psi[b][i]*psi[b][j]
                beta[((b+1) % blocks)*n+i][b*n+j] += psi[(b+1) % blocks][i]*psi[b][j]
    middle = mul(mul(s, dag(W)), dag(s))
    return shift, beta, mul(P, mul(middle, W)), middle


def flow(u, cut, half):
    size, total = len(u), 0
    for i in range(size):
        for j in range(size):
            x, y = (i-cut) % size, (j-cut) % size
            total += abs(u[i][j])**2*((x < half)*(y >= size-half)-(y < half)*(x >= size-half))
    return total


def eigenvalues(a):
    """Jacobi method for a real symmetric matrix."""
    a = [[x.real for x in row] for row in a]
    n = len(a)
    for _ in range(40):
        if sum(a[i][j]**2 for i in range(n) for j in range(n) if i != j) < 1e-20:
            break
        for p in range(n):
            for q in range(p+1, n):
                if abs(a[p][q]) < 1e-15:
                    continue
                t = (a[q][q]-a[p][p])/(2*a[p][q])
                t = (1 if t >= 0 else -1)/(abs(t)+sqrt(t*t+1))
                co = 1/sqrt(t*t+1)
                si = t*co
                for k in range(n):
                    x, y = a[k][p], a[k][q]
                    a[k][p], a[k][q] = co*x-si*y, si*x+co*y
                for k in range(n):
                    x, y = a[p][k], a[q][k]
                    a[p][k], a[q][k] = co*x-si*y, si*x+co*y
    return [a[i][i] for i in range(n)]


def transfer(u, cut, inside):
    """Matrix of the quadratic form J_u for the charge on the sites from cut on."""
    size = len(u)
    return [[sum(u[k][i].conjugate()*u[k][j] for k in range(cut, size))-(i == j and i >= cut)
             for j in inside] for i in inside]


def distance(a, b, cut, inside):
    """A quadratic form with matrix K has distance |K|_1/2 to the constants."""
    return sum(map(abs, eigenvalues(add(transfer(a, cut, inside), transfer(b, cut, inside), -1))))/2


for n, smooth in ((2, 0), (3, 0), (4, 0), (8, 0), (12, 0), (4, 1), (8, 1), (12, 1)):
    blocks = 6
    T, beta, c, middle = one_particle(n, blocks, smooth)
    size = n*blocks
    assert max(abs(x) for row in add(c, mul(T, dag(beta)), -1) for x in row) < 1e-12
    for j in range(size):                                     # gates of the middle layer
        home = j//n-(j % n == n-1)
        for i in range(size):
            assert abs(middle[i][j]) < 1e-12 or (i//n-(i % n == n-1)-home) % blocks == 0
    w = profile(n, smooth)
    errors = [sqrt(sum(abs(c[i][j]-T[i][j])**2 for i in range(size))) for j in range(size)]
    assert max(abs(x-sqrt(2)*w[j % n]) for j, x in enumerate(errors)) < 1e-12
    flows = [flow(u, 3*n+n//2, 2*n) for u in (T, beta, c)]
    assert all(abs(x-y) < 1e-10 for x, y in zip(flows, (1, 1, 0)))
    middle_cut, edge_cut, one = (distance(u, T, cut, range(n, 5*n)) for u, cut in
                                 ((c, 3*n+n//2), (c, 3*n+1), (eye(size), 3*n)))
    assert min(middle_cut, edge_cut) >= .5-1e-9 and abs(one-.5) < 1e-9
    print(f"n={n} {'smooth' if smooth else 'flat'}: three layers verified, largest one-site error {max(errors):.4f}, "
          f"charge flows 1,1,0, transfer distance {middle_cut:.4f} (middle), {edge_cut:.4f} (edge), identity {one:.4f}")

# The charge on an interval of length 2R+2 with R = 2n is wrong by at least one.
for n in (2, 3):
    T, _, c, _ = one_particle(n, 12)
    form = lambda u: [[sum(u[k][i].conjugate()*u[k][j] for k in range(3*n, 7*n+2)) for j in range(12*n)] for i in range(12*n)]
    values = eigenvalues(add(form(c), form(T), -1))
    size_of_error = max(sum(x for x in values if x > 0), -sum(x for x in values if x < 0))
    assert size_of_error >= 1-1e-9
    print(f"n={n}: error of the charge on {4*n+2} sites {size_of_error:.4f}")

# Theorem 2: sup of |psi^(k)| for |k| <= pi/2, and motion of a wide packet at k = 0 in one step.
sups = {}
for n in (32, 64, 128, 256):
    for smooth in (0, 1):
        w = profile(n, smooth)
        sups[n, smooth] = max(abs(sum(x*exp(1j*(pi-pi*q/1200)*i) for i, x in enumerate(w))) for q in range(601))
    print(f"n={n}: largest amplitude for |k|<=pi/2, flat {sups[n, 0]:.2e}, smooth {sups[n, 1]:.2e}")
assert sups[256, 1] < 1e-6 < 1e-2 < sups[256, 0]
for n in (8, 16, 32):
    size = 24*n
    f = [real_exp(-((j-size/2)/(4*n))**2/2) for j in range(size)]
    s = sqrt(sum(x*x for x in f))
    f = [x/s for x in f]
    moves = []
    for sign, smooth in ((1, 0), (-1, 0), (-1, 1)):
        w = [sign**i*x for i, x in enumerate(profile(n, smooth))]
        overlap = [sum(w[i]*f[b*n+i] for i in range(n)) for b in range(24)]
        g = [f[b*n+i]+w[i]*(overlap[(b+1) % 24]-overlap[b]) for b in range(24) for i in range(n)]
        moves.append(1+sum(j*(y*y-x*x) for j, (x, y) in enumerate(zip(f, g))))
    assert moves[0] < -.8*n and all(abs(x-1) < .01 for x in moves[1:])
    print(f"n={n}: packet at k=0 moves by {moves[0]:.2f} without the sign, {moves[1]:.4f} (flat), {moves[2]:.4f} (smooth)")


# States whose particles all have |k| <= pi/2: norm of the compressed one-particle operator of J_c - J_T.
low = []
for n in (4, 8, 12):
    size = 8*n
    cut, inside = 4*n+n//2, range(n, 7*n)
    row = []
    for smooth in (0, 1):
        T, _, c, _ = one_particle(n, 8, smooth)
        K = mat(size)
        for i, values in zip(inside, add(transfer(c, cut, inside), transfer(T, cut, inside), -1)):
            K[i][n:7*n] = values
        band = [q for q in range(-size//4, size//4+1)]
        F = [[exp(2j*pi*q*j/size)/sqrt(size) for q in band] for j in range(size)]
        small = mul(dag(F), mul(K, F))
        row.append(sqrt(sum(abs(x)**2 for line in small for x in line)))
    low.append(row)
    print(f"n={n}: charge transfer error on low-momentum modes, flat {row[0]:.2e}, smooth {row[1]:.2e}")
assert low[2][1] < low[1][1] < low[0][1] and low[2][1] < .3*low[0][1]


def fermions(modes):
    ops = []
    for j in range(modes):
        a = mat(2**modes)
        for x in range(2**modes):
            if x >> j & 1:
                a[x ^ 1 << j][x] = complex((-1)**bin(x & (1 << j)-1).count("1"))
        ops.append(a)
    return ops


def combine(terms):
    out = mat(len(terms[0][1]))
    for coefficient, a in terms:
        for i, row in enumerate(a):
            for j, x in enumerate(row):
                if x:
                    out[i][j] += coefficient*x
    return out


def hop(a, b, theta):
    h = add(mul(dag(a), b), mul(dag(b), a))
    return combine([(1, eye(len(a))), (1j*sin(theta), h), (cos(theta)-1, mul(h, h))])


def interaction(a, b, theta):
    return combine([(1, eye(len(a))), (exp(1j*theta)-1, mul(mul(dag(a), a), mul(dag(b), b)))])


def three_site(a):
    """An interacting contraction on three sites, as a word in the annihilation operators."""
    v = mul(interaction(a[0], a[1], 1.3), mul(hop(a[1], a[2], .7), mul(interaction(a[1], a[2], 2.1), hop(a[0], a[1], .9))))
    return mul(dag(v), mul(a[1], v))


# Modes: three window sites, the rest of psi, psi'. beta^-1 moves e_j by n^{-1/2}(psi'-psi).
basis = fermions(5)
word = three_site(basis)
assert abs(norm(word)-1) < 1e-3
scaled = []
for n in (16, 64, 256, 1024, 4096):
    psi = [n**-.5, -n**-.5, n**-.5, sqrt(1-3/n), 0]
    move = [(k == 4)-psi[k] for k in range(5)]
    images = [combine([((k == j)+psi[j]*move[k], basis[k]) for k in range(5)]) for j in range(3)]
    error = norm(add(three_site(images), word, -1))
    scaled.append(error*sqrt(n))
    print(f"n={n}: interacting operator, error {error:.4f}, times sqrt(n) {scaled[-1]:.3f}")
assert abs(scaled[-1]/scaled[-2]-1) < .02

# Theorem 4 for random interacting charge-conserving unitaries on two sites on each side of the cut.
modes = fermions(4)
number = [mul(dag(a), a) for a in modes]
right = add(number[2], number[3])
smallest = 9
for _ in range(25):
    w = eye(16)
    for _ in range(8):
        i, j = rng.sample(range(4), 2)
        w = mul(mul(hop(modes[i], modes[j], rng.uniform(0, pi)), interaction(modes[i], modes[j], rng.uniform(0, 2*pi))), w)
    base = add(mul(dag(w), mul(right, w)), number[3], -1)      # J_c - J_T
    for kappa in (0, .25, .5, .75, 1):
        difference = combine([(1, base), (-kappa, eye(16))])
        two = sqrt(sum(abs(x)**2 for row in difference for x in row)/16)
        assert two >= .5-1e-12 and norm(difference) >= .5-1e-3
        smallest = min(smallest, norm(difference))
print(f"charge transfer: smallest norm over random interacting circuits and constants {smallest:.3f}")


# Theorem 6: degree-one map of the three-torus and a compensating map in a ball of radius rho.
def degree(q, size):
    h = 2*pi/size
    total = 0
    for i in range(size):
        for j in range(size):
            for k in range(size):
                m = [q[i][j][k]]
                for (a, b) in ((q[(i+1) % size][j][k], q[i-1][j][k]), (q[i][(j+1) % size][k], q[i][j-1][k]),
                               (q[i][j][(k+1) % size], q[i][j][k-1])):
                    m.append([(x-y)/(2*h) for x, y in zip(a, b)])
                p01 = [[m[0][a]*m[1][b]-m[0][b]*m[1][a] for b in range(4)] for a in range(4)]
                p23 = [[m[2][a]*m[3][b]-m[2][b]*m[3][a] for b in range(4)] for a in range(4)]
                total += (p01[0][1]*p23[2][3]-p01[0][2]*p23[1][3]+p01[0][3]*p23[1][2]
                          + p01[1][2]*p23[0][3]-p01[1][3]*p23[0][2]+p01[2][3]*p23[0][1])
    return total*h**3/(2*pi**2)


def field(f, size):
    axis = [2*pi*i/size-pi for i in range(size)]
    return [[[f((x, y, z)) for z in axis] for y in axis] for x in axis]


def weyl(k):
    q = [sum(map(cos, k))-2]+[sin(x) for x in k]
    s = sqrt(sum(x*x for x in q))
    return [x/s for x in q]


def ball(rho):
    def f(k):
        r = sqrt(sum(x*x for x in k))
        y = max(0, 1-r/rho)
        t = pi*(3*y*y-2*y**3)
        return [cos(t)]+[sin(t)*x/max(r, 1e-12) for x in k]
    return f


size = 40
target = degree(field(weyl, size), size)
assert abs(target-1) < .03
ratios = []
for rho in (2.8, 2.2):
    g = field(ball(rho), size)
    d = degree(g, size)
    square = sum(4*(1-q[0]) for plane in g for row in plane for q in row)/size**3
    ratios.append(square/rho**3)
    assert abs(d+1) < .06
    print(f"torus: degrees {target:.3f} and {d:.3f}, squared error over rho^3 {ratios[-1]:.5f}")
assert abs(ratios[0]/ratios[1]-1) < .02
print("PASS")
