"""
Reference for the lift O(r) -> Pin+(r) and the two cochains s, z of an O(r)
lattice gauge field (PinLift and StiefelWhitneyFlux of Operadica`NonAbelian`):
the discrete first and second Stiefel-Whitney classes of Shiozaki and Chen,
arXiv:2412.18796, Eqs. (6)-(15), on a periodic square lattice, for general r
and with reflections.

Gamma matrices: gamma_(2a-1) = Z..Z X 1..1, gamma_(2a) = Z..Z Y 1..1 and, for
odd r, gamma_r = Z..Z (matrices of size 2^floor(r/2)).

The lift.  For w in O(r): s = (1 - det w) / 2, q = w R1^s in SO(r) with R1
the reflection of the first coordinate, and u(w) = u(q) gamma_1^s.  The
paper defines u(q) = exp(sum of theta_ij Sigma_ij) with log q = sum of
theta_ij L_ij and the angles in (-pi, pi).  Here it is computed without a
logarithm:

    S = sum over the subsets I of {1, ..., r} of gamma'_I gamma_I^-1,
    gamma'_i = sum over j of gamma_j q_ji,       u(q) = S / |S|.

S intertwines gamma and gamma', so it is a multiple of the element of
Spin(r) over q, and the multiple is 2^r tr(u^-1) / dim, which is positive
for the lift of the paper (its trace is dim times the product of
cos(angle / 2) over the planes of rotation).  So u(q) is the lift over q
with positive trace.  It needs q without the eigenvalue -1.

The cochains.  s on the links, and on a plaquette with the links 1, 2, 3, 4
and (delta s) = 0 mod 2:  W~ = u(w1) u(w2) u(w3)^-1 u(w4)^-1, z = 0 or 1 when
Re tr W~ is positive or negative.

Checked here:
 a. the lift covers q (u gamma_i u^-1 = gamma'_i), is unitary and has a
    positive trace, for r = 2, ..., 6; for rotations in commuting planes it
    is the exponential of the paper; u(q^T) = u(q)^-1;
 b. r = 3 without reflections: z equals the z of so3flux_reference.py;
 c. sums of real line bundles on the two-torus, after a gauge
    transformation by generic elements of O(r):  L1 + L2 (the Moebius
    bundles along the two directions) has sum of z = 1 = w1(L1) w1(L2);
    in general the sum of n1 copies of L1, n2 copies of L2 and trivial
    bundles has sum of z = n1 n2 mod 2 (the Whitney sum formula on the
    torus, where w1(L1)^2 = w1(L2)^2 = 0);
 d. gauge transformations with reflections change the sum of z by an even
    number;
 e. the numbers of the tests.

Run:  python3 reference/pinflux_reference.py      (a few seconds)
"""

import itertools
import math
import random
import sys

import so3flux_reference as so3
from sunflux_reference import matmul, dagger, trace, det, scale

X = [[0, 1], [1, 0]]
Y = [[0, -1j], [1j, 0]]
Z = [[1, 0], [0, -1]]
ONE = [[1, 0], [0, 1]]


def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def gammas(r):
    k = r // 2
    out = []
    for a in range(k):
        for mid in (X, Y):
            m = [[1]]
            for t in range(k):
                m = kron(m, Z if t < a else (mid if t == a else ONE))
            out.append(m)
    if r % 2:
        m = [[1]]
        for t in range(k):
            m = kron(m, Z)
        out.append(m)
    return out


def product(mats, dim):
    out = [[1.0 * (i == j) for j in range(dim)] for i in range(dim)]
    for m in mats:
        out = matmul(out, m)
    return out


def spin_lift(q):
    r = len(q)
    g = gammas(r)
    dim = len(g[0])
    gp = [[[sum(g[j][a][b] * q[j][i] for j in range(r)) for b in range(dim)] for a in range(dim)] for i in range(r)]
    total = [[0j] * dim for _ in range(dim)]
    for size in range(r + 1):
        for sub in itertools.combinations(range(r), size):
            term = matmul(product([gp[i] for i in sub], dim), product([g[i] for i in reversed(sub)], dim))
            total = [[total[a][b] + term[a][b] for b in range(dim)] for a in range(dim)]
    norm = math.sqrt(sum(abs(t) ** 2 for row in total for t in row) / dim)
    return scale(total, 1 / norm)


def pin_lift(w):
    """(u(w), s)"""
    r = len(w)
    s = 0 if det(w).real > 0 else 1
    q = [[-w[i][j] if (s and j == 0) else w[i][j] for j in range(r)] for i in range(r)]
    u = spin_lift(q)
    return (matmul(u, gammas(r)[0]) if s else u), s


def flux(dims, links):
    """s, z and the smallest |Re tr W~| / dim; z is None where delta s is odd"""
    lifted = {key: pin_lift(w) for key, w in links.items()}
    s = {key: v[1] for key, v in lifted.items()}
    z, margin = {}, 1.0
    for x in so3.points(dims):
        a, b = (x, 1), (so3.shift(x, 1, dims), 2)
        c, d = (so3.shift(x, 2, dims), 1), (x, 2)
        if (s[a] + s[b] + s[c] + s[d]) % 2:
            z[(x, (1, 2))] = None
            continue
        w = matmul(matmul(lifted[a][0], lifted[b][0]), matmul(dagger(lifted[c][0]), dagger(lifted[d][0])))
        t = trace(w).real / len(w)
        z[(x, (1, 2))] = 0 if t > 0 else 1
        margin = min(margin, abs(t))
    return s, z, margin


def rotation_in_planes(r, angles):
    """block rotations by the angles in the planes (1, 2), (3, 4), ..."""
    q = [[1.0 * (i == j) for j in range(r)] for i in range(r)]
    for a, t in enumerate(angles):
        i, j = 2 * a, 2 * a + 1
        q[i][i], q[i][j], q[j][i], q[j][j] = math.cos(t), -math.sin(t), math.sin(t), math.cos(t)
    return q


def random_orthogonal(rng, r, reflect=None):
    """a generic element of O(r): a product of rotations in coordinate planes, and a reflection"""
    q = [[1.0 * (i == j) for j in range(r)] for i in range(r)]
    for i in range(r):
        for j in range(i + 1, r):
            t = rng.uniform(-1.2, 1.2)
            g = [[1.0 * (a == b) for b in range(r)] for a in range(r)]
            g[i][i], g[i][j], g[j][i], g[j][j] = math.cos(t), -math.sin(t), math.sin(t), math.cos(t)
            q = matmul(q, g)
    if reflect if reflect is not None else rng.random() < 0.5:
        q = [[-q[i][j] if j == 0 else q[i][j] for j in range(r)] for i in range(r)]
    return [[t.real if isinstance(t, complex) else t for t in row] for row in q]


def transform(dims, links, g):
    tr = lambda m: [[m[j][i] for j in range(len(m))] for i in range(len(m))]
    return {(x, mu): matmul(matmul(g[x], w), tr(g[so3.shift(x, mu, dims)])) for (x, mu), w in links.items()}


def line_bundles(dims, twists):
    """the sum of real line bundles: twists is a list of 0 (trivial), 1 or 2 (Moebius along that direction)"""
    r = len(twists)
    links = {}
    for x in so3.points(dims):
        for mu in (1, 2):
            links[(x, mu)] = [[(-1.0 if (twists[i] == mu and x[mu - 1] == dims[mu - 1] - 1) else 1.0) * (i == j)
                               for j in range(r)] for i in range(r)]
    return links


def test_gauge(dims, r):
    """a deterministic generic gauge transformation in SO(r): rotations in the planes (i, i + 1)"""
    out = {}
    for x in so3.points(dims):
        q = [[1.0 * (i == j) for j in range(r)] for i in range(r)]
        for i in range(r - 1):
            t = 0.4 + 0.3 * x[0] - 0.2 * x[1] + 0.5 * i
            g = [[1.0 * (a == b) for b in range(r)] for a in range(r)]
            g[i][i], g[i][i + 1], g[i + 1][i], g[i + 1][i + 1] = math.cos(t), -math.sin(t), math.sin(t), math.cos(t)
            q = matmul(q, g)
        out[x] = q
    return out


def main():
    rng = random.Random(13)
    worst = 0.0
    for r in (2, 3, 4, 5, 6):
        g = gammas(r)
        dim = len(g[0])
        for _ in range(8):
            q = random_orthogonal(rng, r, reflect=False)
            u = spin_lift(q)
            ui = dagger(u)
            for i in range(r):
                lhs = matmul(matmul(u, g[i]), ui)
                rhs = [[sum(g[j][a][b] * q[j][i] for j in range(r)) for b in range(dim)] for a in range(dim)]
                worst = max(worst, max(abs(lhs[a][b] - rhs[a][b]) for a in range(dim) for b in range(dim)))
            assert trace(u).real > 0 and abs(trace(u).imag) < 1e-12
            ut = spin_lift([[q[j][i] for j in range(r)] for i in range(r)])
            worst = max(worst, max(abs(ut[a][b] - ui[a][b]) for a in range(dim) for b in range(dim)))
        angles = [rng.uniform(-3.0, 3.0) for _ in range(r // 2)]
        u = spin_lift(rotation_in_planes(r, angles))
        expected = [[1.0 * (a == b) for b in range(dim)] for a in range(dim)]
        for a, t in enumerate(angles):        # exp(theta Sigma) with Sigma = -gamma gamma' / 2
            gg = matmul(g[2 * a], g[2 * a + 1])
            factor = [[math.cos(t / 2) * (i == j) - math.sin(t / 2) * gg[i][j] for j in range(dim)] for i in range(dim)]
            expected = matmul(expected, factor)
        worst = max(worst, max(abs(u[a][b] - expected[a][b]) for a in range(dim) for b in range(dim)))
    print("a. the lift for r = 2, ..., 6: largest deviation %.2e" % worst)
    assert worst < 1e-10

    dims = (6, 6)
    links = {(x, mu): so3.random_rotation(rng, 2.0) for x in so3.points(dims) for mu in (1, 2)}
    s, z, _ = flux(dims, links)
    assert z == so3.flux(dims, links)[0] and not any(s.values())
    print("b. r = 3: equal to the z of so3flux_reference.py on all %d plaquettes (%d of them 1)" % (len(z), sum(z.values())))

    dims = (4, 4)
    row = []
    for twists in ((1, 2), (1, 1), (1, 0), (1, 2, 0), (1, 2, 1), (1, 2, 1, 2)):
        r = len(twists)
        links = line_bundles(dims, twists)
        sums = []
        for trial in range(3):
            g = test_gauge(dims, r) if trial == 0 else {x: random_orthogonal(rng, r) for x in so3.points(dims)}
            s, z, margin = flux(dims, transform(dims, links, g))
            assert None not in z.values() and margin > 1e-3
            sums.append(sum(z.values()))
        row.append((twists, sums))
        n1, n2 = twists.count(1), twists.count(2)
        assert all(t % 2 == (n1 * n2) % 2 for t in sums), (twists, sums)
    print("c. sums of line bundles on 4 x 4 (twists; sum of z after the gauge transformation of the tests and two random ones):")
    for twists, sums in row:
        print("   %s: %s" % (twists, sums))
    print("d. in c. the random gauge transformations contain reflections; the parity of the sum of z did not change")

    links = transform(dims, line_bundles(dims, (1, 2)), test_gauge(dims, 2))
    s, z, margin = flux(dims, links)
    print("e. L1 + L2 on 4 x 4 after the gauge transformation of the tests (smallest |Re tr W~| / dim = %.3f):" % margin)
    print("   z by rows of x1: %s" % [[z[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    print("   s on the links in the directions 1 and 2, by rows of x1: %s, %s"
          % ([[s[((i, j), 1)] for j in range(4)] for i in range(4)], [[s[((i, j), 2)] for j in range(4)] for i in range(4)]))
    links = transform(dims, line_bundles(dims, (1, 2, 0)), test_gauge(dims, 3))
    s, z, margin = flux(dims, links)
    print("   L1 + L2 + trivial (smallest %.3f): z: %s" % (margin, [[z[((i, j), (1, 2))] for j in range(4)] for i in range(4)]))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
