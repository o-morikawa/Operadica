#!/usr/bin/env python3
"""Operadica reference: the second Stiefel-Whitney class of band models.

Shiozaki and Chen (arXiv:2412.18796, Sec. III): for a real symmetric Hamiltonian H_k on the
Brillouin zone torus with a gap between the r-th and the (r+1)-th eigenvalue, take on an
L x L mesh the real frames Phi_n of the r lowest eigenvectors, the overlaps Phi_n^T Phi_{n+mu}
normalized by the singular value decomposition to w in O(r) (Eq. (4)), the lifts u(w) and
the cochain z of Eqs. (24), (25); nu is the sum of z over the plaquettes mod 2.  The paper
states nu for three families of models (Eqs. (27)-(31)).  Here the same numbers are computed
with separate pieces: a Jacobi eigenvalue routine, the polar factor from it, and the lift of
pinflux_reference.py (no logarithm).

The frames are fixed with trial vectors: for an N x r matrix T, Phi = Phi_0 polar(Phi_0^T T)
= P T (T^T P T)^(-1/2), with P the projector on the r lowest eigenvectors.  It does not depend
on the choice of the eigenvectors Phi_0.  A change of T is a gauge transformation.

Predictions, written before the computation:

1. The Jacobi routine gives orthonormal eigenvectors (residuals at rounding).  The polar
   factor w of a matrix M is orthogonal, w^T M is symmetric and positive, and tr(w'^T M) is
   not larger than tr(w^T M), the sum of the singular values, for any w' in O(r): the
   normalization of Eq. (4) is the maximum of the weight tr(Phi_v w Phi_v'^T) of Sec. IV.
2. The frame fixed by T does not change when the eigenvectors are mixed by an O(r) matrix,
   and Phi Phi^T is the projector.
3. Eqs. (27), (28): H_k = sin kx sx.s0 + sin ky sy.sy + (m - cos kx - cos ky) sz.s0, r = 2.
   For a fine enough mesh, nu = 1 for 0 < |m| < 2 and 0 otherwise, and w1 = 0 (the sum of s
   along both cycles is 0).  How fine the mesh has to be is not predicted; it is measured.
   The result does not depend on the trial vectors.
4. An independent value: H_k commutes with 1.sy, and on its eigenspaces it is the two-band
   model d.sigma, d = (sin kx, +-sin ky, m - cos kx - cos ky), whose lower band has the Chern
   number C with |C| = 1 for 0 < |m| < 2, C(-m) = -C(m), and 0 otherwise.  The real bundle of
   Eq. (27) is the realification of that line bundle, so that its Euler number is +-C and
   nu = C mod 2.  C is computed from U(1) link variables (complex numbers, no lift).  On the
   real side, after orienting the frames (w1 = 0), the links are in SO(2), z = n mod 2 on
   every plaquette, and the sum of F / 2 pi is +-C.
5. The 8 x 8 model H_k + (sz.s0) with a real symmetric perturbation, r = 4: the same nu as
   long as the gap stays open.
6. Eqs. (29)-(31): H(mx, my) = Hx(mx) + Hy(my) with Hx = sin kx sx + (mx - cos kx) sz and
   Hy the same in ky, r = 2: the sum of s along the kx cycle is 1 for |mx| < 1 and 0
   otherwise, along the ky cycle 1 for |my| < 1, and nu = 1 exactly when both are 1
   (the Whitney sum formula for two Moebius bundles).
7. The numbers of the tests in Tests/NonAbelian.wlt.

The matrices are floating point; what is compared are integers.  Only the standard library
is used.
"""

import itertools
import math
import random

import so3flux_reference as so3
import pinflux_reference as pin
import swmonopole_reference as sw
import whitney_reference as wh
from sunflux_reference import matmul

PI = math.pi


def real(m):
    return [[t.real if isinstance(t, complex) else float(t) for t in row] for row in m]


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def tr(m):
    return [list(row) for row in zip(*m)]


def jacobi(a):
    """the eigenvalues (ascending) and orthonormal eigenvectors (as rows) of a real symmetric matrix"""
    n = len(a)
    a = [list(map(float, row)) for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    scale = sum(t * t for row in a for t in row) or 1.0
    for _ in range(100):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(i + 1, n))
        if off < 1e-30 * scale:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p], v[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    order = sorted(range(n), key=lambda i: a[i][i])
    return [a[i][i] for i in order], [[v[k][i] for k in range(n)] for i in order]


def polar(m, scale=1.0):
    """the orthogonal polar factor m (m^T m)^(-1/2) of a square real matrix, and its smallest singular value;
    None when that is not larger than 1e-10 scale"""
    values, vectors = jacobi(mm(tr(m), m))
    r = len(m)
    if values[0] <= (1e-10 * scale) ** 2:
        return None, 0.0
    inverse_root = [[sum(vectors[k][i] * vectors[k][j] / math.sqrt(values[k]) for k in range(r)) for j in range(r)]
                    for i in range(r)]
    return mm(m, inverse_root), math.sqrt(values[0])


def eigenframe(h, r):
    """the N x r matrix of the r lowest eigenvectors, and the gap above them; None when there is no gap"""
    values, vectors = jacobi(h)
    gap = values[r] - values[r - 1]
    if gap <= 1e-10 * max(1.0, max(abs(t) for t in values)):
        return None, 0.0
    return tr(vectors[:r]), gap


def fix_frame(phi, trial):
    """phi polar(phi^T trial): the frame of the same space fixed by the trial vectors"""
    norm = math.sqrt(jacobi(mm(tr(trial), trial))[0][-1])
    p, smallest = polar(mm(tr(phi), trial), norm)
    return (mm(phi, p) if p is not None else None), smallest / norm if norm else 0.0


def default_trial(n, r):
    """the trial vectors used when none are given: a fixed N x r matrix"""
    return [[math.sin(1.0 + 2.3 * i + 1.3 * j + 2.23 * i * j) for j in range(1, r + 1)] for i in range(1, n + 1)]


def site_trial(n, r, x):
    """trial vectors that depend on the site, for a different gauge"""
    return [[math.sin(1.0 + 2.3 * i + 1.3 * j + 2.23 * i * j + 1.1 * x[0] + 0.4 * x[1]) for j in range(1, r + 1)]
            for i in range(1, n + 1)]


def band_links(h, r, dims, trial=None):
    """the O(r) links of the mesh k = 2 pi x / dims; also the smallest gap, the smallest singular values of the
    trial overlaps and of the frame overlaps"""
    frames, gap, fixing = {}, None, None
    for x in so3.points(dims):
        hk = h([2 * PI * x[i] / dims[i] for i in range(len(dims))])
        phi, g = eigenframe(hk, r)
        if phi is None:
            return None, 0.0, None, None
        t = default_trial(len(hk), r) if trial is None else trial(len(hk), r, x)
        frames[x], f = fix_frame(phi, t)
        if frames[x] is None:
            return None, g, 0.0, None
        gap = g if gap is None else min(gap, g)
        fixing = f if fixing is None else min(fixing, f)
    links, overlap = {}, None
    for x in so3.points(dims):
        for mu in range(1, len(dims) + 1):
            w, o = polar(mm(tr(frames[x]), frames[so3.shift(x, mu, dims)]))
            if w is None:
                return None, gap, fixing, 0.0
            links[(x, mu)] = w
            overlap = o if overlap is None else min(overlap, o)
    return links, gap, fixing, overlap


def kron(a, b):
    return [[a[i][j] * b[k][l] for j in range(len(a)) for l in range(len(b))] for i in range(len(a)) for k in range(len(b))]


S0 = [[1.0, 0.0], [0.0, 1.0]]
SX = [[0.0, 1.0], [1.0, 0.0]]
SZ = [[1.0, 0.0], [0.0, -1.0]]
SYSY = [[0.0, 0.0, 0.0, -1.0], [0.0, 0.0, 1.0, 0.0], [0.0, 1.0, 0.0, 0.0], [-1.0, 0.0, 0.0, 0.0]]
SXS0, SZS0 = kron(SX, S0), kron(SZ, S0)


def combine(terms):
    n = len(terms[0][1])
    return [[sum(c * m[i][j] for c, m in terms) for j in range(n)] for i in range(n)]


def direct_sum(a, b):
    n, m = len(a), len(b)
    return [[a[i][j] if i < n and j < n else (b[i - n][j - n] if i >= n and j >= n else 0.0) for j in range(n + m)]
            for i in range(n + m)]


def model27(m):
    return lambda k: combine([(math.sin(k[0]), SXS0), (math.sin(k[1]), SYSY), (m - math.cos(k[0]) - math.cos(k[1]), SZS0)])


def test_perturbation(n):
    """the symmetric part of the fixed matrix sin(1.7 i + 2.3 j + 0.5 i j)"""
    v = [[math.sin(1.7 * i + 2.3 * j + 0.5 * i * j) for j in range(1, n + 1)] for i in range(1, n + 1)]
    return [[(v[i][j] + v[j][i]) / 2 for j in range(n)] for i in range(n)]


def model8(m, strength, v):
    base = model27(m)
    return lambda k: [[a + strength * b for a, b in zip(ra, rb)] for ra, rb in zip(direct_sum(base(k), SZS0), v(k))]


def model29(m, direction):
    return lambda k: combine([(math.sin(k[direction]), SX), (m - math.cos(k[direction]), SZ)])


def model31(mx, my):
    hx, hy = model29(mx, 0), model29(my, 1)
    return lambda k: direct_sum(hx(k), hy(k))


def numbers(dims, links):
    """(nu, the sums of s along the two cycles for every starting point, the smallest |tr| / dim on the plaquettes,
    the smallest margin of the lifts on the links, the largest Theta / pi)"""
    s, z, margin = pin.flux(dims, links)
    if any(v is None for v in z.values()):
        return None
    cycles = []
    for mu in (1, 2):
        other = 2 - mu
        sums = set()
        for start in range(dims[other]):
            total = 0
            for step in range(dims[mu - 1]):
                x = [0, 0]
                x[mu - 1], x[other] = step, start
                total += s[(tuple(x), mu)]
            sums.add(total % 2)
        cycles.append(sorted(sums))
    angle = max(sw.theta(plaquette_matrix(dims, links, x)) for x in so3.points(dims)) / PI
    return sum(z.values()) % 2, cycles, margin, sw.link_margin(links), angle, s, z


def plaquette_matrix(dims, links, x):
    a, b = links[(x, 1)], links[(so3.shift(x, 1, dims), 2)]
    c, d = links[(so3.shift(x, 2, dims), 1)], links[(x, 2)]
    return mm(mm(a, b), mm(tr(c), tr(d)))


def principal(t):
    return t - 2 * PI * math.ceil((t - PI) / (2 * PI))


def chern_two_band(m, sign, size):
    """the Chern number of the lower band of d.sigma, d = (sin kx, sign sin ky, m - cos kx - cos ky), from U(1) links"""
    def state(n):
        kx, ky = 2 * PI * n[0] / size, 2 * PI * n[1] / size
        d = (math.sin(kx), sign * math.sin(ky), m - math.cos(kx) - math.cos(ky))
        e = math.sqrt(sum(t * t for t in d))
        # the projector (1 - d.sigma / e) / 2 on the trial vectors (1, 0) and (0, 1); the larger one is taken
        first = ((1 - d[2] / e) / 2, complex(-d[0], -d[1]) / (2 * e))
        second = (complex(-d[0], d[1]) / (2 * e), (1 + d[2] / e) / 2)
        best = max((first, second), key=lambda u: abs(u[0]) ** 2 + abs(u[1]) ** 2)
        norm = math.sqrt(abs(best[0]) ** 2 + abs(best[1]) ** 2)
        return (best[0] / norm, best[1] / norm)

    states = {n: state(n) for n in itertools.product(range(size), repeat=2)}

    def link(n, mu):
        other = list(n)
        other[mu] = (other[mu] + 1) % size
        a, b = states[n], states[tuple(other)]
        o = a[0].conjugate() * b[0] + a[1].conjugate() * b[1]
        return o / abs(o), tuple(other)

    total = 0.0
    for n in states:
        ux, nx = link(n, 0)
        uy, ny = link(n, 1)
        uxy, _ = link(ny, 0)
        uyx, _ = link(nx, 1)
        loop = ux * uyx * uxy.conjugate() * uy.conjugate()
        total += math.atan2(loop.imag, loop.real)
    return total / (2 * PI)


def oriented(dims, links, s):
    """for exact s: the links after reflections at the sites that make all determinants 1, the angles, and the
    integers n and the angles F of the plaquettes"""
    eta = {(0, 0): 0}
    for x in so3.points(dims):
        if x == (0, 0):
            continue
        if x[1] > 0:
            before = (x[0], x[1] - 1)
            eta[x] = (eta[before] + s[(before, 2)]) % 2
        else:
            before = (x[0] - 1, 0)
            eta[x] = (eta[before] + s[(before, 1)]) % 2
    angles = {}
    for (x, mu), w in links.items():
        y = so3.shift(x, mu, dims)
        if (eta[x] + eta[y] + s[(x, mu)]) % 2:
            return None
        q = [row[:] for row in w]
        if eta[x]:
            q = [[-t for t in q[0]], q[1]]
        if eta[y]:
            q = [[-row[0], row[1]] for row in q]
        angles[(x, mu)] = math.atan2(q[1][0], q[0][0])
    n, f = {}, {}
    for x in so3.points(dims):
        raw = (angles[(x, 1)] + angles[(so3.shift(x, 1, dims), 2)]
               - angles[(so3.shift(x, 2, dims), 1)] - angles[(x, 2)])
        f[x] = principal(raw)
        n[x] = round((raw - f[x]) / (2 * PI))
    return angles, n, f


def main():
    rng = random.Random(62)

    # 1. the eigenvalue routine and the polar factor
    worst = [0.0, 0.0, 0.0, 0.0]
    excess, count = 0.0, 0
    for trial in range(200):
        n = rng.choice((2, 3, 4, 8))
        a = [[rng.uniform(-1, 1) for _ in range(n)] for _ in range(n)]
        a = [[(a[i][j] + a[j][i]) / 2 for j in range(n)] for i in range(n)]
        values, vectors = jacobi(a)
        residual = max(abs(sum(a[i][j] * vec[j] for j in range(n)) - val * vec[i])
                       for val, vec in zip(values, vectors) for i in range(n))
        gram = mm(vectors, tr(vectors))
        worst[0] = max(worst[0], residual, max(abs(gram[i][j] - (i == j)) for i in range(n) for j in range(n)))
        assert values == sorted(values)
        r = rng.choice((1, 2, 3, 4))
        m = [[rng.uniform(-1, 1) for _ in range(r)] for _ in range(r)]
        w, smallest = polar(m)
        if smallest < 0.05:
            continue
        count += 1
        unit = mm(tr(w), w)
        sym = mm(tr(w), m)
        worst[1] = max(worst[1], max(abs(unit[i][j] - (i == j)) for i in range(r) for j in range(r)))
        worst[2] = max(worst[2], max(abs(sym[i][j] - sym[j][i]) for i in range(r) for j in range(r)))
        assert jacobi(sym)[0][0] > 0
        top = sum(sym[i][i] for i in range(r))
        singular = sum(math.sqrt(t) for t in jacobi(mm(tr(m), m))[0])
        worst[3] = max(worst[3], abs(top - singular))
        for _ in range(20):
            other = real(pin.random_orthogonal(rng, r)) if r > 1 else [[rng.choice((-1.0, 1.0))]]
            excess = max(excess, sum(mm(tr(other), m)[i][i] for i in range(r)) - top)
    print("1. the Jacobi routine (200 matrices, N = 2, 3, 4, 8): largest residual and deviation from orthonormality %.1e" % worst[0])
    print("   the polar factor w of M (%d matrices with singular values above 0.05, r = 1, ..., 4): w^T w - 1 %.1e," % (count, worst[1]))
    print("   w^T M - (w^T M)^T %.1e, tr(w^T M) - sum of the singular values %.1e;" % (worst[2], worst[3]))
    print("   for %d other elements w' of O(r), the largest tr(w'^T M) - tr(w^T M): %.1e" % (20 * count, excess))
    assert max(worst) < 1e-10 and excess < 1e-12

    # 2. the frame fixed by trial vectors
    worst = [0.0, 0.0]
    for trial in range(60):
        m = rng.uniform(-3, 3)
        k = [rng.uniform(0, 2 * PI), rng.uniform(0, 2 * PI)]
        h = model27(m)(k)
        phi, gap = eigenframe(h, 2)
        t = [[rng.uniform(-1, 1) for _ in range(2)] for _ in range(4)]
        fixed, smallest = fix_frame(phi, t)
        mixed, _ = fix_frame(mm(phi, real(pin.random_orthogonal(rng, 2))), t)
        worst[0] = max(worst[0], max(abs(fixed[i][j] - mixed[i][j]) for i in range(4) for j in range(2)))
        e = math.sqrt(math.sin(k[0]) ** 2 + math.sin(k[1]) ** 2 + (m - math.cos(k[0]) - math.cos(k[1])) ** 2)
        projector = mm(fixed, tr(fixed))
        worst[1] = max(worst[1], max(abs(projector[i][j] - ((i == j) - h[i][j] / e) / 2) for i in range(4) for j in range(4)))
    print("2. the frame fixed by trial vectors (60 points of the model (27)): change when the eigenvectors are mixed %.1e;"
          % worst[0])
    print("   Phi Phi^T - (1 - H / E) / 2: %.1e" % worst[1])
    assert max(worst) < 1e-9

    # 3. Eqs. (27), (28)
    print("3. the model (27), r = 2: nu for the meshes L = 3, 4, 6, 8, 12 (and the largest Theta / pi of a plaquette);")
    print("   the sums of s along the two cycles are 0 in every row")
    masses = (-3.0, -2.5, -2.1, -1.9, -1.5, -1.0, -0.5, -0.1, 0.1, 0.5, 1.0, 1.5, 1.9, 2.1, 2.5, 3.0)
    sizes = (3, 4, 6, 8, 12)
    right_from = {}
    for m in masses:
        expected = 1 if 0 < abs(m) < 2 else 0
        row, good = [], []
        for size in sizes:
            links, gap, fixing, overlap = band_links(model27(m), 2, (size, size))
            out = None if links is None else numbers((size, size), links)
            if out is None:
                row.append("no links")
                good.append(False)
                continue
            assert out[1] == [[0], [0]], (m, size)
            row.append("%d (%.2f)" % (out[0], out[4]))
            good.append(out[0] == expected)
        first = next((sizes[i] for i in range(len(sizes)) if all(good[i:])), None)
        right_from[m] = first
        print("   m = %5.1f: expected %d; %s; right from L = %s" % (m, expected, ", ".join(row), first))
        # every mesh of the list from L = 4 on gives the value of Eq. (28)
        assert first is not None and first <= 4, m
    wrong = sorted(m for m in masses if right_from[m] != sizes[0])
    print("   L = 3 does not give the value of Eq. (28) for m =", wrong)
    # L = 2: the points are k = 0 and pi; for 0 < |m| < 2 the frames at (0, 0) and (pi, pi) are orthogonal
    for m in masses:
        failed = band_links(model27(m), 2, (2, 2))[0] is None
        assert failed == (0 < abs(m) < 2), m
    print("   L = 2: no links for 0 < |m| < 2 (two of the frames are orthogonal to each other)")

    print("   other trial vectors (depending on the site), L = 6 and 8: the same nu and sums of s for all m")
    for m in masses:
        for size in (6, 8):
            if right_from[m] > size:
                continue
            a = numbers((size, size), band_links(model27(m), 2, (size, size))[0])
            b = numbers((size, size), band_links(model27(m), 2, (size, size), site_trial)[0])
            assert b is not None and (a[0], a[1]) == (b[0], b[1]), (m, size)

    # 4. the Chern number of the two-band model and the Euler number
    print("4. the Chern number C of the two-band model (U(1) links, L = 12) and, for (27) with L = 12 after orienting")
    print("   the frames, the sum of F / 2 pi and the number of plaquettes with z = n mod 2 (m; C for the two signs of")
    print("   sin ky; nu; sum of F / 2 pi; plaquettes):")
    for m in masses:
        c_plus, c_minus = chern_two_band(m, 1, 12), chern_two_band(m, -1, 12)
        assert abs(c_plus - round(c_plus)) < 1e-9 and round(c_plus) == -round(c_minus)
        links, gap, fixing, overlap = band_links(model27(m), 2, (12, 12))
        out = numbers((12, 12), links)
        result = oriented((12, 12), links, out[5])
        assert result is not None
        angles, n, f = result
        euler = sum(f.values()) / (2 * PI)
        assert abs(euler - round(euler)) < 1e-9
        # z of the oriented links is n mod 2; z of the links themselves differs from it by a coboundary
        turned = {}
        for (x, mu), t in angles.items():
            turned[(x, mu)] = [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]
        s2, z2, margin2 = pin.flux((12, 12), turned)
        same = sum(1 for x in so3.points((12, 12)) if z2[(x, (1, 2))] == n[x] % 2)
        print("   m = %5.1f: %+d, %+d; %d; %+d; %d / 144" % (m, round(c_plus), round(c_minus), out[0], round(euler), same))
        assert same == 144 and all(v == 0 for v in s2.values())
        assert abs(round(euler)) == abs(round(c_plus)) and out[0] == round(c_plus) % 2
        assert abs(round(c_plus)) == (1 if 0 < abs(m) < 2 else 0)
        if m > 0:
            assert round(c_plus) == -round(chern_two_band(-m, 1, 12))

    # 5. the 8 x 8 model
    print("5. the 8 x 8 model H + (sz.s0) + strength V, r = 4, L = 12 (V; strength; m: nu, with the smallest gap):")
    constant = test_perturbation(8)
    pieces = [[[rng.uniform(-1, 1) for _ in range(8)] for _ in range(8)] for _ in range(5)]
    pieces = [[[(p[i][j] + p[j][i]) / 2 for j in range(8)] for i in range(8)] for p in pieces]

    def moving(k):
        weights = (1.0, math.cos(k[0]), math.sin(k[0]), math.cos(k[1]), math.sin(k[1]))
        return [[sum(c * p[i][j] for c, p in zip(weights, pieces)) for j in range(8)] for i in range(8)]

    for label, v in (("the fixed matrix of the tests", lambda k: constant), ("random, depending on k", moving)):
        for strength in (0.0, 0.1, 0.2, 0.4):
            row = []
            for m in (-3.0, -1.0, 1.0, 3.0):
                links, gap, fixing, overlap = band_links(model8(m, strength, v), 4, (12, 12))
                out = numbers((12, 12), links)
                row.append("%.0f: %s (%.2f)" % (m, "-" if out is None else out[0], gap))
                if gap > 0.3:
                    assert out is not None and out[0] == (1 if 0 < abs(m) < 2 else 0), (label, strength, m)
                    assert out[1] == [[0], [0]]
            print("   %s; %.1f; %s" % (label, strength, ", ".join(row)))

    # 6. Eqs. (29)-(31)
    print("6. the models (29)-(31), r = 2 (mx, my: sums of s along the kx and the ky cycle, nu), the same for the meshes")
    print("   L = 4, 6, 8, 12, and for L = 6 with trial vectors depending on the site:")
    for mx in (-1.5, -0.5, 0.5, 1.5):
        row = []
        for my in (-1.5, -0.5, 0.5, 1.5):
            expected = ([[1 if abs(mx) < 1 else 0], [1 if abs(my) < 1 else 0]], 1 if abs(mx) < 1 and abs(my) < 1 else 0)
            for size in (4, 6, 8, 12):
                links, gap, fixing, overlap = band_links(model31(mx, my), 2, (size, size))
                out = numbers((size, size), links)
                assert out is not None and (out[1], out[0]) == expected, (mx, my, size, out[:2])
            other = numbers((6, 6), band_links(model31(mx, my), 2, (6, 6), site_trial)[0])
            assert (other[1], other[0]) == expected
            row.append("(%.1f, %.1f): %d, %d, %d" % (mx, my, expected[0][0][0], expected[0][1][0], expected[1]))
        print("   " + "; ".join(row))
    for m in (-1.5, -0.5, 0.5, 1.5):
        for direction in (0, 1):
            # r = 1: the links are signs
            links = band_links(model29(m, direction), 1, (8, 8))[0]
            sums = [sum(0 if links[((step if mu == 1 else 0, 0 if mu == 1 else step), mu)][0][0] > 0 else 1
                        for step in range(8)) % 2 for mu in (1, 2)]
            assert sums == [1 if (abs(m) < 1 and direction == mu - 1) else 0 for mu in (1, 2)]
    print("   one model (29) or (30), r = 1: the sum of s is 1 along its own cycle for |m| < 1, and 0 otherwise")

    # 7. the numbers of the tests
    print("7. the tests:")
    k1, k2 = (0.7, 1.9), (1.2, 2.4)
    trial = [[math.sin(0.3 + 1.1 * i + 1.7 * j + 0.4 * i * j) for j in (1, 2)] for i in (1, 2, 3, 4)]
    phi1, gap1 = eigenframe(model27(1.0)(k1), 2)
    phi2, gap2 = eigenframe(model27(1.0)(k2), 2)
    f1, small1 = fix_frame(phi1, trial)
    f2, small2 = fix_frame(phi2, trial)
    link, small = polar(mm(tr(f1), f2))
    print("   m = 1, k = (0.7, 1.9) and (1.2, 2.4), trial vectors sin(0.3 + 1.1 i + 1.7 j + 0.4 i j): the link")
    print("   %s" % [[round(t, 10) for t in row] for row in link])
    print("   the frame at the first point: %s" % [[round(t, 10) for t in row] for row in f1])
    print("   gaps %.3f, %.3f; smallest singular values of the trial overlaps %.3f, %.3f, of the overlap %.3f"
          % (gap1, gap2, small1, small2, small))

    def report(label, h, r, dims, trial=None):
        links, gap, fixing, overlap = band_links(h, r, dims, trial)
        if links is None:
            print("   %s: no links" % label)
            return None
        out = numbers(dims, links)
        print("   %s: nu %d, sums of s %d, %d; gap %.2f, trial overlaps %.3f, overlaps %.3f, plaquettes %.3f, lifts %.3f"
              % (label, out[0], out[1][0][0], out[1][1][0], gap, fixing, overlap, out[2], out[3]))
        return out

    rows = [report("(27), m = %4.1f, 6 x 6" % m, model27(m), 2, (6, 6)) for m in (-3.0, -1.0, 1.0, 3.0)]
    assert [(o[0], o[1]) for o in rows] == [(0, [[0], [0]]), (1, [[0], [0]]), (1, [[0], [0]]), (0, [[0], [0]])]
    other = report("(27), m =  1.0, 6 x 6, trial vectors depending on the site", model27(1.0), 2, (6, 6), site_trial)
    assert (other[0], other[1]) == (1, [[0], [0]])
    assert report("(27), m =  2.0, 6 x 6", model27(2.0), 2, (6, 6)) is None
    small = report("(27), m =  1.0, 4 x 4", model27(1.0), 2, (4, 4))
    print("      z:", [[small[6][((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    print("      s in direction 1:", [[small[5][((i, j), 1)] for j in range(4)] for i in range(4)])
    print("      s in direction 2:", [[small[5][((i, j), 2)] for j in range(4)] for i in range(4)])
    rows = [report("8 x 8, strength 0.2, m = %4.1f, 6 x 6" % m, model8(m, 0.2, lambda k: constant), 4, (6, 6)) for m in (1.0, 3.0)]
    assert [(o[0], o[1]) for o in rows] == [(1, [[0], [0]]), (0, [[0], [0]])]
    pairs = ((0.5, 0.5), (0.5, 1.5), (1.5, 0.5), (1.5, 1.5), (-0.5, 0.5))
    rows = [report("(31), (%4.1f, %4.1f), 6 x 6" % pair, model31(*pair), 2, (6, 6)) for pair in pairs]
    assert [(o[0], o[1][0][0], o[1][1][0]) for o in rows] == [(1, 1, 1), (0, 1, 0), (0, 0, 1), (0, 0, 0), (1, 1, 1)]
    small = report("(31), ( 0.5,  0.5), 4 x 4", model31(0.5, 0.5), 2, (4, 4))
    print("      z:", [[small[6][((i, j), (1, 2))] for j in range(4)] for i in range(4)])

    row = []
    for m in (0.5, 1.5):
        links, gap, fixing, overlap = band_links(model29(m, 0), 1, (6, 6))
        row.append(sum(0 if links[((step, 0), 1)][0][0] > 0 else 1 for step in range(6)) % 2)
        print("   (29), m = %.1f, r = 1, 6 x 6: the sum of s along the kx cycle %d; gap %.2f, trial overlaps %.3f, overlaps %.3f"
              % (m, row[-1], gap, fixing, overlap))
    assert row == [1, 0]

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
