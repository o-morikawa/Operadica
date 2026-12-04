#!/usr/bin/env python3
"""Operadica reference: the lattice Chern-Simons-Maxwell theory with a cup product that changes
with tau (Section 7.2 and Figs. 21, 22 of Xu and Chen, arXiv:2410.11034).

The cup product of a 1-cochain A and a 2-cochain B with the convention eps in {+1, -1}^3 is
DisplacedCup[eps] of Operadica`Lattice` (the link is displaced by eps / 2 against the
plaquette).  A change of the sign of the direction c (1 or 2) in a region with the indicator
function chi(tau) is made in two ways on the layer of cubes where chi goes from 0 to 1:

  rule F : InterpolatedCup, m + chi (m' - m) + (d chi) cup H with the homotopy H of CupHomotopy.
           For the first change, from (1, 1, 1) to (-1, 1, 1), the cubes o of the layer have the
           three terms of (1, 1, 1) and the term A_x(o + t) B_xy(o + t).
  rule F': the four pairs read from Fig. 21b of the paper, with the signs fixed by gauge
           invariance (cupconvention_reference.py).  F' is F plus (dA)_xt(o) B_xy(o + t) on the
           layer, up to a difference in x.  The reading of the figure has not been confirmed
           with the authors.

The action is (beta / 2) |dA|^2 - (i k / 4 pi) sum of A cup dA, the Wilson loop of the surface
s is exp(i <s, dA>), and its expectation value is exp(-(1/2) J^T M^+ J), J = d^T s.  The
conventions depend on tau only, so that M is a block matrix for every momentum (qx, qy), with
the positions tau and the three directions as indices.

Statements 1-3 were written before the computation.  Statements 4-6 were found with a faster
version of this program (with numpy, on lattices up to 56 x 56 x 64, not part of the
repository) and are reproduced here on small lattices.

1. With one convention for all tau the program gives the numbers of cscup_reference.py.
2. The Chern-Simons kernel K + K^T vanishes on d(lambda) for both rules and for four changes.
3. The flux of a static line (Fig. 22 of the paper): far below the layer the two plaquettes
   on the diagonal next to the line carry more flux than the two on the antidiagonal, far above
   it is the other way round, with the same values (a rotation by pi / 2).
4. The phase of a rectangle whose two sides along tau cross one layer, times k / pi: y for a
   rectangle in the (y, tau) plane and x for one in the (x, tau) plane.  x - y is the same for
   F and F', and it is e = (flux of a static line in the two quadrants of the diagonal) minus
   (flux in the two other quadrants), in units of the total flux, of the theory with one
   convention.  This is the conservation of flux: the flux that leaves the quadrants of the
   diagonal crosses the plane x = const or the plane y = const through the line.
5. x + y is not the same for F and F': the part of the flux that crosses each of the two
   planes depends on the rule of the layer and on beta / k.  With u = -y / (x - y), the part
   that crosses the plane x = const (the sense of a counterclockwise rotation of the
   diagonal), u is neither 1 nor 0.
6. Four changes (x, y, x, y), after which the convention is the first one again, with rule F:
   the phase of a rectangle through the four layers is the same for the two kinds of
   rectangles, and it is the sum 2 (x + y) of the four layers.  With the order (y, x, y, x)
   the phases have the other sign (and the two kinds of rectangles are exchanged).  In the
   terms of Eq. (7.7) of the paper, one turn of every flux tube around the two sides of the
   rectangle would give 2 or -2, and the motion of the excess e alone, by the shortest way,
   2 e or -2 e; the phase is neither.  (Until v0.69.0 this file called 2 e the phase of a
   full twist of the framing.)

Run:  python3 reference/cslayer_reference.py      (a few seconds)
Only the standard library is used.
"""

import cmath
import math

import cscup_reference as cc
import cswilson_reference as cw

PLANES = ((1, 2), (1, 3), (2, 3))
SIGN = {1: 1, 2: -1, 3: 1}
REST = {1: (2, 3), 2: (1, 3), 3: (1, 2)}


def unit(mu):
    return tuple(1 if i == mu - 1 else 0 for i in range(3))


def uniform_terms(eps):
    """the terms (coefficient, mu, offset of the link, plane, offset of the plaquette) of DisplacedCup[eps]"""
    out = []
    for mu in (1, 2, 3):
        rest = REST[mu]
        off_a = tuple(1 if (nu in rest and eps[nu - 1] == -1) else 0 for nu in (1, 2, 3))
        off_b = tuple(1 if (nu == mu and eps[nu - 1] == 1) else 0 for nu in (1, 2, 3))
        out.append((SIGN[mu], mu, off_a, rest, off_b))
    return out


def flip(eps, c):
    return tuple(-e if i == c - 1 else e for i, e in enumerate(eps))


class Product:
    """a cup product that depends on tau.  changes: a list of (a, b, c): the sign of the direction c changes
    for a <= tau < b (rule F on the two layers); extra: further terms on the cubes of a layer"""

    def __init__(self, lt, changes, extra=None, start=(1, 1, 1)):
        self.lt, self.changes, self.extra, self.start = lt, changes, extra or {}, start

    def cube_terms(self, tau):
        terms = list(uniform_terms(self.start))
        eps = self.start
        for a, b, c in self.changes:
            new = flip(eps, c)
            chi = 1 if a <= tau < b else 0
            after = (tau + 1) % self.lt
            dchi = (1 if a <= after < b else 0) - chi
            if chi:
                terms += uniform_terms(new) + [(-t[0],) + t[1:] for t in uniform_terms(eps)]
            if dchi:
                nu = 3 - c
                off_a = [0, 0, 1]
                if eps[nu - 1] == -1:
                    off_a[nu - 1] = 1
                terms.append((dchi * eps[c - 1], c, tuple(off_a), (1, 2), (0, 0, 1)))
            eps = new
        return terms + self.extra.get(tau, [])


def figure_21b(tau):
    """the terms that make rule F' from rule F on the cubes of the layer tau: (dA)_xt(o) B_xy(o + t)"""
    return {tau: [(1, 1, (0, 0, 0), (1, 2), (0, 0, 1)), (1, 3, (1, 0, 0), (1, 2), (0, 0, 1)),
                  (-1, 1, (0, 0, 1), (1, 2), (0, 0, 1)), (-1, 3, (0, 0, 0), (1, 2), (0, 0, 1))]}


def d_terms(plane):
    m, n = plane
    return [(1, m, (0, 0, 0)), (1, n, unit(m)), (-1, m, unit(n)), (-1, n, (0, 0, 0))]


def chern_simons_block(q, lt, product):
    """K(q): the matrix of the sum of A cup dA'; the index is 3 tau + mu - 1"""
    size = 3 * lt
    k = [[0j] * size for _ in range(size)]
    for tau in range(lt):
        for coef, mu, off_a, plane, off_b in product.cube_terms(tau):
            row = 3 * ((tau + off_a[2]) % lt) + mu - 1
            for dc, nu, off_d in d_terms(plane):
                off = tuple(x + y for x, y in zip(off_b, off_d))
                phase = cmath.exp(1j * (q[0] * (off[0] - off_a[0]) + q[1] * (off[1] - off_a[1])))
                k[row][3 * ((tau + off[2]) % lt) + nu - 1] += coef * dc * phase
    return k


def gauge_block(q, lt):
    size = 3 * lt
    g = [[0j] * lt for _ in range(size)]
    for tau in range(lt):
        for mu in (1, 2, 3):
            off = unit(mu)
            g[3 * tau + mu - 1][(tau + off[2]) % lt] += cmath.exp(1j * (q[0] * off[0] + q[1] * off[1]))
            g[3 * tau + mu - 1][tau] -= 1
    return g


def kernel_block(q, lt, product, beta, cc_level):
    """beta d^dagger d - i c (K + K^dagger) + G G^dagger (and the constant modes at q = 0)"""
    size = 3 * lt
    k = chern_simons_block(q, lt, product)
    m = [[-1j * cc_level * (k[i][j] + k[j][i].conjugate()) for j in range(size)] for i in range(size)]
    for tau in range(lt):
        for plane in PLANES:
            row = [(3 * ((tau + off[2]) % lt) + nu - 1, dc * cmath.exp(1j * (q[0] * off[0] + q[1] * off[1])))
                   for dc, nu, off in d_terms(plane)]
            for i, vi in row:
                for j, vj in row:
                    m[i][j] += beta * vi.conjugate() * vj
    g = gauge_block(q, lt)
    for r in range(lt):
        column = [(i, g[i][r]) for i in range(size) if g[i][r] != 0]
        for i, vi in column:
            for j, vj in column:
                m[i][j] += vi * vj.conjugate()
    if abs(q[0]) < 1e-12 and abs(q[1]) < 1e-12:
        for mu in range(3):
            for t1 in range(lt):
                for t2 in range(lt):
                    m[3 * t1 + mu][3 * t2 + mu] += 1.0 / lt
    return m


def solve(mat, columns):
    """the solutions of mat x = c for several right sides (Gauss elimination)"""
    size, count = len(mat), len(columns)
    a = [list(row) + [c[i] for c in columns] for i, row in enumerate(mat)]
    for c in range(size):
        p = max(range(c, size), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        pivot = a[c]
        inverse = 1 / pivot[c]
        for r in range(c + 1, size):
            if a[r][c] != 0:
                f = a[r][c] * inverse
                a[r] = a[r][:c] + [x - f * y for x, y in zip(a[r][c:], pivot[c:])]
    out = [[0j] * size for _ in range(count)]
    for n in range(count):
        x = out[n]
        for i in range(size - 1, -1, -1):
            row = a[i]
            x[i] = (row[size + n] - sum(row[j] * x[j] for j in range(i + 1, size))) / row[i]
    return out


def add(table, key, value):
    table[key] = table.get(key, 0) + value
    if table[key] == 0:
        del table[key]


def boundary(dims, s):
    """J = d^T s"""
    out = {}
    move = lambda x, mu: tuple((c + (1 if i == mu - 1 else 0)) % size for i, (c, size) in enumerate(zip(x, dims)))
    for (x, (m, n)), v in s.items():
        add(out, (x, m), v)
        add(out, (move(x, m), n), v)
        add(out, (move(x, n), m), -v)
        add(out, (x, n), -v)
    return out


def rect(plane, origin, r, t):
    s = {}
    m, n = plane
    for i in range(r):
        for j in range(t):
            x = list(origin)
            x[m - 1] += i
            x[n - 1] += j
            s[(tuple(x), plane)] = 1
    return s


def responses(dims, product, beta, level, surfaces, fields=False):
    """for every surface -(1/2) J^T M^+ J; with fields also the function (x, mu) -> (i M^+ J)(x, mu) of the first"""
    lx, ly, lt = dims
    currents = [boundary(dims, s) for s in surfaces]
    totals = [0j] * len(surfaces)
    solutions = {}
    for a in range(lx):
        for b in range(ly):
            mirror = ((-a) % lx, (-b) % ly)
            if not fields and mirror < (a, b):
                continue
            q = (2 * math.pi * a / lx, 2 * math.pi * b / ly)
            vectors = []
            for cur in currents:
                v = [0j] * (3 * lt)
                for (x, mu), value in cur.items():
                    v[3 * x[2] + mu - 1] += value * cmath.exp(-1j * (q[0] * x[0] + q[1] * x[1])) / math.sqrt(lx * ly)
                vectors.append(v)
            if all(abs(t) < 1e-14 for v in vectors for t in v):
                continue
            xs = solve(kernel_block(q, lt, product, beta, level / (4 * math.pi)), vectors)
            weight = 1 if (fields or mirror == (a, b)) else 2
            for n, (v, x) in enumerate(zip(vectors, xs)):
                totals[n] += weight * sum(s.conjugate() * t for s, t in zip(v, x))
            if fields:
                solutions[(a, b)] = xs[0]
    logs = [-t / 2 for t in totals]
    if not fields:
        return logs

    def field(x, mu):
        total = 0j
        for (a, b), sol in solutions.items():
            total += sol[3 * (x[2] % lt) + mu - 1] * cmath.exp(2j * math.pi * (a * x[0] / lx + b * x[1] / ly))
        return 1j * total / math.sqrt(lx * ly)
    return logs, field


def flux_xy(field, x):
    return (field(x, 1) + field((x[0] + 1, x[1], x[2]), 2) - field((x[0], x[1] + 1, x[2]), 1) - field(x, 2)).real


def gauge_defect(lt, product):
    worst = 0.0
    for q in ((0.7, 1.9), (0.0, 0.0), (2.1, 0.0)):
        k = chern_simons_block(q, lt, product)
        g = gauge_block(q, lt)
        size = 3 * lt
        for r in range(lt):
            for i in range(size):
                worst = max(worst, abs(sum((k[i][j] + k[j][i].conjugate()) * g[j][r] for j in range(size))))
    return worst


def main():
    level = 2

    # 1. one convention for all tau
    dims = (6, 6, 8)
    s = rect((1, 3), (1, 2, 1), 3, 4)
    s.update(rect((1, 2), (1, 2, 5), 3, 2))
    worst = 0.0
    for sigma in ((1, 1, 1), (-1, 1, 1), (-1, -1, 1)):
        old = cc.log_wilson(0.3, level, cw.currents(dims, s), sigma)
        new = responses(dims, Product(8, [], start=sigma), 0.3, level, [s])[0]
        worst = max(worst, abs(old - new))
    print("1. one convention, 6 x 6 x 8: largest difference from cscup_reference.py %.1e" % worst)
    assert worst < 1e-10

    # 2. gauge invariance
    lt = 16
    lower, upper = 6, 14
    rule = {"F": Product(lt, [(lower, upper, 1)]), "F'": Product(lt, [(lower, upper, 1)], figure_21b(lower - 1))}
    cycle = [(4, 23, 1), (9, 23, 2), (14, 23, 1), (19, 23, 2)]
    reverse = [(4, 23, 2), (9, 23, 1), (14, 23, 2), (19, 23, 1)]
    defects = [gauge_defect(lt, rule["F"]), gauge_defect(lt, rule["F'"]), gauge_defect(24, Product(24, cycle)),
               gauge_defect(24, Product(24, reverse))]
    print("2. (K + K^T) d(lambda): largest entries %s (F, F', four changes, four changes in the other order)"
          % ", ".join("%.1e" % t for t in defects))
    assert max(defects) < 1e-12

    # 3. the flux of a static line through the layer
    dims = (12, 12, lt)
    strip = {((i, 3, t), (1, 3)): 1 for i in range(3, 9) for t in range(lt)}
    ratio = 0.2
    logs, field = responses(dims, rule["F"], ratio * level, level, [strip], fields=True)
    norm = level / (2 * math.pi)
    print("3. 12 x 12 x 16, beta / k = %.1f, rule F, the convention changes at the cubes tau = %d: a line at (3, 3);" % (ratio, lower - 1))
    print("   the flux of the plaquettes with the corners (3, 3), (2, 2) (diagonal) and (2, 3), (3, 2) (antidiagonal),")
    print("   in units of the flux of the line:")
    rows = {}
    for tau in (1, 4, 5, 6, 7, 10):
        rows[tau] = [flux_xy(field, (3 + i, 3 + j, tau)) * norm for i, j in ((0, 0), (-1, -1), (-1, 0), (0, -1))]
        print("   tau = %2d: %.4f %.4f | %.4f %.4f" % ((tau,) + tuple(rows[tau])))
    assert min(rows[1][:2]) > max(rows[1][2:]) + 0.02 and min(rows[10][2:]) > max(rows[10][:2]) + 0.02
    assert max(abs(a - b) for a, b in zip(sorted(rows[1]), sorted(rows[10]))) < 2e-3

    # 4., 5. rectangles across one layer
    print("4., 5. 12 x 12 x 16: rectangles 5 x 8 across the layer; phase k / pi of the rectangle in the (y, tau) plane (y)")
    print("   and in the (x, tau) plane (x); u = -y / (x - y)")
    ry, rx = rect((2, 3), (3, 3, 2), 5, 8), rect((1, 3), (3, 3, 2), 5, 8)
    table = {}
    for ratio in (0.3, 0.2, 0.1):
        row = []
        for name in ("F", "F'"):
            y, x = [t.imag * level / math.pi for t in responses(dims, rule[name], ratio * level, level, [ry, rx])]
            table[(ratio, name)] = (y, x)
            row.append("%s: y %+.4f, x %+.4f, x - y %.4f, x + y %+.4f, u %.3f" % (name, y, x, x - y, x + y, -y / (x - y)))
        print("   beta / k = %.1f: %s" % (ratio, " | ".join(row)))
        (y1, x1), (y2, x2) = table[(ratio, "F")], table[(ratio, "F'")]
        assert abs((x1 - y1) - (x2 - y2)) < 2e-3
        assert 0.05 < -y1 / (x1 - y1) < 0.6 and 0.05 < -y2 / (x2 - y2) < 0.6
    assert abs(sum(table[(0.1, "F")]) - sum(table[(0.1, "F'")])) > 0.02
    # the quadrants of the theory with one convention
    logs, field = responses(dims, Product(lt, []), 0.1 * level, level, [strip], fields=True)
    quadrant = {}
    for sx in (1, -1):
        for sy in (1, -1):
            quadrant[(sx, sy)] = sum(flux_xy(field, (3 + i, 3 + j, 3)) * norm
                                     for i in (range(0, 3) if sx > 0 else range(-3, 0))
                                     for j in (range(0, 3) if sy > 0 else range(-3, 0)))
    e = quadrant[(1, 1)] + quadrant[(-1, -1)] - quadrant[(1, -1)] - quadrant[(-1, 1)]
    y, x = table[(0.1, "F")]
    print("   one convention, beta / k = 0.1: the flux in the quadrants (3 x 3 plaquettes each) ++ %.4f, -- %.4f, +- %.4f, -+ %.4f;"
          % (quadrant[(1, 1)], quadrant[(-1, -1)], quadrant[(1, -1)], quadrant[(-1, 1)]))
    print("   e = %.4f, and x - y = %.4f" % (e, x - y))
    assert abs(e - (x - y)) < 0.015

    # 6. four changes
    dims = (12, 12, 24)
    ratio = 0.2
    ry, rx = rect((2, 3), (3, 3, 1), 5, 20), rect((1, 3), (3, 3, 1), 5, 20)
    forward = [t.imag * level / math.pi for t in responses(dims, Product(24, cycle), ratio * level, level, [ry, rx])]
    backward = [t.imag * level / math.pi for t in responses(dims, Product(24, reverse), ratio * level, level, [ry, rx])]
    y, x = table[(0.2, "F")]
    print("6. 12 x 12 x 24, beta / k = 0.2, rule F, changes at the cubes tau = 3, 8, 13, 18; rectangles 5 x 20:")
    print("   order (x, y, x, y): y %+.4f, x %+.4f; order (y, x, y, x): y %+.4f, x %+.4f" % (forward[0], forward[1], backward[0], backward[1]))
    print("   2 (x + y) of one layer: %+.4f; one turn of every flux tube would give 2, the motion of the excess alone 2 e = %.4f, or the opposite"
          % (2 * (x + y), 2 * (x - y)))
    assert abs(forward[0] + backward[1]) < 1e-9 and abs(forward[1] + backward[0]) < 1e-9
    assert abs(forward[0] - forward[1]) < 5e-3 and abs(forward[0] - 2 * (x + y)) < 8e-3
    assert abs(forward[0]) < 0.8 * 2 * (x - y)

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
