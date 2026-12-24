"""
Reference for the comparison of the saddle point of Zhang and Chen,
arXiv:2411.07195 (version 4), Eq. (49), with the geometric construction of
Luescher, on top of su2interpolation_reference.py, su2saddle_reference.py,
su2charge_reference.py and su2instanton_reference.py.  There is no function of
Operadica`NonAbelian` for this: the construction is only here.

Luescher's construction is taken as it is written out by Abe, Morikawa,
Onoda, Suzuki and Tanizaki, arXiv:2303.10977 (version 2), Secs. 3 and 4 and
Appendix A, with B_p = 0 and for SU(2).  The paper of Luescher (Commun. Math.
Phys. 85 (1982) 39) was not opened.  From Abe et al.:

  w^m(x)      the standard transporter from m to a corner x of the cell c(m),
              along the directions 4, 3, 2, 1 (their Eq. (3.5); their footnote
              2 says that this order differs from that of Luescher)
  u^m_xy      the link in the complete axial gauge of c(m), (3.6)
  S^m(x)      the interpolation on a cube f on the boundary of c(m), (3.17);
              powers u^y are taken with the angle of u in [0, pi), so they are
              not defined at u = -1
  P^m, R^m    (3.18)-(3.20)
  v_{n,mu}    the transition function S^{n-mu}^-1 v_{n,mu}(n) S^n on the cube
              f(n, mu) between the cells c(n - mu) and c(n), (3.14)
  q(n)        the charge density at the site n, (4.2): a volume term on the
              four cubes f(n, mu) and a term on the plaquettes p(n, mu, nu)

and from Appendix A of Zhang and Chen:

  X^(m)(f)    Eq. (74) for a cube f on the boundary of c(m), with S, P, R in
              the gauge of c(m)
  D(m)        Eq. (64) for the hypercube h(m): the sum over mu of
              X^(m)(f(m + mu, mu)) - X^(m)(f(m, mu)).  The paper says that
              this is 2 pi times the density of Luescher on h(m), that it is
              equal to the right-hand side of Eq. (49) up to a multiple of
              2 pi, and that the multiple depends on the choice of gauge.

W + P is the right-hand side of Eq. (49) (su2saddle_reference.saddle_terms) and
Q_s the charge at the saddle point (su2charge_reference.py).

How the integrals are computed.  A volume term is the volume that a map of a
cube to SU(2) sweeps.  It is computed from the six faces of the cube (Stokes,
as in su2saddle_reference.py), which gives it up to a multiple of 2 pi^2; for
fields far from the places where a power is not defined the multiple is 0.  In
check j the volume is also computed as an integral over the cube.  The terms on
the plaquettes are computed by the midpoint rule.  N is the number of intervals
on a side.

Checked here (the predictions were written before any of this was computed;
they are listed in docs/DESIGN.ja.md):
 a. properties that Abe et al. state: S at the eight corners (3.15), the
    cocycle condition (3.16) at points inside the plaquettes, v_{n,4} constant,
    R_beta without y_alpha and R_alpha as in (3.20);
 b. the two terms of q(n) do not change under a gauge transformation;
 c. links exp(i a sigma_3) with constant plaquette angles: the volume terms are
    0, and q(n), D(n) / 2 pi and (W + P) / 2 pi go to
    (f_12 f_34 - f_13 f_24 + f_14 f_23) / (2 pi^2), with errors that fall as
    1 / N^2;
 d. the field of the tests with link angles up to 0.1 and up to 0.3 (2^4, all
    plaquettes in the first way): D(m) = W + P on each of the 16 hypercubes,
    with a difference that falls with N;
 e. the same with the standard transporter along 1, 2, 3, 4: D goes to the
    same limit, q(n) does not (the cocycle condition holds for both orders);
 f. q(n) is not the regrouping sum_mu [X^(n-mu)(f(n, mu)) - X^(n)(f(n, mu))]
    / 2 pi of the terms of D (this was a prediction, and it was wrong: terms on
    the plaquettes that mix the gauges of two cells were left out), but the
    sums over the closed lattice agree;
 g. constant abelian flux (1, 1) on 4^4: q(n), D(n) / 2 pi and (W + P) / 2 pi
    are the same at every site and their sums go to 2; with (1, -1) to -2;
 h. the instanton of su2charge_reference.py on 4^4 (centre of a hypercube):
    with the size 1.2 the three sums are near 1, with the size 0.7 near 0.
    (The volumes are those of the faces, so these sums do not show the integer
    of Luescher's construction; see i and j.);
 i. the size at which the construction of Luescher is not defined: the element
    l(y_beta, y_gamma) of (3.17), on the cube {n + 1, 1} in the gauge of the
    cell n that holds the centre, is -1 at one point of the square for
    rho = 0.907698 (centre of the hypercube) and rho = 0.827559 (centre
    (1.7, 1.6, 1.55, 1.8)).  The phase of Eq. (49) of that hypercube is then pi
    within the accuracy of the integration in the first case (it passes pi
    between 0.90771 and 0.90781, su2instanton_reference.py) and pi - 0.02 in
    the second (it passes pi near 0.82495, su2axes_reference.py);
 j. for the second centre, the volume that S sweeps on that cube, computed as
    an integral over the cube on a mesh that is graded towards the point of i:
    it agrees with the value from the faces above rho = 0.827559 and is lower
    by 2 pi^2 below, so X changes by 2 pi there and the density of that
    hypercube by 1, while Eq. (49) is continuous.

Not checked: the sum of q(n) inside the window between the two sizes of i by
integrals over the cubes; fields with plaquettes as close to 1 as the bound of
Abe et al. asks (the weakest field here has link angles up to 0.1); rough
fields (with link angles up to 1.0, D and W + P of the one hypercube looked at
still differ by 0.013 x 2 pi, modulo 2 pi, at N = 16); plaquettes interpolated
in the second way; SU(N); B_p != 0.

With the argument long: the three sums for the instanton at more sizes and with
N = 8, the flux on 3^4, and the rough field (about 3 minutes in all); nothing
is asserted there.

Run:  python3 reference/su2luescher_reference.py      (about 40 seconds)
      python3 reference/su2luescher_reference.py long
"""

import itertools
import math
import sys

import su2charge_reference as chg
import su2instanton_reference as ins
import su2interpolation_reference as su2
import su2saddle_reference as sad
from su2interpolation_reference import ONE, axis_angle, dist, g_plus, qinv, qmul, qprod

DIRS = (1, 2, 3, 4)
TWO_PI = 2 * math.pi
EPS1 = {1: 1, 2: -1, 3: 1, 4: -1}      # eps_{mu al be ga}, al < be < ga the other directions
# the corners s_0 .. s_7 of a cube in the coordinates (y_al, y_be, y_ga), Fig. 2 of Abe et al.
CORNER = {0: (0, 0, 0), 1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1),
          4: (1, 1, 1), 5: (1, 0, 1), 6: (1, 1, 0), 7: (0, 1, 1)}
EDGES = [(0, 1), (0, 2), (0, 3), (1, 5), (1, 6), (2, 6), (2, 7), (3, 5), (3, 7), (5, 4), (6, 4), (7, 4)]


# ------------------------------------------------------------ small helpers

def qpow(u, y):
    """u^y with the angle of u in [0, pi); g_plus raises at u = -1"""
    return g_plus(u, y)


def perm_sign(p):
    sign = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sign = -sign
    return sign


def others(*used):
    return tuple(d for d in DIRS if d not in used)


def shift(x, z, sign=1):
    return tuple(a + sign * b for a, b in zip(x, z))


def unitvec(mu):
    return tuple(1 if i == mu - 1 else 0 for i in range(4))


def cell_ops(grid, i, j):
    """the mean and the two differences of a function on one cell of a square grid"""
    a, b, c, d = grid[i][j], grid[i + 1][j], grid[i][j + 1], grid[i + 1][j + 1]
    mean = tuple((a[t] + b[t] + c[t] + d[t]) / 4 for t in range(4))
    d1 = tuple((b[t] + d[t] - a[t] - c[t]) / 2 for t in range(4))
    d2 = tuple((c[t] + d[t] - a[t] - b[t]) / 2 for t in range(4))
    return mean, d1, d2


def two_form(a_grid, b_grid, size):
    """int over the unit square of tr[A d_1(A^-1) B^-1 d_2 B] - tr[A d_2(A^-1) B^-1 d_1 B], midpoint rule"""
    ai_grid = [[qinv(q) for q in row] for row in a_grid]
    bi_grid = [[qinv(q) for q in row] for row in b_grid]
    total = 0.0
    for i in range(size):
        for j in range(size):
            am = cell_ops(a_grid, i, j)[0]
            _, ai1, ai2 = cell_ops(ai_grid, i, j)
            bim = cell_ops(bi_grid, i, j)[0]
            _, b1, b2 = cell_ops(b_grid, i, j)
            total += 2 * (qprod(am, ai1, bim, b2)[0] - qprod(am, ai2, bim, b1)[0])
    return total


def swept_volume(fun, size, base=None):
    """int over the unit cube of l_1 . (l_2 x l_3) for fun^-1 d fun = i l . sigma, from the six faces:
    the volume form of the unit S^3 is d[F(theta) dOmega] around the point base.  Defined up to a
    multiple of 2 pi^2 (the volume of S^3)"""
    ts = [i / size for i in range(size + 1)]
    grids = {}
    for axis in range(3):
        for s in (0, 1):
            def point(y1, y2, axis=axis, s=s):
                c = [y1, y2]
                c.insert(axis, float(s))
                return fun(*c)
            grids[axis, s] = [[point(y1, y2) for y2 in ts] for y1 in ts]
    if base is None:
        total = [0.0] * 4
        for grid in grids.values():
            for row in grid:
                for q in row:
                    for t in range(4):
                        total[t] += q[t]
        norm = math.sqrt(sum(t * t for t in total))
        base = tuple(t / norm for t in total)
    inverse = qinv(base)
    volume = 0.0
    for (axis, s), grid in grids.items():
        polar = [[axis_angle(qmul(q, inverse)) for q in row] for row in grid]
        part = 0.0
        for i in range(size):
            for j in range(size):
                for tri in (((i, j), (i + 1, j), (i + 1, j + 1)), ((i, j), (i + 1, j + 1), (i, j + 1))):
                    pts = [polar[a][b] for a, b in tri]
                    if any(p[1] is None for p in pts):
                        continue
                    part += sum(sad.volume_density(p[0]) for p in pts) / 3 * sad.solid_angle(*[p[1] for p in pts])
        volume += (1, -1, 1)[axis] * (2 * s - 1) * part
    return volume


def swept_volume_inside(fun, ta, tb, tc):
    """the same integral by the midpoint rule on the cells of a mesh (no multiple of 2 pi^2 is lost)"""
    grid = [[[fun(a, b, c) for c in tc] for b in tb] for a in ta]
    total = 0.0
    for i in range(len(ta) - 1):
        for j in range(len(tb) - 1):
            for k in range(len(tc) - 1):
                c = [grid[i + a][j + b][k + d] for a in (0, 1) for b in (0, 1) for d in (0, 1)]
                mean = tuple(sum(q[t] for q in c) / 8 for t in range(4))
                d1 = tuple(sum(c[4 + r][t] - c[r][t] for r in range(4)) / 4 for t in range(4))
                d2 = tuple(sum(c[r + 2][t] - c[r][t] for r in (0, 1, 4, 5)) / 4 for t in range(4))
                d3 = tuple(sum(c[r + 1][t] - c[r][t] for r in (0, 2, 4, 6)) / 4 for t in range(4))
                inverse = sad.general_inverse(mean)
                l1, l2, l3 = qmul(inverse, d1)[1:], qmul(inverse, d2)[1:], qmul(inverse, d3)[1:]
                total += sad.dot(l1, sad.cross(l2, l3))
    return total


def graded(y0, step=0.001, inner=12, growth=1.3):
    """points of [0, 1] that are close together around y0"""
    points = {y0, 0.0, 1.0}
    for sign in (-1, 1):
        distance, h, count = 0.0, step, 0
        while True:
            distance += h
            count += 1
            if count > inner:
                h *= growth
            y = y0 + sign * distance
            if y <= 1e-4 or y >= 1 - 1e-4:
                break
            points.add(y)
    return sorted(points)


# ------------------------------------------- the construction, Abe et al. Sec. 3

class Cube:
    """the cube f(m + upper mu, mu) with its links in the complete axial gauge of the cell c(m)"""

    def __init__(self, luescher, m, mu, upper):
        self.dirs = others(mu)
        base = unitvec(mu) if upper else (0, 0, 0, 0)

        def offset(i):
            z = list(base)
            for d, c in zip(self.dirs, CORNER[i]):
                z[d - 1] += c
            return tuple(z)

        self.u = {}
        for i, j in EDGES:
            self.u[i, j] = luescher.link(m, offset(i), offset(j))
            self.u[j, i] = qinv(self.u[i, j])
        u = self.u
        self.p0372 = qprod(u[0, 3], u[3, 7], u[7, 2], u[2, 0])
        self.p1546 = qprod(u[1, 5], u[5, 4], u[4, 6], u[6, 1])
        self.p0351 = qprod(u[0, 3], u[3, 5], u[5, 1], u[1, 0])
        self.p2746 = qprod(u[2, 7], u[7, 4], u[4, 6], u[6, 2])
        self._fghk, self._l = {}, {}

    def fghk(self, yg):
        """f, g, h, k of (3.17), and three powers of links"""
        if yg not in self._fghk:
            u = self.u
            a03, a15, a27, a64 = qpow(u[0, 3], yg), qpow(u[1, 5], yg), qpow(u[2, 7], yg), qpow(u[6, 4], yg)
            f = qprod(qinv(a03), qpow(self.p0372, yg), u[0, 2], a27)
            g = qprod(qinv(a15), qpow(self.p1546, yg), u[1, 6], a64)
            h = qprod(qinv(a03), qpow(self.p0351, yg), u[0, 1], a15)
            k = qprod(qinv(a27), qpow(self.p2746, yg), u[2, 6], a64)
            self._fghk[yg] = (f, g, h, k, a03, a15, a27)
        return self._fghk[yg]

    def l(self, yb, yg):
        if (yb, yg) not in self._l:
            f, g, h, k = self.fghk(yg)[:4]
            self._l[yb, yg] = qprod(qinv(qpow(f, yb)), qpow(qprod(f, k, qinv(g), qinv(h)), yb), h, qpow(g, yb))
        return self._l[yb, yg]

    def interpolation(self, ya, yb, yg):
        """S of (3.17)"""
        terms = self.fghk(yg)
        return qprod(terms[4], qpow(terms[0], yb), qpow(self.l(yb, yg), ya))

    def plaquette(self, index, y1, yg):
        """P of (3.18) on the far face in the direction dirs[index] (0: alpha, 1: beta); y1 is the other
        of y_alpha, y_beta"""
        f, g, h, k, a03, a15, a27 = self.fghk(yg)
        return qmul(a15, qpow(g, y1)) if index == 0 else qmul(a27, qpow(k, y1))

    def line(self, index, y1, yg):
        """R of (3.19) on that face: S P^-1"""
        if index == 0:
            return qmul(self.interpolation(1.0, y1, yg), qinv(self.plaquette(0, y1, yg)))
        return qmul(self.interpolation(y1, 1.0, yg), qinv(self.plaquette(1, y1, yg)))


class Luescher:
    def __init__(self, field, order=(4, 3, 2, 1)):
        self.field, self.order = field, order
        self._w, self._cube, self._x = {}, {}, {}

    def transporter(self, m, z):
        """w^m at the corner m + z, (3.5)"""
        key = (self.field.at(m), z)
        if key not in self._w:
            out, position = ONE, self.field.at(m)
            for mu in self.order:
                if z[mu - 1]:
                    out = qmul(out, self.field.link(position, mu))
                    position = self.field.step(position, mu)
            self._w[key] = out
        return self._w[key]

    def link(self, m, zx, zy):
        """u^m_xy for the corners x = m + zx, y = m + zy, (3.6)"""
        d = [b - a for a, b in zip(zx, zy)]
        mu = [i for i, t in enumerate(d) if t][0] + 1
        if d[mu - 1] == 1:
            return qprod(self.transporter(m, zx), self.field.link(shift(m, zx), mu), qinv(self.transporter(m, zy)))
        return qinv(self.link(m, zy, zx))

    def cube(self, m, mu, upper):
        key = (self.field.at(m), mu, upper)
        if key not in self._cube:
            self._cube[key] = Cube(self, self.field.at(m), mu, upper)
        return self._cube[key]

    def transition(self, n, mu, ya, yb, yg):
        """v_{n,mu} on the cube f(n, mu), (3.14); v_{n,mu}(n) is the link from n - mu to n"""
        m = shift(n, unitvec(mu), -1)
        return qprod(qinv(self.cube(m, mu, True).interpolation(ya, yb, yg)), self.field.link(m, mu),
                     self.cube(n, mu, False).interpolation(ya, yb, yg))

    def transition_at(self, n, mu, coords):
        d = others(mu)
        return self.transition(n, mu, coords[d[0]], coords[d[1]], coords[d[2]])

    def density_terms(self, n, size):
        """the volume term and the plaquette term of q(n), (4.2)"""
        ts = [i / size for i in range(size + 1)]
        volume = 0.0
        for mu in DIRS:
            def fun(ya, yb, yg, mu=mu):
                return self.transition(n, mu, ya, yb, yg)
            volume += EPS1[mu] * swept_volume(fun, size, base=fun(0.0, 0.0, 0.0))
        plaquettes = 0.0
        for mu in DIRS:
            nm = shift(n, unitvec(mu), -1)
            for nu in others(mu):
                r, s = others(mu, nu)
                a_grid = [[self.transition_at(n, mu, {nu: 0.0, r: y1, s: y2}) for y2 in ts] for y1 in ts]
                b_grid = [[self.transition_at(nm, nu, {mu: 1.0, r: y1, s: y2}) for y2 in ts] for y1 in ts]
                plaquettes += perm_sign((mu, nu, r, s)) * two_form(a_grid, b_grid, size)
        return -volume / (2 * math.pi ** 2), -plaquettes / (8 * math.pi ** 2)

    def density(self, n, size):
        return sum(self.density_terms(n, size))

    def boundary_term(self, m, mu, upper, size):
        """X^(m) of the cube f(m + upper mu, mu), Eq. (74) of Zhang and Chen"""
        key = (self.field.at(m), mu, upper, size)
        if key not in self._x:
            cube = self.cube(m, mu, upper)
            ts = [i / size for i in range(size + 1)]
            value = EPS1[mu] * swept_volume(cube.interpolation, size) / math.pi
            for index in (0, 1):
                nu = cube.dirs[index]
                r, s = tuple(d for d in cube.dirs if d != nu)
                p_grid = [[cube.plaquette(index, y1, yg) for yg in ts] for y1 in ts]
                r_grid = [[cube.line(index, y1, yg) for yg in ts] for y1 in ts]
                value += perm_sign((mu, nu, r, s)) * two_form(p_grid, r_grid, size) / (4 * math.pi)
            self._x[key] = value
        return self._x[key]

    def hypercube(self, m, size):
        """D(m), Eq. (64) of Zhang and Chen"""
        return sum(self.boundary_term(m, mu, True, size) - self.boundary_term(m, mu, False, size) for mu in DIRS)

    def regrouped(self, n, size):
        """sum_mu [X^(n-mu)(f(n, mu)) - X^(n)(f(n, mu))] / 2 pi: what q(n) is not"""
        return sum(self.boundary_term(shift(n, unitvec(mu), -1), mu, True, size)
                   - self.boundary_term(n, mu, False, size) for mu in DIRS) / TWO_PI


# ------------------------------------------------------------- the fields

def saddle(field, n, size):
    return sum(sad.saddle_terms(field, n, DIRS, size))


def abelian_field(dims):
    """links exp(i a sigma_3) with a_mu(x) = sum_nu B_mu,nu x_nu (not periodic: used away from the seam)"""
    links = {(x, mu): su2.qexp(sum(sad.abelian_angle(mu, nu) * x[nu - 1] for nu in DIRS), (0.0, 0.0, 1.0))
             for x in su2.sites(dims) for mu in DIRS}
    return sad.Cached(dims, links, {})


def instanton(rho, centre=None):
    """the instanton of charge +1 on 4^4; centre None is the centre of the hypercube (1, 1, 1, 1)"""
    field = chg.instanton_field(4, rho, -1) if centre is None else ins.field(4, centre, rho, -1)
    return sad.Cached(field.dims, field.links, {})


def lattice_sums(field, size):
    """the sums of q(n), of D(m) / 2 pi and of (W + P) / 2 pi, and Q_s"""
    lue, every = Luescher(field), su2.sites(field.dims)
    wp = [saddle(field, n, size) for n in every]
    return (sum(lue.density(n, size) for n in every), sum(lue.hypercube(n, size) for n in every) / TWO_PI,
            sum(wp) / TWO_PI, sum(sad.wrap(x) for x in wp) / TWO_PI)


def closest(rho, centre, start=(0.53, 0.6), rounds=12):
    """the smallest 1 + cos of l(y_be, y_ga) on the cube {(1,1,1,1) + 1, 1} in the gauge of the cell
    (1,1,1,1), by repeated 9 x 9 grids around the best point; and that point"""
    cube = Luescher(instanton(rho, centre)).cube((1, 1, 1, 1), 1, True)
    yb0, yg0 = start
    half, best = 0.4, None
    for _ in range(rounds):
        candidates = []
        for i in range(-4, 5):
            for j in range(-4, 5):
                yb = min(1.0, max(0.0, yb0 + half * i / 4))
                yg = min(1.0, max(0.0, yg0 + half * j / 4))
                candidates.append((1.0 + cube.l(yb, yg)[0], yb, yg))
        best = min(candidates)
        yb0, yg0 = best[1], best[2]
        half /= 2.5
    return best


def golden(fun, low, high, tol=2e-7):
    ratio = (math.sqrt(5) - 1) / 2
    c, d = high - ratio * (high - low), low + ratio * (high - low)
    fc, fd = fun(c), fun(d)
    while high - low > tol:
        if fc < fd:
            high, d, fd = d, c, fc
            c = high - ratio * (high - low)
            fc = fun(c)
        else:
            low, c, fc = c, d, fd
            d = low + ratio * (high - low)
            fd = fun(d)
    return (low + high) / 2


def extrapolated_phase(rho, centre):
    """W + P of the hypercube (1, 1, 1, 1) from 8 and 16 intervals, as a number near pi"""
    field = instanton(rho, centre)
    coarse, fine = (saddle(field, (1, 1, 1, 1), size) % TWO_PI for size in (8, 16))
    return (4 * fine - coarse) / 3


# ------------------------------------------------------------------ checks

def main(long_run):
    centre_cell = (1, 1, 1, 1)

    # a. the properties that Abe et al. state
    field = sad.first_kind(1.0)
    lue = Luescher(field)
    worst = {"corners": 0.0, "cocycle": 0.0, "v4": 0.0, "R_beta": 0.0, "R_alpha": 0.0}
    values = [0.0, 0.3, 0.5, 0.85, 1.0]
    for n in su2.sites(field.dims):
        for mu in DIRS:
            for upper in (False, True):
                cube = lue.cube(n, mu, upper)
                u = cube.u
                want = {0: ONE, 1: u[0, 1], 2: u[0, 2], 3: u[0, 3], 4: qprod(u[0, 3], u[3, 7], u[7, 4]),
                        5: qprod(u[0, 3], u[3, 5]), 6: qprod(u[0, 2], u[2, 6]), 7: qprod(u[0, 3], u[3, 7])}
                for i, c in CORNER.items():
                    worst["corners"] = max(worst["corners"], dist(cube.interpolation(*map(float, c)), want[i]))
                for yg in values:
                    worst["R_beta"] = max(worst["R_beta"], dist(cube.line(1, 0.2, yg), cube.line(1, 0.9, yg)))
                    loop = qprod(qpow(cube.p0372, yg), u[0, 2], qpow(cube.p2746, yg), u[2, 6], u[6, 1],
                                 qpow(qprod(u[1, 6], u[6, 4], u[4, 5], u[5, 1]), yg), u[1, 0],
                                 qpow(qprod(u[0, 1], u[1, 5], u[5, 3], u[3, 0]), yg))
                    for yb in values:
                        formula = qprod(qpow(loop, yb), qpow(cube.p0351, yg), u[0, 1])
                        worst["R_alpha"] = max(worst["R_alpha"], dist(cube.line(0, yb, yg), formula))
        for y in itertools.product(values, repeat=3):
            worst["v4"] = max(worst["v4"], dist(lue.transition(n, 4, *y), lue.transition(n, 4, 0.0, 0.0, 0.0)))
        for mu in DIRS:
            for nu in others(mu):
                r, s = others(mu, nu)
                for y1, y2 in itertools.product(values, repeat=2):
                    c = {r: y1, s: y2}
                    product = qprod(lue.transition_at(shift(n, unitvec(nu), -1), mu, {**c, nu: 1.0}),
                                    lue.transition_at(n, nu, {**c, mu: 0.0}),
                                    qinv(lue.transition_at(n, mu, {**c, nu: 0.0})),
                                    qinv(lue.transition_at(shift(n, unitvec(mu), -1), nu, {**c, mu: 1.0})))
                    worst["cocycle"] = max(worst["cocycle"], dist(product, ONE))
    print("a. field of the tests with link angles up to 1.0 (2^4), all cells and cubes, 5 values of each coordinate:")
    print("   largest deviation of S at the corners (3.15) %.1e, of the cocycle condition (3.16) %.1e, of v_{n,4} from "
          "a constant %.1e," % (worst["corners"], worst["cocycle"], worst["v4"]))
    print("   of R_beta at two values of y_alpha %.1e, of R_alpha from (3.20) %.1e"
          % (worst["R_beta"], worst["R_alpha"]))
    assert max(worst.values()) < 1e-12

    # b. gauge invariance
    gauge = {x: su2.test_gauge(x) for x in su2.sites(field.dims)}
    change = 0.0
    for strength in (0.3, 1.0):
        field = sad.first_kind(strength)
        lue, moved = Luescher(field), Luescher(field.transformed(gauge))
        for n in ((0, 0, 0, 0), (1, 0, 1, 1), (1, 1, 1, 0)):
            before, after = lue.density_terms(n, 4), moved.density_terms(n, 4)
            change = max(change, abs(before[0] - after[0]), abs(before[1] - after[1]))
    print("b. the two terms of q(n) at three sites, link angles up to 0.3 and 1.0, N = 4: largest change under a gauge "
          "transformation %.1e" % change)
    assert change < 1e-12

    # c. constant abelian plaquette angles
    field = abelian_field((4, 4, 4, 4))
    lue = Luescher(field)
    f = {(a, b): sad.abelian_angle(b, a) - sad.abelian_angle(a, b) for a, b in itertools.combinations(DIRS, 2)}
    limit = (f[1, 2] * f[3, 4] - f[1, 3] * f[2, 4] + f[1, 4] * f[2, 3]) / (2 * math.pi ** 2)
    errors = []
    for size in (2, 4, 8):
        volume, plaquettes = lue.density_terms(centre_cell, size)
        errors.append((volume, volume + plaquettes - limit, lue.hypercube(centre_cell, size) / TWO_PI - limit,
                       saddle(field, centre_cell, size) / TWO_PI - limit))
    print("c. constant abelian plaquette angles, (f12 f34 - f13 f24 + f14 f23) / (2 pi^2) = %.12f; N = 2, 4, 8:" % limit)
    print("   q - limit %+.2e, %+.2e, %+.2e (volume terms %.0e); D / 2 pi - limit %+.2e, %+.2e, %+.2e; "
          "(W + P) / 2 pi - limit %+.2e, %+.2e, %+.2e"
          % (errors[0][1], errors[1][1], errors[2][1], max(abs(e[0]) for e in errors),
             errors[0][2], errors[1][2], errors[2][2], errors[0][3], errors[1][3], errors[2][3]))
    assert max(abs(e[0]) for e in errors) < 1e-12
    for column in (1, 2, 3):
        assert abs(errors[2][column]) < 2e-6
        assert 3.8 < errors[0][column] / errors[1][column] < 4.2 and 3.8 < errors[1][column] / errors[2][column] < 4.2

    # d, e, f. the field of the tests
    for strength, bound in ((0.1, 1e-5), (0.3, 5e-4)):
        field = sad.first_kind(strength)
        every = su2.sites(field.dims)
        first, second = Luescher(field), Luescher(field, order=(1, 2, 3, 4))
        rows, q1, wp, apart = [], {}, {}, 0.0
        for size in (4, 8, 16):
            wp = {n: saddle(field, n, size) for n in every}
            d1 = {n: first.hypercube(n, size) for n in every}
            d2 = {n: second.hypercube(n, size) for n in every}
            rows.append((max(abs(d1[n] - wp[n]) for n in every), max(abs(d2[n] - wp[n]) for n in every),
                         sum(d1.values()) / TWO_PI, sum(wp.values()) / TWO_PI))
            if size < 16:
                q1[size] = {n: first.density(n, size) for n in every}
                apart = max(abs(q1[size][n] - d1[n] / TWO_PI) for n in every)
        q2 = {n: second.density(n, 8) for n in every}
        regroup = [max(abs(q1[size][n] - first.regrouped(n, size)) for n in every) for size in (4, 8)]
        order = max(abs(q2[n] - q1[8][n]) for n in every)
        print("d. link angles up to %.1f, N = 4, 8, 16: largest |D - (W + P)| over the 16 hypercubes %.2e, %.2e, %.2e "
              "(largest |W + P| %.3f)" % (strength, rows[0][0], rows[1][0], rows[2][0], max(abs(x) for x in wp.values())))
        print("e. with the transporter along 1, 2, 3, 4: largest |D' - (W + P)| %.2e, %.2e, %.2e; largest |q' - q| "
              "%.2e (N = 8; largest |q| %.2e)" % (rows[0][1], rows[1][1], rows[2][1], order,
                                                  max(abs(x) for x in q1[8].values())))
        print("f. largest |q - regrouping| %.3e, %.3e (N = 4, 8), largest |q - D / 2 pi| %.2e (N = 8); sums over the "
              "lattice at N = 8: q %+.1e, D / 2 pi %+.1e, (W + P) / 2 pi %+.1e"
              % (regroup[0], regroup[1], apart, sum(q1[8].values()), rows[1][2], rows[1][3]))
        assert rows[2][0] < bound and rows[2][0] < rows[1][0] < rows[0][0]
        assert rows[2][1] < 10 * bound and rows[2][1] < rows[1][1] < rows[0][1]
        assert order > 10 * rows[2][1] and apart > 10 * rows[1][0]
        assert regroup[1] > 10 * rows[1][0] and abs(regroup[0] - regroup[1]) < 0.05 * regroup[1]
        assert abs(sum(q1[8].values())) < 3e-4 and abs(rows[1][2]) < 3e-4 and abs(rows[1][3]) < 3e-4
    second = Luescher(sad.first_kind(0.3), order=(1, 2, 3, 4))
    worst = 0.0
    for n in su2.sites((2, 2, 2, 2)):
        for mu in DIRS:
            for nu in others(mu):
                r, s = others(mu, nu)
                for y1, y2 in ((0.3, 0.25), (0.8, 0.6)):
                    c = {r: y1, s: y2}
                    product = qprod(second.transition_at(shift(n, unitvec(nu), -1), mu, {**c, nu: 1.0}),
                                    second.transition_at(n, nu, {**c, mu: 0.0}),
                                    qinv(second.transition_at(n, mu, {**c, nu: 0.0})),
                                    qinv(second.transition_at(shift(n, unitvec(mu), -1), nu, {**c, mu: 1.0})))
                    worst = max(worst, dist(product, ONE))
    print("   the cocycle condition with the transporter along 1, 2, 3, 4: largest deviation %.1e" % worst)
    assert worst < 1e-12

    # g. constant flux on 4^4
    sample = [n for n in su2.sites((4, 4, 4, 4)) if all(c in (0, 3) for c in n)]
    for n34 in (1, -1):
        field = chg.flux_field(4, 1, n34)
        field = sad.Cached(field.dims, field.links, {})
        lue = Luescher(field)
        every = su2.sites(field.dims)
        q2 = [lue.density(n, 2) for n in every]
        d2 = [lue.hypercube(n, 2) / TWO_PI for n in every]
        w2 = [saddle(field, n, 2) / TWO_PI for n in every]
        q4 = [lue.density(n, 4) for n in sample]
        d4 = [lue.hypercube(n, 4) / TWO_PI for n in sample]
        w4 = [saddle(field, n, 4) / TWO_PI for n in sample]
        spread = max(max(v) - min(v) for v in (q2, d2, w2, q4, d4, w4))
        sums2 = [sum(v) for v in (q2, d2, w2)]
        sums4 = [256 * v[0] for v in (q4, d4, w4)]
        limits = [(4 * b - a) / 3 for a, b in zip(sums2, sums4)]
        print("g. flux (1, %d) on 4^4: q, D / 2 pi, (W + P) / 2 pi are the same at every site to %.0e (N = 2: all sites, "
              "N = 4: the 16 sites with coordinates 0 or 3);" % (n34, spread))
        print("   sums %.5f, %.5f, %.5f (N = 2), %.5f, %.5f, %.5f (N = 4), extrapolated %.5f, %.5f, %.5f"
              % tuple(sums2 + sums4 + limits))
        assert spread < 1e-9
        assert all(abs(v - 2 * n34) < 2e-4 for v in limits)

    # h. the instanton at the centre of a hypercube
    for rho, charge in ((1.2, 1), (0.7, 0)):
        sums = lattice_sums(instanton(rho), 4)
        print("h. instanton of the size %.1f on 4^4, N = 4: sum of q %.4f, of D / 2 pi %.4f, of (W + P) / 2 pi %.4f, "
              "Q_s %.4f" % ((rho,) + sums))
        assert all(abs(v - charge) < 0.03 for v in sums)

    # i. where the construction of Luescher is not defined
    found = {}
    for name, centre, low, high, size, phase_low, phase_high in (
            ("the centre of the hypercube (1, 1, 1, 1)", None, 0.89, 0.93, 0.907698, -0.01, 0.01),
            ("(1.7, 1.6, 1.55, 1.8)", (1.7, 1.6, 1.55, 1.8), 0.80, 0.85, 0.827559, 0.015, 0.03)):
        rho = golden(lambda r: closest(r, centre)[0], low, high)
        value, yb, yg = closest(rho, centre)
        near = closest(rho + 0.002, centre)[0], closest(rho - 0.002, centre)[0]
        phase = extrapolated_phase(rho, centre)
        found[name] = (rho, yb, yg)
        print("i. instanton at %s: 1 + cos of l is smallest at rho = %.6f, %.1e at (y_be, y_ga) = (%.5f, %.5f) "
              "(%.1e, %.1e at rho + 0.002, rho - 0.002);" % (name, rho, value, yb, yg, near[0], near[1]))
        print("   there pi - (W + P) of that hypercube = %+.4f (from 8 and 16 intervals)" % (math.pi - phase))
        assert abs(rho - size) < 3e-6 and value < 1e-9 and min(near) > 1e-5
        assert phase_low < math.pi - phase < phase_high

    # j. the volume on both sides of that size, for the second centre
    centre = (1.7, 1.6, 1.55, 1.8)
    rho, yb, yg = found["(1.7, 1.6, 1.55, 1.8)"]
    ta, tb, tc = [i / 16 for i in range(17)], graded(yb), graded(yg)
    jumps = []
    for step in (0.0015, -0.0015):
        cube = Luescher(instanton(rho + step, centre)).cube(centre_cell, 1, True)
        inside = swept_volume_inside(cube.interpolation, ta, tb, tc)
        faces = swept_volume(cube.interpolation, 16)
        jumps.append((inside - faces) / (2 * math.pi ** 2))
        print("j. rho = %.6f: volume swept by S on the cube, as an integral over the cube (%d x %d x %d points) %+.4f, "
              "from the faces %+.4f; difference / 2 pi^2 = %+.4f"
              % (rho + step, len(ta), len(tb), len(tc), inside, faces, jumps[-1]))
    assert abs(jumps[0]) < 0.03 and abs(jumps[1] + 1) < 0.03

    if long_run:
        print("long: the instanton at the centre of the hypercube, N = 4: rho, sum of q, of D / 2 pi, Q_s")
        for rho in (2.0, 1.5, 1.0, 0.95, 0.908, 0.906, 0.9, 0.8, 0.5, 0.3):
            sums = lattice_sums(instanton(rho), 4)
            print("   %.3f  %+.4f  %+.4f  %+.4f" % (rho, sums[0], sums[1], sums[3]))
        for centre, rho in ((None, 0.907698), ((1.7, 1.6, 1.55, 1.8), 0.827559)):
            field = instanton(rho, centre)
            coarse, fine = (saddle(field, centre_cell, size) % TWO_PI for size in (16, 32))
            print("long: centre %s, rho = %.6f: pi - (W + P) from 16 and 32 intervals %+.5f"
                  % (centre, rho, math.pi - (4 * fine - coarse) / 3))
        print("long: the size 1.2 with N = 8: sum of q %.5f, of D / 2 pi %.5f, of (W + P) / 2 pi %.5f, Q_s %.5f"
              % lattice_sums(instanton(1.2), 8))
        field = chg.flux_field(3, 1, 1)
        field = sad.Cached(field.dims, field.links, {})
        for size in (2, 4):
            print("long: flux (1, 1) on 3^4, N = %d: sum of q %.5f, of D / 2 pi %.5f, of (W + P) / 2 pi %.5f, Q_s %.5f"
                  % ((size,) + lattice_sums(field, size)))
        field = sad.first_kind(1.0)
        lue = Luescher(field)
        for size in (4, 8, 16):
            n = (1, 0, 0, 1)
            apart = (lue.hypercube(n, size) - saddle(field, n, size)) / TWO_PI
            print("long: link angles up to 1.0, hypercube %s, N = %d: (D - (W + P)) / 2 pi modulo 1 = %+.4f"
                  % (n, size, apart - round(apart)))

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long")
