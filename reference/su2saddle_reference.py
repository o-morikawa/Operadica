"""
Reference for the saddle point of the Chern-Simons phase around a hypercube
of Zhang and Chen, arXiv:2411.07195 (version 4), Eq. (49) (SU2SaddleTerms and
SU2SaddlePhase of Operadica`NonAbelian`), on top of
su2interpolation_reference.py, which has the lines R and T.

For the hypercube {n, {1, 2, 3, 4}} and x on the boundary of the cube
c(n + 1, 1),

  (d alpha^(0))_h mod 2 pi = W + P,
  W = -(eps^{1 mu nu rho} / 12 pi) int_{c(n+1,1)} d^3x
        tr[(T^-1 d_mu T) (T^-1 d_nu T) (T^-1 d_rho T)],
  P = -(eps^{1 mu nu rho} / 4 pi) int_{p(n+1+mu,1,mu)} d^2x
        tr{T^-1 [A d_nu B d_rho C^-1 + d_nu A B d_rho C^-1 + d_nu A d_rho B C^-1]},
  A = R_{n,1;mu}(x - 1), B = R_{n+mu,mu;1}(x), C = R_{n+1,1;mu}(x),
  T = A B C^-1 on the face x_mu = n_mu + 1.

How the two terms are computed here, with n intervals in every direction
(n even, so that the kinks of the interpolation at 1/2 are on grid lines):

  W  eps^{1 mu nu rho} tr[L_mu L_nu L_rho] = 12 l_2 . (l_3 x l_4) for
     L_mu = T^-1 d_mu T = i l_mu . sigma, and l is an orthonormal frame of the
     unit S^3 (l = da at T = 1 for T = a0 + i a . sigma).  So W is -(1/pi)
     times the oriented volume that the image of the boundary of the cube
     encloses; SU(2) has the volume 2 pi^2, which gives 2 pi.  With
     T g0^-1 = cos(th) + i sin(th) (m . sigma) the volume form is
     d[F(th) dOmega(m)], F(th) = (th - sin th cos th) / 2, so the volume is
     the sum over the six faces, with the outward orientation, of
     int F(th) m . (d_1 m x d_2 m).  Each cell of a face is cut into two
     triangles, and a triangle gives the mean of F at its three vertices times
     the solid angle of the three directions m.  The base point g0 is the
     normalized sum of all values of T on the grid; it changes like T under a
     gauge transformation, so W does not change.  F is flat at th = pi, where
     m is not defined, so a surface that passes there changes W by 2 pi only.
  P  the face mu = 4 gives nothing (A and C are links).  On a cell, the four
     corner values give the mean and the two differences of A, B and C^-1.

Checked here:
 a. links exp(i a sigma_3) with constant plaquette angles f_ab: W = 0 and
    P -> (f_12 f_34 - f_13 f_24 + f_14 f_23) / pi, with an error that falls
    as 1 / n^2 (the limit was derived by hand before computing; it is
    2 pi x (1 / 4 pi^2) f ^ f, with the sign fixed by the order 1, 2, 3, 4);
 b. W and P are each unchanged by a gauge transformation, to rounding at a
    fixed n;
 c. W with the corner n + 1 as the base point differs from W with the mean
    by a term that falls as 1 / n^2;
 d. Eq. (53): the sum of W + P over the 16 hypercubes of the periodic 2^4
    lattice goes to 0 mod 2 pi, for the field of the tests with link angles
    up to 1.0 and up to 1.6 and all plaquettes interpolated in the first way
    (the sums of W and of P are each of order 1 for the second field);
 e. one small hypercube of side a in a smooth non-abelian field
    A_mu(x) = (c_mu + M_mu,nu x_nu) . sigma, with the links
    P exp(i int A) for the line from x + mu to x: W + P over
    (1 / 4 pi) int tr(F ^ F), F = dA - i A ^ A (Eq. (1) of the paper), goes to
    1 as a -> 0, for A and for -A; W + P for A over the integral for -A does
    not (the term 2 i tr(dA ^ A ^ A) has the other sign for -A).  With every
    link transposed and the sign of W changed, which is what a reading of the
    paper with all products in the other order computes, the result goes to
    the integral for -A: the comparison tells the two readings apart;
 f. plaquettes interpolated in the second way: for the first field of d with
    one link multiplied by -1 and the six plaquettes around it interpolated
    in the second way, k = (0, 0, 1), the sum over the lattice falls with n
    (it is not yet small at n = 32);
 g. the numbers of the tests.

With the argument long, the sums of d and f are also printed for finer
grids and for rougher fields (about 5 minutes in all); nothing is asserted
there.

Run:  python3 reference/su2saddle_reference.py      (about 20 seconds)
"""

import itertools
import math
import random
import sys

import su2interpolation_reference as su2
from su2interpolation_reference import ONE, axis_angle, qexp, qinv, qmul, qprod

DIMS = (2, 2, 2, 2)
DIRS = (1, 2, 3, 4)
ORIGIN = (0, 0, 0, 0)
SIGN = (1, -1, 1)        # eps^{1 mu nu rho} for mu = 2, 3, 4 and nu < rho


class Cached(su2.Field):
    """the field, with the loops of the plaquettes and of the cubes kept by their arguments"""

    def __init__(self, dims, links, labels):
        super().__init__(dims, links, labels)
        self._loop, self._cube = {}, {}

    def loop(self, m, a, b, y):
        key = (self.at(m), a, b, y)
        if key not in self._loop:
            self._loop[key] = super().loop(m, a, b, y)
        return self._loop[key]

    def cube_loop(self, n, dirs, y):
        key = (self.at(n), tuple(dirs), y)
        if key not in self._cube:
            self._cube[key] = super().cube_loop(n, dirs, y)
        return self._cube[key]

    def transformed(self, w):
        moved = super().transformed(w)
        return Cached(moved.dims, moved.links, moved.labels)


def qadd(*qs):
    return tuple(sum(c) for c in zip(*qs))


def qscale(c, q):
    return tuple(c * t for t in q)


def general_inverse(q):
    """the inverse of a real multiple of an element of SU(2)"""
    norm2 = sum(t * t for t in q)
    return (q[0] / norm2, -q[1] / norm2, -q[2] / norm2, -q[3] / norm2)


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def cross(p, q):
    return (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])


def volume_density(th):
    return (th - math.sin(th) * math.cos(th)) / 2


def solid_angle(n1, n2, n3):
    x = 1 + dot(n1, n2) + dot(n2, n3) + dot(n3, n1)
    y = dot(n1, cross(n2, n3))
    if abs(y) < 1e-12 and x < 1e-12:
        return 0.0
    return 2 * math.atan2(y, x)


def face_grids(field, n, dirs, size):
    """T on the six faces of c(n + d1, d1), and A, B, C on the three faces x_mu = n_mu + 1, on the grid i / size"""
    d1, inner = dirs[0], tuple(dirs[1:])
    ts = [i / size for i in range(size + 1)]
    faces, lines = {}, {}
    for mu in inner:
        rest = tuple(d for d in inner if d != mu)
        faces[(mu, 0)] = [[field.cube_line(n, (d1,) + rest, d1, y1, y2) for y2 in ts] for y1 in ts]
        a_grid, b_grid, c_grid = [], [], []
        for y1 in ts:
            a_row, b_row, c_row = [], [], []
            for y2 in ts:
                coords = {mu: 1.0, rest[0]: y1, rest[1]: y2}
                yb, yg = coords[inner[1]], coords[inner[2]]
                a_row.append(field.cube_line(n, inner, mu, yb, yg))
                b_row.append(field.cube_line(field.step(n, mu), (d1,) + rest, d1, y1, y2))
                c_row.append(field.cube_line(field.step(n, d1), inner, mu, yb, yg))
            a_grid.append(a_row)
            b_grid.append(b_row)
            c_grid.append(c_row)
        lines[mu] = (a_grid, b_grid, c_grid)
        faces[(mu, 1)] = [[qprod(a_grid[i][j], b_grid[i][j], qinv(c_grid[i][j])) for j in range(size + 1)]
                          for i in range(size + 1)]
    return faces, lines


def mean_point(faces, inner):
    total = (0.0, 0.0, 0.0, 0.0)
    for grid in faces.values():
        for row in grid:
            total = qadd(total, *row)
    norm = math.sqrt(sum(t * t for t in total))
    return faces[(inner[0], 0)][0][0] if norm < 1e-9 else qscale(1 / norm, total)


def first_term(faces, inner, size, base):
    total = 0.0
    for (mu, s), grid in faces.items():
        polar = [[axis_angle(qmul(t, qinv(base))) for t in row] for row in grid]
        part = 0.0
        for i in range(size):
            for j in range(size):
                for tri in (((i, j), (i + 1, j), (i + 1, j + 1)), ((i, j), (i + 1, j + 1), (i, j + 1))):
                    pts = [polar[a][b] for a, b in tri]
                    if any(p[1] is None for p in pts):
                        continue
                    part += sum(volume_density(p[0]) for p in pts) / 3 * solid_angle(*[p[1] for p in pts])
        total += SIGN[inner.index(mu)] * (2 * s - 1) * part
    return -total / math.pi


def second_term(lines, inner, size):
    total = 0.0
    for k, mu in enumerate(inner[:2]):
        a_grid, b_grid, c_grid = lines[mu]
        ci_grid = [[qinv(c) for c in row] for row in c_grid]
        part = 0.0
        for i in range(size):
            for j in range(size):
                def mean(g):
                    return qscale(0.25, qadd(g[i][j], g[i + 1][j], g[i][j + 1], g[i + 1][j + 1]))

                def d1(g):
                    return qscale(0.5, qadd(g[i + 1][j], g[i + 1][j + 1], qscale(-1, g[i][j]), qscale(-1, g[i][j + 1])))

                def d2(g):
                    return qscale(0.5, qadd(g[i][j + 1], g[i + 1][j + 1], qscale(-1, g[i][j]), qscale(-1, g[i + 1][j])))

                am, bm, cm = mean(a_grid), mean(b_grid), mean(ci_grid)
                tm = qprod(am, bm, cm)
                if sum(t * t for t in tm) < 1e-30:
                    continue
                x12 = qadd(qprod(am, d1(b_grid), d2(ci_grid)), qprod(d1(a_grid), bm, d2(ci_grid)),
                           qprod(d1(a_grid), d2(b_grid), cm))
                x21 = qadd(qprod(am, d2(b_grid), d1(ci_grid)), qprod(d2(a_grid), bm, d1(ci_grid)),
                           qprod(d2(a_grid), d1(b_grid), cm))
                part += 2 * qmul(general_inverse(tm), qadd(x12, qscale(-1, x21)))[0]
        total += SIGN[k] * part
    return -total / (4 * math.pi)


def saddle_terms(field, n, dirs, size, corner=False):
    """(W, P) of Eq. (49) for the hypercube {n, dirs} on the grid of size intervals"""
    faces, lines = face_grids(field, n, dirs, size)
    inner = tuple(dirs[1:])
    base = faces[(inner[0], 0)][0][0] if corner else mean_point(faces, inner)
    return first_term(faces, inner, size, base), second_term(lines, inner, size)


def wrap(angle):
    """into (-pi, pi]"""
    return angle - 2 * math.pi * math.ceil((angle - math.pi) / (2 * math.pi))


def lattice_sums(field, size):
    terms = [saddle_terms(field, n, DIRS, size) for n in su2.sites(DIMS)]
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


# ------------------------------------------------------------- the fields

def first_kind(strength):
    """the field of the tests of su2interpolation_reference.py with all plaquettes interpolated in the first way"""
    return Cached(DIMS, su2.test_field(DIMS, strength, lambda m, a, b: False).links, {})


def abelian_angle(mu, nu):
    return 0.25 * math.sin(1.7 * mu + 2.3 * nu)


def abelian_field():
    """links exp(i a sigma_3), a_mu(x) = sum_nu B_mu,nu x_nu; plaquette angles f_ab = B_b,a - B_a,b"""
    links = {(x, mu): qexp(sum(abelian_angle(mu, nu) * x[nu - 1] for nu in DIRS), (0.0, 0.0, 1.0))
             for x in su2.sites(DIMS) for mu in DIRS}
    return Cached(DIMS, links, {})


def flipped_field(strength, flips, direction):
    """first_kind(strength) with the links of flips multiplied by -1, and the plaquettes whose holonomy
    changes sign interpolated in the second way with the vector direction"""
    plain = first_kind(strength)
    links = dict(plain.links)
    for key in flips:
        links[key] = qscale(-1, links[key])
    changed = su2.Field(DIMS, links, {})
    labels = {(m, (a, b)): direction for m in su2.sites(DIMS) for a, b in itertools.combinations(DIRS, 2)
              if abs(plain.plaquette(m, a, b)[0] + changed.plaquette(m, a, b)[0]) < 1e-12}
    return Cached(DIMS, links, labels)


GAUSS3 = ((0.5 - math.sqrt(0.15), 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(0.15), 5 / 18))


class Smooth:
    """A_mu(x) = sign (c_mu + sum_nu M_mu,nu x_nu) . sigma"""

    def __init__(self, c, m, sign):
        self.c, self.m, self.sign = c, m, sign

    def alpha(self, mu, x):
        return tuple(self.sign * (self.c[mu][k] + sum(self.m[mu][nu][k] * x[nu] for nu in range(4)))
                     for k in range(3))

    def phi(self, mu, nu, x):
        """F_mu,nu = phi . sigma for F = dA - i A ^ A:  d_mu alpha_nu - d_nu alpha_mu + 2 alpha_mu x alpha_nu"""
        twice = cross(self.alpha(mu, x), self.alpha(nu, x))
        return tuple(self.sign * (self.m[nu][mu][k] - self.m[mu][nu][k]) + 2 * twice[k] for k in range(3))

    def density(self, x):
        """(1 / 4 pi) tr(F ^ F) / d^4x = (phi_12 . phi_34 - phi_13 . phi_24 + phi_14 . phi_23) / pi"""
        return (dot(self.phi(0, 1, x), self.phi(2, 3, x)) - dot(self.phi(0, 2, x), self.phi(1, 3, x))
                + dot(self.phi(0, 3, x), self.phi(1, 2, x))) / math.pi

    def integral(self, side):
        """over the hypercube [0, side]^4 (the density is a polynomial of degree 4: three Gauss points)"""
        total = 0.0
        for pts in itertools.product(GAUSS3, repeat=4):
            weight = side ** 4
            for p in pts:
                weight *= p[1]
            total += weight * self.density(tuple(side * p[0] for p in pts))
        return total

    def link(self, x, mu, side, steps=64):
        """the line from x + mu to x: the ordered exponential of i A along the link"""
        out = ONE
        for k in range(steps):
            s = 1 - (k + 0.5) / steps
            a = self.alpha(mu - 1, tuple(side * (c + (s if i == mu - 1 else 0.0)) for i, c in enumerate(x)))
            norm = math.sqrt(dot(a, a))
            if norm > 0:
                out = qmul(qexp(-side / steps * norm, tuple(t / norm for t in a)), out)
        return out

    def field(self, side):
        return Cached(DIMS, {(x, mu): self.link(x, mu, side) for x in su2.sites(DIMS) for mu in DIRS}, {})


def nano(value):
    return int(round(1e9 * value))


# ------------------------------------------------------------------ checks

def main(long_run):
    # a. abelian links with constant plaquette angles
    field = abelian_field()
    f = {(a, b): abelian_angle(b, a) - abelian_angle(a, b) for a, b in itertools.combinations(DIRS, 2)}
    for (a, b), value in f.items():
        loop = field.plaquette(ORIGIN, a, b)
        assert abs(math.atan2(loop[3], loop[0]) + value) < 1e-14      # u_p = exp(-i f sigma_3)
    closed = (f[(1, 2)] * f[(3, 4)] - f[(1, 3)] * f[(2, 4)] + f[(1, 4)] * f[(2, 3)]) / math.pi
    print("a. links exp(i a sigma_3), plaquette angles %s" % ", ".join("f_%d%d = %.4f" % (a, b, v) for (a, b), v in f.items()))
    print("   (f_12 f_34 - f_13 f_24 + f_14 f_23) / pi = %.10f" % closed)
    errors = []
    for size in (2, 4, 8, 16, 32):
        w, p = saddle_terms(field, ORIGIN, DIRS, size)
        errors.append(p - closed)
        print("   n = %2d: W = %.1e, P = %.10f, P minus the closed form = %+.3e" % (size, abs(w), p, p - closed))
        assert abs(w) < 1e-14
    assert all(3.9 < errors[i] / errors[i + 1] < 4.1 for i in range(4)) and abs(errors[-1]) < 1e-6

    # b. gauge transformations, c. the base point
    gauge = {x: su2.test_gauge(x) for x in su2.sites(DIMS)}
    rough = Cached(DIMS, su2.test_field(DIMS, 2.4, su2.third).links, su2.test_field(DIMS, 2.4, su2.third).labels)
    smooth = first_kind(1.0)
    worst = 0.0
    for field in (smooth, rough):
        moved = field.transformed(gauge)
        for n in (ORIGIN, (1, 0, 1, 1)):
            before, after = saddle_terms(field, n, DIRS, 8), saddle_terms(moved, n, DIRS, 8)
            worst = max(worst, abs(before[0] - after[0]), abs(before[1] - after[1]))
    print("b. W and P at n = 8 before and after a gauge transformation (two fields, two hypercubes): largest "
          "difference %.1e" % worst)
    assert worst < 1e-12
    gaps = []
    for size in (8, 16, 32):
        gaps.append(saddle_terms(smooth, ORIGIN, DIRS, size, corner=True)[0] - saddle_terms(smooth, ORIGIN, DIRS, size)[0])
    print("c. W with the corner as the base point minus W with the mean, link angles up to 1.0, n = 8, 16, 32: "
          "%s" % ", ".join("%+.2e" % g for g in gaps))
    assert abs(gaps[2]) < abs(gaps[1]) / 3 < abs(gaps[0]) / 9

    # d. Eq. (53) on the periodic lattice
    for strength in (1.0, 1.6):
        field = first_kind(strength)
        sums = {size: lattice_sums(field, size) for size in (8, 16, 32)}
        rest = {size: wrap(sum(sums[size])) for size in sums}
        fine = wrap((4 * sum(sums[32]) - sum(sums[16])) / 3)
        print("d. link angles up to %.1f, all plaquettes in the first way, 16 hypercubes: sum of W = %+.4f, sum of P = "
              "%+.4f at n = 32;" % (strength, sums[32][0], sums[32][1]))
        print("   sum of W + P mod 2 pi at n = 8, 16, 32: %+.2e, %+.2e, %+.2e; (4 x (n = 32) - (n = 16)) / 3: %+.1e"
              % (rest[8], rest[16], rest[32], fine))
        assert 3 < rest[8] / rest[16] < 6 and 3 < rest[16] / rest[32] < 6 and abs(fine) < 5e-3
        if long_run:
            fine_sum = lattice_sums(field, 64)
            print("   (long) n = 64: %+.2e" % wrap(sum(fine_sum)))

    # e. a small hypercube in a smooth non-abelian field
    rng = random.Random(3)
    c = [[rng.uniform(-1, 1) for _ in range(3)] for _ in range(4)]
    m = [[[rng.uniform(-1, 1) for _ in range(3)] for _ in range(4)] for _ in range(4)]
    plus, minus = Smooth(c, m, 1), Smooth(c, m, -1)
    print("e. A_mu = (c_mu + M_mu,nu x_nu) . sigma, c and M uniform in [-1, 1]; W + P at n = 16 over (1 / 4 pi) int tr(F ^ F):")
    ratios = []
    for side in (0.1, 0.05, 0.025):
        lattice = plus.field(side)
        on_plus = sum(saddle_terms(lattice, ORIGIN, DIRS, 16))
        on_minus = sum(saddle_terms(minus.field(side), ORIGIN, DIRS, 16))
        transposed = Cached(DIMS, {key: (q[0], q[1], -q[2], q[3]) for key, q in lattice.links.items()}, {})
        w, p = saddle_terms(transposed, ORIGIN, DIRS, 16)
        ratios.append((on_plus / plus.integral(side), on_minus / minus.integral(side), (-w + p) / minus.integral(side),
                       on_plus / minus.integral(side)))
        print("   side %.3f: the links of A over the integral for A %.5f; -A over -A %.5f; A transposed, -W + P, "
              "over -A %.5f; A over -A %.5f" % ((side,) + ratios[-1]))
    for k in (0, 1, 2):
        assert 1.8 < (ratios[0][k] - 1) / (ratios[1][k] - 1) < 2.6 and 1.8 < (ratios[1][k] - 1) / (ratios[2][k] - 1) < 2.6
        assert abs(ratios[2][k] - 1) < 0.2
    assert abs(ratios[2][0] - 1) < 0.03 and abs(ratios[2][3] - 1) > 1

    # f. plaquettes interpolated in the second way
    field = flipped_field(1.0, [(ORIGIN, 4)], (0.0, 0.0, 1.0))
    sums = {size: lattice_sums(field, size) for size in (16, 32)}
    print("f. link angles up to 1.0, the link {(0, 0, 0, 0), 4} times -1, %d plaquettes in the second way, k = (0, 0, 1):"
          % len(field.labels))
    print("   sum of W + P mod 2 pi at n = 16, 32: %+.3f, %+.3f (sum of W = %+.3f, sum of P = %+.3f at n = 32)"
          % (wrap(sum(sums[16])), wrap(sum(sums[32])), sums[32][0], sums[32][1]))
    assert len(field.labels) == 6 and abs(wrap(sum(sums[32]))) < abs(wrap(sum(sums[16]))) / 2
    if long_run:
        for strength, sizes in ((1.0, (16, 32, 64)), (1.3, (16, 32, 64, 128)), (1.6, (16, 32, 64))):
            field = flipped_field(strength, [(ORIGIN, 4)], (0.0, 0.0, 1.0))
            print("   (long) link angles up to %.1f, one link times -1: n = %s: %s"
                  % (strength, ", ".join("%d" % size for size in sizes),
                     ", ".join("%+.3f" % wrap(sum(lattice_sums(field, size))) for size in sizes)))
        print("   (long) the field of the tests of su2interpolation_reference.py (angles up to 2.4, a third of the "
              "plaquettes in the second way): n = 16, 32, 64: %s"
              % ", ".join("%+.3f" % wrap(sum(lattice_sums(rough, size))) for size in (16, 32, 64)))
        plain = first_kind(2.4)
        print("   (long) angles up to 2.4, all plaquettes in the first way: n = 16, 32, 64, 128: %s"
              % ", ".join("%+.3f" % wrap(sum(lattice_sums(plain, size))) for size in (16, 32, 64, 128)))

    # g. the numbers of the tests
    print("g. 10^9 x (W, P):")
    w, p = saddle_terms(abelian_field(), ORIGIN, DIRS, 8)
    print("   abelian links, hypercube (0, 0, 0, 0), n = 8: P = %d; 10^9 x the closed form = %d" % (nano(p), nano(closed)))
    for n in (ORIGIN, (1, 0, 1, 1)):
        w, p = saddle_terms(smooth, n, DIRS, 8)
        print("   link angles up to 1.0, hypercube %s, n = 8: (%d, %d); W + P into (-pi, pi]: %d"
              % (n, nano(w), nano(p), nano(wrap(w + p))))
    w, p = saddle_terms(rough, ORIGIN, DIRS, 4)
    print("   the field of the tests of su2interpolation_reference.py, hypercube (0, 0, 0, 0), n = 4: (%d, %d); "
          "W + P into (-pi, pi]: %d" % (nano(w), nano(p), nano(wrap(w + p))))
    w, p = lattice_sums(smooth, 4)
    print("   link angles up to 1.0, sum over the 16 hypercubes at n = 4: (%d, %d)" % (nano(w), nano(p)))
    vacuum = Cached(DIMS, {(x, mu): ONE for x in su2.sites(DIMS) for mu in DIRS}, {})
    print("   all links 1: %s" % (saddle_terms(vacuum, ORIGIN, DIRS, 4),))
    assert saddle_terms(vacuum, ORIGIN, DIRS, 4) == (0.0, 0.0) or saddle_terms(vacuum, ORIGIN, DIRS, 4) == (-0.0, -0.0)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
