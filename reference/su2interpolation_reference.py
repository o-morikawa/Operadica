"""
Reference for the interpolation of an SU(2) lattice gauge field into the
plaquettes and the cubes of Zhang and Chen, arXiv:2411.07195 (version 4),
Sec. 3.1 and Eqs. (45)-(48) (SU2PlaquetteInterpolation,
SU2DirectionInterpolation, SU2CubeHolonomy, SU2CubeInterpolation, SU2CubeLine
and SU2HypercubeLine of Operadica`NonAbelian`).  These are the functions from
which the saddle point of the Chern-Simons phase, Eq. (49) of the paper, is
made.  The integral of Eq. (49) is not here.

Elements of SU(2) are unit quaternions q = (a0, a1, a2, a3) here, for the
matrix a0 + i (a1 sigma_1 + a2 sigma_2 + a3 sigma_3); the Wolfram Language
code works with the matrices.  exp(i t n.sigma) = (cos t, sin t n).

Conventions (read from Figs. 4, 5, 8, 9 of the paper):
  U(x, mu)         the Wilson line from x + mu to x on the link {x, mu}; a
                   gauge transformation w gives w(x) U w(x + mu)^-1
  plaquette {m, {a, b}}, a < b
                   u_p = U(m,b) U(m+b,a) U(m+a,b)^-1 U(m,a)^-1, the loop
                   m -> m+a -> m+a+b -> m+b -> m (the loop (02310) of Fig. 4)
  label            None for xi = +, a unit vector k for xi = -; k.sigma
                   changes to w(m) (k.sigma) w(m)^-1
  G(m, {a, b}, y)  g_xi(u_p, y; k): the loop m -> m+a -> m+a+y b -> m+y b -> m
  cube {n, {al, be, ga}}, al < be < ga
                   u_c(y) of Eq. (28), the loop at the height y in the
                   direction ga; bottom {n, {al, be}} with the label 1, top
                   {n+ga, {al, be}} with the label 2

Checked here:
 a. the plaquette: g(u, 0) = 1 and g(u, 1) = u (Eq. (21)) for g_+, g_- and
    g~_x; g_- and g~_x are continuous at y = 1/2; the three change by
    conjugation (Eq. (26)); g~_0 = g_- with k the axis of u, g~_1 = g_+
    (Eq. (42));
 b. the direction r^ of Eqs. (36), (37): the end values and the rotation
    (Eq. (38)); r^(y) stays in the plane of the two directions and is the
    middle of the arc at y = 1/2; its angle from the first direction is not
    y times the whole angle;
 c. the cube: for the four pairs of labels of the bottom and the top, with
    either label on the four other faces, h = 1 at y_be = 0 and h = u_c at
    y_be = 1 (Eq. (29)), h is the g of the bottom at y_ga = 0 (Eq. (30)) and
    the g of the top, carried to n, at y_ga = 1 (Eq. (31)), h changes by
    conjugation with w(n) (Eq. (33)), and h is continuous at y_ga = 1/2;
 d. the lines R of Eqs. (45), (46): the end values, and R -> w(n) R
    w(n + nu)^-1 (Eq. (52));
 e. the line T of Eq. (48) on the six faces of the cube c(n + 1, 1) of a
    hypercube: the values of two faces agree on each of the 12 edges; at the
    corner n + 1 it is the link U(n, 1), and at the opposite corner the
    product of the links along n+1 -> +4 -> +3 -> +2 -> -1 -> -2 -> -3 -> -4;
    T -> w(n) T w(n + 1)^-1;
 f. the numbers of the tests;
 g. beyond the properties that the paper states: the kinks of h at
    y_be = 1/2 and at y_ga = 1/2 (jumps of the derivative), and how close
    u_c(y) comes to -1 for random links when all plaquettes are interpolated
    in the first way (there h_++ is not defined, and Eq. (54) of the paper
    asks for |nu_c| = 0).

Run:  python3 reference/su2interpolation_reference.py      (about 5 seconds)
"""

import itertools
import math
import random
import sys

ONE = (1.0, 0.0, 0.0, 0.0)


# ---------------------------------------------------------------- SU(2)

def qmul(p, q):
    """(a0 + i a.sigma)(b0 + i b.sigma) = a0 b0 - a.b + i (a0 b + b0 a - a x b).sigma"""
    a0, a1, a2, a3 = p
    b0, b1, b2, b3 = q
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + b0 * a1 - (a2 * b3 - a3 * b2),
            a0 * b2 + b0 * a2 - (a3 * b1 - a1 * b3),
            a0 * b3 + b0 * a3 - (a1 * b2 - a2 * b1))


def qinv(q):
    return (q[0], -q[1], -q[2], -q[3])


def qprod(*factors):
    out = ONE
    for f in factors:
        out = qmul(out, f)
    return out


def qexp(angle, axis):
    s = math.sin(angle)
    return (math.cos(angle), s * axis[0], s * axis[1], s * axis[2])


def dist(p, q):
    return max(abs(a - b) for a, b in zip(p, q))


def unit(v):
    norm = math.sqrt(sum(t * t for t in v))
    return tuple(t / norm for t in v)


def axis_angle(u):
    """u = exp(i t n.sigma) with 0 <= t <= pi: (t, n); n is None for u = 1 and u = -1"""
    norm = math.sqrt(u[1] ** 2 + u[2] ** 2 + u[3] ** 2)
    t = math.atan2(norm, u[0])
    return t, (None if norm < 1e-13 else (u[1] / norm, u[2] / norm, u[3] / norm))


def rotate(w, k):
    """the vector of w (k.sigma) w^-1"""
    return qprod(w, (0.0, k[0], k[1], k[2]), qinv(w))[1:]


# ------------------------------------------- the plaquette: Eqs. (23), (24), (41)

def g_plus(u, y):
    t, axis = axis_angle(u)
    if axis is None:
        if u[0] > 0:
            return ONE
        raise ValueError("g_+ is not defined at u = -1")
    return qexp(y * t, axis)


def g_minus(u, y, k):
    if y <= 0.5:
        return qexp(2 * math.pi * y, k)
    t, axis = axis_angle(u)
    if axis is None:
        if u[0] < 0:
            return (-1.0, 0.0, 0.0, 0.0)
        raise ValueError("g_- is not defined at u = 1")
    return qexp(math.pi - (2 * y - 1) * (math.pi - t), axis)


def g_tilde(u, y, x):
    t, axis = axis_angle(u)
    if axis is None:
        if u[0] > 0 and x == 1:
            return ONE
        raise ValueError("g~ is not defined at u = 1 (x < 1) and at u = -1")
    top = math.pi - math.pi * x + t * x / 2
    if y <= 0.5:
        return qexp(top * 2 * y, axis)
    return qexp(t + (top - t) * (2 - 2 * y), axis)


def g(u, y, label):
    return g_plus(u, y) if label is None else g_minus(u, y, label)


def r_hat(y, t1, t2):
    """Eqs. (36), (37): the direction of (exp(i t2.sigma) exp(-i t1.sigma))^y exp(i t1.sigma)"""
    a = qmul(qexp(1.0, t2), qexp(-1.0, t1))
    return unit(qmul(g_plus(a, y), qexp(1.0, t1))[1:])


# ------------------------------------------------------------ the lattice

class Field:
    def __init__(self, dims, links, labels):
        self.dims, self.links, self.labels = tuple(dims), links, labels

    def at(self, x):
        return tuple(c % length for c, length in zip(x, self.dims))

    def step(self, x, mu):
        return self.at(tuple(c + (1 if i == mu - 1 else 0) for i, c in enumerate(x)))

    def link(self, x, mu):
        return self.links[(self.at(x), mu)]

    def label(self, m, a, b):
        return self.labels.get((self.at(m), (a, b)))

    def plaquette(self, m, a, b):
        return qprod(self.link(m, b), self.link(self.step(m, b), a),
                     qinv(self.link(self.step(m, a), b)), qinv(self.link(m, a)))

    def loop(self, m, a, b, y):
        """G(m, {a, b}, y)"""
        return g(self.plaquette(m, a, b), y, self.label(m, a, b))

    def cube_loop(self, n, dirs, y):
        """u_c(y), Eq. (28)"""
        al, be, ga = dirs
        return qprod(self.loop(n, be, ga, y), self.link(n, be),
                     self.loop(self.step(n, be), al, ga, y), self.link(self.step(n, be), al),
                     qinv(self.link(self.step(n, al), be)), qinv(self.loop(self.step(n, al), be, ga, y)),
                     qinv(self.link(n, al)), qinv(self.loop(n, al, ga, y)))

    def cube_interpolation(self, n, dirs, yb, yg):
        """h_{xi1 xi2}(u_c(yg), yb, yg; k1, k2), Eqs. (34), (35), (39), (43)"""
        al, be, ga = dirs
        k1 = self.label(n, al, be)
        k2 = self.label(self.step(n, ga), al, be)
        if k2 is not None:
            k2 = rotate(self.link(n, ga), k2)
        uc = self.cube_loop(n, dirs, yg)
        if k1 is None and k2 is None:
            return g_plus(uc, yb)
        if k1 is not None and k2 is not None:
            return g_minus(uc, yb, r_hat(yg, k1, k2))
        half = axis_angle(self.cube_loop(n, dirs, 0.5))[1]
        if k1 is not None:
            if yg <= 0.5:
                return g_minus(uc, yb, r_hat(2 * yg, k1, half))
            return g_tilde(uc, yb, 2 * yg - 1)
        if yg <= 0.5:
            return g_tilde(uc, yb, 1 - 2 * yg)
        return g_minus(uc, yb, r_hat(2 * yg - 1, half, k2))

    def cube_line(self, n, dirs, nu, yb, yg):
        """R_{n, mu; nu}, Eqs. (45), (46): the line from n + nu to n in the cube {n, dirs}"""
        al, be, ga = dirs
        if nu == ga:
            return self.link(n, ga)
        if nu == be:
            return qmul(self.loop(n, be, ga, yg), self.link(n, be))
        return qprod(self.cube_interpolation(n, dirs, yb, yg), self.loop(n, al, ga, yg), self.link(n, al))

    def hypercube_line(self, n, dirs, mu, s, y1, y2):
        """T_n of Eq. (48) on the face x_mu = n_mu + s of the cube c(n + d1, d1) of the hypercube
        {n, dirs}, at the point with the coordinates y1, y2 in the two other directions"""
        d1 = dirs[0]
        rest = tuple(d for d in dirs[1:] if d != mu)
        if s == 0:
            return self.cube_line(n, (d1,) + rest, d1, y1, y2)
        inner = dirs[1:]
        coords = {mu: 1.0, rest[0]: y1, rest[1]: y2}
        yb, yg = coords[inner[1]], coords[inner[2]]
        return qprod(self.cube_line(n, inner, mu, yb, yg),
                     self.cube_line(self.step(n, mu), (d1,) + rest, d1, y1, y2),
                     qinv(self.cube_line(self.step(n, d1), inner, mu, yb, yg)))

    def transformed(self, w):
        """the field after the gauge transformation w (a dictionary from the sites)"""
        links = {(x, mu): qprod(w[x], u, qinv(w[self.step(x, mu)])) for (x, mu), u in self.links.items()}
        labels = {(m, p): rotate(w[m], k) for (m, p), k in self.labels.items()}
        return Field(self.dims, links, labels)


def sites(dims):
    return list(itertools.product(*[range(length) for length in dims]))


# ----------------------------------------------------- the field of the tests

def test_link(x, mu, strength):
    axis = unit((math.sin(1.9 * x[0] + 0.6 * x[1] + 2.9 * x[2] + 0.4 * x[3] + 1.3 * mu),
                 math.cos(0.5 * x[0] + 0.3 * x[1] + 2.2 * x[3] + 1.7 * mu),
                 math.sin(1.2 * x[1] + 0.7 * x[2] + 2.6 * x[3] + 2.1 * mu)))
    angle = strength * (0.6 + 0.4 * math.cos(1.7 * x[0] + 2.3 * x[1] + 0.4 * x[2] + 1.1 * x[3] + 0.8 * mu))
    return qexp(angle, axis)


def test_direction(m, a, b):
    return unit((math.cos(1.1 * m[0] + 0.9 * m[2] + 0.7 * a + 2.0 * b),
                 math.sin(0.8 * m[1] + 1.4 * m[3] + 1.9 * a - 0.6 * b),
                 math.cos(2.4 * m[0] - 1.3 * m[1] + 0.6 * m[2] * m[3] + 0.5 * a * b)))


def test_gauge(x):
    return qexp(0.8 + 0.5 * math.sin(1.3 * x[0] + 0.7 * x[1] - 0.9 * x[2] + 2.1 * x[3]),
                unit((math.cos(0.6 * x[0] + 1.5 * x[2]), math.sin(1.1 * x[1] - 0.4 * x[3]) + 0.3,
                      math.cos(0.9 * x[0] - 1.2 * x[1] + 0.5 * x[3]))))


def test_field(dims, strength, minus):
    """minus(m, a, b) says which plaquettes carry the label xi = -"""
    links = {(x, mu): test_link(x, mu, strength) for x in sites(dims) for mu in range(1, len(dims) + 1)}
    labels = {(m, (a, b)): test_direction(m, a, b) for m in sites(dims)
              for a, b in itertools.combinations(range(1, len(dims) + 1), 2) if minus(m, a, b)}
    return Field(dims, links, labels)


def third(m, a, b):
    return (m[0] + 2 * m[1] + m[2] + a + b) % 3 == 0


def with_labels(field, n, dirs, bottom, top):
    """the same field with the labels of the bottom and the top of the cube set: True for xi = -"""
    al, be, ga = dirs
    labels = dict(field.labels)
    for m, minus in ((field.at(n), bottom), (field.step(n, ga), top)):
        labels.pop((m, (al, be)), None)
        if minus:
            labels[(m, (al, be))] = test_direction(m, al, be)
    return Field(field.dims, field.links, labels)


def micro(q):
    return [int(round(1e6 * t)) for t in q]


# ------------------------------------------------------------------ checks

def main():
    rng = random.Random(20261212)

    def haar():
        return unit([rng.gauss(0, 1) for _ in range(4)])

    def direction():
        return unit([rng.gauss(0, 1) for _ in range(3)])

    # a. the plaquette
    worst = {"ends": 0.0, "half": 0.0, "covariance": 0.0, "(42)": 0.0}
    for _ in range(200):
        u, w, k, x = haar(), haar(), direction(), rng.random()
        uw, kw = qprod(w, u, qinv(w)), rotate(w, k)
        axis = axis_angle(u)[1]
        paths = (lambda v, y, kk, ax: g_plus(v, y), lambda v, y, kk, ax: g_minus(v, y, kk),
                 lambda v, y, kk, ax: g_tilde(v, y, x))
        for path in paths:
            worst["ends"] = max(worst["ends"], dist(path(u, 0.0, k, axis), ONE), dist(path(u, 1.0, k, axis), u))
            worst["half"] = max(worst["half"],
                                dist(path(u, 0.5 - 1e-9, k, axis), path(u, 0.5 + 1e-9, k, axis)))
            for y in (0.2, 0.5, 0.8):
                worst["covariance"] = max(
                    worst["covariance"],
                    dist(path(uw, y, kw, None), qprod(w, path(u, y, k, axis), qinv(w))))
        for y in (0.1, 0.4, 0.5, 0.7, 0.95):
            worst["(42)"] = max(worst["(42)"], dist(g_tilde(u, y, 0.0), g_minus(u, y, axis)),
                                dist(g_tilde(u, y, 1.0), g_plus(u, y)))
    print("a. g_+, g_-, g~_x for 200 random u, k, x: largest deviation of the end values (21) %.1e, "
          "of the two sides of y = 1/2 (2e-9 apart) %.1e," % (worst["ends"], worst["half"]))
    print("   of the conjugation (26) %.1e, of g~_0 = g_-(k = axis) and g~_1 = g_+ (42) %.1e"
          % (worst["covariance"], worst["(42)"]))
    assert worst["ends"] < 1e-14 and worst["half"] < 1e-7 and worst["covariance"] < 1e-13 and worst["(42)"] < 1e-14

    # b. the direction
    ends = cov = plane = middle = 0.0
    largest = 0.0
    for _ in range(200):
        t1, t2, w = direction(), direction(), haar()
        ends = max(ends, dist(r_hat(0.0, t1, t2), t1), dist(r_hat(1.0, t1, t2), t2))
        normal = unit((t1[1] * t2[2] - t1[2] * t2[1], t1[2] * t2[0] - t1[0] * t2[2], t1[0] * t2[1] - t1[1] * t2[0]))
        whole = math.acos(sum(p * q for p, q in zip(t1, t2)))
        for y in (0.15, 0.25, 0.5, 0.8):
            r = r_hat(y, t1, t2)
            cov = max(cov, dist(rotate(w, r), r_hat(y, rotate(w, t1), rotate(w, t2))))
            plane = max(plane, abs(sum(p * q for p, q in zip(r, normal))))
            part = math.acos(max(-1.0, min(1.0, sum(p * q for p, q in zip(r, t1))))) / whole
            if y == 0.5:
                middle = max(middle, abs(part - 0.5))
            else:
                largest = max(largest, abs(part - y))
    t1, t2 = (1.0, 0.0, 0.0), (math.cos(2.0), math.sin(2.0), 0.0)
    quarter = math.acos(r_hat(0.25, t1, t2)[0]) / 2.0
    wide = (math.cos(3.0), math.sin(3.0), 0.0)
    print("b. r^ for 200 random pairs: end values %.1e, rotation (38) %.1e, component out of the plane %.1e,"
          % (ends, cov, plane))
    print("   angle at y = 1/2 over the whole angle minus 1/2: %.1e; largest |angle / whole - y| at "
          "y = 0.15, 0.25, 0.8: %.3f" % (middle, largest))
    print("   two directions 2 rad apart: angle at y = 1/4 over the whole angle = %.4f (not 0.25); "
          "3 rad apart: %.4f" % (quarter, math.acos(r_hat(0.25, t1, wide)[0]) / 3.0))
    assert ends < 1e-14 and cov < 1e-13 and plane < 1e-14 and middle < 1e-7 and abs(quarter - 0.25) > 0.01

    # c. the cube
    dims = (2, 2, 2, 2)
    base = test_field(dims, 2.4, third)
    gauge = {x: test_gauge(x) for x in sites(dims)}
    cubes = (((0, 0, 0, 0), (1, 3, 4)), ((1, 0, 1, 1), (2, 3, 4)), ((0, 1, 0, 1), (1, 2, 3)))
    grid = (0.0, 0.15, 0.4, 0.5, 0.65, 0.9, 1.0)
    for bottom, top in ((False, False), (True, True), (True, False), (False, True)):
        worst = {"(29)": 0.0, "(30)": 0.0, "(31)": 0.0, "(33)": 0.0, "half": 0.0}
        margin = 2.0
        for n, dirs in cubes:
            al, be, ga = dirs
            field = with_labels(base, n, dirs, bottom, top)
            moved = field.transformed(gauge)
            up = field.step(n, ga)
            for yg in grid:
                uc = field.cube_loop(n, dirs, yg)
                margin = min(margin, 1 - abs(uc[0]))
                worst["(29)"] = max(worst["(29)"], dist(field.cube_interpolation(n, dirs, 0.0, yg), ONE),
                                    dist(field.cube_interpolation(n, dirs, 1.0, yg), uc))
            for yb in grid:
                worst["(30)"] = max(worst["(30)"], dist(field.cube_interpolation(n, dirs, yb, 0.0),
                                                        field.loop(n, al, be, yb)))
                worst["(31)"] = max(worst["(31)"], dist(
                    field.cube_interpolation(n, dirs, yb, 1.0),
                    qprod(field.link(n, ga), field.loop(up, al, be, yb), qinv(field.link(n, ga)))))
                worst["half"] = max(worst["half"], dist(field.cube_interpolation(n, dirs, yb, 0.5 - 1e-9),
                                                        field.cube_interpolation(n, dirs, yb, 0.5 + 1e-9)))
                for yg in grid:
                    worst["(33)"] = max(worst["(33)"], dist(
                        moved.cube_interpolation(n, dirs, yb, yg),
                        qprod(gauge[field.at(n)], field.cube_interpolation(n, dirs, yb, yg),
                              qinv(gauge[field.at(n)]))))
        print("c. bottom %s, top %s, three cubes: (29) %.1e, (30) %.1e, (31) %.1e, (33) %.1e, the two sides of "
              "y_ga = 1/2 %.1e; smallest 1 - |tr u_c / 2| on the grid %.3f"
              % ("-" if bottom else "+", "-" if top else "+", worst["(29)"], worst["(30)"], worst["(31)"],
                 worst["(33)"], worst["half"], margin))
        assert max(worst["(29)"], worst["(30)"], worst["(31)"]) < 1e-13 and worst["(33)"] < 1e-12
        assert worst["half"] < 1e-6 and margin > 0.01

    # d. the lines R
    moved = base.transformed(gauge)
    ends = cov = 0.0
    for n, dirs in cubes:
        al, be, ga = dirs
        ends = max(ends,
                   dist(base.cube_line(n, dirs, be, 0.3, 0.0), base.link(n, be)),
                   dist(base.cube_line(n, dirs, be, 0.3, 1.0),
                        qprod(base.link(n, ga), base.link(base.step(n, ga), be),
                              qinv(base.link(base.step(n, be), ga)))),
                   dist(base.cube_line(n, dirs, al, 0.0, 0.0), base.link(n, al)),
                   dist(base.cube_line(n, dirs, al, 1.0, 0.0),
                        qprod(base.link(n, be), base.link(base.step(n, be), al),
                              qinv(base.link(base.step(n, al), be)))))
        for nu in dirs:
            for yb, yg in ((0.3, 0.7), (0.8, 0.2), (0.5, 0.5), (1.0, 0.6)):
                cov = max(cov, dist(moved.cube_line(n, dirs, nu, yb, yg),
                                    qprod(gauge[base.at(n)], base.cube_line(n, dirs, nu, yb, yg),
                                          qinv(gauge[base.step(n, nu)]))))
    print("d. R on three cubes: end values %.1e, R -> w(n) R w(n + nu)^-1 (52) %.1e" % (ends, cov))
    assert ends < 1e-13 and cov < 1e-12

    # e. the line T on the boundary of c(n + 1, 1)
    grid = (0.0, 0.2, 0.5, 0.75, 1.0)
    for n, dirs in (((0, 0, 0, 0), (1, 2, 3, 4)), ((1, 0, 1, 1), (1, 2, 3, 4))):
        worst = 0.0
        edges = 0
        faces = [(mu, s) for mu in dirs[1:] for s in (0, 1)]
        for (mu, s), (nu, r) in itertools.combinations(faces, 2):
            if mu == nu:
                continue
            edges += 1
            lam = [d for d in dirs[1:] if d not in (mu, nu)][0]
            for t in grid:
                def on(face, value):
                    """T on the face at the point with coordinate t along lam and value along the other"""
                    other = nu if face == mu else mu
                    rest = tuple(d for d in dirs[1:] if d != face)
                    coords = {lam: t, other: float(value)}
                    return base.hypercube_line(n, dirs, face, s if face == mu else r, coords[rest[0]], coords[rest[1]])
                worst = max(worst, dist(on(mu, r), on(nu, s)))
        corner = dist(base.hypercube_line(n, dirs, 2, 0, 0.0, 0.0), base.link(n, 1))
        far = n
        path = []
        point = base.step(n, 1)
        for mu in (4, 3, 2):
            path.append(qinv(base.link(point, mu)))
            point = base.step(point, mu)
        point = tuple(c + (1 if i in (1, 2, 3) else 0) for i, c in enumerate(n))
        path.append(base.link(point, 1))
        for mu in (2, 3, 4):
            back = base.at(tuple(c - (1 if i == mu - 1 else 0) for i, c in enumerate(point)))
            path.append(base.link(back, mu))
            point = back
        assert point == base.at(far)
        opposite = qprod(*reversed(path))
        corner2 = dist(base.hypercube_line(n, dirs, 4, 1, 1.0, 1.0), opposite)
        cov = 0.0
        for mu, s in faces:
            for y1, y2 in ((0.3, 0.6), (0.9, 0.1)):
                cov = max(cov, dist(moved.hypercube_line(n, dirs, mu, s, y1, y2),
                                    qprod(gauge[base.at(n)], base.hypercube_line(n, dirs, mu, s, y1, y2),
                                          qinv(gauge[base.step(n, 1)]))))
        print("e. T at n = %s: %d edges, largest difference of the two faces %.1e; corner n + 1: %.1e; opposite "
              "corner: %.1e; T -> w(n) T w(n + 1)^-1: %.1e" % (n, edges, worst, corner, corner2, cov))
        assert edges == 12 and worst < 1e-12 and corner < 1e-14 and corner2 < 1e-12 and cov < 1e-12

    # f. the numbers of the tests
    u = qexp(1.1, unit((0.3, -0.5, 0.8)))
    k = unit((0.6, 0.2, -0.7))
    print("f. u = exp(1.1 i n.sigma), n = (0.3, -0.5, 0.8) / |.|, k = (0.6, 0.2, -0.7) / |.|; 10^6 x (a0, a1, a2, a3):")
    print("   g_+(u, 0.3) = %s" % micro(g_plus(u, 0.3)))
    print("   g_-(u, 0.3; k) = %s" % micro(g_minus(u, 0.3, k)))
    print("   g_-(u, 0.8; k) = %s" % micro(g_minus(u, 0.8, k)))
    print("   g~_0.4(u, 0.3) = %s" % micro(g_tilde(u, 0.3, 0.4)))
    print("   g~_0.4(u, 0.8) = %s" % micro(g_tilde(u, 0.8, 0.4)))
    print("   r^(0.25; (1, 0, 0), (cos 2, sin 2, 0)) = %s" % micro(r_hat(0.25, (1.0, 0.0, 0.0), (math.cos(2.0), math.sin(2.0), 0.0))))
    n, dirs = (0, 0, 0, 0), (1, 3, 4)
    print("   the field of the tests on 2^4 (strength 2.4), cube {(0, 0, 0, 0), {1, 3, 4}}:")
    print("   u_c(0.3) = %s" % micro(base.cube_loop(n, dirs, 0.3)))
    for bottom, top in ((False, False), (True, True), (True, False), (False, True)):
        field = with_labels(base, n, dirs, bottom, top)
        print("   bottom %s, top %s: h(0.4, 0.7) = %s, h(0.4, 0.2) = %s"
              % ("-" if bottom else "+", "-" if top else "+", micro(field.cube_interpolation(n, dirs, 0.4, 0.7)),
                 micro(field.cube_interpolation(n, dirs, 0.4, 0.2))))
    print("   R_{nu = 1}(0.4, 0.7) = %s, R_{nu = 3}(0.7) = %s"
          % (micro(base.cube_line(n, dirs, 1, 0.4, 0.7)), micro(base.cube_line(n, dirs, 3, 0.4, 0.7))))
    print("   T on the face x_3 = n_3 at (y_2, y_4) = (0.3, 0.6): %s"
          % micro(base.hypercube_line(n, (1, 2, 3, 4), 3, 0, 0.3, 0.6)))
    print("   T on the face x_3 = n_3 + 1 at (y_2, y_4) = (0.3, 0.6): %s"
          % micro(base.hypercube_line(n, (1, 2, 3, 4), 3, 1, 0.3, 0.6)))
    trivial = {(x, mu): ONE for x in sites(dims) for mu in (1, 2, 3, 4)}
    vacuum = Field(dims, trivial, {})
    one = Field(dims, trivial, {(n, (3, 4)): (0.0, 0.0, 1.0)})
    try:
        one.cube_loop(n, dirs, 0.8)
        late = "a value"
    except ValueError:
        late = "no value"
    print("   all links 1: T on the face x_3 = n_3 + 1 at (0.3, 0.6) = %s; with the second way on the plaquette "
          "{n, {3, 4}}, k = (0, 0, 1): u_c(0.3) = %s, u_c(0.8): %s"
          % (micro(vacuum.hypercube_line(n, (1, 2, 3, 4), 3, 1, 0.3, 0.6)), micro(one.cube_loop(n, dirs, 0.3)), late))
    assert late == "no value" and vacuum.hypercube_line(n, (1, 2, 3, 4), 3, 1, 0.3, 0.6) == ONE

    # g. the kinks of h, and u_c(y) near -1
    step = 1e-6

    def jump(path, t):
        """the norm of the jump of the derivative of the path at t"""
        here, after, before = path(t), path(t + step), path(t - step)
        return math.sqrt(sum(((q - p) / step - (p - r) / step) ** 2 for p, q, r in zip(here, after, before)))

    print("g. jumps of the derivative of h on the cube {(0, 0, 0, 0), {1, 3, 4}} (in y_be at (1/2, 0.3) and (1/2, 0.8); "
          "in y_ga at (0.3, 1/2) and (0.8, 1/2)):")
    jumps = {}
    for bottom, top in ((False, False), (True, True), (True, False), (False, True)):
        field = with_labels(base, n, dirs, bottom, top)
        jumps[(bottom, top)] = [jump(lambda t: field.cube_interpolation(n, dirs, t, 0.3), 0.5),
                                jump(lambda t: field.cube_interpolation(n, dirs, t, 0.8), 0.5),
                                jump(lambda t: field.cube_interpolation(n, dirs, 0.3, t), 0.5),
                                jump(lambda t: field.cube_interpolation(n, dirs, 0.8, t), 0.5)]
        print("   bottom %s, top %s: %s" % ("-" if bottom else "+", "-" if top else "+",
                                           ", ".join("%.3f" % v for v in jumps[(bottom, top)])))
    # g_+ is smooth in y_be; the other paths have a kink at y_be = 1/2; u_c has a kink at y_ga = 1/2 when a
    # plaquette that contains the direction ga is interpolated in the second way
    assert max(jumps[(False, False)][:2]) < 1e-3 and min(jumps[(True, True)][:2]) > 0.1
    assert jumps[(False, False)][2] > 0.1 and min(jumps[(True, False)]) > 0.1 and min(jumps[(False, True)]) > 0.1
    heights = [i / 40 for i in range(41)]
    for name, angle in (("Haar", None), ("angles below 1.0", 1.0), ("angles below 0.5", 0.5)):
        lowest = []
        for _ in range(60):
            links = {(x, mu): (haar() if angle is None else qexp(angle * rng.random(), direction()))
                     for x in sites(dims) for mu in (1, 2, 3, 4)}
            rough = Field(dims, links, {})
            for point in sites(dims)[:4]:
                for cell in itertools.combinations((1, 2, 3, 4), 3):
                    try:
                        lowest.append(min(rough.cube_loop(point, cell, y)[0] for y in heights))
                    except ValueError:
                        lowest.append(-1.0)
        count = len(lowest)
        print("   random links (%s), %d cubes, all plaquettes in the first way: min over y of tr u_c(y) / 2 is below "
              "-0.99 in %.1f%%, below -0.9 in %.1f%%, below 0 in %.1f%% of the cubes"
              % (name, count, 100 * sum(v < -0.99 for v in lowest) / count,
                 100 * sum(v < -0.9 for v in lowest) / count, 100 * sum(v < 0 for v in lowest) / count))
        if angle == 0.5:
            assert min(lowest) > 0
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
