"""
Reference for Eq. (49) of Zhang and Chen, arXiv:2411.07195 (version 4),
written for another orientation of the axes.  On top of
su2saddle_reference.py and su2grid_reference.py; no new function of
Operadica`NonAbelian`.  Only fields with every plaquette interpolated in the
first way (xi = +).

Eq. (49) singles out the cube c(n + 1, 1): the line of Eq. (65) goes back
along the directions 1, 2, 3, 4 in this order, and the lines R_{n,mu;nu} of
Eqs. (45), (46) depend only on the coordinates in the directions above nu.
With the same lines R another cube cannot be singled out (a line across a
direction that is not the lowest, through a point with a lower coordinate
that is not 0, needs strips of partial width, which the functions g and h do
not give).  What can be computed is the formula with the roles of the
directions changed:

  version g, for a signed permutation g = (d, s) of the four axes:
     det(g) x [Eq. (49) for the field in the coordinates x'_i = s_i x_{d_i},
               at the image of the hypercube].

There are 384 of them.  For s = (+, +, +, +) this is the signature of d times
the function of the references with the list d (check a).  SU2SaddlePhase of
the package takes d1 < d2 < d3 < d4 only; there the field is relabelled.
"Role i" below is the direction that plays the direction i of the paper.

What was found (the predictions were written first; three of them failed).

 1. The value on one hypercube depends on the version.  On the field of the
    tests (link angles up to 1.0, 2^4) the 24 lists give 24 different values
    on the hypercube at the origin, from -0.104 to +0.342 (the list
    1, 2, 3, 4: +0.274), and the 384 versions values from -0.215 to +0.469.
 2. Two reflections keep the value: that of the role 1 (to rounding, at any
    number of intervals) and that of the role 4 (in the limit of many
    intervals).  Those of the roles 2 and 3 change it.  The 384 versions fall
    into 96 sets of four.
 3. Abelian links exp(i a sigma_3) are not an exception.  There W = 0 and the
    limit of P is a quadratic form in the plaquette angles, in closed form
    (phi_ab(m) is the angle of the plaquette {m, {a, b}}, the loop
    U(m, b) U(m + b, a) U(m + a, b)^-1 U(m, a)^-1):

       (d alpha)_h = P2 + P3,
       P3 = (1 / 4 pi) [phi_34(n) + phi_34(n + 1)]
                       [phi_12(n + 3) + phi_12(n + 3 + 4)],
       P2 = -(1 / 2 pi) [J(B, C) + J(A, C) - J(A, B)],
       J(X, Y) = Q_X P_Y - P_X Q_Y,

    where for a cube {m, (al, be, ga)}
       Q = [phi_al,be(m) + phi_al,be(m + ga)] / 2,
       P = phi_al,ga(m) + [phi_al,be(m + ga) - phi_al,be(m)] / 2,
    and A is the cube {n, (2, 3, 4)}, C the cube {n + 1, (2, 3, 4)}, B the
    cube {n + 2, (1, 3, 4)}.  (Q and P are the means over the face of the two
    derivatives of the angle of the line across al.)  The term with
    f12 f34 is a product of the means of two of the four parallel plaquettes
    each, at chosen places; for plaquette angles that do not change over the
    hypercube the form is (f12 f34 - f13 f24 + f14 f23) / pi (v0.82.0).
    The 384 versions are 48 different quadratic forms (for abelian links the
    reversed list with the roles 2 and 3 reflected also keeps the value; for
    the non-abelian field of the tests it does not).  Their mean is the form
    of the multilinear interpolation of the angles: the same expression with
    every f the mean of all four parallel plaquettes.
 4. Every version is a sum of terms of the eight boundary cubes, as Eq. (73)
    says of Eq. (49): when two links that lie on no common boundary cube are
    changed, the change of the phase is the sum of the two single changes
    (mod 2 pi).  For two links of one cube it is not.  So two versions differ
    by cube terms, and the sums over a closed lattice agree: each goes to 0
    mod 2 pi (Eq. (53)), and the sum of the differences goes to 0.
 5. The differences between versions are of the order of the square of the
    link angles, like the phase itself.  For a smooth field on a hypercube of
    side a every version over (1 / 4 pi) int tr(F ^ F) goes to 1, with a term
    of order a whose sign changes when the roles 2 and 3 are both reflected;
    the mean over the 384 versions has no term of order a.
 6. For the instanton with its centre at the centre of a hypercube all
    versions agree (the field is symmetric).  With the centre elsewhere in
    the hypercube the size at which the charge at the saddle point jumps
    moves in the fourth digit only.

Checked here:
 a. the function with the list d against the list 1, 2, 3, 4 on the
    relabelled field;
 b. the 24 lists on one hypercube;
 c. the four reflections of one role;
 d. abelian links: the closed form against the integral; the 384 versions
    as exact quadratic forms (with fractions); their mean;
 e. Eq. (73): changing two links;
 f. the sums over the closed lattice;
 g. the differences against the size of the link angles;
 h. the smooth field of su2saddle_reference.py;
 i. the numbers of the tests.

With the argument long: all 384 versions on the hypercube (the 96 sets of
four) and on the smooth field, and the instanton.  About 4 minutes in all;
nothing is asserted there.

Run:  python3 reference/su2axes_reference.py      (about 40 seconds)
      python3 reference/su2axes_reference.py long

Standard library only; floating point, and fractions for the abelian forms.
Prints ALL CHECKS PASSED.
"""

import itertools
import math
import random
import sys
from fractions import Fraction

import su2grid_reference as grid
import su2interpolation_reference as su2
import su2saddle_reference as sad
from su2interpolation_reference import qexp, qinv, qmul, unit
from su2saddle_reference import Cached, nano, wrap

DIMS = (2, 2, 2, 2)
DIRS = (1, 2, 3, 4)
ORIGIN = (0, 0, 0, 0)
LISTS = list(itertools.permutations(DIRS))
SIGNS = list(itertools.product((1, -1), repeat=4))
PLAIN = (1, 1, 1, 1)
IDENTITY = (DIRS, PLAIN)
W1 = qexp(0.7, unit((0.3, -0.5, 0.8)))
W2 = qexp(0.9, unit((-0.6, 0.2, 0.7)))


# ------------------------------------------------------- signed permutations

def signature(d):
    d, sign = list(d), 1
    for i in range(4):
        while d[i] != i + 1:
            j = d[i] - 1
            d[i], d[j] = d[j], d[i]
            sign = -sign
    return sign


def det(g):
    d, s = g
    return signature(d) * s[0] * s[1] * s[2] * s[3]


def image(dims, x, g):
    """the lowest corner, in the new coordinates, of the hypercube with the lowest corner x"""
    d, s = g
    return tuple((x[d[i] - 1] if s[i] > 0 else -x[d[i] - 1] - 1) % dims[i] for i in range(4))


def source(dims, y, g):
    """the old coordinates of the site y of the new ones"""
    d, s = g
    x = [0] * 4
    for i in range(4):
        x[d[i] - 1] = (y[i] if s[i] > 0 else -y[i]) % dims[i]
    return tuple(x)


def moved_links(link, dims, g, inverse):
    """the links in the coordinates x'_i = s_i x_{d_i}; link(x, mu) gives the old ones"""
    d, s = g
    out = {}
    for y in su2.sites(dims):
        x = source(dims, y, g)
        for i in range(4):
            if s[i] > 0:
                out[(y, i + 1)] = link(x, d[i])
            else:
                back = tuple((c - (1 if k == d[i] - 1 else 0)) % dims[k] for k, c in enumerate(x))
                out[(y, i + 1)] = inverse(link(back, d[i]))
    return out


def moved(field, g):
    return Cached(field.dims, moved_links(field.link, field.dims, g, qinv), {})


def best(n):
    """the phase with the grids that follow the field, extrapolated from n intervals"""
    def phase(field, site, dirs):
        w, p = grid.extrapolated(field, site, dirs, grid.adapted_grids(field, site, dirs, n))[2]
        return wrap(w + p)
    return phase


def equal(n):
    def phase(field, site, dirs):
        return wrap(sum(sad.saddle_terms(field, site, dirs, n)))
    return phase


def version(field, site, g, phase):
    return det(g) * phase(moved(field, g), image(field.dims, site, g), DIRS)


def changed(field, link, w):
    links = dict(field.links)
    links[link] = qmul(w, links[link])
    return Cached(field.dims, links, {})


def mixed(field, site, g, first, second, phase):
    """the change of the version g when both links are changed, minus the two single changes, mod 2 pi"""
    one, two = changed(field, first, W1), changed(field, second, W2)
    return wrap(version(changed(one, second, W2), site, g, phase) - version(one, site, g, phase)
                - version(two, site, g, phase) + version(field, site, g, phase))


# -------------------------------------------------------------- abelian links

def shifted(x, dirs):
    y = list(x)
    for d in dirs:
        y[d - 1] = (y[d - 1] + 1) % 2
    return tuple(y)


def plaquette_angle(ang, m, a, b):
    return ang[(m, b)] + ang[(shifted(m, [b]), a)] - ang[(shifted(m, [a]), b)] - ang[(m, a)]


def closed_form(ang, n, d):
    """pi times the limit of Eq. (49) for the links exp(i ang sigma_3) and the list d"""
    d1, d2, d3, d4 = d

    def means(m, al, be, ga):
        low, high = plaquette_angle(ang, m, al, be), plaquette_angle(ang, shifted(m, [ga]), al, be)
        return plaquette_angle(ang, m, al, ga) + (high - low) / 2, (low + high) / 2      # (P, Q)

    def jac(x, y):
        return x[1] * y[0] - x[0] * y[1]

    a, c, b = means(n, d2, d3, d4), means(shifted(n, [d1]), d2, d3, d4), means(shifted(n, [d2]), d1, d3, d4)
    two = -(jac(b, c) + jac(a, c) - jac(a, b)) / 2
    three = ((plaquette_angle(ang, n, d3, d4) + plaquette_angle(ang, shifted(n, [d1]), d3, d4))
             * (plaquette_angle(ang, shifted(n, [d3]), d1, d2) + plaquette_angle(ang, shifted(n, [d3, d4]), d1, d2))) / 4
    return two + three


def closed_version(ang, site, g):
    new = moved_links(lambda x, mu: ang[(x, mu)], DIMS, g, lambda a: -a)
    return det(g) * closed_form(new, image(DIMS, site, g), DIRS)


def multilinear(ang, n):
    """pi times (1 / 2 pi) int F ^ F for the multilinear interpolation of the angles: products of the means of
    the four parallel plaquettes"""
    def mean(a, b):
        r = [d for d in DIRS if d not in (a, b)]
        return sum(plaquette_angle(ang, shifted(n, [r[0]] * i + [r[1]] * j), a, b) for i in (0, 1) for j in (0, 1)) / 4
    return mean(1, 2) * mean(3, 4) - mean(1, 3) * mean(2, 4) + mean(1, 4) * mean(2, 3)


def hypercube_links(site):
    out = []
    for mu in DIRS:
        others = [d for d in DIRS if d != mu]
        for bits in itertools.product((0, 1), repeat=3):
            out.append((shifted(site, [d for d, bit in zip(others, bits) if bit]), mu))
    return out


def common_cube(site, first, second):
    """whether a boundary cube of the hypercube at site holds both links"""
    return any((first[0][lam - 1] - second[0][lam - 1]) % 2 == 0 for lam in DIRS if lam not in (first[1], second[1]))


def abelian_field(ang):
    return Cached(DIMS, {key: qexp(a, (0.0, 0.0, 1.0)) for key, a in ang.items()}, {})


def test_angle(x, mu):
    return 0.4 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.7 * x[2] + 1.9 * x[3] + 0.9 * mu)


def smooth_field():
    rng = random.Random(3)
    c = [[rng.uniform(-1, 1) for _ in range(3)] for _ in range(4)]
    m = [[[rng.uniform(-1, 1) for _ in range(3)] for _ in range(4)] for _ in range(4)]
    return sad.Smooth(c, m, 1)


def name(g):
    return "%s %s" % (" ".join(str(k) for k in g[0]), "".join("+" if k > 0 else "-" for k in g[1]))


# ------------------------------------------------------------------ checks

def main(long_run):
    field = sad.first_kind(1.0)

    # a. the list d against the relabelled field
    worst = 0.0
    for d in LISTS:
        g = (d, PLAIN)
        here = sad.saddle_terms(field, ORIGIN, d, 4)
        there = sad.saddle_terms(moved(field, g), image(DIMS, ORIGIN, g), DIRS, 4)
        worst = max(worst, abs(here[0] - there[0]), abs(here[1] - there[1]))
    print("a. the 24 lists d, 4 intervals: (W, P) with the list d minus (W, P) with 1, 2, 3, 4 on the relabelled field: "
          "%.0e at most" % worst)
    assert worst < 1e-13

    # b. the 24 lists on one hypercube
    values = {d: signature(d) * best(16)(field, ORIGIN, d) for d in LISTS}
    print("b. the field of the tests (link angles up to 1.0), the hypercube at the origin; signature x phase, extrapolated "
          "from 16 intervals:")
    for k in range(0, 24, 4):
        print("   " + ";  ".join("%d %d %d %d: %+.6f" % (d + (values[d],)) for d in LISTS[k:k + 4]))
    ordered = sorted(values.values())
    gap = min(q - p for p, q in zip(ordered, ordered[1:]))
    first_two, last_two = 0.0, 0.0
    for d in LISTS:
        a, b, c, e = d
        first_two = max(first_two, abs((values[(b, a, c, e)] - values[d]) - (values[(b, a, e, c)] - values[(a, b, e, c)])))
        last_two = max(last_two, abs((values[(a, b, e, c)] - values[d]) - (values[(b, a, e, c)] - values[(b, a, c, e)])))
    print("   from %+.6f to %+.6f; the smallest distance between two of the 24 values: %.5f" % (ordered[0], ordered[-1], gap))
    print("   the change when the first two roles are exchanged does not depend on the order of the last two (to %.0e), "
          "nor the other way round (to %.0e)" % (first_two, last_two))
    assert gap > 1e-3 and first_two < 5e-4 and last_two < 5e-4
    assert abs(values[DIRS] - 0.274136) < 1e-4 and abs(values[(2, 1, 3, 4)] - 0.289675) < 1e-4

    # c. the reflections of one role
    print("c. one role reflected (version minus the plain one):")
    plain8 = version(field, ORIGIN, IDENTITY, equal(8))
    for role in (1, 2, 3, 4):
        g = (DIRS, tuple(-1 if k == role else 1 for k in DIRS))
        at8 = version(field, ORIGIN, g, equal(8)) - plain8
        fine = version(field, ORIGIN, g, best(32 if role == 4 else 16)) - version(field, ORIGIN, IDENTITY,
                                                                                  best(32 if role == 4 else 16))
        print("   the role %d: 8 equal intervals %+.2e; extrapolated from %d intervals %+.1e"
              % (role, at8, 32 if role == 4 else 16, fine))
        if role == 1:
            assert abs(at8) < 1e-13 and abs(fine) < 1e-13
        elif role == 4:
            assert abs(at8) > 1e-4 and abs(fine) < 3e-5
        else:
            assert abs(fine) > 0.02

    # d. abelian links
    rng = random.Random(7)
    ang = {(x, mu): rng.uniform(-0.4, 0.4) for x in su2.sites(DIMS) for mu in DIRS}
    lattice = abelian_field(ang)
    print("d. abelian links, angles uniform in [-0.4, 0.4]:")
    for d in (DIRS, (3, 1, 4, 2)):
        formula = closed_form(ang, ORIGIN, d) / math.pi
        w, p = grid.extrapolated(lattice, ORIGIN, d, {k: grid.uniform(16) for k in d[1:]})[2]
        coarse = sad.saddle_terms(lattice, ORIGIN, d, 4)[1], sad.saddle_terms(lattice, ORIGIN, d, 8)[1]
        print("   the list %d %d %d %d: closed form %+.9f; P at 4, 8 equal intervals minus it %+.2e, %+.2e; extrapolated "
              "from 16: %+.1e; W = %.0e" % (d + (formula, coarse[0] - formula, coarse[1] - formula, p - formula, abs(w))))
        assert abs(p - formula) < 1e-7 and abs(w) < 1e-12 and 3.5 < (coarse[0] - formula) / (coarse[1] - formula) < 4.5
    whole = multilinear(ang, ORIGIN) / math.pi
    print("   the product of the means of the four parallel plaquettes: %+.9f (not the value of the list 1 2 3 4)" % whole)
    assert abs(whole - closed_form(ang, ORIGIN, DIRS) / math.pi) > 0.01
    whole_numbers = random.Random(11)
    trials = [{(x, mu): Fraction(whole_numbers.randint(-9, 9)) for x in su2.sites(DIMS) for mu in DIRS} for _ in range(4)]
    table = {(d, s): tuple(closed_version(trial, ORIGIN, (d, s)) for trial in trials) for d in LISTS for s in SIGNS}
    classes = {}
    for g, row in table.items():
        classes.setdefault(row, []).append(g)
    home = sorted(classes[table[IDENTITY]])
    print("   exact, on 4 fields of whole numbers: %d different rows of values among the 384 versions, each for %s versions"
          % (len(classes), sorted(set(len(v) for v in classes.values()))))
    print("   the versions with the values of the plain one: " + "; ".join(name(g) for g in home))
    assert len(classes) == 48 and all(len(v) == 8 for v in classes.values())
    assert set(home) == set([(DIRS, (a, 1, 1, b)) for a in (1, -1) for b in (1, -1)]
                            + [((4, 3, 2, 1), (a, -1, -1, b)) for a in (1, -1) for b in (1, -1)])
    for k, trial in enumerate(trials):
        assert sum(row[k] for row in table.values()) / 384 == multilinear(trial, ORIGIN)
    print("   the mean of the 384 versions is the product of the means of the four parallel plaquettes (exactly, on the "
          "4 fields)")
    links = hypercube_links(ORIGIN)
    far = [(p, q) for p, q in itertools.combinations(links, 2) if not common_cube(ORIGIN, p, q)]
    zero = {key: Fraction(0) for key in trials[0]}

    def value(*on):
        return closed_form({**zero, **{link: Fraction(1) for link in on}}, ORIGIN, DIRS)

    single = {link: value(link) for link in links}
    crossed = sum(1 for p, q in far if value(p, q) - single[p] - single[q] != 0)
    near = sum(1 for p, q in itertools.combinations(links, 2)
               if common_cube(ORIGIN, p, q) and value(p, q) - single[p] - single[q] != 0)
    print("   the form of the list 1 2 3 4 in the 32 link angles: of the %d pairs of links without a common boundary cube "
          "%d have a term; of the %d pairs with one, %d" % (len(far), crossed, 496 - len(far), near))
    assert len(far) == 112 and crossed == 0 and near > 100

    # e. Eq. (73): two links changed
    pairs = (("{(0,0,1,0), 2} and {(1,0,0,0), 4}", ((0, 0, 1, 0), 2), ((1, 0, 0, 0), 4), False),
             ("{(0,0,0,0), 1} and {(0,1,1,1), 1}", ((0, 0, 0, 0), 1), ((0, 1, 1, 1), 1), False),
             ("{(0,0,0,0), 1} and {(0,1,1,0), 1}", ((0, 0, 0, 0), 1), ((0, 1, 1, 0), 1), True))
    some = (IDENTITY, ((3, 1, 4, 2), (1, 1, -1, 1)))
    print("e. two links are multiplied by fixed elements; the change of the phase minus the two single changes, mod 2 pi "
          "(extrapolated from 16), for the versions %s and %s:" % (name(some[0]), name(some[1])))
    for label, first, second, together in pairs:
        assert common_cube(ORIGIN, first, second) == together
        got = [mixed(field, ORIGIN, g, first, second, best(16)) for g in some]
        print("   %s (%s): %+.5f, %+.5f" % (label, "in one boundary cube" if together else "no common boundary cube",
                                            got[0], got[1]))
        assert all(abs(x) > 5e-3 for x in got) if together else all(abs(x) < 5e-4 for x in got)
    single_changes = [version(changed(field, link, w), ORIGIN, IDENTITY, best(16)) - values[DIRS]
                      for link, w in ((pairs[0][1], W1), (pairs[0][2], W2))]
    print("   (the single changes of the first pair, plain version: %+.4f, %+.4f)" % tuple(single_changes))
    assert all(abs(x) > 0.05 for x in single_changes)

    # f. the sums over the closed lattice
    print("f. the 16 hypercubes of the lattice (extrapolated from 16):")
    per = {}
    for g in (IDENTITY, ((4, 3, 2, 1), PLAIN), (DIRS, (1, -1, 1, 1))):
        per[g] = [version(field, site, g, best(16)) for site in su2.sites(DIMS)]
        differences = [x - y for x, y in zip(per[g], per[IDENTITY])]
        print("   version %s: the sum of the phases %+.5f; the sum of (version - plain) %+.5f; the largest |version - plain| "
              "on one hypercube %.4f" % (name(g), sum(per[g]), sum(differences), max(abs(x) for x in differences)))
        assert abs(wrap(sum(per[g]))) < 1e-3 and abs(sum(differences)) < 1e-3
        assert g == IDENTITY or max(abs(x) for x in differences) > 0.3

    # g. the size of the link angles
    print("g. link angles up to s; (version - plain) / s^2 on the hypercube at the origin, for the versions 2 1 3 4 ++++, "
          "1 2 3 4 +-++, and 4 3 2 1 +--+ (the one that keeps the value for abelian links):")
    rows = []
    for s in (0.125, 0.25, 0.5, 1.0):
        weak = sad.first_kind(s)
        plain = version(weak, ORIGIN, IDENTITY, best(16))
        rows.append([plain / s ** 2] + [(version(weak, ORIGIN, g, best(16)) - plain) / s ** 2
                                        for g in (((2, 1, 3, 4), PLAIN), (DIRS, (1, -1, 1, 1)), ((4, 3, 2, 1), (1, -1, -1, 1)))])
        print("   s = %.3f: %+.5f, %+.5f, %+.5f  (plain / s^2 = %+.5f)" % (s, rows[-1][1], rows[-1][2], rows[-1][3], rows[-1][0]))
    assert 0.8 < rows[0][1] / rows[1][1] < 1.25 and 0.8 < rows[0][2] / rows[1][2] < 1.25
    assert abs(rows[0][3]) < 2e-4 and abs(rows[1][3]) < 5e-4 and abs(rows[3][3]) > 0.01

    # h. the smooth field
    smooth = smooth_field()
    some = (IDENTITY, (DIRS, (1, -1, -1, 1)), ((2, 1, 3, 4), PLAIN), ((4, 3, 2, 1), PLAIN))
    print("h. A_mu = (c_mu + M_mu,nu x_nu) . sigma on a hypercube of side a; (version / (1 / 4 pi) int tr(F ^ F) - 1) / a, "
          "16 equal intervals:")
    ratios = {}
    for side in (0.1, 0.05, 0.025):
        lattice, whole = smooth.field(side), smooth.integral(side)
        ratios[side] = [version(lattice, ORIGIN, g, equal(16)) / whole for g in some]
        print("   a = %.3f: %s" % (side, ";  ".join("%s: %+.4f" % (name(g), (r - 1) / side) for g, r in zip(some, ratios[side]))))
    last = ratios[0.025]
    assert all(abs(r - 1) < 0.06 for r in last) and all(abs(r - 1) > 0.02 for r in last)
    assert abs((last[0] - 1) + (last[1] - 1)) < 2e-3

    # i. the numbers of the tests
    print("i. the numbers of the tests:")
    four = [nano(equal(4)(field, ORIGIN, d)) for d in ((2, 1, 3, 4), (1, 2, 4, 3), (4, 3, 2, 1), (3, 1, 4, 2))]
    print("   the phase at 4 equal intervals, in 10^-9, for the lists 2 1 3 4, 1 2 4 3, 4 3 2 1, 3 1 4 2 (in the test: "
          "the list 1 2 3 4 on the relabelled field): %s" % four)
    mirror = moved(field, (DIRS, (-1, 1, 1, 1)))
    both = equal(4)(mirror, (1, 0, 0, 0), DIRS) + equal(4)(field, ORIGIN, DIRS)
    print("   the direction 1 reflected: the phase of the hypercube at (1, 0, 0, 0), 4 equal intervals, plus that of the "
          "field at the origin: %.0e" % abs(both))
    assert abs(both) < 1e-13
    ang = {(x, mu): test_angle(x, mu) for x in su2.sites(DIMS) for mu in DIRS}
    lattice = abelian_field(ang)
    for d in (DIRS, (3, 1, 4, 2)):
        formula = closed_form(ang, ORIGIN, d) / math.pi
        w, p = grid.extrapolated(lattice, ORIGIN, d, grid.adapted_grids(lattice, ORIGIN, d, 8))[2]
        print("   abelian links with the angles 0.4 sin(1.3 x1 + 2.1 x2 + 0.7 x3 + 1.9 x4 + 0.9 mu), the list %d %d %d %d: "
              "closed form %+.12f (in 10^-9: %d); P extrapolated from 8 minus it %+.1e; W %.0e"
              % (d + (formula, nano(formula), p - formula, abs(w))))
        assert abs(p - formula) < 2e-7 and abs(w) < 1e-12
    low, far_link, near_link = ((0, 0, 0, 0), 4), ((1, 1, 1, 0), 4), ((1, 0, 0, 0), 4)
    apart = mixed(field, ORIGIN, IDENTITY, low, far_link, best(8))
    close = mixed(field, ORIGIN, IDENTITY, low, near_link, best(8))
    print("   two links changed, extrapolated from 8: {(0,0,0,0), 4} and {(1,1,1,0), 4} (no common boundary cube): %+.6f; "
          "{(0,0,0,0), 4} and {(1,0,0,0), 4} (in one): %+.6f" % (apart, close))
    assert not common_cube(ORIGIN, low, far_link) and common_cube(ORIGIN, low, near_link)
    assert abs(apart) < 3e-4 and abs(close) > 0.03

    if long_run:
        every = {(d, s): version(field, ORIGIN, (d, s), best(16)) for d in LISTS for s in SIGNS}
        sets = {}
        for (d, s), v in every.items():
            sets.setdefault((d, s[1], s[2]), []).append(v)
        centres = sorted(sum(v) / 4 for v in sets.values())
        print("(long) the 384 versions on the hypercube at the origin (extrapolated from 16): from %+.5f to %+.5f; %d sets "
              "{list, signs of the roles 2 and 3}; the largest spread inside a set %.1e; the smallest distance between "
              "two sets %.1e" % (min(every.values()), max(every.values()), len(sets),
                                 max(max(v) - min(v) for v in sets.values()),
                                 min(q - p for p, q in zip(centres, centres[1:]))))
        turned = ((4, 3, 2, 1), (1, -1, -1, 1))
        print("(long) the reversed list with the roles 2 and 3 reflected, extrapolated from 32: %+.6f; the plain version: "
              "%+.6f" % (version(field, ORIGIN, turned, best(32)), version(field, ORIGIN, IDENTITY, best(32))))
        for side in (0.1, 0.05, 0.025):
            lattice, whole = smooth.field(side), smooth.integral(side)
            got = [version(lattice, ORIGIN, (d, s), equal(16)) / whole for d in LISTS for s in SIGNS]
            print("(long) the smooth field, a = %.3f: the 384 versions over the integral from %.5f to %.5f; their mean "
                  "minus 1: %+.2e" % (side, min(got), max(got), sum(got) / 384 - 1))
        import su2instanton_reference as inst
        some = (IDENTITY, ((4, 3, 2, 1), PLAIN), (DIRS, (1, -1, 1, 1)), ((2, 1, 3, 4), PLAIN))
        centred = inst.field(4, (1.5, 1.5, 1.5, 1.5), 1.2)
        for g in some[:3]:
            there = moved(centred, g)
            phases = [det(g) * equal(8)(there, site, DIRS) for site in su2.sites(there.dims)]
            print("(long) the instanton at the centre of a hypercube, 4^4, size 1.2, 8 equal intervals, version %s: charge "
                  "%+.5f, the largest phase %+.4f" % (name(g), sum(phases) / (2 * math.pi), max(phases)))
        centre, site = (1.7, 1.6, 1.55, 1.8), (1, 1, 1, 1)
        for g in some:
            low, high = 0.6, 1.2
            for _ in range(14):
                middle = (low + high) / 2
                if version(inst.field(4, centre, middle), site, g, best(16)) < 0:
                    low = middle
                else:
                    high = middle
            print("(long) the instanton with its centre at (1.7, 1.6, 1.55, 1.8), version %s: the phase of the hypercube "
                  "(1, 1, 1, 1) passes pi between the sizes %.5f and %.5f" % (name(g), low, high))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
