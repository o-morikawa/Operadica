"""
Reference for the phases of Eq. (49) of Zhang and Chen, arXiv:2411.07195
(version 4), on a lattice with 't Hooft lines, when the links commute: the
sum over the hypercubes away from the lines is written with the cup
products.  On top of su2abelian_reference.py, cupconvention_reference.py,
cubical_reference.py, su2grid_reference.py and su2saddle_reference.py; no
new function of Operadica`NonAbelian`.

Setting (chosen here; the paper has no such background).  B is a cochain
with the values 0 and 1 on the plaquettes.  A cube on which dB is odd is a
Z_2 monopole, and a line of such cubes is a 't Hooft line, with q = dB on
its cubes.  A hypercube is called flat when dB is even on its eight cubes.
There B = d lambda (mod 2) for signs lambda on the 32 links, the links are
multiplied by (-1)^lambda, and the phase of Eq. (49) is computed as before
(another lambda is a gauge transformation by signs).  Let

    F = the sum of these phases over the flat hypercubes   (mod 2 pi).

A weight exp(i theta F / 2 pi) is a theta term away from the lines.  The
hypercubes that are not flat, here the eight that hold a cube of a line,
have no phase in this setting.

The formula.  For links exp(i a sigma_3) the multiplied links have the
plaquette angles f = da + pi B (no folding is needed while |f| < pi, as in
the field used here), and by su2abelian_reference.py the phase of a flat
hypercube h is

    Phi_h(f) = (1 / 2 pi) [mean over the 16 conventions eps of
                           (f u_eps f)_h  -  (dM)_h].

On a periodic lattice the sum of dM is zero.  With the Leibniz rule, for
each convention,

    (1 / 2 pi) sum over all h of (f u_eps f)_h
       = (1 / 2) sum (a u_eps dB - dB u_eps a) + (pi / 2) sum (B u_eps B),

and a u dB, dB u a are the links of a across a cube of a line, at two
opposite corners of the cube.  For straight lines in the direction 4 they
add up to holonomies H = sum over x4 of a_4 at these corners:

       = - sum over the lines of q (H(corner) + H(opposite corner)) / 2
         + (pi / 2) sum (B u_eps B).

The mean over the conventions is the mean over the 8 corners, so

    F = W - sum over the hypercubes that are not flat of Phi_h(f),
    W = - sum over the lines of q <H> + (pi / 2) <sum (B u B)>,

where the last sum depends on the plaquette angles of those hypercubes
only.  This was derived here, by hand, before the numbers; it is not in the
paper.

The field.  4^4.  B = 1 on the plaquettes (2, 3) at x1 = 1 and x1 = 2,
(x2, x3) = (1, 1), every x4.  Then dB = +1 on the cubes (1, 2, 3) at
(0, 1, 1, t) (line 1, q = +1) and -1 at (2, 1, 1, t) (line 2, q = -1); 8 of
the 256 hypercubes are not flat.  a is the minimum of the sum of
(da + pi B)^2, found by conjugate gradients, plus the noise
0.15 sin(1.3 x1 + 2.1 x2 + 0.7 x3 + 1.9 x4 + 0.9 mu).  For this B,
B u_eps B = 0 in every convention.

What was found (the predictions were written first; one failed in part,
as said in docs/DESIGN.ja.md).

 1. On the 248 flat hypercubes the phases of the SU(2) functions (grids
    that follow the field, extrapolated) agree with Phi_h(f) to 5.9e-8 from
    8 intervals (3.7e-9 from 16 on the 24 hypercubes where the difference
    was largest).
 2. The identity: the sum of Phi_h(f) over the flat hypercubes is
    -0.084004529 = W - (the sum over the 8 others) = -0.080861822 -
    0.003142707, with W computed by the Leibniz rule and as the mean of the
    holonomies.
 3. The 16 conventions: (1 / 2 pi) sum of f u_eps f over all hypercubes
    takes 4 values, from -0.217044 to 0.100198, each equal to the pair of
    holonomies above.  The conventions differ in the corners through which
    the Wilson line goes, and not in its charge.
 4. Holonomies on plateaus (a_4 + phi1 / 4 for x1 = 0, 1 and + phi2 / 4 for
    x1 = 2, 3): F changes by -(phi1 - phi2), exactly in the formula and to 6
    digits in the SU(2) functions.  With the weight exp(i theta F / 2 pi), a
    line with q carries the charge -q theta / 2 pi of the U(1) of the links
    (the Witten effect), one unit at theta = 2 pi.
 5. Links that do not commute: the links in the direction 4 on the 8
    columns through the corners of the cubes of line 1 are multiplied by
    exp(i (phi / 4) n . sigma), n = (sin gamma, 0, cos gamma).  The change
    of F is -phi for gamma = 0 and stays within 0.005 of -phi cos gamma up
    to phi = 0.8 (gamma = pi / 3, pi / 2, 2 pi / 3); at gamma = pi / 2 it is
    even in phi and about -0.0016 phi^2.
 6. With an SU(2) noise of angle 0.3 on every link, multiplying a link far
    from the lines by a rotation of angle 0.5 changes F by 3.3e-5 from 8
    intervals and 2e-6 from 16; the same for a link of a cube of line 1
    changes it by 0.00222 and 0.00225.

Checked here:
 a. the background: the lines, the flat hypercubes, the minimum, df;
 b. the identity 2 (to 1e-9), and B u_eps B = 0, B u_1 dB = 0;
 c. the 16 conventions against the pairs of holonomies (to 1e-12);
 d. 1, with 8 intervals;
 e. 4 for (phi1, phi2) = (0.6, 0);
 f. 5 for gamma = 0 in the formula, and for phi = 0.4 with gamma = pi / 3
    and pi / 2 in the SU(2) functions;
 g. 6.

With the argument long: 16 intervals in d, three plateaus, three angles
phi at four gamma, the two signs of phi at gamma = pi / 2 with 16
intervals.  3 to 7 minutes; nothing is asserted there.

Limits.  Commuting links, but for 5 and 6; one lattice, one B with two
straight lines, one field; |f| at most 0.95.  No term is defined on the
hypercubes that are not flat, for links that do not commute.  For this B
the terms through which a framing of the lines could enter, B u B and
B u_1 dB, are zero, and nothing is said about them.

Run:  python3 reference/su2thooft_reference.py      (about 40 seconds)
      python3 reference/su2thooft_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""
import itertools
import math
import random
import sys

import cubical_reference as cr
import cupconvention_reference as cc
import su2abelian_reference as ab
import su2grid_reference as grid
import su2saddle_reference as sad
from su2interpolation_reference import qexp, qmul, unit

L = 4
DIMS = (L,) * 4
DIRS = (1, 2, 3, 4)
LAT = cr.Lattice(4, L)
SITES = list(itertools.product(range(L), repeat=4))
EPS = list(itertools.product((1, -1), repeat=4))
PLAQS = [(x, s) for x in SITES for s in itertools.combinations(DIRS, 2)]
PI = math.pi

B = {(x, (2, 3)): 1 for x in SITES if x[0] in (1, 2) and x[1] == 1 and x[2] == 1}
BC = cr.Cochain(LAT, 2, lambda x, s: B.get((x, s), 0))
DB = cr.delta(BC)
LINES = {q: [x for x in SITES if DB(x, (1, 2, 3)) == q] for q in (1, -1)}


def cubes_of(n):
    for mu in DIRS:
        rest = tuple(d for d in DIRS if d != mu)
        yield n, rest
        yield LAT.shift(n, [mu]), rest


FLAT = [n for n in SITES if all(DB(x, s) % 2 == 0 for x, s in cubes_of(n))]
OTHERS = [n for n in SITES if n not in FLAT]
FLATSET = set(FLAT)


def boundary(x, s):
    """the links of the plaquette (x, s) with the signs of the coboundary"""
    mu, nu = s
    return (((LAT.shift(x, [mu]), nu), 1), ((x, nu), -1), ((LAT.shift(x, [nu]), mu), -1), ((x, mu), 1))


def d_links(a):
    return {p: sum(sign * a[link] for link, sign in boundary(*p)) for p in PLAQS}


def d_transpose(v):
    out = {(x, mu): 0.0 for x in SITES for mu in DIRS}
    for p in PLAQS:
        for link, sign in boundary(*p):
            out[link] += sign * v[p]
    return out


def minimum():
    """a with the smallest sum of (da + pi B)^2, by conjugate gradients on the normal equations, from zero"""
    keys = [(x, mu) for x in SITES for mu in DIRS]
    r = d_transpose({p: -PI * B.get(p, 0) for p in PLAQS})
    a = {k: 0.0 for k in keys}
    p = dict(r)
    rr = first = sum(v * v for v in r.values())
    count = 0
    while rr > 1e-28 * first and count < 2000:
        ap = d_transpose(d_links(p))
        step = rr / sum(p[k] * ap[k] for k in keys)
        for k in keys:
            a[k] += step * p[k]
            r[k] -= step * ap[k]
        new = sum(v * v for v in r.values())
        for k in keys:
            p[k] = r[k] + (new / rr) * p[k]
        rr = new
        count += 1
    return a, count


def noise(x, mu, strength):
    return strength * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.7 * x[2] + 1.9 * x[3] + 0.9 * mu)


def flux(a):
    da = d_links(a)
    table = {p: da[p] + PI * B.get(p, 0) for p in PLAQS}
    return cr.Cochain(LAT, 2, lambda x, s: table[(x, s)])


def formula_values(f):
    """Phi_h(f) for every hypercube"""
    form = ab.formula(f)
    return {n: form(n, DIRS) / (2 * PI) for n in SITES}


def holonomy(a, corner):
    return sum(a[((corner[0], corner[1], corner[2], t), 4)] for t in range(L))


def corners(base):
    return [tuple((base[i] + e[i]) % L for i in range(3)) for e in itertools.product((0, 1), repeat=3)]


def line_cubes():
    """(q, the first three coordinates of the cubes) for the two lines"""
    return [(q, sites[0][:3]) for q, sites in LINES.items()]


def wilson(a):
    """- sum over the lines of q times the holonomy averaged over the 8 corners"""
    return -sum(q * sum(holonomy(a, c) for c in corners(base)) / 8 for q, base in line_cubes())


def leibniz(a):
    """(1 / 2) sum (a u_eps dB - dB u_eps a) + (pi / 2) sum (B u_eps B) for the 16 conventions, and the 16 sums of B u_eps B"""
    one = cr.Cochain(LAT, 1, lambda x, s: a[(x, s[0])])
    each, bb = [], []
    for eps in EPS:
        bb.append(cc.integrate(LAT, cc.displaced_cup(eps, BC, BC)))
        each.append(0.5 * (cc.integrate(LAT, cc.displaced_cup(eps, one, DB)) - cc.integrate(LAT, cc.displaced_cup(eps, DB, one))) + 0.5 * PI * bb[-1])
    return each, bb


def pair_of_holonomies(a, eps):
    out = 0.0
    for q, base in line_cubes():
        minus = tuple((base[i] + (1 if eps[i] == -1 else 0)) % L for i in range(3))
        plus = tuple((base[i] + (1 if eps[i] == 1 else 0)) % L for i in range(3))
        out -= q * (holonomy(a, minus) + holonomy(a, plus)) / 2
    return out


def signs(n):
    """lambda on the 32 links of the hypercube at n with d lambda = B (mod 2): zero on the links that a path in the order of
    the directions uses, the others fixed plaquette by plaquette"""
    at = lambda y: tuple((p + q) % L for p, q in zip(n, y))
    lam = {}

    def value(y, mu):
        if (y, mu) not in lam:
            later = [nu for nu in DIRS if nu > mu and y[nu - 1]]
            if not later:
                lam[(y, mu)] = 0
            else:
                nu = later[-1]
                y0 = tuple(c - (i == nu - 1) for i, c in enumerate(y))
                y1 = tuple(c + (i == mu - 1) for i, c in enumerate(y0))
                lam[(y, mu)] = (value(y0, mu) + value(y0, nu) + value(y1, nu) + B.get((at(y0), (mu, nu)), 0)) % 2
        return lam[(y, mu)]
    return {(at(y), mu): value(y, mu) for y in itertools.product((0, 1), repeat=4) for mu in DIRS if not y[mu - 1]}


def phase(links, n, size):
    """the phase of Eq. (49) of the flat hypercube at n, with the links multiplied by the signs"""
    local = {k: tuple(-t for t in links[k]) if s else links[k] for k, s in signs(n).items()}
    field = sad.Cached(DIMS, local, {})
    w, p = grid.extrapolated(field, n, DIRS, grid.adapted_grids(field, n, DIRS, size))[2]
    return sad.wrap(w + p)


def holders(link):
    """the flat hypercubes that hold the link (x, mu)"""
    x, mu = link
    out = []
    for e in itertools.product((0, 1), repeat=3):
        n = list(x)
        for d, back in zip([d for d in DIRS if d != mu], e):
            n[d - 1] = (n[d - 1] - back) % L
        if tuple(n) in FLATSET:
            out.append(tuple(n))
    return out


def change(before, links, size, sites):
    """the sum over sites of the changes of the phases, each change folded into (-pi, pi]"""
    return sum(sad.wrap(phase(links, n, size) - before[n]) for n in sites)


COLUMNS = corners(LINES[1][0][:3])
COLUMN_LINKS = [((c[0], c[1], c[2], t), 4) for c in COLUMNS for t in range(L)]
AFFECTED = sorted({n for link in COLUMN_LINKS for n in holders(link)})


def turned(links, phi, gamma):
    axis = (math.sin(gamma), 0.0, math.cos(gamma))
    moved = dict(links)
    for link in COLUMN_LINKS:
        moved[link] = qmul(qexp(phi / L, axis), links[link])
    return moved


def main(long_run):
    # a. the background
    a0, count = minimum()
    f0 = flux(a0)
    cube = LINES[1][0]
    faces = [(cube, (2, 3)), (LAT.shift(cube, [1]), (2, 3)), (cube, (1, 3)), (LAT.shift(cube, [2]), (1, 3)), (cube, (1, 2)), (LAT.shift(cube, [3]), (1, 2))]
    action = sum(f0(*p) ** 2 for p in PLAQS)
    print("a. 4^4, B = 1 on %d plaquettes; line 1 (q = +1) on the cubes (1, 2, 3) at %s, line 2 (q = -1) at %s; flat hypercubes %d, others %d"
          % (len(B), LINES[1], LINES[-1], len(FLAT), len(OTHERS)))
    print("   the minimum of the sum of (da + pi B)^2: %.6f after %d steps (pi^2 times the number of plaquettes of B: %.3f); largest |a_4| %.1e, "
          "largest |f| %.4f; f on the 6 faces of a cube of line 1: %s"
          % (action, count, PI ** 2 * len(B), max(abs(a0[(x, 4)]) for x in SITES), max(abs(f0(*p)) for p in PLAQS), ", ".join("%.4f" % f0(*p) for p in faces)))
    assert len(FLAT) == 248 and sorted(OTHERS) == sorted(LINES[1] + LINES[-1]) and len(B) == 8
    assert abs(action - 17.765288) < 1e-5 and max(abs(a0[(x, 4)]) for x in SITES) < 1e-12
    assert abs(cr.delta(f0)(cube, (1, 2, 3)) - PI) < 1e-9, "the flux pi out of a cube of line 1"
    a = {(x, mu): a0[(x, mu)] + noise(x, mu, 0.15) for x in SITES for mu in DIRS}
    f = flux(a)
    df = cr.delta(f)
    on_lines = sorted({round(df(x, (1, 2, 3)) / PI, 9) for q in LINES for x in LINES[q]})
    elsewhere = max(abs(df(x, s)) for x, s in LAT.cells(3) if not (s == (1, 2, 3) and (x in LINES[1] or x in LINES[-1])))
    largest = max(abs(f(*p)) for p in PLAQS)
    print("   with the noise: largest |f| %.4f; df / pi on the cubes of the lines: %s; largest |df| elsewhere %.1e" % (largest, on_lines, elsewhere))
    assert abs(largest - 0.9487) < 1e-4 and on_lines == [-1.0, 1.0] and elsewhere < 1e-12

    # b. the identity
    form = formula_values(f)
    flat, others = sum(form[n] for n in FLAT), sum(form[n] for n in OTHERS)
    each, bb = leibniz(a)
    w_leibniz, w_corners = sum(each) / 16, wilson(a)
    cup1 = cr.higher_cup(1, BC, DB)
    largest_cup1 = max(abs(cup1(n, DIRS)) for n in SITES)
    print("b. the sum of Phi_h(f) over the flat hypercubes %.9f; W by the Leibniz rule %.9f, by the holonomies at the corners %.9f; the sum over "
          "the %d others %.9f; W minus that sum %.9f" % (flat, w_leibniz, w_corners, len(OTHERS), others, w_leibniz - others))
    print("   the sums of B u_eps B, 16 conventions: largest %.1e; B u_1 dB on the hypercubes: largest %.1e" % (max(abs(v) for v in bb), largest_cup1))
    assert abs(flat - (w_leibniz - others)) < 1e-9 and abs(w_leibniz - w_corners) < 1e-9
    assert abs(flat + 0.084004529) < 1e-8 and abs(w_corners + 0.080861822) < 1e-8 and abs(others - 0.003142707) < 1e-8
    assert max(abs(v) for v in bb) == 0 and largest_cup1 == 0

    # c. the 16 conventions
    conventions = [cc.integrate(LAT, cc.displaced_cup(eps, f, f)) / (2 * PI) for eps in EPS]
    worst_pair = max(abs(pair_of_holonomies(a, eps) - value) for eps, value in zip(EPS, conventions))
    different = sorted({round(v, 9) for v in conventions})
    print("c. (1 / 2 pi) sum over all hypercubes of f u_eps f: %d values among the 16 conventions, %s; against the pairs of holonomies: largest "
          "difference %.1e; against the Leibniz rule %.1e; mean %.9f"
          % (len(different), ", ".join("%.6f" % v for v in different), worst_pair, max(abs(x - y) for x, y in zip(conventions, each)), sum(conventions) / 16))
    assert len(different) == 4 and worst_pair < 1e-12 and max(abs(x - y) for x, y in zip(conventions, each)) < 1e-12
    assert abs(different[0] + 0.217044) < 1e-6 and abs(different[-1] - 0.100198) < 1e-6 and abs(sum(conventions) / 16 - w_corners) < 1e-12

    # d. the SU(2) functions on the flat hypercubes
    links = {k: qexp(v, (0.0, 0.0, 1.0)) for k, v in a.items()}
    base = {n: phase(links, n, 8) for n in FLAT}
    diffs = {n: abs(sad.wrap(base[n] - form[n])) for n in FLAT}
    worst = max(diffs, key=diffs.get)
    print("d. the phases of Eq. (49) with the links multiplied by the signs, 8 intervals: largest |phase - Phi_h(f)| over the %d flat hypercubes "
          "%.2e (at %s); the sum of the phases %.6f" % (len(FLAT), diffs[worst], worst, sum(base.values())))
    assert diffs[worst] < 1e-6 and abs(sad.wrap(sum(base.values()) - flat)) < 1e-5

    # e. holonomies on plateaus
    def plateau(phi1, phi2):
        moved = dict(a)
        for x in SITES:
            moved[(x, 4)] += (phi1 if x[0] in (0, 1) else phi2) / L
        formm = formula_values(flux(moved))
        touched = [n for n in FLAT if abs(formm[n] - form[n]) > 1e-12]
        by_formula, rest = sum(formm[n] for n in FLAT) - flat, sum(formm[n] for n in OTHERS) - others
        by_code = change(base, {k: qexp(v, (0.0, 0.0, 1.0)) for k, v in moved.items()}, 8, touched)
        print("   (phi1, phi2) = (%.1f, %.1f): -(phi1 - phi2) = %+.4f; Phi: %+.9f (the %d others change by %.1e); SU(2) functions, 8 intervals, "
              "%d hypercubes: %+.6f" % (phi1, phi2, -(phi1 - phi2), by_formula, len(OTHERS), rest, len(touched), by_code))
        return by_formula, rest, by_code
    print("e. a_4 + phi1 / 4 for x1 = 0, 1 and a_4 + phi2 / 4 for x1 = 2, 3; the change of F:")
    got = plateau(0.6, 0.0)
    assert abs(got[0] + 0.6) < 1e-9 and abs(got[1]) < 1e-12 and abs(got[2] + 0.6) < 1e-5

    # f. the 8 columns of line 1
    print("f. the links in the direction 4 on the 8 columns %s, multiplied by exp(i (phi / 4) n . sigma), n = (sin gamma, 0, cos gamma); "
          "%d flat hypercubes hold them; the change of F:" % (COLUMNS, len(AFFECTED)))
    for phi in (0.4,) if not long_run else (0.2, 0.4, 0.8):
        moved = dict(a)
        for link in COLUMN_LINKS:
            moved[link] += phi / L
        formm = formula_values(flux(moved))
        by_formula, rest = sum(formm[n] - form[n] for n in FLAT), sum(formm[n] - form[n] for n in OTHERS)
        print("   gamma = 0, phi = %.1f: Phi: %+.9f (the %d others change by %.1e)" % (phi, by_formula, len(OTHERS), rest))
        assert abs(by_formula + phi) < 1e-9 and abs(rest) < 1e-12
    for gamma, name in ((PI / 3, "pi / 3"), (PI / 2, "pi / 2")):
        got = change(base, turned(links, 0.4, gamma), 8, AFFECTED)
        print("   gamma = %s, phi = 0.4: SU(2) functions, 8 intervals: %+.6f; -phi cos gamma = %+.6f" % (name, got, -0.4 * math.cos(gamma)))
        assert abs(got + 0.4 * math.cos(gamma)) < 0.001
        assert gamma < 1.5 or -0.0004 < got < -0.0001

    # g. SU(2) noise
    rng = random.Random(20261229)
    rough = {}
    for key, q in links.items():
        axis = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        rough[key] = qmul(qexp(0.3 * rng.uniform(-1, 1), axis), q)
    kick = qexp(0.5, unit((0.3, -0.8, 0.5)))
    print("g. an SU(2) noise of angle up to 0.3 on every link; one link multiplied by a rotation of angle 0.5; the change of F:")
    rows = []
    for name, link in (("far from the lines", ((3, 3, 3, 0), 2)), ("of a cube of line 1", (LINES[1][0], 2))):
        hs = holders(link)
        row = []
        for size in (8, 16):
            before = {n: phase(rough, n, size) for n in hs}
            moved = dict(rough)
            moved[link] = qmul(kick, rough[link])
            row.append(change(before, moved, size, hs))
        print("   the link %s, %s (%d flat hypercubes hold it): %+.6f from 8 intervals, %+.6f from 16" % (link, name, len(hs), row[0], row[1]))
        rows.append(row)
    assert abs(rows[0][0]) < 2e-4 and abs(rows[0][1]) < 2e-5 and abs(rows[0][1]) < abs(rows[0][0]) / 3
    assert 0.0015 < rows[1][0] < 0.003 and abs(rows[1][1] / rows[1][0] - 1) < 0.05

    if long_run:
        near = sorted(FLAT, key=lambda n: -diffs[n])[:24]
        print("(long) d with 16 intervals on the 24 hypercubes with the largest differences: largest |phase - Phi_h(f)| %.2e"
              % max(abs(sad.wrap(phase(links, n, 16) - form[n])) for n in near))
        print("(long) e, the other plateaus:")
        plateau(1.0, 0.0)
        plateau(0.4, -0.4)
        print("(long) f, SU(2) functions, 8 intervals:")
        for gamma, name in ((0.0, "0"), (PI / 3, "pi / 3"), (PI / 2, "pi / 2"), (2 * PI / 3, "2 pi / 3")):
            for phi in (0.2, 0.4, 0.8):
                got = change(base, turned(links, phi, gamma), 8, AFFECTED)
                print("   (long) gamma = %s, phi = %.1f: %+.6f; -phi cos gamma = %+.6f; -atan2(sin phi cos gamma, cos phi) = %+.6f"
                      % (name, phi, got, -phi * math.cos(gamma), -math.atan2(math.sin(phi) * math.cos(gamma), math.cos(phi))))
        base16 = {n: phase(links, n, 16) for n in AFFECTED}
        for phi in (-0.4, 0.4):
            print("   (long) gamma = pi / 2, phi = %+.1f, 16 intervals: %+.6f" % (phi, change(base16, turned(links, phi, PI / 2), 16, AFFECTED)))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
