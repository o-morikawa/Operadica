"""
Reference for the saddle point of the Chern-Simons phase around a hypercube
of Zhang and Chen, arXiv:2411.07195 (version 4), Eq. (49), on grids that
follow the field, and for its extrapolation (SU2SaddleGrid,
SU2SaddleExtrapolation and the form of SU2SaddleTerms with three grids, of
Operadica`NonAbelian`), on top of su2saddle_reference.py.

The two terms W and P of su2saddle_reference.py are computed from the values
of the lines at the corners of the cells of a grid on each face of the cube
{n + d1, {d2, d3, d4}}, and both are integrals of 2-forms pulled back to the
face.  So the same sums hold on any grid that is a product of two lists of
coordinates.  Here there is one list for each of the directions d2, d3, d4,
used on all faces that contain the direction, so that the triangles on the
six faces still make a closed surface.  Every list contains 1/2, where the
interpolations have kinks.

The grid that follows the field.  Start from the uniform grid of n intervals
(n even).  For a direction, the monitor of an interval is the largest
distance (the Frobenius norm of the difference of the 2 x 2 matrices; here
sqrt(2) times the distance of the quaternions) between the values at its two
ends, over the faces that contain the direction, over T on the two faces
and A, B, C on the upper one, and over the other coordinate.  The weight of
an interval is its monitor plus its length times the sum of the monitors.
The new points cut the cumulative weight into equal parts, separately on
[0, 1/2] and on [1/2, 1], with n/2 intervals on each.  This is repeated
(two rounds unless said otherwise).  The monitor does not change under a
gauge transformation, so W and P on this grid do not either.

The extrapolation.  Both sums are of the second order: when every interval
is cut in two at its middle, the error falls to a quarter in the leading
order, for any grid.  So with (W1, P1) on a grid and (W2, P2) on the grid
with the middles added, W2 + (W2 - W1) / 3 and P2 + (P2 - P1) / 3 are of
a higher order (W2 - W1 is taken in (-pi, pi]).

Why both are needed (found here; the numbers are printed below):
  - a plaquette interpolated in the second way goes from 1 to -1 on a half
    circle while its coordinate goes from 0 to 1/2, so the lines turn fast
    everywhere on such faces, not in a small region: a grid that follows
    the field does not help there, the extrapolation does;
  - in rough fields, and where two directions of the second way are nearly
    opposite, the lines turn fast in narrow regions: there the uniform grid
    is not yet in the regime where the error falls as 1 / n^2, and the grid
    that follows the field is.

Checked here:
 a. on uniform grids the sums are those of su2saddle_reference.py (the same
    floating-point numbers);
 b. for links exp(i a sigma_3) with constant plaquette angles the grid that
    follows the field is the uniform grid, and the extrapolation from 8 and
    16 intervals gives the closed form (f_12 f_34 - f_13 f_24 + f_14 f_23)
    / pi to 1e-9;
 c. the grids, and W and P on them, do not change under a gauge
    transformation, to rounding;
 d. one hypercube: on a grid and on its refinements (8, 16, 32, 64
    intervals) the differences fall by factors that go to 4 (5.6, 4.3);
 e. Eq. (53): the sum of W + P over the 16 hypercubes of the periodic 2^4
    lattice, on the grid that follows the field, on its refinement and
    extrapolated, for the fields of su2saddle_reference.py: link angles up
    to 1.0 and 1.6 with all plaquettes interpolated in the first way, one
    link times -1 with the six plaquettes around it interpolated in the
    second way (angles up to 1.0 and 1.6), and angles up to 2.4 with all
    plaquettes in the first way;
 f. how uneven the grids are;
 g. the numbers of the tests.

With the argument long, the sums of e are also printed for three more
fields: one link times -1 with link angles up to 1.3, the field of the
tests of su2interpolation_reference.py (angles up to 2.4, a third of the
plaquettes in the second way), and angles up to 2.0 in the first way; from
32 intervals (refined to 64) for all eight fields; and from 64 intervals
(refined to 128) for the two slowest.  That takes about 7 minutes in all;
nothing is asserted there.

Run:  python3 reference/su2grid_reference.py      (about 30 seconds)
"""

import math
import sys

import su2interpolation_reference as su2
import su2saddle_reference as sad
from su2interpolation_reference import ONE, axis_angle, qinv, qmul, qprod
from su2saddle_reference import (DIMS, DIRS, ORIGIN, SIGN, Cached, general_inverse, nano, qadd, qscale,
                                 solid_angle, volume_density, wrap)

ROUNDS = 2
ROOT2 = math.sqrt(2.0)


def uniform(size):
    return [i / size for i in range(size + 1)]


def face_grids(field, n, dirs, grids):
    """as su2saddle_reference.face_grids, with the coordinates grids[d] in the direction d"""
    d1, inner = dirs[0], tuple(dirs[1:])
    faces, lines = {}, {}
    for mu in inner:
        rest = tuple(d for d in inner if d != mu)
        t1, t2 = grids[rest[0]], grids[rest[1]]
        faces[(mu, 0)] = [[field.cube_line(n, (d1,) + rest, d1, y1, y2) for y2 in t2] for y1 in t1]
        a_grid, b_grid, c_grid = [], [], []
        for y1 in t1:
            a_row, b_row, c_row = [], [], []
            for y2 in t2:
                coords = {mu: 1.0, rest[0]: y1, rest[1]: y2}
                yb, yg = coords[inner[1]], coords[inner[2]]
                a_row.append(field.cube_line(n, inner, mu, yb, yg))
                b_row.append(field.cube_line(field.step(n, mu), (d1,) + rest, d1, y1, y2))
                c_row.append(field.cube_line(field.step(n, d1), inner, mu, yb, yg))
            a_grid.append(a_row)
            b_grid.append(b_row)
            c_grid.append(c_row)
        lines[mu] = (a_grid, b_grid, c_grid)
        faces[(mu, 1)] = [[qprod(a_grid[i][j], b_grid[i][j], qinv(c_grid[i][j])) for j in range(len(t2))]
                          for i in range(len(t1))]
    return faces, lines


def mean_point(faces, inner):
    total = (0.0, 0.0, 0.0, 0.0)
    for grid in faces.values():
        for row in grid:
            total = qadd(total, *row)
    norm = math.sqrt(sum(t * t for t in total))
    return faces[(inner[0], 0)][0][0] if norm < 1e-9 else qscale(1 / norm, total)


def first_term(faces, inner, base):
    total = 0.0
    for (mu, s), grid in faces.items():
        polar = [[axis_angle(qmul(t, qinv(base))) for t in row] for row in grid]
        part = 0.0
        for i in range(len(grid) - 1):
            for j in range(len(grid[0]) - 1):
                for tri in (((i, j), (i + 1, j), (i + 1, j + 1)), ((i, j), (i + 1, j + 1), (i, j + 1))):
                    pts = [polar[a][b] for a, b in tri]
                    if any(p[1] is None for p in pts):
                        continue
                    part += sum(volume_density(p[0]) for p in pts) / 3 * solid_angle(*[p[1] for p in pts])
        total += SIGN[inner.index(mu)] * (2 * s - 1) * part
    return -total / math.pi


def second_term(lines, inner):
    total = 0.0
    for k, mu in enumerate(inner[:2]):
        a_grid, b_grid, c_grid = lines[mu]
        ci_grid = [[qinv(c) for c in row] for row in c_grid]
        part = 0.0
        for i in range(len(a_grid) - 1):
            for j in range(len(a_grid[0]) - 1):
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


def terms_on(field, n, dirs, grids):
    """(W, P) of Eq. (49) for the hypercube {n, dirs} on the grids {direction: coordinates}"""
    faces, lines = face_grids(field, n, dirs, grids)
    inner = tuple(dirs[1:])
    return first_term(faces, inner, mean_point(faces, inner)), second_term(lines, inner)


def chord(p, q):
    """the Frobenius norm of the difference of the two matrices"""
    return ROOT2 * math.sqrt(sum((a - b) ** 2 for a, b in zip(p, q)))


def monitors(faces, lines, inner):
    """for each direction and each interval: the largest step of T (both faces) and of A, B, C"""
    out = {}
    for mu in inner:
        rest = tuple(d for d in inner if d != mu)
        for grid in [faces[(mu, 0)], faces[(mu, 1)]] + list(lines[mu]):
            rows, cols = len(grid), len(grid[0])
            along = [max(chord(grid[i][j], grid[i + 1][j]) for j in range(cols)) for i in range(rows - 1)]
            across = [max(chord(grid[i][j], grid[i][j + 1]) for i in range(rows)) for j in range(cols - 1)]
            for d, steps in ((rest[0], along), (rest[1], across)):
                out[d] = [max(a, b) for a, b in zip(out.get(d, steps), steps)]
    return out


def equal_shares(ts, weights, count):
    """the count - 1 points that cut the cumulative weight on the grid ts into count equal parts"""
    cum = [0.0]
    for w in weights:
        cum.append(cum[-1] + w)
    points, k = [], 0
    for j in range(1, count):
        share = cum[-1] * j / count
        while cum[k + 1] < share:
            k += 1
        points.append(ts[k] + (share - cum[k]) / (cum[k + 1] - cum[k]) * (ts[k + 1] - ts[k]))
    return points


def redistribute(ts, monitor):
    total = sum(monitor)
    if total == 0.0:
        return list(ts)
    weights = [m + (ts[k + 1] - ts[k]) * total for k, m in enumerate(monitor)]
    half, count = ts.index(0.5), (len(ts) - 1) // 2
    return ([ts[0]] + equal_shares(ts[:half + 1], weights[:half], count) + [ts[half]]
            + equal_shares(ts[half:], weights[half:], count) + [ts[-1]])


def adapted_grids(field, n, dirs, size, rounds=ROUNDS):
    """the grids that follow the field: {direction: coordinates}"""
    inner = tuple(dirs[1:])
    grids = {d: uniform(size) for d in inner}
    for _ in range(rounds):
        faces, lines = face_grids(field, n, dirs, grids)
        steps = monitors(faces, lines, inner)
        grids = {d: redistribute(grids[d], steps[d]) for d in inner}
    return grids


def refine(grid):
    """the grid with the middle of every interval added"""
    out = []
    for a, b in zip(grid, grid[1:]):
        out += [a, (a + b) / 2]
    return out + [grid[-1]]


def extrapolated(field, n, dirs, grids):
    """(W, P) on the grids, on the refined grids, and (4 x refined - coarse) / 3"""
    w1, p1 = terms_on(field, n, dirs, grids)
    w2, p2 = terms_on(field, n, dirs, {d: refine(g) for d, g in grids.items()})
    return (w1, p1), (w2, p2), (w2 + wrap(w2 - w1) / 3, p2 + (p2 - p1) / 3)


def lattice_sums(field, size, rounds=ROUNDS):
    """the sums over the 16 hypercubes of W + P: on the grid that follows the field, refined, extrapolated"""
    totals = [0.0, 0.0, 0.0]
    for n in su2.sites(DIMS):
        field._loop.clear()
        field._cube.clear()
        for k, (w, p) in enumerate(extrapolated(field, n, DIRS, adapted_grids(field, n, DIRS, size, rounds))):
            totals[k] += w + p
    return [wrap(t) for t in totals]


def spread(grid):
    steps = [b - a for a, b in zip(grid, grid[1:])]
    return max(steps) / min(steps)


def rough_field():
    made = su2.test_field(DIMS, 2.4, su2.third)
    return Cached(DIMS, made.links, made.labels)


def flipped(strength):
    return sad.flipped_field(strength, [(ORIGIN, 4)], (0.0, 0.0, 1.0))


def main(long_run):
    inner = DIRS[1:]
    smooth, rough = sad.first_kind(1.0), rough_field()

    # a. uniform grids
    worst = 0.0
    for field, size in ((smooth, 8), (rough, 4)):
        here = terms_on(field, ORIGIN, DIRS, {d: uniform(size) for d in inner})
        there = sad.saddle_terms(field, ORIGIN, DIRS, size)
        worst = max(worst, abs(here[0] - there[0]), abs(here[1] - there[1]))
    print("a. uniform grids: largest difference from su2saddle_reference.saddle_terms %.1e" % worst)
    assert worst == 0.0

    # b. abelian links with constant plaquette angles
    field = sad.abelian_field()
    f = {(a, b): sad.abelian_angle(b, a) - sad.abelian_angle(a, b) for a in DIRS for b in DIRS if a < b}
    closed = (f[(1, 2)] * f[(3, 4)] - f[(1, 3)] * f[(2, 4)] + f[(1, 4)] * f[(2, 3)]) / math.pi
    grids = adapted_grids(field, ORIGIN, DIRS, 8)
    moved = max(abs(a - b) for d in inner for a, b in zip(grids[d], uniform(8)))
    coarse, fine, best = extrapolated(field, ORIGIN, DIRS, grids)
    print("b. links exp(i a sigma_3): the grid that follows the field differs from the uniform grid by %.1e" % moved)
    print("   P minus the closed form: 8 intervals %+.3e, 16 intervals %+.3e, extrapolated %+.3e; W = %.1e"
          % (coarse[1] - closed, fine[1] - closed, best[1] - closed, abs(best[0])))
    assert moved < 1e-14 and abs(best[1] - closed) < 1e-9 and abs(best[0]) < 1e-14

    # c. gauge transformations
    gauge = {x: su2.test_gauge(x) for x in su2.sites(DIMS)}
    grid_gap, term_gap = 0.0, 0.0
    for field in (smooth, rough):
        other = field.transformed(gauge)
        for n in (ORIGIN, (1, 0, 1, 1)):
            before, after = adapted_grids(field, n, DIRS, 8), adapted_grids(other, n, DIRS, 8)
            grid_gap = max(grid_gap, max(abs(a - b) for d in inner for a, b in zip(before[d], after[d])))
            one, two = terms_on(field, n, DIRS, before), terms_on(other, n, DIRS, after)
            term_gap = max(term_gap, abs(one[0] - two[0]), abs(one[1] - two[1]))
    print("c. a gauge transformation (two fields, two hypercubes, 8 intervals): the grid points move by at most "
          "%.1e, W and P by %.1e" % (grid_gap, term_gap))
    assert grid_gap < 1e-12 and term_gap < 1e-11

    # d. the order of the sums on a grid and its refinements
    field = flipped(1.0)
    grids = adapted_grids(field, ORIGIN, DIRS, 8)
    values = []
    for _ in range(4):
        values.append(sum(terms_on(field, ORIGIN, DIRS, grids)))
        grids = {d: refine(g) for d, g in grids.items()}
    steps = [b - a for a, b in zip(values, values[1:])]
    print("d. one link times -1, hypercube (0, 0, 0, 0): W + P on a grid of 8 intervals that follows the field and "
          "on its refinements (16, 32, 64): %s" % ", ".join("%.6f" % v for v in values))
    print("   differences %s; ratios %.2f, %.2f" % (", ".join("%+.2e" % s for s in steps), steps[0] / steps[1],
                                                    steps[1] / steps[2]))
    assert 3.0 < steps[1] / steps[2] < 5.0

    # e. Eq. (53) on the periodic lattice
    print("e. the sum of W + P over the 16 hypercubes mod 2 pi: on the grid that follows the field, on its "
          "refinement, extrapolated")
    cases = [("link angles up to 1.0, first way", sad.first_kind(1.0), 8),
             ("link angles up to 1.6, first way", sad.first_kind(1.6), 8),
             ("link angles up to 1.0, one link times -1", flipped(1.0), 16),
             ("link angles up to 1.6, one link times -1", flipped(1.6), 16),
             ("link angles up to 2.4, first way", sad.first_kind(2.4), 16)]
    for label, field, size in cases:
        sums = lattice_sums(field, size)
        print("   %s, %d intervals: %+.4f, %+.4f, %+.4f" % ((label, size) + tuple(sums)))
        assert abs(sums[2]) < 0.05 and abs(sums[2]) < abs(sums[0])
    if long_run:
        more = [("link angles up to 1.3, one link times -1", flipped(1.3)),
                ("the field of the tests of su2interpolation_reference.py", rough),
                ("link angles up to 2.0, first way", sad.first_kind(2.0))]
        for label, field in more:
            print("   (long) %s, 16 intervals: %+.5f, %+.5f, %+.5f" % ((label,) + tuple(lattice_sums(field, 16))))
        for label, field in [(c[0], c[1]) for c in cases] + more:
            print("   (long) %s, 32 intervals: %+.5f, %+.5f, %+.5f" % ((label,) + tuple(lattice_sums(field, 32))))
        for label, field in more[:2]:
            print("   (long) %s, 64 intervals: %+.5f, %+.5f, %+.5f" % ((label,) + tuple(lattice_sums(field, 64))))

    # f. how uneven the grids are
    for label, field in (("link angles up to 1.0, first way", smooth), ("link angles up to 2.4, first way", sad.first_kind(2.4)),
                         ("one link times -1, angles up to 1.0", flipped(1.0)),
                         ("the field of the tests of su2interpolation_reference.py", rough)):
        ratios = [spread(g) for n in su2.sites(DIMS) for g in adapted_grids(field, n, DIRS, 16).values()]
        print("f. %s, 16 intervals: the longest interval over the shortest, over the 16 hypercubes: from %.2f to %.2f"
              % (label, min(ratios), max(ratios)))

    # g. the numbers of the tests
    print("g. the numbers of the tests:")
    field = flipped(1.0)
    grids = adapted_grids(field, ORIGIN, DIRS, 8)
    print("   one link times -1 (angles up to 1.0), hypercube (0, 0, 0, 0), 8 intervals: 10^9 x the grid in the "
          "direction 2: %s" % ", ".join("%d" % nano(t) for t in grids[2]))
    print("   in the direction 3: %s" % ", ".join("%d" % nano(t) for t in grids[3]))
    print("   in the direction 4: %s" % ", ".join("%d" % nano(t) for t in grids[4]))
    w, p = terms_on(field, ORIGIN, DIRS, grids)
    print("   10^9 x (W, P) on these grids: (%d, %d); W + P into (-pi, pi]: %d" % (nano(w), nano(p), nano(wrap(w + p))))
    uneven = {2: [0.0, 0.2, 0.5, 0.6, 1.0], 3: [0.0, 0.5, 1.0], 4: [0.0, 0.1, 0.3, 0.5, 0.9, 1.0]}
    w, p = terms_on(smooth, ORIGIN, DIRS, uneven)
    print("   link angles up to 1.0, hypercube (0, 0, 0, 0), the grids {0, 0.2, 0.5, 0.6, 1}, {0, 0.5, 1}, "
          "{0, 0.1, 0.3, 0.5, 0.9, 1}: (%d, %d)" % (nano(w), nano(p)))
    for label, field, n, size in (("link angles up to 1.0", smooth, (1, 0, 1, 1), 4),
                                  ("one link times -1 (angles up to 1.0)", flipped(1.0), ORIGIN, 4)):
        coarse, fine, best = extrapolated(field, n, DIRS, adapted_grids(field, n, DIRS, size))
        print("   %s, hypercube %s, %d intervals: (%d, %d), refined (%d, %d), extrapolated (%d, %d)"
              % (label, n, size, nano(coarse[0]), nano(coarse[1]), nano(fine[0]), nano(fine[1]), nano(best[0]), nano(best[1])))
    field = sad.abelian_field()
    coarse, fine, best = extrapolated(field, ORIGIN, DIRS, adapted_grids(field, ORIGIN, DIRS, 4))
    print("   abelian links, hypercube (0, 0, 0, 0), 4 intervals: 10^8 x P = %d; 10^9 x P refined %d, extrapolated %d; "
          "10^9 x the closed form = %d" % (round(1e8 * coarse[1]), nano(fine[1]), nano(best[1]), nano(closed)))
    totals = [[0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
    for n in su2.sites(DIMS):
        for k, (w, p) in enumerate(extrapolated(smooth, n, DIRS, adapted_grids(smooth, n, DIRS, 4))):
            totals[k] = [totals[k][0] + w, totals[k][1] + p]
    print("   link angles up to 1.0, the sums of (W, P) over the 16 hypercubes from 4 intervals: (%d, %d), refined "
          "(%d, %d), extrapolated (%d, %d)" % tuple(nano(t) for pair in totals for t in pair))
    print("   their W + P mod 2 pi: %+.4f, %+.4f, %+.4f" % tuple(wrap(sum(pair)) for pair in totals))
    assert abs(wrap(sum(totals[2]))) < abs(wrap(sum(totals[1]))) / 4
    vacuum = Cached(DIMS, {(x, mu): ONE for x in su2.sites(DIMS) for mu in DIRS}, {})
    grids = adapted_grids(vacuum, ORIGIN, DIRS, 4)
    assert all(grids[d] == uniform(4) for d in inner)
    print("   all links 1: the grid stays uniform; extrapolated %s" % (extrapolated(vacuum, ORIGIN, DIRS, grids)[2],))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
