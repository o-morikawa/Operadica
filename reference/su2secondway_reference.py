"""
Reference for the second way of interpolating a plaquette (xi = -) of Zhang
and Chen, arXiv:2411.07195 (version 4), on the plaquette around the centre
of an instanton, and for the phase of Eq. (49) around the place where the
loop of a cube is -1.  On top of su2instanton_reference.py; no new function
of Operadica`NonAbelian` (the tests use SU2InstantonLinks with SU2SaddlePhase
and SU2SaddleExtrapolation).

The second way.  The instanton of su2instanton_reference.py has its centre
at the centre of a plaquette p0 of 4^4.  With every plaquette interpolated in
the first way (xi = +) the charge Q_s is 1 for rho > 0.55802 and 0 below,
and at that size p0 is -1, where the first way is not defined.  p0 is the
rotation by the angle 4 Theta about one axis, with 4 Theta growing from 0
(rho -> 0) through pi (rho = 0.55802) to 2 pi.  Call t the axis of p0 for
small rho (the axis of the reference's axis_angle while 4 Theta < pi).

Now p0 alone is interpolated in the second way, with a direction k: from 1 to
-1 along k, then from -1 to u_p along the geodesic (Eq. (24)).  Only the 4
hypercubes that hold p0 change, so

    Q_s(k) = Q_s(xi = +) + sum over these 4 of (phase with k - phase with
             xi = +) / 2 pi.

What was found (the predictions were written first):

  k = +t   Q_s = 0 for every size that was tried (0.1 to 1.6): the value of
           the first way below 0.55802 goes on through that size.  (For 4
           Theta > pi the path goes on beyond -1 to u_p; below, it goes to -1
           and comes back.)
  k = -t   Q_s = 1 for every size that was tried: the value of the first way
           above 0.55802 goes on down to small sizes.
  between  the sum of the 4 phases with k = -t minus that with k = +t is
           2 pi; with p0 in the plane (3, 4) each phase differs by pi / 2.
  planes   the same in all six planes of p0 (in three of them p0 is a face
           of cubes whose interpolation is of the mixed kinds, Eqs. (39),
           (43)).
  other k  with k at the angle theta from +t the charge is 0 up to an angle
           and 1 beyond it; the jump is the passage of one hypercube through
           pi (between 145 and 150 degrees at rho = 0.5, between 135 and 140
           at rho = 0.6), not a place where an interpolation is not defined.

So the two values of the charge that the first way gives on the two sides of
its singular size are both there, for every size, on the two branches of the
second way.

The winding.  With all plaquettes xi = + and the centre at (c1, 3/2, 3/2,
3/2), the loop u_c(1/2) of the cube {(2, 1, 1, 1), (2, 3, 4)} is -1 at
(rho, c1) = (0.7551, 2) (su2instanton_reference.py).  On a circle around that
point in the plane of (rho, c1) the phase of the hypercube (1, 1, 1, 1)
changes by -2 pi and the phase of (2, 1, 1, 1) by +2 pi, and 2 + min_y tr
u_c(y) grows with the square of the distance from the point.  So a function
nu_c with the phase of the cube that is continuous there has a zero with a
winding phase, and |nu_c| proportional to the distance is the smooth choice,
e.g. sqrt(2 + min tr u_c) (the paper asks only for |nu_c| -> 0, Eq. (54)).
This last sentence is a reading, not a check; su2nuc_reference.py tries it
with numbers.

Checked here:
 a. the path of the second way on p0: with k = +t the angle along t grows
    from 0 to 4 Theta when 4 Theta > pi, and turns back at pi when 4 Theta <
    pi;
 b. Q_s for xi = +, k = +t, k = -t at rho = 0.5 and 0.6 with p0 in the
    plane (3, 4), and at rho = 0.6 in the planes (1, 2) and (2, 3); the 4
    phases are extrapolated from 16 intervals; the 252 other hypercubes,
    which do not see how p0 is interpolated, are taken with 8 intervals;
 c. the difference between the two branches: 2 pi in the sum, pi / 2 for
    each hypercube in the plane (3, 4);
 d. a tilted k: the phase of one hypercube passes pi;
 e. the phases do not change under a gauge transformation, which turns k;
 f. the winding of the two phases around the place where the loop of the
    cube is -1, and 2 + min tr u_c at two distances;
 g. the numbers of the tests.

With the argument long: all six planes at rho = 0.5 and 0.6, the sizes 0.1
to 1.6 in the plane (3, 4), the angles of k, a finer and a wider circle.
About 4 minutes in all; nothing is asserted there.

Run:  python3 reference/su2secondway_reference.py      (about 30 seconds)
      python3 reference/su2secondway_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2grid_reference as grid
import su2instanton_reference as inst
import su2interpolation_reference as su2
from su2interpolation_reference import axis_angle, g_minus
from su2saddle_reference import Cached, nano, wrap

DIRS = (1, 2, 3, 4)
P0 = ((2, 2, 1, 1), (3, 4))
PLANES = (((1, 1, 2, 2), (1, 2)), ((1, 2, 1, 2), (1, 3)), ((1, 2, 2, 1), (1, 4)),
          ((2, 1, 1, 2), (2, 3)), ((2, 1, 2, 1), (2, 4)), P0)
STAR = 0.7551


def centre_of(plaq):
    m, (a, b) = plaq
    return tuple(c + (0.5 if i + 1 in (a, b) else 0.0) for i, c in enumerate(m))


def holders(plaq):
    """the 4 hypercubes of 4^4 that hold the plaquette"""
    m, (a, b) = plaq
    out = [()]
    for i, c in enumerate(m):
        out = [s + (v,) for s in out for v in ((c,) if i + 1 in (a, b) else (c - 1, c))]
    return out


def field(centre, rho, labels):
    f = inst.field(4, centre, rho)
    return Cached(f.dims, f.links, dict(labels))


def turning_axis(plaq, rho=0.3):
    """the axis t of the plaquette around the centre while 4 Theta < pi"""
    f = inst.field(4, centre_of(plaq), rho)
    return axis_angle(f.plaquette(plaq[0], plaq[1][0], plaq[1][1]))[1]


def labelled(plaq, rho, sense):
    """the instanton at the centre of the plaquette; the plaquette has xi = + (sense 0) or xi = - with k = sense t"""
    labels = {} if sense == 0 else {plaq: tuple(sense * c for c in turning_axis(plaq))}
    return field(centre_of(plaq), rho, labels)


def best(f, site, n):
    """the phase W + P of a hypercube into (-pi, pi], extrapolated from the grid with n intervals that follows the field"""
    f._loop.clear()
    f._cube.clear()
    w, p = grid.extrapolated(f, site, DIRS, grid.adapted_grids(f, site, DIRS, n))[2]
    return wrap(w + p)


def four(plaq, rho, sense, n=16):
    f = labelled(plaq, rho, sense)
    return [best(f, site, n) for site in holders(plaq)]


def others(plaq, rho):
    """the sum of the phases of the 252 hypercubes that do not hold the plaquette (8 intervals); they do not see how
    the plaquette is interpolated, and the field with k = +t is used so that the size where the first way has no
    result can be taken too"""
    f = labelled(plaq, rho, 1)
    mine = holders(plaq)
    return sum(inst.phase(f, site, 8) for site in su2.sites(f.dims) if site not in mine)


def winding(values):
    """the number of turns of a phase along a closed list of values"""
    return sum(wrap(b - a) for a, b in zip(values, values[1:] + values[:1])) / (2 * math.pi)


def circle(count, radius, n=16):
    """the phases of the hypercubes (1, 1, 1, 1) and (2, 1, 1, 1) on a circle around (rho, c1) = (STAR, 2), xi = +"""
    first, second = [], []
    for j in range(count):
        angle = 2 * math.pi * j / count
        f = field((2.0 + radius * math.sin(angle), 1.5, 1.5, 1.5), STAR + radius * math.cos(angle), {})
        first.append(best(f, (1, 1, 1, 1), n))
        second.append(best(f, (2, 1, 1, 1), n))
    return first, second


def cube_distance(rho, c1, steps=400):
    """2 + the smallest tr u_c(y) of the cube {(2, 1, 1, 1), (2, 3, 4)}"""
    f = field((c1, 1.5, 1.5, 1.5), rho, {})
    return 2 + 2 * min(f.cube_loop((2, 1, 1, 1), (2, 3, 4), k / steps)[0] for k in range(steps + 1))


def main(long_run):
    axis = turning_axis(P0)
    print("the axis t of the plaquette %s around the centre, for small rho: %s" % (P0, tuple(round(c, 12) for c in axis)))
    assert max(abs(a - b) for a, b in zip(axis, (0.0, 0.0, 1.0))) < 1e-12

    # a. the path of the second way
    for rho, beyond in ((0.5, False), (0.6, True)):
        f = inst.field(4, inst.PLAQUETTE, rho)
        u = f.plaquette(P0[0], 3, 4)
        angle = 4 * inst.plaquette_angle(rho)
        assert abs(u[0] - math.cos(angle)) < 1e-14 and abs(u[3] - math.sin(angle)) < 1e-14
        path = [g_minus(u, y, axis) for y in (0.25, 0.5, 0.75, 1.0)]
        assert all(abs(q[1]) < 1e-14 and abs(q[2]) < 1e-14 for q in path)
        turns = [math.atan2(q[3], q[0]) % (2 * math.pi) for q in path]
        print("a. rho = %.1f, 4 Theta = %.4f (%s pi): with k = +t the angle along t at y = 1/4, 1/2, 3/4, 1 is %s"
              % (rho, angle, "above" if beyond else "below", ", ".join("%.4f" % v for v in turns)))
        assert abs(turns[1] - math.pi) < 1e-12 and abs(turns[3] - angle) < 1e-12
        assert (turns[2] > math.pi) == beyond

    # b., c. the charge on the two branches
    print("b. Q_s with the plaquette around the centre in the first way, and in the second way with k = +t and k = -t "
          "(phases extrapolated from 16 intervals):")
    table = {}
    for plaq, rho in ((P0, 0.5), (P0, 0.6), (PLANES[0], 0.6), (PLANES[3], 0.6)):
        rest = others(plaq, rho)
        for sense in (0, 1, -1):
            table[(plaq, rho, sense)] = four(plaq, rho, sense)
        values = [(sum(table[(plaq, rho, sense)]) + rest) / (2 * math.pi) for sense in (0, 1, -1)]
        print("   plane %s, rho = %.1f: %+.4f, %+.4f, %+.4f" % (plaq[1], rho, values[0], values[1], values[2]))
        assert abs(values[0] - (1 if rho > 0.558 else 0)) < 0.005 and abs(values[1]) < 0.005 and abs(values[2] - 1) < 0.005
    for (plaq, rho, sense), phases in sorted(table.items()):
        if sense == 0:
            same = table[(plaq, rho, -1 if rho > 0.558 else 1)]
            assert abs(sum(phases) - sum(same)) < 2e-3
    print("c. the phases with k = -t minus those with k = +t:")
    for plaq, rho in ((P0, 0.5), (P0, 0.6), (PLANES[0], 0.6), (PLANES[3], 0.6)):
        gaps = [a - b for a, b in zip(table[(plaq, rho, -1)], table[(plaq, rho, 1)])]
        print("   plane %s, rho = %.1f: %s; the sum over 2 pi: %.5f"
              % (plaq[1], rho, ", ".join("%.4f" % v for v in gaps), sum(gaps) / (2 * math.pi)))
        assert abs(sum(gaps) / (2 * math.pi) - 1) < 5e-4
        if plaq == P0:
            assert all(abs(v - math.pi / 2) < 2e-3 for v in gaps)

    # d. a tilted direction
    tilted = []
    for degrees in (145, 150):
        theta = math.radians(degrees)
        f = field(inst.PLAQUETTE, 0.5, {P0: (math.sin(theta), 0.0, math.cos(theta))})
        tilted.append(best(f, (1, 1, 1, 1), 16))
    print("d. rho = 0.5, k at 145 and at 150 degrees from +t: the phase of the hypercube (1, 1, 1, 1) is %+.4f and "
          "%+.4f: it passes pi" % (tilted[0], tilted[1]))
    assert tilted[0] < -2.7 and tilted[1] > 2.9

    # e. gauge transformation
    f = labelled(P0, 0.6, 1)
    moved = f.transformed({x: su2.test_gauge(x) for x in su2.sites(f.dims)})
    moved = Cached(moved.dims, moved.links, moved.labels)
    gap = max(abs(inst.phase(f, site, 8) - inst.phase(moved, site, 8)) for site in holders(P0))
    print("e. after a gauge transformation (the direction k turns with it) the 4 phases change by at most %.1e" % gap)
    assert gap < 1e-11

    # f. the winding around the place where the loop of the cube is -1
    first, second = circle(12, 0.02)
    print("f. on a circle of radius 0.02 around (rho, c1) = (%.4f, 2), 12 points: the phase of (1, 1, 1, 1) turns "
          "%+.6f times and that of (2, 1, 1, 1) %+.6f times" % (STAR, winding(first), winding(second)))
    assert abs(winding(first) + 1) < 1e-9 and abs(winding(second) - 1) < 1e-9
    near = [cube_distance(STAR + d, 2.0) for d in (0.01, 0.02)] + [cube_distance(STAR, 2.0 + d) for d in (0.01, 0.02)]
    print("   2 + min tr u_c at the distances 0.01 and 0.02 from that point: along rho %.6f, %.6f (ratio %.2f); along "
          "c1 %.6f, %.6f (ratio %.2f)" % (near[0], near[1], near[1] / near[0], near[2], near[3], near[3] / near[2]))
    assert 3.5 < near[1] / near[0] < 4.5 and 3.5 < near[3] / near[2] < 4.5

    # g. the numbers of the tests
    print("g. the numbers of the tests (10^9 x the phase of the hypercube (1, 1, 1, 1), 8 equal intervals):")
    for plaq, rho, sense in ((P0, 0.5, 1), (P0, 0.5, -1), (P0, 0.6, 1), (P0, 0.6, -1), (PLANES[0], 0.6, 1), (PLANES[0], 0.6, -1)):
        k = tuple(int(round(sense * c)) for c in turning_axis(plaq))
        print("   plaquette %s, rho = %.1f, k = %s: %d" % (plaq, rho, k, nano(inst.phase(labelled(plaq, rho, sense), (1, 1, 1, 1), 8))))
    pair = [best(labelled(P0, 0.6, sense), (1, 1, 1, 1), 8) for sense in (-1, 1)]
    print("   plaquette %s, rho = 0.6, extrapolated from 8 intervals: the phase with k = -t minus that with k = +t, minus "
          "pi / 2: %+.2e" % (P0, pair[0] - pair[1] - math.pi / 2))
    assert abs(pair[0] - pair[1] - math.pi / 2) < 3e-3

    if long_run:
        for plaq in PLANES:
            for rho in (0.5, 0.6):
                rest = others(plaq, rho)
                rows = [four(plaq, rho, sense) for sense in (0, 1, -1)]
                print("(long) plane %s, rho = %.1f, t = %s: Q_s = %+.4f, %+.4f, %+.4f; the 4 phases with k = +t: %s"
                      % (plaq[1], rho, tuple(int(round(c)) for c in turning_axis(plaq)),
                         (sum(rows[0]) + rest) / (2 * math.pi), (sum(rows[1]) + rest) / (2 * math.pi),
                         (sum(rows[2]) + rest) / (2 * math.pi), ", ".join("%+.4f" % v for v in rows[1])))
        for rho in (0.1, 0.15, 0.2, 0.3, 0.4, inst.plaquette_size(), 0.7, 0.9, 1.2, 1.6):
            rest = others(P0, rho)
            try:
                plain = "%+.4f" % ((sum(four(P0, rho, 0)) + rest) / (2 * math.pi))
            except ValueError:
                plain = "no result (the plaquette is -1)"
            rows = [four(P0, rho, sense) for sense in (1, -1)]
            print("(long) plane (3, 4), rho = %.5f: Q_s = %s, %+.4f, %+.4f"
                  % (rho, plain, (sum(rows[0]) + rest) / (2 * math.pi), (sum(rows[1]) + rest) / (2 * math.pi)))
        for rho in (0.5, 0.6):
            rest = others(P0, rho)
            for degrees in (0, 45, 90, 135, 140, 145, 150, 155, 180):
                theta = math.radians(degrees)
                f = field(inst.PLAQUETTE, rho, {P0: (math.sin(theta), 0.0, math.cos(theta))})
                phases = [best(f, site, 16) for site in holders(P0)]
                print("(long) rho = %.1f, k at %3d degrees from +t: Q_s = %+.4f; the 4 phases %s"
                      % (rho, degrees, (sum(phases) + rest) / (2 * math.pi), ", ".join("%+.4f" % v for v in phases)))
        first, second = circle(24, 0.02)
        print("(long) the circle with 24 points: the phase of (1, 1, 1, 1): %s" % ", ".join("%+.3f" % v for v in first))
        print("(long) the phase of (2, 1, 1, 1): %s" % ", ".join("%+.3f" % v for v in second))
        first, second = circle(12, 0.05)
        print("(long) radius 0.05, 12 points: the turns are %+.6f and %+.6f" % (winding(first), winding(second)))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
