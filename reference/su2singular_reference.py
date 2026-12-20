"""
Reference for the places where the interpolation into a cube of Zhang and
Chen, arXiv:2411.07195 (version 4), is not defined, Eqs. (54)-(57), and for
the phase of Eq. (49) around them.  On top of su2saddle_reference.py and
su2grid_reference.py; no new function of Operadica`NonAbelian`.

The paper asks |nu_c| = 0 where the function h of a cube is singular.  With
u_c(y) the loop of the cube at the height y, k1 the direction of the bottom
face and k2 that of the top face (when they are interpolated in the second
way, xi = -), t the axis of u_c(1/2), the list is

  (bottom, top) = (+, +)   u_c(y) = -1 for a y in [0, 1]                 (54)
                  (-, -)   u_c(y) = +1 for a y in [0, 1];
                           k1 opposite to k2 (carried to the bottom)     (55)
                  (-, +)   u_c(y) = +1 for a y in [0, 1];
                           u_c(y) = -1 for a y in [1/2, 1];
                           k1 opposite to t                              (56)
                  (+, -)   u_c(y) = +1 for a y in [0, 1];
                           u_c(y) = -1 for a y in [0, 1/2];
                           k2 (carried to the bottom) opposite to t      (57)

Each of these is two conditions on the field (or on a direction), so it
holds at single points of a plane of fields.  In v0.86.0 the phases of the
two hypercubes that share a cube with both faces xi = + were seen to turn
once, -1 and +1 times, around such a point.  Here every item of the list is
met on purpose, and the turns are counted.

The field: that of the tests on 2^4 with link angles up to 1.6, all
plaquettes xi = +.  The cube c = {(0, 0, 0, 0), (1, 2, 3)}, its bottom face
{(0, 0, 0, 0), (1, 2)} and top face {(0, 0, 1, 0), (1, 2)}; the hypercubes
(0, 0, 0, 0) and (0, 0, 0, 1) share it.  For the kinds with a face xi = - the
directions are fixed vectors K1, K2.  The loop u_c(y) does not depend on the
kind, because the side faces stay xi = +.  One link of the cube, ((0, 1, 0,
0), 1) on the bottom or ((0, 1, 1, 0), 1) on the top, is multiplied by w =
exp(i v . sigma), and v* with u_c(y*) = -1 or +1 is found by Newton's
method, for y* = 1/4 with the bottom link and y* = 3/4 with the top link.
The turns are counted on a circle around v* in the plane across the curve
of such v (one v for every y).  For the directions, the circle is one of
directions at the angle 0.3 from the stated direction.

What was found (the predictions were written first).  "once" = the phase of
(0, 0, 0, 0) turns -1 time and that of (0, 0, 0, 1) +1 time, or the
opposite; "none" = neither turns.

  kind     u_c = -1 at 1/4   at 3/4    u_c = +1 at 1/4   at 3/4    direction
  (+, +)   once              once      none              none
  (-, -)   none              none      once              once      once
  (-, +)   none              once      once              none      once
  (+, -)   once              none      none              once      once

and none around the direction itself (not its opposite) in every kind.
Every place where the phase turns is in the list of the paper.  One item of
the list has no turn: for the mixed kinds, u_c(y) = +1 on the half of the
cube where the function h is the bridge between the two ways ([1/2, 1] for
(-, +), [0, 1/2] for (+, -)).  That place is in the list because h is not
defined there: by Eq. (41) the bridge at u = 1 goes out from 1 along an axis
and comes back the same way, and the axis is not defined.  The phase does
not turn, and on circles of radius 0.1, 0.05, 0.025 around the place its
spread shrinks with the radius (part f), as it does around the places that
are not in the list.  A prediction failed there.

Near v* of u_c(3/4) = -1 the kind (+, -) has another place of the list, k2
opposite to t, at the distance 0.039; a circle of radius 0.05 holds it and
counts once, a circle of radius 0.03 does not.

Checked here:
 a. the four v*: u_c(y*) = -1 or +1 to rounding, and only at that height;
 b. the turns of the 16 cases of the table;
 c. the neighbour of the case (+, -), u_c(3/4) = -1;
 d. the turns around the directions (6 cases);
 e. the numbers of the tests: the same counts with 8 equal intervals and
    inputs rounded to 6 digits;
 f. where the paper lists a place and the phase does not turn: the spread of
    the phase on circles of radius 0.1, 0.05, 0.025 shrinks with the radius.

With the argument long: all 16 cases on circles of radius 0.03 with phases
extrapolated from 16 intervals, the directions with 16 points and the angle
0.15, and the spread on the circles around three places that are not in the
list.  About 4 minutes in all; nothing is asserted there.

Run:  python3 reference/su2singular_reference.py      (about 1 minute)
      python3 reference/su2singular_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2grid_reference as grid
import su2saddle_reference as sad
from su2interpolation_reference import axis_angle, qexp, qinv, qmul, rotate, unit
from su2saddle_reference import Cached, wrap

DIRS = (1, 2, 3, 4)
BASE = sad.first_kind(1.6)
N0, CUBE = (0, 0, 0, 0), (1, 2, 3)
LOW, HIGH = ((0, 1, 0, 0), 1), ((0, 1, 1, 0), 1)
HYPER = ((0, 0, 0, 0), (0, 0, 0, 1))
BOTTOM, TOP = ((0, 0, 0, 0), (1, 2)), ((0, 0, 1, 0), (1, 2))
K1, K2 = unit((0.3, -0.5, 0.8)), unit((-0.6, 0.2, 0.7))
KINDS = {"++": {}, "--": {BOTTOM: K1, TOP: K2}, "-+": {BOTTOM: K1}, "+-": {TOP: K2}}
# (sign of u_c, height, link, start of Newton's method)
PLACES = ((-1, 0.25, LOW, (1.61, 0.15, -0.57)), (-1, 0.75, HIGH, (0.41, -1.88, -1.10)),
          (1, 0.25, LOW, (-0.62, 0.14, 1.85)), (1, 0.75, HIGH, (0.13, -0.18, 1.08)))
# the turns of the phase of (0, 0, 0, 0); those of (0, 0, 0, 1) are the opposite
TABLE = {"++": (-1, -1, 0, 0), "--": (0, 0, -1, -1), "-+": (0, -1, -1, 0), "+-": (-1, 0, 0, -1)}


def deformed(v, labels, link):
    """the field with the link multiplied by exp(i v . sigma), and the directions of the faces that are xi = -"""
    links = dict(BASE.links)
    size = math.sqrt(sum(t * t for t in v))
    if size > 0:
        links[link] = qmul(qexp(size, tuple(t / size for t in v)), links[link])
    return Cached(BASE.dims, links, dict(labels))


def loop(v, y, link):
    return deformed(v, {}, link).cube_loop(N0, CUBE, y)


def residual(v, y, sign, link):
    """the vector of the logarithm of sign u_c(y)"""
    u = loop(v, y, link)
    if sign < 0:
        u = tuple(-c for c in u)
    t, axis = axis_angle(u)
    return (0.0, 0.0, 0.0) if axis is None else tuple(t * a for a in axis)


def determinant(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def solve(m, b):
    det = determinant(m)
    return [determinant([[b[i] if j == k else m[i][j] for j in range(3)] for i in range(3)]) / det for k in range(3)]


def root(y, sign, start, link, steps=60):
    """Newton's method for u_c(y) = sign, with steps of length at most 0.5"""
    v = list(start)
    for _ in range(steps):
        f = residual(v, y, sign, link)
        if math.sqrt(sum(t * t for t in f)) < 1e-13:
            break
        jac = [[0.0] * 3 for _ in range(3)]
        for j in range(3):
            moved = list(v)
            moved[j] += 1e-6
            g = residual(moved, y, sign, link)
            for i in range(3):
                jac[i][j] = (g[i] - f[i]) / 1e-6
        step = solve(jac, f)
        norm = math.sqrt(sum(t * t for t in step))
        scale = 1.0 if norm <= 0.5 else 0.5 / norm
        v = [a - scale * b for a, b in zip(v, step)]
    return tuple(v)


def frame(direction):
    """two unit vectors across the direction"""
    t = unit(direction)
    seed = (1.0, 0.0, 0.0) if abs(t[0]) < 0.9 else (0.0, 1.0, 0.0)
    d = sum(p * q for p, q in zip(seed, t))
    a = unit(tuple(s - d * c for s, c in zip(seed, t)))
    b = (t[1] * a[2] - t[2] * a[1], t[2] * a[0] - t[0] * a[2], t[0] * a[1] - t[1] * a[0])
    return a, b


def best(n):
    def phase(f, site):
        f._loop.clear()
        f._cube.clear()
        w, p = grid.extrapolated(f, site, DIRS, grid.adapted_grids(f, site, DIRS, n))[2]
        return wrap(w + p)
    return phase


def equal(n):
    def phase(f, site):
        w, p = sad.saddle_terms(f, site, DIRS, n)
        return wrap(w + p)
    return phase


def turns(values):
    """the number of turns of a phase along a closed list of values"""
    return sum(wrap(b - a) for a, b in zip(values, values[1:] + values[:1])) / (2 * math.pi)


def counted(fields, phase):
    """the turns of the phases of the two hypercubes along a closed list of fields, as integers"""
    out = []
    for site in HYPER:
        value = turns([phase(f, site) for f in fields])
        assert abs(value - round(value)) < 1e-9, value
        out.append(int(round(value)))
    return tuple(out)


def field_circle(kind, centre, tangent, link, radius, count):
    a, b = frame(tangent)
    return [deformed(tuple(c + radius * (math.cos(2 * math.pi * j / count) * p + math.sin(2 * math.pi * j / count) * q)
                           for c, p, q in zip(centre, a, b)), KINDS[kind], link) for j in range(count)]


def direction_circle(face, centre, fixed, opening, count):
    c = unit(centre)
    a, b = frame(c)
    out = []
    for j in range(count):
        angle = 2 * math.pi * j / count
        labels = dict(fixed)
        labels[face] = tuple(math.cos(opening) * x + math.sin(opening) * (math.cos(angle) * p + math.sin(angle) * q)
                             for x, p, q in zip(c, a, b))
        out.append(Cached(BASE.dims, dict(BASE.links), labels))
    return out


def spread(fields, phase, site):
    """the largest minus the smallest value of a phase along a closed list of fields, followed continuously"""
    values = [phase(f, site) for f in fields]
    followed = [0.0]
    for a, b in zip(values, values[1:]):
        followed.append(followed[-1] + wrap(b - a))
    return max(followed) - min(followed)


def spreads(kind, place):
    v, tangent, link = place
    return tuple(spread(field_circle(kind, v, tangent, link, radius, 8), best(16), HYPER[0])
                 for radius in (0.1, 0.05, 0.025))


def opposite(k):
    return tuple(-c for c in k)


def carried_up(k):
    """the direction on the top face whose image at the bottom, by the link in the direction 3, is k"""
    return rotate(qinv(BASE.link(N0, 3)), k)


def rounded(v, digits=6):
    return tuple(round(c, digits) for c in v)


def main(long_run):
    # a. the four places
    print("a. the link is multiplied by exp(i v . sigma); v* with u_c(y*) = -1 or +1, and the direction of the curve of "
          "such v:")
    found = {}
    for sign, y, link, start in PLACES:
        v = root(y, sign, start, link)
        u = loop(v, y, link)
        gap = max(abs(u[0] - sign), abs(u[1]), abs(u[2]), abs(u[3]))
        tangent = tuple(q - p for p, q in zip(root(y - 0.02, sign, v, link), root(y + 0.02, sign, v, link)))
        far = min(1 - sign * loop(v, k / 200, link)[0] for k in range(201) if abs(k / 200 - y) > 0.1)
        found[(sign, y)] = (v, tangent, link)
        print("   u_c(%.2f) = %+d, link %s: v* = (%.6f, %.6f, %.6f), |u_c - (%+d)| = %.0e; direction (%.4f, %.4f, %.4f); "
              "at the heights more than 0.1 away 1 - (%+d) tr u_c / 2 is at least %.3f"
              % ((y, sign, link) + v + (sign, gap) + unit(tangent) + (sign, far)))
        assert gap < 1e-10 and far > 0.01

    # b. the table
    print("b. the turns of the phases of the hypercubes (0, 0, 0, 0) and (0, 0, 0, 1) around v* (12 points; radius 0.05 "
          "and phases extrapolated from 8 intervals, but radius 0.03 and 16 intervals for the kind (+, -) at u_c(3/4) = -1):")
    for kind in ("++", "--", "-+", "+-"):
        row = []
        for index, (sign, y, link, start) in enumerate(PLACES):
            v, tangent, link = found[(sign, y)]
            close = kind == "+-" and (sign, y) == (-1, 0.75)
            got = counted(field_circle(kind, v, tangent, link, 0.03 if close else 0.05, 12), best(16 if close else 8))
            row.append("u_c(%.2f) = %+d: %+d, %+d" % (y, sign, got[0], got[1]))
            assert got == (TABLE[kind][index], -TABLE[kind][index]), (kind, sign, y, got)
        print("   (%s, %s)  %s" % (kind[0], kind[1], ";  ".join(row)))

    # c. the neighbour
    v, tangent, link = found[(-1, 0.75)]
    a, b = frame(tangent)
    image = rotate(BASE.link(N0, 3), K2)
    nearest = (9.0, 0.0)
    for i in range(-12, 13):
        for j in range(-12, 13):
            x, y = 0.005 * i, 0.005 * j
            if x * x + y * y <= 0.06 ** 2:
                axis = axis_angle(loop(tuple(c + x * p + y * q for c, p, q in zip(v, a, b)), 0.5, link))[1]
                nearest = min(nearest, (1 + sum(p * q for p, q in zip(axis, image)), math.hypot(x, y)))
    wide = counted(field_circle("+-", v, tangent, link, 0.05, 12), best(8))
    print("c. the kind (+, -) near v* of u_c(3/4) = -1: the direction of the top, carried to the bottom, is opposite to "
          "the axis of u_c(1/2) at the distance %.3f (1 + their product is %.0e there); on the circle of radius 0.05 the "
          "turns are %+d, %+d" % (nearest[1], nearest[0], wide[0], wide[1]))
    assert nearest[0] < 1e-5 and 0.03 < nearest[1] < 0.05 and wide == (-1, 1)

    # d. the directions
    half = axis_angle(loop((0.0, 0.0, 0.0), 0.5, LOW))[1]
    cases = (("(-, -), the top around the opposite of the bottom", "--", TOP, carried_up(opposite(K1)), {BOTTOM: K1}, 1),
             ("(-, -), the top around the direction of the bottom", "--", TOP, carried_up(K1), {BOTTOM: K1}, 0),
             ("(-, +), the bottom around the opposite of the axis of u_c(1/2)", "-+", BOTTOM, opposite(half), {}, 1),
             ("(-, +), the bottom around that axis", "-+", BOTTOM, half, {}, 0),
             ("(+, -), the top around the opposite of that axis", "+-", TOP, carried_up(opposite(half)), {}, 1),
             ("(+, -), the top around that axis", "+-", TOP, carried_up(half), {}, 0))
    print("d. the turns around a direction (a circle at the angle 0.3, 8 points, phases extrapolated from 8 intervals):")
    for name, kind, face, centre, fixed, expected in cases:
        got = counted(direction_circle(face, centre, fixed, 0.3, 8), best(8))
        print("   %s: %+d, %+d" % (name, got[0], got[1]))
        assert abs(got[0]) == expected and got[1] == -got[0]

    # e. the numbers of the tests
    print("e. the numbers of the tests (8 equal intervals, 8 points, inputs rounded to 6 digits):")
    print("   the axis of u_c(1/2): %s; its opposite carried to the top: %s; the opposite of K1 carried to the top: %s"
          % (rounded(half), rounded(carried_up(opposite(half))), rounded(carried_up(opposite(K1)))))
    low = rounded(opposite(half))
    got = counted(direction_circle(BOTTOM, low, {}, 0.3, 8), equal(8))
    print("   (-, +), the bottom around the opposite of the axis: %+d, %+d" % got)
    same = counted(direction_circle(BOTTOM, rounded(half), {}, 0.3, 8), equal(8))
    print("   (-, +), the bottom around the axis: %+d, %+d" % same)
    both = counted(direction_circle(TOP, rounded(carried_up(opposite(K1))), {BOTTOM: K1}, 0.3, 8), equal(8))
    print("   (-, -), the top around the opposite of the bottom: %+d, %+d" % both)
    assert got == (1, -1) and same == (0, 0) and both == (-1, 1)
    for kind, sign, y, expected in (("++", -1, 0.25, -1), ("-+", 1, 0.25, -1), ("-+", 1, 0.75, 0), ("-+", -1, 0.25, 0),
                                    ("-+", -1, 0.75, -1)):
        v, tangent, link = found[(sign, y)]
        fields = field_circle(kind, rounded(v), rounded(unit(tangent)), link, 0.1, 8)
        value = turns([equal(8)(f, HYPER[0]) for f in fields])
        print("   (%s, %s), u_c(%.2f) = %+d, radius 0.1, the hypercube (0, 0, 0, 0): %+d" % (kind[0], kind[1], y, sign, round(value)))
        assert abs(value - expected) < 1e-9

    # f. no turn where the paper lists a place: the spread of the phase
    print("f. the largest minus the smallest phase of the hypercube (0, 0, 0, 0) on circles of radius 0.1, 0.05, 0.025 "
          "(8 points, phases extrapolated from 16 intervals):")
    for kind, sign, y in (("-+", 1, 0.75), ("+-", 1, 0.25)):
        got = spreads(kind, found[(sign, y)])
        print("   (%s, %s), u_c(%.2f) = %+d (in the list of the paper; the phase does not turn): %.4f, %.4f, %.4f"
              % ((kind[0], kind[1], y, sign) + got))
        assert 0.2 < got[2] / got[0] < 0.33 and got[2] < got[1] < got[0]

    if long_run:
        for kind, sign, y in (("++", 1, 0.25), ("--", -1, 0.25), ("-+", -1, 0.25)):
            got = spreads(kind, found[(sign, y)])
            print("(long) the spread on circles of radius 0.1, 0.05, 0.025: (%s, %s), u_c(%.2f) = %+d (not in the list): "
                  "%.4f, %.4f, %.4f" % ((kind[0], kind[1], y, sign) + got))
        for kind in ("++", "--", "-+", "+-"):
            row = []
            for sign, y, link, start in PLACES:
                v, tangent, link = found[(sign, y)]
                got = counted(field_circle(kind, v, tangent, link, 0.03, 12), best(16))
                row.append("u_c(%.2f) = %+d: %+d, %+d" % (y, sign, got[0], got[1]))
            print("(long) radius 0.03, 16 intervals: (%s, %s)  %s" % (kind[0], kind[1], ";  ".join(row)))
        for name, kind, face, centre, fixed, expected in cases:
            got = counted(direction_circle(face, centre, fixed, 0.15, 16), best(16))
            print("(long) the angle 0.15, 16 points, 16 intervals: %s: %+d, %+d" % (name, got[0], got[1]))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
