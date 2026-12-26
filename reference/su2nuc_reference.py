"""
Reference for the way the absolute value of nu_c has to go to zero where
the interpolation into a cube of Zhang and Chen, arXiv:2411.07195 (version
4), is not defined, Eqs. (11), (54)-(57).  On top of
su2secondway_reference.py and su2singular_reference.py; no new function of
Operadica`NonAbelian`.

The paper asks |nu_c| -> 0 at these places and gives no form of |nu_c|.
Around most of them the phase of Eq. (49) of each of the two hypercubes that
share the cube turns once (v0.86.0, v0.87.0), so nu_c, with that phase, can
be smooth only if |nu_c| is proportional to the distance from the place.
Here that is checked with numbers, for the factors

    m-(a, b) = sqrt((2 + min tr u_c(y)) / 4)  over y in [a, b]   (0 where u_c = -1)
    m+(a, b) = sqrt((2 - max tr u_c(y)) / 4)  over y in [a, b]   (0 where u_c = +1)
    d        = sqrt((1 + cos(angle between two directions)) / 2) (0 where they are opposite)

and their powers: G = (factor)^(2p) exp(i phase).  On a closed curve around
the place G is expanded in harmonics of the parameter of the curve, and

    R = (harmonics other than +1, -1) / (harmonics +1, -1).

If G is a linear function of the two variables of the plane, with a simple
zero, R falls in proportion to the size of the curve.  A circle on which the
factor is constant cannot tell the powers apart, an ellipse can.  These
forms are a choice made here, not the paper's.

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md):

  kind (+, +), the instanton of su2secondway_reference.py, the zero of the
  loop of the cube {(2, 1, 1, 1), (2, 3, 4)} at (rho, c1) = (0.7551001, 2):
  m- is 2.80 to 2.83 times the distance, in every direction.  On
  ellipses (2 r, r) R with p = 1/2 is 0.227, 0.113, 0.056 for r = 0.04,
  0.02, 0.01 (32 points); with p = 1/4 it is 0.233, 0.135, 0.097 and with
  p = 1 0.285, 0.186, 0.151.  m- exp(i phase) is alpha [(rho - rho*) -+ i
  kappa (c1 - 2)] with kappa = 1.006, the two signs for the two hypercubes.

  a face xi = -, the field of su2singular_reference.py: the same at the six
  places where the phase turns (u_c = -1 or +1 with m- or m+), once the
  curves are small enough (factor 0.003 to 0.025; in that field the range
  of the first order is small), and around the three directions with d.
  For the directions R with p = 1/2 goes to zero more slowly than in
  proportion (by 1.3 to 1.7 when the size halves).

  the item of the list of the paper around which the phase does not turn
  (the mixed kinds, u_c = +1 on the half of the cube where h is the bridge):
  the phase is differentiable there.  So a factor that is proportional to
  the distance would put a cone into nu_c at that place, and its square
  would not.

Checked here:
 a. kind (+, +): the zero of the loop, and m- over the distance in 8
    directions;
 b. kind (+, +): R for p = 1/4, 1/2, 1 on ellipses of two sizes, and the fit
    of a linear function to m- exp(i phase);
 c. kind (-, -), u_c(3/4) = +1, m+: R on ellipses of two sizes, drawn in the
    coordinates in which m+ is the distance;
 d. kind (-, +), the direction of the bottom face around the opposite of
    the axis of u_c(1/2), d: R on ellipses of two sizes;
 e. kind (-, +), u_c(3/4) = +1 (in the list; no turn): the harmonics of the
    phase on curves of constant m+.

With the argument long: more sizes and 32 points for the kind (+, +), with
both hypercubes and a centre in a general position; the six places and the
three directions with a face xi = - down to smaller curves, with phases
from 32 intervals (one of the places, (-, +) with u_c(1/4) = +1, needs the
smallest curve before the powers separate); the two places without a turn
and the same places for the kind (+, +).  20 to 40 minutes in all; nothing
is asserted there.

Run:  python3 reference/su2nuc_reference.py      (about 30 seconds)
      python3 reference/su2nuc_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import cmath
import math
import sys

import su2secondway_reference as sw
import su2singular_reference as sg
from su2interpolation_reference import unit

CUBE = ((2, 1, 1, 1), (2, 3, 4))
PAIR = ((1, 1, 1, 1), (2, 1, 1, 1))
SYMMETRIC = (1.5, 1.5, 1.5)
GENERAL = (1.56, 1.47, 1.62)
POWERS = (0.25, 0.5, 1.0)


def golden(fun, a, b, tol):
    """the place of the smallest value of fun between a and b, and the value"""
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = fun(c), fun(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fun(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fun(d)
    x = (a + b) / 2
    return x, fun(x)


def loop_factor(f, site, dirs, sign=-1, lo=0.0, hi=1.0, grid=80):
    """m-(lo, hi) for sign = -1 and m+(lo, hi) for sign = +1 of the cube, and the height of the extremum"""
    def g(y):
        return -sign * f.cube_loop(site, dirs, y)[0]

    ys = [lo + (hi - lo) * i / grid for i in range(grid + 1)]
    k = min(range(grid + 1), key=lambda i: g(ys[i]))
    y, val = golden(g, ys[max(0, k - 1)], ys[min(grid, k + 1)], 1e-9)
    return math.sqrt(max(0.0, (1 + val) / 2)), y


def harmonics(values):
    count = len(values)
    return {k: sum(v * cmath.exp(-2j * math.pi * k * j / count) for j, v in enumerate(values)) / count
            for k in range(-count // 2 + 1, count // 2 + 1)}


def nonlinear(values):
    """R: the harmonics other than +1 and -1 over the harmonics +1 and -1"""
    c = harmonics(values)
    return math.sqrt(sum(abs(v) ** 2 for k, v in c.items() if k not in (1, -1))) / math.sqrt(abs(c[1]) ** 2 + abs(c[-1]) ** 2)


def three(factors, phases):
    """R of (factor)^(2p) exp(i phase) for p = 1/4, 1/2, 1"""
    return tuple(nonlinear([m ** (2 * p) * cmath.exp(1j * q) for m, q in zip(factors, phases)]) for p in POWERS)


def linear_fit(points, values):
    """least squares for value = alpha x + beta y; alpha, beta and the rest over the size of the values"""
    sxx = sum(x * x for x, y in points)
    syy = sum(y * y for x, y in points)
    sxy = sum(x * y for x, y in points)
    gx = sum(v * x for v, (x, y) in zip(values, points))
    gy = sum(v * y for v, (x, y) in zip(values, points))
    det = sxx * syy - sxy * sxy
    alpha, beta = (gx * syy - gy * sxy) / det, (gy * sxx - gx * sxy) / det
    rest = math.sqrt(sum(abs(v - alpha * x - beta * y) ** 2 for v, (x, y) in zip(values, points))
                     / sum(abs(v) ** 2 for v in values))
    return alpha, beta, rest


def ellipse(a, b, count):
    return [(a * math.cos(2 * math.pi * j / count), b * math.sin(2 * math.pi * j / count)) for j in range(count)]


# the kind (+, +): the instanton with its centre at (c1, tail), all plaquettes in the first way

def star(tail):
    """the size at which the loop of the cube is -1 for c1 = 2, the smallest value of 1 + tr u_c / 2, and the height"""
    def worst(rho):
        f = sw.field((2.0,) + tail, rho, {})
        m, y = loop_factor(f, CUBE[0], CUBE[1])
        return m

    rho, m = golden(worst, 0.72, 0.78, 1e-9)
    return rho, m, loop_factor(sw.field((2.0,) + tail, rho, {}), CUBE[0], CUBE[1])[1]


def instanton_rows(zero, tail, offsets, n, sites):
    """the factor m- and the phases of the hypercubes at the points zero + offset of the plane (rho, c1)"""
    rows = []
    for dx, dy in offsets:
        f = sw.field((zero[1] + dy,) + tail, zero[0] + dx, {})
        rows.append((loop_factor(f, CUBE[0], CUBE[1])[0], [sw.best(f, site, n) for site in sites]))
    return rows


def instanton_line(label, zero, tail, shape, r, count, n, sites):
    offsets = ellipse(shape[0] * r, shape[1] * r, count)
    rows = instanton_rows(zero, tail, offsets, n, sites)
    ms = [row[0] for row in rows]
    out = []
    text = "   %s, r = %.3f: m- / r from %.4f to %.4f;" % (label, r, min(ms) / r, max(ms) / r)
    for i, site in enumerate(sites):
        ph = [row[1][i] for row in rows]
        rs = three(ms, ph)
        out.append((sw.winding(ph), rs, offsets, [m * cmath.exp(1j * q) for m, q in zip(ms, ph)]))
        text += " hypercube %s: turns %+.2f, R = %.4f, %.4f, %.4f;" % ("".join(str(s) for s in site), out[-1][0], rs[0], rs[1], rs[2])
    print(text)
    return out


# a face xi = -: the field, the cube and the places of su2singular_reference.py

def places():
    out = {}
    for sign, y, link, start in sg.PLACES:
        v = sg.root(y, sign, start, link)
        tangent = tuple(q - p for p, q in zip(sg.root(y - 0.02, sign, v, link), sg.root(y + 0.02, sign, v, link)))
        out[(sign, y)] = (v, unit(tangent), link)
    return out


def factor_at(v, link, sign, lo, hi):
    return loop_factor(sg.deformed(v, {}, link), sg.N0, sg.CUBE, sign, lo, hi)


def metric(where, sign, lo, hi, radius=0.01, count=24):
    """the inverse square root of the quadratic form factor^2 = Q(x, y) at v*, in the frame across the curve of v*"""
    v, tangent, link = where
    a, b = sg.frame(tangent)
    mean = cos2 = sin2 = 0.0
    for j in range(count):
        t = 2 * math.pi * j / count
        m = factor_at(tuple(c + radius * (math.cos(t) * p + math.sin(t) * q) for c, p, q in zip(v, a, b)), link, sign, lo, hi)[0]
        w = (m / radius) ** 2
        mean += w / count
        cos2 += 2 * w * math.cos(2 * t) / count
        sin2 += 2 * w * math.sin(2 * t) / count
    q11, q22, q12 = mean + cos2, mean - cos2, sin2
    s = math.sqrt(q11 * q22 - q12 * q12)
    tt = math.sqrt(q11 + q22 + 2 * s)
    r11, r22, r12 = (q11 + s) / tt, (q22 + s) / tt, q12 / tt
    det = r11 * r22 - r12 * r12
    return r22 / det, -r12 / det, r11 / det


def place_rows(kind, where, sign, lo, hi, shape, m0, count, n, site):
    """the factor and the phase on the curve (shape[0] m0 cos t, shape[1] m0 sin t) in the coordinates of the factor"""
    v, tangent, link = where
    a, b = sg.frame(tangent)
    inv = metric(where, sign, lo, hi)
    rows = []
    for big_x, big_y in ellipse(shape[0] * m0, shape[1] * m0, count):
        x, y = inv[0] * big_x + inv[1] * big_y, inv[1] * big_x + inv[2] * big_y
        moved = tuple(c + x * p + y * q for c, p, q in zip(v, a, b))
        rows.append((factor_at(moved, link, sign, lo, hi)[0], sg.best(n)(sg.deformed(moved, sg.KINDS[kind], link), site)))
    return rows


def place_line(label, kind, where, sign, lo, hi, m0, count, n, site=sg.HYPER[0]):
    rows = place_rows(kind, where, sign, lo, hi, (2, 1), m0, count, n, site)
    ms, ph = [row[0] for row in rows], [row[1] for row in rows]
    rs = three(ms, ph)
    print("   %s, factor from %.4f to %.4f (%d intervals): turns %+.2f, R = %.4f, %.4f, %.4f"
          % (label, min(ms), max(ms), n, sg.turns(ph), rs[0], rs[1], rs[2]))
    return sg.turns(ph), rs


def direction_cases():
    half = sg.axis_angle(sg.loop((0.0, 0.0, 0.0), 0.5, sg.LOW))[1]
    return (("(-, -), the top around the opposite of the bottom", sg.TOP, sg.carried_up(sg.opposite(sg.K1)), {sg.BOTTOM: sg.K1}),
            ("(-, +), the bottom around the opposite of the axis of u_c(1/2)", sg.BOTTOM, sg.opposite(half), {}),
            ("(+, -), the top around the opposite of that axis", sg.TOP, sg.carried_up(sg.opposite(half)), {}))


def direction_line(case, e0, count, n, site=sg.HYPER[0]):
    """the direction of a face on the ellipse (2 e0, e0) of the plane tangent to the sphere at the stated direction"""
    label, face, centre, fixed = case
    c = unit(centre)
    a, b = sg.frame(c)
    ds, ph = [], []
    for big_x, big_y in ellipse(2 * e0, e0, count):
        eps, th = math.hypot(big_x, big_y), math.atan2(big_y, big_x)
        labels = dict(fixed)
        labels[face] = tuple(math.cos(eps) * x + math.sin(eps) * (math.cos(th) * p + math.sin(th) * q) for x, p, q in zip(c, a, b))
        ds.append(math.sin(eps / 2))
        ph.append(sg.best(n)(sg.Cached(sg.BASE.dims, dict(sg.BASE.links), labels), site))
    rs = three(ds, ph)
    print("   %s, e0 = %.5f (%d intervals): turns %+.2f, R = %.4f, %.4f, %.4f" % (label, e0, n, sg.turns(ph), rs[0], rs[1], rs[2]))
    return sg.turns(ph), rs


def phase_harmonics(label, kind, where, m0, count, n, site=sg.HYPER[0]):
    """the phase on the curve of constant m+ = m0: turns, mean, amplitudes of the harmonics 1, 2, 3"""
    rows = place_rows(kind, where, 1, 0.0, 1.0, (1, 1), m0, count, n, site)
    ph = [row[1] for row in rows]
    followed = [ph[0]]
    for q in ph[1:]:
        followed.append(followed[-1] + sg.wrap(q - followed[-1]))
    c = harmonics(followed)
    out = (sg.turns(ph), c[0].real, 2 * abs(c[1]), 2 * abs(c[2]), 2 * abs(c[3]))
    print("   %s, m+ = %.4f (from %.4f to %.4f; %d intervals): turns %+.2f, mean %+.5f, harmonics 1, 2, 3: %.5f, %.5f, %.5f"
          % ((label, m0, min(row[0] for row in rows), max(row[0] for row in rows), n) + out))
    return out


def main(long_run):
    # a. the zero of the loop of the cube, kind (+, +)
    rho_star, smallest, height = star(SYMMETRIC)
    zero = (rho_star, 2.0)
    print("a. the instanton with its centre at (c1, 3/2, 3/2, 3/2), all plaquettes in the first way: the loop of the cube %s is -1 at "
          "c1 = 2, rho* = %.7f (m- = %.1e there, at the height %.4f)" % (CUBE, rho_star, smallest, height))
    assert abs(rho_star - 0.7551001) < 3e-7 and smallest < 1e-6 and abs(height - 0.5) < 1e-3
    ratios = []
    for j in range(8):
        angle = 2 * math.pi * j / 8
        f = sw.field((2.0 + 0.005 * math.sin(angle),) + SYMMETRIC, rho_star + 0.005 * math.cos(angle), {})
        ratios.append(loop_factor(f, CUBE[0], CUBE[1])[0] / 0.005)
    print("   m- over the distance, at the distance 0.005 in 8 directions: from %.4f to %.4f" % (min(ratios), max(ratios)))
    assert 2.78 < min(ratios) and max(ratios) < 2.86

    # b. the powers, kind (+, +)
    print("b. R of (m-)^(2p) exp(i phase) for p = 1/4, 1/2, 1 on ellipses (2 r, r) around that zero in the plane (rho, c1), 16 points, phases "
          "extrapolated from 16 intervals:")
    first = instanton_line("ellipse", zero, SYMMETRIC, (2, 1), 0.02, 16, 16, PAIR[:1])[0]
    second = instanton_line("ellipse", zero, SYMMETRIC, (2, 1), 0.01, 16, 16, PAIR)
    assert abs(first[0] + 1) < 1e-9 and abs(second[0][0] + 1) < 1e-9 and abs(second[1][0] - 1) < 1e-9
    assert 1.7 < first[1][1] / second[0][1][1] < 2.3, "p = 1/2: R halves with the size"
    assert second[0][1][0] > 1.4 * second[0][1][1] and second[0][1][2] > 2.0 * second[0][1][1], "p = 1/4 and p = 1 stay"
    assert first[1][0] / second[0][1][0] < 1.6 and first[1][2] / second[0][1][2] < 1.4
    assert max(abs(x - y) for x, y in zip(second[0][1], second[1][1])) < 0.003, "the two hypercubes give the same R"
    for (turn, rs, offsets, values), site in zip(second, PAIR):
        alpha, beta, rest = linear_fit(offsets, values)
        ratio = beta / alpha
        print("   fit of alpha (rho - rho*) + beta (c1 - 2) to m- exp(i phase) at r = 0.01, hypercube %s: |alpha| = %.4f, |beta / alpha| = %.4f, "
              "angle of beta / alpha = %+.2f degrees, rest %.4f" % ("".join(str(s) for s in site), abs(alpha), abs(ratio), math.degrees(cmath.phase(ratio)), rest))
        assert 2.7 < abs(alpha) < 2.9 and abs(abs(ratio) - 1) < 0.02 and rest < 0.08
        assert abs(math.degrees(cmath.phase(ratio)) - (-90 if site == PAIR[0] else 90)) < 1.0

    # c. a face xi = -: kind (-, -), u_c(3/4) = +1
    found = places()
    where = found[(1, 0.75)]
    u = sg.loop(where[0], 0.75, where[2])
    print("c. the field of su2singular_reference.py, kind (-, -): u_c(3/4) = +1 at v* = (%.6f, %.6f, %.6f) (m+ = %.1e); ellipses (2 m0, m0) in "
          "the coordinates in which m+ is the distance, 12 points, hypercube (0, 0, 0, 0):" % (where[0] + (factor_at(where[0], where[2], 1, 0.0, 1.0)[0],)))
    assert max(abs(u[0] - 1), abs(u[1]), abs(u[2]), abs(u[3])) < 1e-10
    big = place_line("m0 = 0.05", "--", where, 1, 0.0, 1.0, 0.05, 12, 16)
    small = place_line("m0 = 0.025", "--", where, 1, 0.0, 1.0, 0.025, 12, 16)
    assert abs(big[0] + 1) < 1e-9 and abs(small[0] + 1) < 1e-9
    assert 1.6 < big[1][1] / small[1][1] < 2.6 and small[1][0] > 1.3 * small[1][1] and small[1][2] > 2.0 * small[1][1]

    # d. a direction
    case = direction_cases()[1]
    print("d. kind (-, +), the direction of the bottom face on ellipses (2 e0, e0) around the opposite of the axis of u_c(1/2), factor "
          "d = sin(angle / 2), 12 points:")
    big = direction_line(case, 0.05, 12, 16)
    small = direction_line(case, 0.025, 12, 16)
    assert abs(abs(big[0]) - 1) < 1e-9 and abs(small[0] - big[0]) < 1e-9
    assert 1.2 < big[1][1] / small[1][1] < 2.2 and small[1][0] > 1.3 * small[1][1] and small[1][2] > 1.8 * small[1][1]

    # e. the item of the list without a turn
    print("e. kind (-, +), u_c(3/4) = +1 (in the list of the paper; the phase does not turn): the phase on curves of constant m+, 12 points:")
    big = phase_harmonics("(-, +)", "-+", where, 0.05, 12, 16)
    small = phase_harmonics("(-, +)", "-+", where, 0.025, 12, 16)
    assert abs(big[0]) < 1e-9 and abs(small[0]) < 1e-9
    assert 1.8 < big[2] / small[2] < 2.2 and 3.0 < big[3] / small[3] < 5.5, "harmonic 1 like the size, harmonic 2 like its square"

    if long_run:
        print("(long) kind (+, +), 32 points, both hypercubes:")
        for r in (0.04, 0.02, 0.01, 0.005):
            instanton_line("(long) circle", zero, SYMMETRIC, (1, 1), r, 32, 16, PAIR)
        for r in (0.04, 0.02, 0.01):
            instanton_line("(long) ellipse (2 r, r)", zero, SYMMETRIC, (2, 1), r, 32, 16, PAIR)
        for r in (0.04, 0.02, 0.01):
            instanton_line("(long) ellipse (r, 2 r)", zero, SYMMETRIC, (1, 2), r, 32, 16, PAIR)
        general = star(GENERAL)
        print("(long) centre (c1, 1.56, 1.47, 1.62): the loop is -1 at c1 = 2, rho = %.7f (m- = %.1e, height %.4f)" % general)
        for r in (0.04, 0.02, 0.01):
            instanton_line("(long) general centre, ellipse (2 r, r)", (general[0], 2.0), GENERAL, (2, 1), r, 32, 16, PAIR)
        print("(long) a face xi = -, the six places, ellipses (2 m0, m0), 24 points, 32 intervals:")
        for kind, key, sign, lo, hi in (("--", (1, 0.25), 1, 0.0, 1.0), ("--", (1, 0.75), 1, 0.0, 1.0), ("-+", (-1, 0.75), -1, 0.5, 1.0),
                                        ("-+", (1, 0.25), 1, 0.0, 1.0), ("+-", (-1, 0.25), -1, 0.0, 0.5), ("+-", (1, 0.75), 1, 0.0, 1.0)):
            for m0 in (0.05, 0.025, 0.0125, 0.00625) + ((0.003125,) if (kind, key) == ("-+", (1, 0.25)) else ()):
                place_line("(long) (%s, %s), u_c(%.2f) = %+d, m0 = %.5f" % (kind[0], kind[1], key[1], key[0], m0), kind, found[key], sign, lo, hi, m0, 24, 32)
        print("(long) the three directions, ellipses (2 e0, e0), 24 points, 32 intervals:")
        for case in direction_cases():
            for e0 in (0.1, 0.05, 0.025, 0.0125):
                direction_line(case, e0, 24, 32)
        print("(long) the places without a turn, and the same places for the kind (+, +), 24 points, 32 intervals:")
        for kind, key in (("-+", (1, 0.75)), ("++", (1, 0.75)), ("+-", (1, 0.25)), ("++", (1, 0.25))):
            for m0 in (0.05, 0.025, 0.0125):
                phase_harmonics("(long) (%s, %s), u_c(%.2f) = +1" % (kind[0], kind[1], key[1]), kind, found[key], m0, 24, 32)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
