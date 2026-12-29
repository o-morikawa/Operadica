"""
Reference for a product of factors that is zero at every place of the list
of Zhang and Chen, arXiv:2411.07195 (version 4), Eqs. (54)-(57), where the
interpolation into a cube is not defined.  On top of su2nuc_reference.py
and su2singular_reference.py; no new function of Operadica`NonAbelian`.

The paper asks |nu_c| -> 0 at these places and gives no form of |nu_c|.
su2nuc_reference.py found that the phase of Eq. (49) turns once around
most of them, where a factor proportional to the distance makes nu_c a
linear function, and that it does not turn around one item (the mixed
kinds, u_c = +1 on the half of the cube where h is the bridge), where the
square of such a factor keeps nu_c differentiable.  The product that this
suggests is tried here.  With the factors of su2nuc_reference.py,

    m-(a, b) = sqrt((2 + min tr u_c(y)) / 4)  over y in [a, b]
    m+(a, b) = sqrt((2 - max tr u_c(y)) / 4)  over y in [a, b]
    d(x, y)  = sqrt((1 + x . y) / 2)          for two directions x, y

k1 the direction of the bottom face, k2' that of the top face carried to
the bottom, t the axis of u_c(1/2), the candidate is

    (bottom, top) = (+, +)   m-(0, 1)
                    (-, -)   m+(0, 1) d(k1, k2')
                    (-, +)   m+(0, 1/2) m+(1/2, 1)^2 m-(1/2, 1) d(k1, t)
                    (+, -)   m+(1/2, 1) m+(0, 1/2)^2 m-(0, 1/2) d(k2', t)

It is an inference made here, not the paper's, and it is not a function of
the package.  The field, the cube, the kinds and the places are those of
su2singular_reference.py; the curves around a place are drawn as in
su2nuc_reference.py, in the coordinates in which the factor that vanishes
there (the single factor) is the distance.  G = (product) exp(i phase),

    R  = (harmonics other than +1, -1) / (harmonics +1, -1)
    R0 = (harmonics other than 0) / (harmonic 0).

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md).  The numbers are those of the argument long.

  the eight places where the phase turns: R of the product falls in
  proportion to the size of the curve, by 1.99 to 2.40 when the size
  halves (m0 = 0.0125 -> 0.00625), as R of the single factor does.  At six
  of them the two R agree to 0.5 percent.  At two they do not: (-, +),
  u_c(1/4) = +1 (0.2130 against 0.1447) and (+, -), u_c(3/4) = +1 (0.0162
  against 0.0062), where the other factors are small (0.02 and 0.10) and
  change along the curve.

  the two places without a turn: with the square, the harmonic 0 of G is
  0.0965 m0^2 and 0.088 to 0.078 m0^2 on curves of constant m+ = m0, and R0
  halves with the size; without the square the harmonic 0 is proportional
  to m0 (a cone).

  the junction of the kind (-, +), u_c(1/2) = +1, where the two halves of
  the cube meet and t is not defined: three sets of zeros meet there, the
  curve of u_c(y) = +1 with y < 1/2 (the phase turns), the same curve with
  y > 1/2 (no turn) and the ray on which t is opposite to k1 (turn).  The
  turn goes from the curve into the ray.  On the ray, 0.36 from the
  junction, R of the product is 0.107, 0.055, 0.028 for the sizes 0.02,
  0.01, 0.005 of d.  On the curve at y = 0.45, 0.14 from the junction, it
  is 1.11, 0.91, 0.60 for m0 = 0.0125, 0.00625, 0.003125: the product is
  not yet linear there.  The other factors change by a factor 6 around the
  smallest curve (0.0003 to 0.0018): m+(1/2, 1), which enters squared, is
  zero at the junction.

  kinks: the product is continuous, and it is not differentiable where the
  height y of an extremum jumps.  On the straight segment of v from 0 to
  the place of u_c(1/4) = -1, the height of m+(0, 1/2) jumps from 1/2 to 0
  at 0.771 of the way (the factor is 0.854 there) and its slope goes from
  0.124 to 0.069; on the segment to the place of u_c(3/4) = +1, that of
  m-(1/2, 1) jumps from 1/2 to 1 at 0.876 (0.879) and the slope goes from
  0.119 to -0.164.

Checked here:
 a. the factors and the four products for the field as it is;
 b. the kinks on the two segments (200 steps);
 c. kind (+, -), u_c(3/4) = +1: R of the single factor and of the product
    on ellipses of two sizes (12 points, 16 intervals);
 d. kind (-, +), u_c(3/4) = +1 (no turn): the harmonic 0 and R0 with the
    square and without, on curves of two sizes;
 e. the junction of the kind (-, +): the points, and the turns of the two
    hypercubes around the curve at y = 0.45 and at y = 0.55 and around the
    ray.

With the argument long: the kinks with 400 steps; the eight places with 24
points and phases from 32 intervals, two sizes (three at one place); the
two places without a turn, three sizes; at the junction the turns on two
radii with the kind (+, +) on the same circles, the product on the curve at
y = 0.45, on the ray and on the curve at y = 0.55; and the place of
u_c(0.55) = -1 reached with the top link, where the kind (+, -) is not in
the list and has another place of the list close by (the turns on three
radii).  13 to 25 minutes; nothing is asserted there but the roots.

Not found: a junction with u_c(1/2) = -1 (Newton's method with the top
link did not converge from y = 0.55 to y = 1/2).

Run:  python3 reference/su2nucproduct_reference.py      (about 30 seconds)
      python3 reference/su2nucproduct_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""
import cmath
import math
import sys

import su2nuc_reference as nuc
import su2singular_reference as sg
from su2interpolation_reference import axis_angle, rotate, unit

K1, K2 = sg.K1, sg.K2
K2DOWN = rotate(sg.BASE.link(sg.N0, 3), K2)
RANGES = (("m-(0, 1)", -1, 0.0, 1.0), ("m+(0, 1)", 1, 0.0, 1.0), ("m-(0, 1/2)", -1, 0.0, 0.5), ("m-(1/2, 1)", -1, 0.5, 1.0),
          ("m+(0, 1/2)", 1, 0.0, 0.5), ("m+(1/2, 1)", 1, 0.5, 1.0))
KIND = {"++": "(+, +)", "--": "(-, -)", "-+": "(-, +)", "+-": "(+, -)"}


def dfac(x, y):
    return math.sqrt(max(0.0, (1 + sum(p * q for p, q in zip(x, y))) / 2))


def pieces(v, link):
    """the six factors with the heights of their extrema, and the axis t of u_c(1/2), for the link multiplied by exp(i v . sigma)"""
    f = sg.deformed(v, {}, link)
    out = {name: nuc.loop_factor(f, sg.N0, sg.CUBE, sign, lo, hi) for name, sign, lo, hi in RANGES}
    out["t"] = axis_angle(f.cube_loop(sg.N0, sg.CUBE, 0.5))[1]
    return out


def product(kind, pc, squared=True):
    val = lambda name: pc[name][0]
    two = 2 if squared else 1
    if kind == "++":
        return val("m-(0, 1)")
    if kind == "--":
        return val("m+(0, 1)") * dfac(K1, K2DOWN)
    if kind == "-+":
        return val("m+(0, 1/2)") * val("m+(1/2, 1)") ** two * val("m-(1/2, 1)") * dfac(K1, pc["t"])
    return val("m+(1/2, 1)") * val("m+(0, 1/2)") ** two * val("m-(0, 1/2)") * dfac(K2DOWN, pc["t"])


def curve(kind, where, single, shape, m0, count, n, site=sg.HYPER[0]):
    """(single factor, product, product without the square, phase) on the curve (shape[0] m0 cos t, shape[1] m0 sin t) around v*,
    in the coordinates in which the single factor (sign, lo, hi) is the distance"""
    sign, lo, hi = single
    v, tangent, link = where
    a, b = sg.frame(tangent)
    inv = nuc.metric(where, sign, lo, hi)
    rows = []
    for big_x, big_y in nuc.ellipse(shape[0] * m0, shape[1] * m0, count):
        x, y = inv[0] * big_x + inv[1] * big_y, inv[1] * big_x + inv[2] * big_y
        moved = tuple(c + x * p + y * q for c, p, q in zip(v, a, b))
        pc = pieces(moved, link)
        rows.append((nuc.factor_at(moved, link, sign, lo, hi)[0], product(kind, pc), product(kind, pc, False),
                     sg.best(n)(sg.deformed(moved, sg.KINDS[kind], link), site)))
    return rows


def with_phase(rows, column):
    return [row[column] * cmath.exp(1j * row[3]) for row in rows]


def zero_mode(values):
    c = nuc.harmonics(values)
    return abs(c[0]), math.sqrt(sum(abs(v) ** 2 for k, v in c.items() if k != 0)) / abs(c[0])


def turning_line(label, kind, where, single, m0, count, n):
    rows = curve(kind, where, single, (2, 1), m0, count, n)
    turn = sg.turns([row[3] for row in rows])
    rs, rp = nuc.nonlinear(with_phase(rows, 0)), nuc.nonlinear(with_phase(rows, 1))
    others = [row[1] / row[0] for row in rows]
    print("   %s, m0 = %.6f: turns %+.2f, R of the single factor %.4f, R of the product %.4f; the other factors from %.4f to %.4f"
          % (label, m0, turn, rs, rp, min(others), max(others)))
    return turn, rs, rp, min(others), max(others)


def flat_line(label, kind, where, single, m0, count, n):
    rows = curve(kind, where, single, (1, 1), m0, count, n)
    turn = sg.turns([row[3] for row in rows])
    squared, plain = zero_mode(with_phase(rows, 1)), zero_mode(with_phase(rows, 2))
    print("   %s, m+ = %.4f: turns %+.2f; with the square: harmonic 0 / m0^2 = %.5f, R0 = %.4f; without: harmonic 0 / m0 = %.5f, R0 = %.4f"
          % (label, m0, turn, squared[0] / m0 ** 2, squared[1], plain[0] / m0, plain[1]))
    return turn, squared[0] / m0 ** 2, squared[1], plain[0] / m0, plain[1]


def norm(v):
    return math.sqrt(sum(t * t for t in v))


def follow(y0, y1, sign, start, link, steps):
    """the root of u_c(y) = sign followed from the height y0 to y1; every step is checked"""
    v = start
    for j in range(1, steps + 1):
        y = y0 + (y1 - y0) * j / steps
        v = sg.root(y, sign, v, link)
        assert norm(sg.residual(v, y, sign, link)) < 1e-10, ("no root", y, sign)
    return v


def tangent_of(y, sign, v, link, step=0.01):
    return unit(tuple(q - p for p, q in zip(sg.root(y - step, sign, v, link), sg.root(y + step, sign, v, link))))


def ray_point(start, angle, direction, link):
    """v with u_c(1/2) = exp(i angle direction . sigma), by Newton's method"""
    target = tuple(angle * c for c in direction)
    v = list(start)
    for _ in range(60):
        f = [p - q for p, q in zip(sg.residual(v, 0.5, 1, link), target)]
        if norm(f) < 1e-12:
            break
        jac = [[0.0] * 3 for _ in range(3)]
        for j in range(3):
            moved = list(v)
            moved[j] += 1e-6
            g = [p - q for p, q in zip(sg.residual(moved, 0.5, 1, link), target)]
            for i in range(3):
                jac[i][j] = (g[i] - f[i]) / 1e-6
        step = sg.solve(jac, f)
        scale = 1.0 if norm(step) <= 0.3 else 0.3 / norm(step)
        v = [a - scale * b for a, b in zip(v, step)]
    assert norm([p - q for p, q in zip(sg.residual(v, 0.5, 1, link), target)]) < 1e-10, ("no point of the ray", angle)
    return tuple(v)


def d_metric(v, tangent, link, radius=0.005, count=24):
    """like nuc.metric, for the factor d(k1, t)"""
    a, b = sg.frame(tangent)
    mean = cos2 = sin2 = 0.0
    for j in range(count):
        t = 2 * math.pi * j / count
        moved = tuple(c + radius * (math.cos(t) * p + math.sin(t) * q) for c, p, q in zip(v, a, b))
        w = (dfac(K1, pieces(moved, link)["t"]) / radius) ** 2
        mean += w / count
        cos2 += 2 * w * math.cos(2 * t) / count
        sin2 += 2 * w * math.sin(2 * t) / count
    q11, q22, q12 = mean + cos2, mean - cos2, sin2
    s = math.sqrt(q11 * q22 - q12 * q12)
    tt = math.sqrt(q11 + q22 + 2 * s)
    r11, r22, r12 = (q11 + s) / tt, (q22 + s) / tt, q12 / tt
    det = r11 * r22 - r12 * r12
    return r22 / det, -r12 / det, r11 / det


def ray_line(label, v, tangent, link, m0, count, n):
    """the kind (-, +) on an ellipse (2 m0, m0) around the ray, in the coordinates in which d(k1, t) is the distance"""
    a, b = sg.frame(tangent)
    inv = d_metric(v, tangent, link)
    rows = []
    for big_x, big_y in nuc.ellipse(2 * m0, m0, count):
        x, y = inv[0] * big_x + inv[1] * big_y, inv[1] * big_x + inv[2] * big_y
        moved = tuple(c + x * p + y * q for c, p, q in zip(v, a, b))
        pc = pieces(moved, link)
        rows.append((dfac(K1, pc["t"]), product("-+", pc), 0.0, sg.best(n)(sg.deformed(moved, sg.KINDS["-+"], link), sg.HYPER[0])))
    turn = sg.turns([row[3] for row in rows])
    rs, rp = nuc.nonlinear(with_phase(rows, 0)), nuc.nonlinear(with_phase(rows, 1))
    others = [row[1] / row[0] for row in rows]
    print("   %s, d from %.4f to %.4f: turns %+.2f, R of d %.4f, R of the product %.4f; the other factors from %.5f to %.5f"
          % (label, min(row[0] for row in rows), max(row[0] for row in rows), turn, rs, rp, min(others), max(others)))
    return turn, rs, rp


def kinks(label, link, end, count):
    """the jumps of the height of an extremum, by more than 0.1, on the segment of v from 0 to end"""
    track = [pieces(tuple(j / count * c for c in end), link) for j in range(count + 1)]
    found = []
    for name, _, lo, hi in RANGES:
        for j in range(1, count - 1):
            before, after = track[j][name], track[j + 1][name]
            if abs(after[1] - before[1]) > 0.1:
                left = (track[j][name][0] - track[j - 1][name][0]) * count
                right = (track[j + 2][name][0] - track[j + 1][name][0]) * count
                found.append((name, (j + 0.5) / count, before[1], after[1], before[0], left, right))
    at_end = {name: sum(1 for p in track if min(abs(p[name][1] - e) for e in (lo, hi)) < 1e-6) for name, _, lo, hi in RANGES}
    print("   %s, %d steps: %d jump(s); points with the extremum at an end of its range, of %d: %s"
          % (label, count, len(found), count + 1, ", ".join("%s %d" % item for item in at_end.items())))
    for name, s, h0, h1, value, left, right in found:
        print("      %s at %.4f of the way: height %.3f -> %.3f, factor %.4f, slope %.4f -> %.4f" % (name, s, h0, h1, value, left, right))
    return found, at_end


def circle_turns(kind, v, tangent, link, radius, count=12, n=16):
    return [sg.turns([sg.best(n)(f, site) for f in sg.field_circle(kind, v, tangent, link, radius, count)]) for site in sg.HYPER]


def junction(found):
    """the junction of the kind (-, +): u_c(1/2) = +1 with the bottom link, the points of u_c(y) = +1 at y = 0.45 and 0.55,
    and a point of the ray on which the axis of u_c(1/2) is opposite to k1, with the directions of the three sets there"""
    link = sg.LOW
    v45 = follow(0.25, 0.45, 1, found[(1, 0.25)][0], link, 8)
    vj = follow(0.45, 0.5, 1, v45, link, 5)
    v55 = follow(0.5, 0.55, 1, vj, link, 5)
    ray = ray_point(vj, 0.1, sg.opposite(K1), link)
    along = unit(tuple(q - p for p, q in zip(ray_point(ray, 0.09, sg.opposite(K1), link), ray_point(ray, 0.11, sg.opposite(K1), link))))
    return {"link": link, "v": vj, "y = 0.45": (v45, tangent_of(0.45, 1, v45, link), link), "y = 0.55": (v55, tangent_of(0.55, 1, v55, link), link),
            "ray": (ray, along, link)}


def main(long_run):
    found = nuc.places()

    # a. the factors for the field as it is
    pc = pieces((0.0, 0.0, 0.0), sg.LOW)
    values = {kind: product(kind, pc) for kind in KIND}
    print("a. the field of su2singular_reference.py, the cube %s at %s: %s" % (sg.CUBE, sg.N0, ", ".join("%s = %.4f" % (name, pc[name][0]) for name, *_ in RANGES)))
    print("   d(k1, k2') = %.4f, d(k1, t) = %.4f, d(k2', t) = %.4f; the products: %s"
          % (dfac(K1, K2DOWN), dfac(K1, pc["t"]), dfac(K2DOWN, pc["t"]), ", ".join("%s %.4f" % (KIND[kind], values[kind]) for kind in KIND)))
    assert abs(dfac(K1, K2DOWN) - 0.7480) < 1e-4
    assert all(0.0 < values[kind] < 1.0 for kind in KIND)
    assert abs(values["--"] - pc["m+(0, 1)"][0] * dfac(K1, K2DOWN)) < 1e-15 and values["++"] == pc["m-(0, 1)"][0]

    # b. the kinks
    print("b. where the height of an extremum jumps, on straight segments of v from 0:")
    first, ends1 = kinks("to the place of u_c(1/4) = -1, bottom link", sg.LOW, found[(-1, 0.25)][0], 400 if long_run else 200)
    second, ends2 = kinks("to the place of u_c(3/4) = +1, top link", sg.HIGH, found[(1, 0.75)][0], 400 if long_run else 200)
    assert len(first) == 1 and first[0][0] == "m+(0, 1/2)" and abs(first[0][1] - 0.771) < 0.006
    assert abs(first[0][2] - 0.5) < 1e-6 and abs(first[0][3]) < 1e-6 and abs(first[0][4] - 0.854) < 0.003
    assert abs(first[0][5] - 0.124) < 0.004 and abs(first[0][6] - 0.069) < 0.004
    assert len(second) == 1 and second[0][0] == "m-(1/2, 1)" and abs(second[0][1] - 0.876) < 0.006
    assert abs(second[0][2] - 0.5) < 1e-6 and abs(second[0][3] - 1) < 1e-6 and abs(second[0][4] - 0.879) < 0.003
    assert abs(second[0][5] - 0.119) < 0.004 and abs(second[0][6] + 0.164) < 0.004
    assert ends1["m-(1/2, 1)"] == ends1["m+(0, 1/2)"] == ends2["m-(1/2, 1)"] == ends2["m+(0, 1/2)"] == len(range((400 if long_run else 200) + 1))

    # c. a place where the phase turns
    print("c. kind (+, -), u_c(3/4) = +1: ellipses (2 m0, m0) in the coordinates in which m+(1/2, 1) is the distance, 12 points, phases from 16 intervals:")
    big = turning_line("(+, -), u_c(3/4) = +1", "+-", found[(1, 0.75)], (1, 0.5, 1.0), 0.05, 12, 16)
    small = turning_line("(+, -), u_c(3/4) = +1", "+-", found[(1, 0.75)], (1, 0.5, 1.0), 0.025, 12, 16)
    assert abs(big[0] + 1) < 1e-9 and abs(small[0] + 1) < 1e-9
    assert 1.6 < big[1] / small[1] < 2.6 and 1.6 < big[2] / small[2] < 2.6, "both fall in proportion to the size"
    assert small[2] > 1.5 * small[1], "the product has more of the other harmonics, because the other factors change"
    assert 0.08 < small[3] < small[4] < 0.13 and (small[4] - small[3]) < 0.6 * (big[4] - big[3])

    # d. the place without a turn
    print("d. kind (-, +), u_c(3/4) = +1 (in the list; no turn): curves of constant m+(1/2, 1), 12 points, 16 intervals:")
    big = flat_line("(-, +), u_c(3/4) = +1", "-+", found[(1, 0.75)], (1, 0.5, 1.0), 0.05, 12, 16)
    small = flat_line("(-, +), u_c(3/4) = +1", "-+", found[(1, 0.75)], (1, 0.5, 1.0), 0.025, 12, 16)
    assert abs(big[0]) < 1e-9 and abs(small[0]) < 1e-9
    assert abs(big[1] / small[1] - 1) < 0.01 and abs(big[3] / small[3] - 1) < 0.01, "harmonic 0 like m0^2 with the square, like m0 without"
    assert 1.8 < big[2] / small[2] < 2.2 and abs(small[1] - 0.0966) < 0.001

    # e. the junction
    jn = junction(found)
    vj, ray = jn["v"], jn["ray"][0]
    u = sg.loop(vj, 0.5, jn["link"])
    th, axis = axis_angle(sg.loop(ray, 0.5, jn["link"]))
    print("e. kind (-, +), the junction: u_c(1/2) = +1 at v = (%.5f, %.5f, %.5f) with the bottom link; the points of u_c(y) = +1 at y = 0.45 "
          "and 0.55 are %.4f and %.4f away; the point of the ray with the angle %.2f of u_c(1/2) is %.4f away (1 + t . k1 = %.1e)"
          % (vj + (math.dist(jn["y = 0.45"][0], vj), math.dist(jn["y = 0.55"][0], vj), th, math.dist(ray, vj), 1 + sum(p * q for p, q in zip(axis, K1)))))
    assert max(abs(u[0] - 1), abs(u[1]), abs(u[2]), abs(u[3])) < 1e-10 and abs(th - 0.1) < 1e-9
    assert max(abs(p - q) for p, q in zip(vj, (-0.26284, 0.36918, 2.02023))) < 1e-4
    counts = {}
    for name in ("y = 0.45", "y = 0.55", "ray"):
        v, tangent, link = jn[name]
        counts[name] = circle_turns("-+", v, tangent, link, 0.02)
        print("   turns of the phases of the two hypercubes on a circle of radius 0.02 around %s: %+.2f, %+.2f"
              % ("the ray" if name == "ray" else "the curve at " + name, counts[name][0], counts[name][1]))
    close = lambda got, want: all(abs(g - w) < 1e-9 for g, w in zip(got, want))
    assert close(counts["y = 0.45"], (-1, 1)) and close(counts["y = 0.55"], (0, 0)) and close(counts["ray"], (-1, 1))

    if long_run:
        print("(long) the eight places where the phase turns, ellipses (2 m0, m0), 24 points, 32 intervals:")
        cases = (("++", (-1, 0.25), (-1, 0.0, 1.0)), ("++", (-1, 0.75), (-1, 0.0, 1.0)), ("--", (1, 0.25), (1, 0.0, 1.0)), ("--", (1, 0.75), (1, 0.0, 1.0)),
                 ("-+", (-1, 0.75), (-1, 0.5, 1.0)), ("-+", (1, 0.25), (1, 0.0, 0.5)), ("+-", (-1, 0.25), (-1, 0.0, 0.5)), ("+-", (1, 0.75), (1, 0.5, 1.0)))
        for kind, key, single in cases:
            for m0 in (0.0125, 0.00625) + ((0.003125,) if (kind, key) == ("-+", (1, 0.25)) else ()):
                turning_line("(long) %s, u_c(%.2f) = %+d" % (KIND[kind], key[1], key[0]), kind, found[key], single, m0, 24, 32)
        print("(long) the two places without a turn, curves of constant m+, 24 points, 32 intervals:")
        for kind, key, single in (("-+", (1, 0.75), (1, 0.5, 1.0)), ("+-", (1, 0.25), (1, 0.0, 0.5))):
            for m0 in (0.05, 0.025, 0.0125):
                flat_line("(long) %s, u_c(%.2f) = +1" % (KIND[kind], key[1]), kind, found[key], single, m0, 24, 32)
        print("(long) the junction: turns of the two hypercubes, 12 points, 16 intervals:")
        for name in ("y = 0.45", "y = 0.55", "ray"):
            v, tangent, link = jn[name]
            for radius in (0.02, 0.01):
                for kind in ("-+", "++"):
                    got = circle_turns(kind, v, tangent, link, radius)
                    print("   (long) %s, around %s, radius %.2f: %+.2f, %+.2f" % (KIND[kind], "the ray" if name == "ray" else "the curve at " + name, radius, got[0], got[1]))
        print("(long) the junction: the product, 24 points, 32 intervals:")
        for m0 in (0.0125, 0.00625, 0.003125):
            turning_line("(long) (-, +), the curve at y = 0.45", "-+", jn["y = 0.45"], (1, 0.0, 0.5), m0, 24, 32)
        for m0 in (0.02, 0.01, 0.005):
            ray_line("(long) (-, +), the ray", jn["ray"][0], jn["ray"][1], jn["link"], m0, 24, 32)
        for m0 in (0.02, 0.01, 0.005):
            flat_line("(long) (-, +), the curve at y = 0.55", "-+", jn["y = 0.55"], (1, 0.5, 1.0), m0, 24, 32)
        link = sg.HIGH
        w55 = follow(0.75, 0.55, -1, found[(-1, 0.75)][0], link, 8)
        tangent = tangent_of(0.55, -1, w55, link)
        print("(long) u_c(0.55) = -1 with the top link, at v = (%.5f, %.5f, %.5f): turns of the two hypercubes:" % w55)
        for radius in (0.01, 0.004, 0.0015):
            for kind in ("++", "-+", "+-"):
                got = circle_turns(kind, w55, tangent, link, radius)
                print("   (long) %s, radius %.4f: %+.2f, %+.2f" % (KIND[kind], radius, got[0], got[1]))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
