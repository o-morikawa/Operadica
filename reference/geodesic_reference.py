#!/usr/bin/env python3
"""Operadica reference: what the links of a bundle of projectors on the sphere compute, and when
the triangulation is fine enough.

The bundles and the links are those of tangent_reference.py (Shiozaki and Chen,
arXiv:2412.18796, Sec. II A and Eq. (4)): frames of the image of a projector at the vertices
and the overlaps of the frames, normalized to O(r).  Theta of a triangle is the angle of the
rotation w01 w12 w02^-1.

Predictions, written before the computation:

1. Two points at the angle t.
   a. tangent bundle: for t < pi / 2 the link is the parallel transport of the sphere along
      the short arc of the great circle, written in the two frames.  For t > pi / 2 it is the
      transport times the reflection of the direction of the arc.
   b. spin-1/2 states: for t < pi the link is the parallel transport of the Berry connection
      along the arc (the phase of the overlap of the states).
   In both cases the link is the product of the links of the pieces when the arc is cut into
   pieces (for the tangent bundle: if t < pi / 2).
2. A triangle with the solid angle A (0 < A < 2 pi, computed from the three vectors alone).
   a. tangent bundle, all three edges with t < pi / 2: Theta = A.
   b. spin-1/2 states: Theta = A / 2, for every triangle.
3. The boundary of the convex hull of points on the sphere (a triangulated sphere), with the
   origin inside (the central projection has the degree 1) or outside (degree 0).
   a. s of the tangent bundle is c + (a coboundary), where c is 1 on the edges with
      t > pi / 2.  So s is closed if and only if every triangle has an even number of them.
   b. tangent bundle without such edges: the sum of eps F / 2 pi is +-2 times the degree, the
      sum of z is 0, and with the origin inside the sum of Theta is 4 pi.
   c. spin-1/2 states, for every hull: the Chern number from U(1) links is +-degree, the sum
      of z is the degree mod 2, and with the origin inside the sum of Theta is 2 pi.
4. Counting (not predicted, only that the first fraction grows with the number of points):
   for random points, how often there is no edge with t > pi / 2, how often s is not closed,
   and what the sum of eps F / 2 pi is when s is closed with such edges.
5. The numbers of the tests in Tests/NonAbelian.wlt.

The matrices are floating point.  Only the standard library is used.
"""

import itertools
import math
import random

import band_reference as bd
import surface_reference as sf
import tangent_reference as tg

PI = math.pi


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def rotation_to(p, q):
    """the rotation about p x q that takes p to q"""
    a = tg.unit(cross(p, q))
    c, s = dot(p, q), math.sqrt(sum(t * t for t in cross(p, q)))
    k = [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]]
    return [[c * (i == j) + s * k[i][j] + (1 - c) * a[i] * a[j] for j in range(3)] for i in range(3)]


def solid_angle(p, q, r):
    """the solid angle of the triangle of great circle arcs, in [0, 2 pi)"""
    return 2 * math.atan2(abs(dot(p, cross(q, r))), 1 + dot(p, q) + dot(q, r) + dot(r, p))


def point_on_arc(p, q, x):
    t = math.acos(max(-1.0, min(1.0, dot(p, q))))
    return tuple((math.sin((1 - x) * t) * a + math.sin(x * t) * b) / math.sin(t) for a, b in zip(p, q))


def random_point(rng):
    while True:
        v = tuple(rng.gauss(0, 1) for _ in range(3))
        if dot(v, v) > 1e-6:
            return tg.unit(v)


def frames_at(points, projector, n, rng):
    table = {v: [[rng.uniform(-1, 1) for _ in range(2)] for _ in range(n)] for v in range(len(points))}
    return tg.frames_of([projector(p) for p in points], 2, lambda v: table[v])[0]


def link(f1, f2):
    return bd.polar(bd.mm(bd.tr(f1), f2))[0]


def det2(w):
    return w[0][0] * w[1][1] - w[0][1] * w[1][0]


def far(a, b):
    return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def angle(links, t):
    """the angle of the rotation w01 w12 w02^-1 (its determinant has to be 1)"""
    h = bd.mm(bd.mm(links[(t[0], t[1])], links[(t[1], t[2])]), bd.tr(links[(t[0], t[2])]))
    assert abs(det2(h) - 1) < 1e-9
    return math.atan2(abs(h[1][0] - h[0][1]) / 2, (h[0][0] + h[1][1]) / 2)


def hull(points):
    """the triangles of the boundary of the convex hull, and whether the origin is inside"""
    faces, inside = [], True
    for i, j, k in itertools.combinations(range(len(points)), 3):
        n = cross(tuple(b - a for a, b in zip(points[i], points[j])), tuple(b - a for a, b in zip(points[i], points[k])))
        d = dot(n, points[i])
        sides = [dot(n, points[m]) - d for m in range(len(points)) if m not in (i, j, k)]
        if all(t < -1e-12 for t in sides) or all(t > 1e-12 for t in sides):
            faces.append((i, j, k))
            if (-d) * sides[0] <= 0:
                inside = False
    return faces, inside


def study(points, tris, inside, rng, record):
    """the checks of 3. for one hull; returns a label for the counting"""
    edges = sf.edges_of(tris)
    eps = sf.orientation(tris)
    assert sf.closed_surface(tris) and eps is not None and len(points) - len(edges) + len(tris) == 2
    degree = 1 if inside else 0
    areas = [solid_angle(points[t[0]], points[t[1]], points[t[2]]) for t in tris]
    if inside:
        assert abs(sum(areas) - 4 * PI) < 1e-9

    # spin-1/2 states
    frames = frames_at(points, tg.spin_projector, 4, rng)
    links = {e: link(frames[e[0]], frames[e[1]]) for e in edges}
    s, z, zsum, margin = sf.flux_sum(tris, links)
    assert sf.exact_q(tris, s)
    record["spin"] = max(record["spin"], max(abs(2 * angle(links, t) - a) for t, a in zip(tris, areas)))
    chern = tg.chern_number(tris, points, eps)
    turned, n, f = tg.oriented_field(tris, links, s)
    euler = sum(eps[t] * f[k] for k, t in enumerate(tris)) / (2 * PI)
    assert abs(abs(chern) - degree) < 1e-9 and abs(abs(euler) - degree) < 1e-9 and zsum == degree
    if inside:
        assert abs(sum(angle(links, t) for t in tris) - 2 * PI) < 1e-9

    # tangent bundle
    cosines = {e: dot(points[e[0]], points[e[1]]) for e in edges}
    if min(abs(t) for t in cosines.values()) < 1e-3:
        return "skipped"
    c = {e: 1 if cosines[e] < 0 else 0 for e in edges}
    frames = frames_at(points, tg.plane_projector, 3, rng)
    links = {e: link(frames[e[0]], frames[e[1]]) for e in edges}
    s = {e: 0 if det2(w) > 0 else 1 for e, w in links.items()}
    assert sf.exact_q(tris, sf.add(s, c))
    odd = [t for t in tris if (c[(t[0], t[1])] + c[(t[1], t[2])] + c[(t[0], t[2])]) % 2]
    assert sf.closed_q(tris, s) == (not odd)
    if odd:
        return "not closed"
    assert sf.exact_q(tris, s)
    turned, n, f = tg.oriented_field(tris, links, s)
    euler = sum(eps[t] * f[k] for k, t in enumerate(tris)) / (2 * PI)
    assert abs(euler - round(euler)) < 1e-9
    if any(c.values()):
        record["closed with such edges"].append(round(euler))
        return "closed with such edges"
    record["tangent"] = max(record["tangent"], max(abs(angle(links, t) - a) for t, a in zip(tris, areas)))
    record["area"] = max(record["area"], max(areas))
    s2, z, zsum, margin = sf.flux_sum(tris, links)
    assert abs(round(euler)) == 2 * degree and zsum == 0
    if inside:
        assert abs(sum(angle(links, t) for t in tris) - 4 * PI) < 1e-9
    return "no such edge"


def fixed_frames(points, projector, n):
    """frames fixed by the trial vectors of the tests, and the smallest singular value met"""
    return tg.frames_of([projector(p) for p in points], 2, lambda v: tg.test_trial(n, 2))


def round_safely(x):
    assert abs(x - round(x)) < 0.4
    return round(x)


def main():
    rng = random.Random(65)

    # 1. two points
    worst = {"tangent": 0.0, "tangent, reflected": 0.0, "spin": 0.0, "tangent, pieces": 0.0, "spin, pieces": 0.0}
    count = {"t < pi / 2": 0, "t > pi / 2": 0}
    for _ in range(300):
        p, q = random_point(rng), random_point(rng)
        if abs(dot(p, q)) < 0.02 or abs(dot(p, q)) > 0.999:
            continue
        r = rotation_to(p, q)
        assert max(abs(sum(r[i][j] * p[j] for j in range(3)) - q[i]) for i in range(3)) < 1e-12
        f = frames_at([p, q], tg.plane_projector, 3, rng)
        w = link(f[0], f[1])
        if dot(p, q) > 0:
            count["t < pi / 2"] += 1
            worst["tangent"] = max(worst["tangent"], far(w, bd.mm(bd.mm(bd.tr(f[0]), bd.tr(r)), f[1])))
        else:
            count["t > pi / 2"] += 1
            along = cross(tg.unit(cross(p, q)), q)
            mirror = [[(i == j) - 2 * along[i] * along[j] for j in range(3)] for i in range(3)]
            worst["tangent, reflected"] = max(worst["tangent, reflected"],
                                              far(w, bd.mm(bd.mm(bd.mm(bd.tr(f[0]), bd.tr(r)), mirror), f[1])))
        pieces = [point_on_arc(p, q, x / 7) for x in range(8)]
        if dot(p, q) > 0:
            g = frames_at(pieces, tg.plane_projector, 3, rng)
            g[0], g[7] = f[0], f[1]
            product = link(g[0], g[1])
            for x in range(1, 7):
                product = bd.mm(product, link(g[x], g[x + 1]))
            worst["tangent, pieces"] = max(worst["tangent, pieces"], far(w, product))
        f = frames_at([p, q], tg.spin_projector, 4, rng)
        g = frames_at(pieces, tg.spin_projector, 4, rng)
        g[0], g[7] = f[0], f[1]
        product = link(g[0], g[1])
        for x in range(1, 7):
            product = bd.mm(product, link(g[x], g[x + 1]))
        worst["spin, pieces"] = max(worst["spin, pieces"], far(link(f[0], f[1]), product))
    print("1. two points (%d with t < pi / 2, %d with t > pi / 2); the largest differences:" % (count["t < pi / 2"], count["t > pi / 2"]))
    for name in ("tangent", "tangent, reflected", "tangent, pieces", "spin, pieces"):
        print("   %-20s %.1e" % (name, worst[name]))
        assert worst[name] < 1e-9
    assert min(count.values()) > 50

    # 2. triangles
    worst_t, worst_s, largest, acute, total = 0.0, 0.0, 0.0, 0, 0
    for _ in range(400):
        pts = [random_point(rng) for _ in range(3)]
        cosines = [dot(pts[a], pts[b]) for a, b in ((0, 1), (1, 2), (0, 2))]
        if min(abs(t) for t in cosines) < 0.02 or abs(dot(pts[0], cross(pts[1], pts[2]))) < 0.02:
            continue
        total += 1
        area = solid_angle(*pts)
        f = frames_at(pts, tg.spin_projector, 4, rng)
        links = {(a, b): link(f[a], f[b]) for a, b in ((0, 1), (1, 2), (0, 2))}
        worst_s = max(worst_s, abs(2 * angle(links, (0, 1, 2)) - area))
        if min(cosines) > 0:
            acute += 1
            f = frames_at(pts, tg.plane_projector, 3, rng)
            links = {(a, b): link(f[a], f[b]) for a, b in ((0, 1), (1, 2), (0, 2))}
            worst_t = max(worst_t, abs(angle(links, (0, 1, 2)) - area))
            largest = max(largest, area)
    print("2. %d triangles, %d with three edges t < pi / 2: |Theta - A| <= %.1e (tangent), |2 Theta - A| <= %.1e (spin-1/2);"
          % (total, acute, worst_t, worst_s))
    print("   the largest A / pi of a triangle with three edges t < pi / 2: %.3f" % (largest / PI))
    assert worst_t < 1e-9 and worst_s < 1e-9 and acute > 20 and largest < PI

    # 3., 4. convex hulls
    print("3., 4. convex hulls of random points (hulls; origin inside; tangent bundle: no edge with t > pi / 2,")
    print("   s not closed, s closed with such edges and the sums of eps F / 2 pi found there, skipped):")
    record = {"spin": 0.0, "tangent": 0.0, "area": 0.0, "closed with such edges": []}
    fractions = []
    for size, samples in ((6, 120), (8, 120), (12, 80), (20, 40), (30, 20)):
        tally = {"no such edge": 0, "not closed": 0, "closed with such edges": 0, "skipped": 0}
        within, before = 0, len(record["closed with such edges"])
        for _ in range(samples):
            points = [random_point(rng) for _ in range(size)]
            tris, inside = hull(points)
            within += inside
            tally[study(points, tris, inside, rng, record)] += 1
        found = sorted(set(record["closed with such edges"][before:]))
        print("   %2d points: %3d; %3d; %3d, %3d, %3d %s, %d" % (size, samples, within, tally["no such edge"], tally["not closed"],
                                                           tally["closed with such edges"], found, tally["skipped"]))
        fractions.append(tally["no such edge"] / samples)
    assert fractions[-1] > fractions[0]
    tally = {"no such edge": 0, "not closed": 0, "closed with such edges": 0, "skipped": 0}
    for _ in range(30):
        center = random_point(rng)
        points = []
        while len(points) < 8:
            p = random_point(rng)
            if dot(p, center) > math.cos(0.6):
                points.append(p)
        tris, inside = hull(points)
        assert not inside
        tally[study(points, tris, inside, rng, record)] += 1
    print("   8 points in a cap of the radius 0.6 (origin outside): %d hulls, all without such edges: %s"
          % (30, tally["no such edge"] == 30))
    assert tally["no such edge"] == 30
    print("   the largest |2 Theta - A| (spin-1/2, all hulls) %.1e, |Theta - A| (tangent, no such edge) %.1e, A / pi %.3f"
          % (record["spin"], record["tangent"], record["area"] / PI))
    assert record["spin"] < 1e-9 and record["tangent"] < 1e-9

    # 5. the numbers of the tests
    print("5. the tests (trial vectors sin(0.4 + 0.4 i + 0.7 j + 1.7 i j)):")
    pts = [tg.unit(v) for v in ((1.0, 0.2, 0.1), (0.3, 1.0, -0.2), (0.1, 0.4, 1.0), (-1.0, 0.3, 0.2))]
    frames, fixing = fixed_frames(pts, tg.plane_projector, 3)
    pairs = ((0, 1), (1, 2), (0, 2), (0, 3))
    links = {e: link(frames[e[0]], frames[e[1]]) for e in pairs}
    moved = {e: bd.mm(bd.mm(bd.tr(frames[e[0]]), bd.tr(rotation_to(pts[e[0]], pts[e[1]]))), frames[e[1]]) for e in pairs}
    area = solid_angle(pts[0], pts[1], pts[2])
    spin_frames, spin_fixing = fixed_frames(pts, tg.spin_projector, 4)
    spin_links = {e: link(spin_frames[e[0]], spin_frames[e[1]]) for e in pairs}
    print("   four points: cosines %s; trial %.3f, %.3f" % ([round(dot(pts[a], pts[b]), 3) for a, b in pairs], fixing, spin_fixing))
    print("   link 12 - transport: %.1e; determinants of link times transport: %d (12), %d (14)"
          % (far(links[(0, 1)], moved[(0, 1)]), round(det2(links[(0, 1)]) * det2(moved[(0, 1)])),
             round(det2(links[(0, 3)]) * det2(moved[(0, 3)]))))
    print("   triangle 123: A = %.9f, 10^6 A rounded %d; |Theta - A| %.1e (tangent), |2 Theta - A| %.1e (spin-1/2)"
          % (area, round_safely(1e6 * area), abs(angle(links, (0, 1, 2)) - area), abs(2 * angle(spin_links, (0, 1, 2)) - area)))
    assert far(links[(0, 1)], moved[(0, 1)]) < 1e-10 and round(det2(links[(0, 3)]) * det2(moved[(0, 3)])) == -1
    assert abs(angle(links, (0, 1, 2)) - area) < 1e-10 and abs(2 * angle(spin_links, (0, 1, 2)) - area) < 1e-10
    assert round_safely(1e6 * area) == 856244

    golden = (1 + math.sqrt(5)) / 2
    raw = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            raw.append((0.0, s1, s2 * golden))
    for s1 in (1, -1):
        for s2 in (1, -1):
            raw.append((s1, s2 * golden, 0.0))
    for s1 in (1, -1):
        for s2 in (1, -1):
            raw.append((s2 * golden, 0.0, s1))
    pts = [tg.unit(tuple(x + 0.2 * math.sin(a * (v + 1) + b) for x, a, b in zip(raw[v], (1.3, 2.1, 0.7), (0.5, 1.1, 2.3))))
           for v in range(12)]
    tris = tg.icosahedron()[1]
    found, inside = hull(pts)
    assert found == tris and inside
    edges = sf.edges_of(tris)
    cosines = [dot(pts[a], pts[b]) for a, b in edges]
    areas = [solid_angle(pts[t[0]], pts[t[1]], pts[t[2]]) for t in tris]
    frames, fixing = fixed_frames(pts, tg.plane_projector, 3)
    links = {e: link(frames[e[0]], frames[e[1]]) for e in edges}
    spin_frames, spin_fixing = fixed_frames(pts, tg.spin_projector, 4)
    spin_links = {e: link(spin_frames[e[0]], spin_frames[e[1]]) for e in edges}
    thetas = [angle(links, t) for t in tris]
    spin_thetas = [angle(spin_links, t) for t in tris]
    print("   icosahedron moved by 0.2 sin(1.3 v + 0.5), 0.2 sin(2.1 v + 1.1), 0.2 sin(0.7 v + 2.3): the same triangles;")
    print("      cosines of the edges from %.3f to %.3f; trial %.3f, %.3f" % (min(cosines), max(cosines), fixing, spin_fixing))
    print("      A from %.6f to %.6f; 1000 A rounded: %d, %d" % (min(areas), max(areas), round_safely(1000 * min(areas)), round_safely(1000 * max(areas))))
    print("      max |Theta - A| %.1e, |sum of Theta - 4 pi| %.1e (tangent); max |2 Theta - A| %.1e, |sum of Theta - 2 pi| %.1e (spin-1/2)"
          % (max(abs(x - a) for x, a in zip(thetas, areas)), abs(sum(thetas) - 4 * PI),
             max(abs(2 * x - a) for x, a in zip(spin_thetas, areas)), abs(sum(spin_thetas) - 2 * PI)))
    assert min(cosines) > 0.1 and min(fixing, spin_fixing) > 0.02
    assert (round_safely(1000 * min(areas)), round_safely(1000 * max(areas))) == (473, 832)
    assert max(abs(x - a) for x, a in zip(thetas, areas)) < 1e-9 and abs(sum(thetas) - 4 * PI) < 1e-9
    assert max(abs(2 * x - a) for x, a in zip(spin_thetas, areas)) < 1e-9 and abs(sum(spin_thetas) - 2 * PI) < 1e-9

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
