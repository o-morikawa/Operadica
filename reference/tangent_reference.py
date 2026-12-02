#!/usr/bin/env python3
"""Operadica reference: w1 and w2 of bundles that are not sums of line bundles, on triangulated
spheres and projective planes.

The bundles are given by projectors at the vertices, as in Sec. II A and III of Shiozaki and
Chen (arXiv:2412.18796): frames of the image at the vertices, the overlaps of the frames on the
edges normalized to O(r) (Eq. (4)), and the cochains s and z on the simplices
(Eqs. (5), (13)-(15)).  The triangulations are the tetrahedron, the octahedron, the icosahedron
and its subdivisions for the sphere, and the quotients of the icosahedron and of its
subdivision by the antipodal map for the projective plane (6 and 21 vertices).  The sum of z
over the triangles mod 2 is the value of w2.

Predictions, written before the computation (for a fine enough triangulation; how fine is
measured):

1. The tangent bundle of the sphere: the planes orthogonal to the position vector, r = 2 in
   R^3.  w1 = 0, the sum of z is 0, and after orienting the frames the links are rotations
   with sum of eps F / 2 pi = +-2, the Euler number of the sphere; z = n mod 2 on every
   triangle of the oriented field.
2. The bundle of the spin-1/2 states: the image of (1 + p.sigma) / 2 in C^2 = R^4, r = 2.  The
   sum of z is 1 and the sum of eps F / 2 pi is +-1; the Chern number computed from U(1) links
   (complex numbers, no lift) is +-1 as well.  With a trivial line added (r = 3) the sum of z is
   again 1: the SO(3) bundle on the sphere that is not trivial.
3. The projective plane, with a line l_v through the origin of R^3 at every vertex.
   a. the tautological line bundle L (r = 1): the signs of the overlaps give a cocycle s that
      is not a coboundary (w1 = a, the nonzero class).
   b. E = the planes orthogonal to the lines (r = 2).  w(E) = 1 + a + a^2: s is in the class a
      and the sum of z is 1.  E is not a sum of line bundles (the total class does not factor).
   c. the tangent bundle is L (x) E: the links of E times the signs of L.  w1 = a and the sum
      of z is 1, the Euler number 1 of the projective plane mod 2.
   d. E + L is the trivial bundle R^3: with the lifts u(w_E) u(w_L) of the direct sum, the
      cochain is z_E + (s_L cup s_E) on every triangle (Eq. (23) with z_L = 0), and its sum is 0.
      With the frames of R^3 themselves the links are a pure gauge and the sum of z is 0.
4. The numbers of the tests in Tests/NonAbelian.wlt.

In 1-3 every case is computed with fixed and with random trial vectors (a gauge transformation):
the sums of z and the classes of s do not depend on them.

How fine: for two neighboring vertices at the angle t, the overlap of the tangent planes has
the singular values 1 and |cos t| and the determinant +-cos t, and the overlap of the spin-1/2
states is cos(t / 2).  For t > pi / 2 (the tetrahedron) the normalized link of the tangent
bundle reverses the outward orientation, and for t = pi / 2 (the octahedron) there is none.

The matrices are floating point; what is compared are integers.  Only the standard library is
used.
"""

import itertools
import math
import random

import band_reference as bd
import pinflux_reference as pin
import simplexflux_reference as sx
import surface_reference as sf
import whitney_reference as wh

PI = math.pi
GOLDEN = (1 + math.sqrt(5)) / 2


def unit(v):
    norm = math.sqrt(sum(t * t for t in v))
    return tuple(t / norm for t in v)


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def tetrahedron():
    verts = [unit(v) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    return verts, list(itertools.combinations(range(4), 3))


def octahedron():
    verts = [(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)]
    faces = [t for t in itertools.combinations(range(6), 3)
             if all(abs(distance(verts[i], verts[j]) - math.sqrt(2)) < 1e-9 for i, j in itertools.combinations(t, 2))]
    return verts, faces


def icosahedron():
    """the vertices (0, +-1, +-g), (+-1, +-g, 0), (+-g, 0, +-1) in this order (first sign outer), on the unit sphere"""
    verts = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            verts.append((0.0, s1, s2 * GOLDEN))
    for s1 in (1, -1):
        for s2 in (1, -1):
            verts.append((s1, s2 * GOLDEN, 0.0))
    for s1 in (1, -1):
        for s2 in (1, -1):
            verts.append((s2 * GOLDEN, 0.0, s1))
    faces = [t for t in itertools.combinations(range(12), 3)
             if all(abs(distance(verts[i], verts[j]) - 2) < 1e-9 for i, j in itertools.combinations(t, 2))]
    return [unit(v) for v in verts], faces


def subdivide(verts, faces):
    """every triangle cut into four, with the new vertices on the unit sphere"""
    verts = list(verts)
    middle = {}

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in middle:
            middle[key] = len(verts)
            verts.append(unit(tuple((a + b) / 2 for a, b in zip(verts[i], verts[j]))))
        return middle[key]

    out = []
    for a, b, c in faces:
        ab, bc, ac = mid(a, b), mid(b, c), mid(a, c)
        out += [(a, ab, ac), (b, ab, bc), (c, ac, bc), (ab, bc, ac)]
    return verts, sorted(tuple(sorted(t)) for t in out)


def projective(verts, faces):
    """the quotient by the antipodal map: the vertex with the smaller number of each pair, renumbered"""
    partner = {}
    for i, v in enumerate(verts):
        partner[i] = next(j for j, w in enumerate(verts) if distance(w, tuple(-t for t in v)) < 1e-9)
    kept = sorted(i for i in partner if i < partner[i])
    number = {}
    for k, i in enumerate(kept):
        number[i] = number[partner[i]] = k
    tris = sorted({tuple(sorted(number[i] for i in t)) for t in faces})
    assert all(len(set(t)) == 3 for t in tris)
    return [verts[i] for i in kept], tris


def test_trial(n, r):
    """the trial vectors of the tests"""
    return [[math.sin(0.4 + 0.4 * i + 0.7 * j + 1.7 * i * j) for j in range(1, r + 1)] for i in range(1, n + 1)]


def frames_of(projectors, r, trial):
    """frames of the images of the projectors (the r lowest eigenvectors of minus the projector), fixed by trial"""
    out, worst = {}, 1.0
    for v, p in enumerate(projectors):
        phi, gap = bd.eigenframe([[-t for t in row] for row in p], r)
        out[v], small = bd.fix_frame(phi, trial(v))
        assert out[v] is not None
        worst = min(worst, small)
    return out, worst


def links_of(frames, tris):
    """the links of the edges and the smallest singular value of an overlap; None when an overlap is singular"""
    links, worst = {}, 1.0
    for e in sf.edges_of(tris):
        links[e], small = bd.polar(bd.mm(bd.tr(frames[e[0]]), frames[e[1]]))
        if links[e] is None:
            return None, 0.0
        worst = min(worst, small)
    return links, worst


def line_projector(p):
    return [[p[i] * p[j] for j in range(3)] for i in range(3)]


def plane_projector(p):
    return [[(1.0 if i == j else 0.0) - p[i] * p[j] for j in range(3)] for i in range(3)]


def spin_projector(p):
    """(1 + p.sigma) / 2 on C^2 as a real 4 x 4 matrix ((Re, -Im), (Im, Re))"""
    re = [[(1 + p[2]) / 2, p[0] / 2], [p[0] / 2, (1 - p[2]) / 2]]
    im = [[0.0, -p[1] / 2], [p[1] / 2, 0.0]]
    return [[re[i][j] for j in range(2)] + [-im[i][j] for j in range(2)] for i in range(2)] + \
           [[im[i][j] for j in range(2)] + [re[i][j] for j in range(2)] for i in range(2)]


def signs_of(links):
    """s of links of rank 1"""
    return {e: 0 if w[0][0] > 0 else 1 for e, w in links.items()}


def oriented_field(tris, links, s):
    """for exact s: reflections at the vertices that make the determinants 1; the integers n and the angles F of
    the triangles, and z of the oriented links"""
    verts = sf.vertices_of(tris)
    eta = {verts[0]: 0}
    todo = [verts[0]]
    while todo:
        v = todo.pop()
        for e in links:
            if v in e:
                other = e[0] if e[1] == v else e[1]
                if other not in eta:
                    eta[other] = (eta[v] + s[e]) % 2
                    todo.append(other)
    turned, angles = {}, {}
    for e, w in links.items():
        assert (eta[e[0]] + eta[e[1]] + s[e]) % 2 == 0
        q = [row[:] for row in w]
        if eta[e[0]]:
            q = [[-t for t in q[0]], q[1]]
        if eta[e[1]]:
            q = [[-row[0], row[1]] for row in q]
        turned[e] = q
        angles[e] = math.atan2(q[1][0], q[0][0])
    n, f = [], []
    for t in tris:
        raw = angles[(t[0], t[1])] + angles[(t[1], t[2])] - angles[(t[0], t[2])]
        f.append(sf.principal(raw))
        n.append(round((raw - f[-1]) / (2 * PI)))
    return turned, n, f


def chern_number(tris, vectors, eps):
    """the Chern number of the image of (1 + p.sigma) / 2 from U(1) links on the triangles"""
    states = {}
    for v, p in enumerate(vectors):
        first = (complex((1 + p[2]) / 2), complex(p[0], p[1]) / 2)
        second = (complex(p[0], -p[1]) / 2, complex((1 - p[2]) / 2))
        best = max((first, second), key=lambda u: abs(u[0]) ** 2 + abs(u[1]) ** 2)
        norm = math.sqrt(abs(best[0]) ** 2 + abs(best[1]) ** 2)
        states[v] = (best[0] / norm, best[1] / norm)

    def link(i, j):
        o = states[i][0].conjugate() * states[j][0] + states[i][1].conjugate() * states[j][1]
        return o / abs(o)

    total = 0.0
    for t in tris:
        loop = link(t[0], t[1]) * link(t[1], t[2]) * link(t[0], t[2]).conjugate()
        total += eps[t] * math.atan2(loop.imag, loop.real)
    return total / (2 * PI)


def largest_angle(tris, links):
    return max(sx.theta_tri(links, t) for t in tris) / PI


def report(tris, links):
    s, z, zsum, margin = sf.flux_sum(tris, links)
    return s, z, zsum, margin, wh.block_margin(links), largest_angle(tris, links)


def main():
    rng = random.Random(64)

    spheres = [("tetrahedron", tetrahedron()), ("octahedron", octahedron()), ("icosahedron", icosahedron())]
    spheres.append(("icosahedron, subdivided", subdivide(*icosahedron())))
    planes = [("icosahedron / antipodes", projective(*icosahedron())),
              ("subdivided icosahedron / antipodes", projective(*subdivide(*icosahedron())))]
    print("the triangulations (vertices, edges, triangles; Euler number; can be oriented):")
    for name, (verts, tris) in spheres + planes:
        euler = len(verts) - len(sf.edges_of(tris)) + len(tris)
        able = sf.orientation(tris) is not None
        print("   %-36s %3d, %3d, %3d; %d; %s" % (name, len(verts), len(sf.edges_of(tris)), len(tris), euler, able))
        assert sf.closed_surface(tris)
        assert (euler, able) == ((2, True) if (name, (verts, tris)) in spheres else (1, False))

    def random_trial(n, r):
        table = {}

        def trial(v):
            if v not in table:
                table[v] = [[rng.uniform(-1, 1) for _ in range(r)] for _ in range(n)]
            return table[v]
        return trial

    # 1. the tangent bundle of the sphere
    print("1. the tangent bundle of the sphere (sum of z; sum of eps F / 2 pi after orienting; triangles with z = n mod 2;")
    print("   smallest |tr| / dim on the triangles; largest Theta / pi; smallest singular value of an overlap):")
    for name, (verts, tris) in spheres:
        eps = sf.orientation(tris)
        for label, trial in (("fixed trial vectors", lambda v: test_trial(3, 2)), ("random trial vectors", random_trial(3, 2))):
            frames, fixing = frames_of([plane_projector(p) for p in verts], 2, trial)
            links, overlap = links_of(frames, tris)
            cosines = {e: sum(x * y for x, y in zip(verts[e[0]], verts[e[1]])) for e in sf.edges_of(tris)}
            for e, c in cosines.items():
                o = bd.mm(bd.tr(frames[e[0]]), frames[e[1]])
                assert abs(abs(o[0][0] * o[1][1] - o[0][1] * o[1][0]) - abs(c)) < 1e-9
            if links is None:
                print("   %-24s %-21s no links: the planes at two neighboring vertices are orthogonal in one direction" % (name, label))
                assert name == "octahedron" and min(abs(c) for c in cosines.values()) < 1e-12
                continue
            assert abs(overlap - min(abs(c) for c in cosines.values())) < 1e-9
            s = sx.block(links)[0]
            if not sf.closed_q(tris, s):
                print("   %-24s %-21s s is not closed: the holonomy of a triangle has the determinant -1 (overlaps %.3f)"
                      % (name, label, overlap))
                assert name == "tetrahedron" and max(cosines.values()) < 0
                assert all((s[(t[0], t[1])] + s[(t[1], t[2])] + s[(t[0], t[2])]) % 2 == 1 for t in tris)
                continue
            assert min(cosines.values()) > 0
            s, z, zsum, margin, lifts, angle = report(tris, links)
            assert sf.exact_q(tris, s)
            turned, n, f = oriented_field(tris, links, s)
            euler = sum(eps[t] * f[k] for k, t in enumerate(tris)) / (2 * PI)
            z2 = sf.flux_sum(tris, turned)[1]
            same = sum(1 for k in range(len(tris)) if z2[k] == n[k] % 2)
            print("   %-24s %-21s %d; %+.6f; %d / %d; %.3f; %.3f; %.3f" % (name, label, zsum, euler, same, len(tris), margin, angle, overlap))
            assert same == len(tris) and abs(euler - round(euler)) < 1e-9 and zsum == round(euler) % 2
            assert zsum == 0 and abs(round(euler)) == 2

    # 2. the bundle of the spin-1/2 states
    print("2. the image of (1 + p.sigma) / 2 in R^4, r = 2 (sum of z; sum of eps F / 2 pi; Chern number from U(1) links;")
    print("   with a trivial line added, r = 3: sum of z; smallest |tr| / dim; largest Theta / pi; overlaps):")
    for name, (verts, tris) in spheres:
        eps = sf.orientation(tris)
        for label, trial in (("fixed trial vectors", lambda v: test_trial(4, 2)), ("random trial vectors", random_trial(4, 2))):
            frames, fixing = frames_of([spin_projector(p) for p in verts], 2, trial)
            links, overlap = links_of(frames, tris)
            halves = [math.sqrt((1 + sum(x * y for x, y in zip(verts[e[0]], verts[e[1]]))) / 2) for e in sf.edges_of(tris)]
            assert abs(overlap - min(halves)) < 1e-9
            chern = chern_number(tris, verts, eps)
            if links is None or not sf.closed_q(tris, sx.block(links)[0]):
                print("   %-24s %-21s no links, or s is not closed; Chern number from U(1) links %+.6f" % (name, label, chern))
                continue
            s, z, zsum, margin, lifts, angle = report(tris, links)
            assert sf.exact_q(tris, s)
            turned, n, f = oriented_field(tris, links, s)
            euler = sum(eps[t] * f[k] for k, t in enumerate(tris)) / (2 * PI)
            gauge = {v: bd.real(pin.random_orthogonal(rng, 3)) for v in sf.vertices_of(tris)}
            wide = {}
            for e, w in links.items():
                block = [[w[0][0], w[0][1], 0.0], [w[1][0], w[1][1], 0.0], [0.0, 0.0, 1.0]]
                wide[e] = bd.mm(bd.mm(gauge[e[0]], block), bd.tr(gauge[e[1]]))
            zsum3 = sf.flux_sum(tris, wide)[2]
            print("   %-24s %-21s %d; %+.6f; %+.6f; %d; %.3f; %.3f; %.3f"
                  % (name, label, zsum, euler, chern, zsum3, margin, angle, overlap))
            assert abs(euler - round(euler)) < 1e-9 and abs(chern - round(chern)) < 1e-9
            assert zsum == round(euler) % 2 and zsum3 == zsum
            assert zsum == 1 and abs(round(euler)) == 1 and round(chern) == 1

    # 3. the projective plane
    print("3. the projective plane:")
    for name, (lines, tris) in planes:
        for label, trial1, trial2 in (("fixed trial vectors", lambda v: test_trial(3, 1), lambda v: test_trial(3, 2)),
                                      ("random trial vectors", random_trial(3, 1), random_trial(3, 2))):
            line_frames, _ = frames_of([line_projector(p) for p in lines], 1, trial1)
            line_links, _ = links_of(line_frames, tris)
            s_line = signs_of(line_links)
            # H^1 with Z_2 coefficients has one nonzero class a: a closed cochain that is not a coboundary is in it
            assert sf.closed_q(tris, s_line) and not sf.exact_q(tris, s_line)
            a = s_line
            assert sf.cup_sum(tris, a, a) == 1
            frames, fixing = frames_of([plane_projector(p) for p in lines], 2, trial2)
            links, overlap = links_of(frames, tris)
            s, z, zsum, margin, lifts, angle = report(tris, links)
            assert sf.closed_q(tris, s) and sf.exact_q(tris, sf.add(s, a))
            tangent = {e: [[(-1) ** s_line[e] * t for t in row] for row in w] for e, w in links.items()}
            s_t, z_t, zsum_t, margin_t, lifts_t, angle_t = report(tris, tangent)
            assert s_t == s
            sums = {e: wh.sum_lift(links[e], line_links[e]) for e in links}
            total = [sx.tri_flux(sums, t)[0] for t in tris]
            formula = [(z[k] + s_line[(t[0], t[1])] * s[(t[1], t[2])]) % 2 for k, t in enumerate(tris)]
            assert total == formula
            whole = {v: [frames[v][i] + line_frames[v][i] for i in range(3)] for v in frames}
            pure = {e: bd.mm(bd.tr(whole[e[0]]), whole[e[1]]) for e in links}
            s_p, z_p, zsum_p, margin_p, lifts_p, angle_p = report(tris, pure)
            assert sf.exact_q(tris, s_p)
            print("   %s, %s:" % (name, label))
            print("      L: s is closed, not a coboundary, in the class a; <a cup a> = 1")
            print("      E (planes orthogonal to the lines): s in the class a; sum of z %d; |tr| / dim %.3f, Theta / pi %.3f,"
                  % (zsum, margin, angle))
            print("         overlaps %.3f, lifts %.3f" % (overlap, lifts))
            print("      L (x) E (tangent bundle): sum of z %d; |tr| / dim %.3f, Theta / pi %.3f, lifts %.3f"
                  % (zsum_t, margin_t, angle_t, lifts_t))
            print("      E + L with the lifts of the direct sum: z_E + (s_L cup s_E) on every triangle; sum %d" % (sum(total) % 2))
            print("      the frames of R^3: s is a coboundary; sum of z %d; |tr| / dim %.3f" % (zsum_p, margin_p))
            assert sum(total) % 2 == 0 and zsum_p == 0
            if "subdivided" in name:
                assert zsum == 1 and zsum_t == 1

    # 4. the numbers of the tests
    print("4. the tests (fixed trial vectors sin(0.4 + 0.4 i + 0.7 j + 1.7 i j)):")
    verts, tris = icosahedron()
    print("   icosahedron: %d triangles, %d edges; vertices numbered from 1 in the tests" % (len(tris), len(sf.edges_of(tris))))
    frames, fixing = frames_of([plane_projector(p) for p in verts], 2, lambda v: test_trial(3, 2))
    links, overlap = links_of(frames, tris)
    s, z, zsum, margin, lifts, angle = report(tris, links)
    print("   tangent bundle: z %s, sum %d; margins: trial %.3f, overlaps %.3f, lifts %.3f, triangles %.3f"
          % (z, zsum, fixing, overlap, lifts, margin))
    assert zsum == 0 and z == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0]
    assert min(fixing, overlap, lifts, margin) > 0.05
    frames, fixing = frames_of([spin_projector(p) for p in verts], 2, lambda v: test_trial(4, 2))
    links, overlap = links_of(frames, tris)
    s, z, zsum, margin, lifts, angle = report(tris, links)
    print("   spin-1/2 bundle: z %s, sum %d; margins: trial %.3f, overlaps %.3f, lifts %.3f, triangles %.3f"
          % (z, zsum, fixing, overlap, lifts, margin))
    assert zsum == 1 and z == [0] * 17 + [1, 0, 0]
    assert min(fixing, overlap, lifts, margin) > 0.05
    gauge = {v: sf.o3(0.7 + 0.8 * (v + 1), (1.0, 0.4 * (v + 1) + 1.0, (v + 1) - 1.2), False) for v in range(12)}
    wide = {}
    for e, w in links.items():
        block = [[w[0][0], w[0][1], 0.0], [w[1][0], w[1][1], 0.0], [0.0, 0.0, 1.0]]
        wide[e] = bd.mm(bd.mm(bd.real(gauge[e[0]]), block), bd.tr(bd.real(gauge[e[1]])))
    s3, z3, zsum3, margin3, lifts3, angle3 = report(tris, wide)
    print("   with a trivial line and the rotations by 0.7 + 0.8 v about (1, 0.4 v + 1, v - 1.2) at the vertices v = 1, ..., 12:")
    print("      sum of z %d; margins: lifts %.3f, triangles %.3f" % (zsum3, lifts3, margin3))
    assert zsum3 == 1 and min(lifts3, margin3) > 0.05

    lines, tris = projective(*icosahedron())
    print("   projective plane: the lines through", [tuple(round(t * math.sqrt(1 + GOLDEN ** 2), 6) for t in p) for p in lines])
    print("      (times 1 / sqrt(1 + g^2)); triangles", tris)
    loop = next(t for t in itertools.combinations(range(6), 3) if t not in tris)
    print("      a loop that is not a triangle:", loop)
    line_frames, fix1 = frames_of([line_projector(p) for p in lines], 1, lambda v: test_trial(3, 1))
    line_links, _ = links_of(line_frames, tris)
    s_line = signs_of(line_links)
    on_loop = lambda c: sum(c[e] for e in itertools.combinations(loop, 2)) % 2
    print("      L: s on the edges %s; on the loop %d; trial %.3f" % ([s_line[e] for e in sf.edges_of(tris)], on_loop(s_line), fix1))
    frames, fixing = frames_of([plane_projector(p) for p in lines], 2, lambda v: test_trial(3, 2))
    links, overlap = links_of(frames, tris)
    s, z, zsum, margin, lifts, angle = report(tris, links)
    print("      E: z %s, sum %d, s on the loop %d; margins: trial %.3f, overlaps %.3f, lifts %.3f, triangles %.3f"
          % (z, zsum, on_loop(s), fixing, overlap, lifts, margin))
    tangent = {e: [[(-1) ** s_line[e] * t for t in row] for row in w] for e, w in links.items()}
    s_t, z_t, zsum_t, margin_t, lifts_t, angle_t = report(tris, tangent)
    print("      L (x) E: z %s, sum %d; margins: lifts %.3f, triangles %.3f" % (z_t, zsum_t, lifts_t, margin_t))
    sums = {e: wh.sum_lift(links[e], line_links[e]) for e in links}
    total = [sx.tri_flux(sums, t)[0] for t in tris]
    cup = [s_line[(t[0], t[1])] * s[(t[1], t[2])] for t in tris]
    print("      E + L: z~ %s, s_L cup s_E %s, sum of z~ %d; smallest |tr| / dim %.3f"
          % (total, cup, sum(total) % 2, min(sx.tri_flux(sums, t)[1] for t in tris)))
    assert total == [(x + y) % 2 for x, y in zip(z, cup)]
    assert z == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0] and cup == z and total == [0] * 10
    assert tris == [(0, 1, 4), (0, 1, 5), (0, 2, 3), (0, 2, 4), (0, 3, 5), (1, 2, 3), (1, 2, 5), (1, 3, 4), (2, 4, 5), (3, 4, 5)]
    assert loop == (0, 1, 2) and len(sf.edges_of(tris)) == 15
    assert min(fix1, fixing, overlap, lifts, margin, lifts_t, margin_t) > 0.05
    whole = {v: [frames[v][i] + line_frames[v][i] for i in range(3)] for v in frames}
    pure = {e: bd.mm(bd.tr(whole[e[0]]), whole[e[1]]) for e in links}
    s_p, z_p, zsum_p, margin_p, lifts_p, angle_p = report(tris, pure)
    print("      the frames of R^3: sum of z %d; margins: lifts %.3f, triangles %.3f" % (zsum_p, lifts_p, margin_p))
    assert (zsum, zsum_t, sum(total) % 2, zsum_p, on_loop(s_line), on_loop(s)) == (1, 1, 0, 0, 1, 1)
    assert min(lifts_p, margin_p) > 0.05

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
