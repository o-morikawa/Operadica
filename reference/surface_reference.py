#!/usr/bin/env python3
"""Operadica reference: the Stiefel-Whitney cochains on triangulated closed surfaces.

Shiozaki and Chen (arXiv:2412.18796, Sec. II B-II D): for an O(r) lattice gauge field on a
triangulation with ordered vertices, the cochains s (Eq. (5)) and z (Eqs. (13)-(15)) are cocycles
whose classes are w1 and w2 of the bundle, when the holonomies are close to 1.  Here this is
checked on closed surfaces, with bundles whose w2 is known from the topology: the sum of z over
all the triangles, mod 2, is the value of w2 on the surface.  (On a surface every 2-cochain is
closed, and its class with Z_2 coefficients is this sum.)

The surfaces, with ordered vertices:

  S^2    the boundary of the tetrahedron       4 vertices,  6 edges,  4 triangles
  RP^2   the triangulation with 6 vertices     6 vertices, 15 edges, 10 triangles
  T^2    the triangulation with 7 vertices     7 vertices, 21 edges, 14 triangles

Predictions, written before the computation:

1. They are closed surfaces (every edge is in two triangles, the link of every vertex is one
   cycle) with the Euler numbers 2, 1, 0.  S^2 and T^2 can be oriented and RP^2 cannot.  The
   dimensions of H^1 with Z_2 coefficients are 0, 1, 2.
2. The cup product (x cup y)(012) = x(01) y(12), summed over all the triangles mod 2, depends
   only on the classes of the cocycles x and y.  On RP^2 it is 1 for the nonzero class a with
   itself.  On T^2, for a basis a, b: 0 on (a, a) and (b, b), and 1 on (a, b) and (b, a).
   For a cocycle x with the values 0 and 1 taken as integers, the coboundary divided by 2 is
   x cup x on every triangle (the Bockstein of x, mod 2, is the square of x); on RP^2 its class
   is not zero.
3. Sums of real line bundles: for cocycles s_1, ..., s_r, the edge variables
   g_i diag((-1)^s_1, ..., (-1)^s_r) g_j^T with generic g_i in O(r).  All the holonomies are 1.
   The cochain s of Eq. (5) is closed and differs from s_1 + ... + s_r by a coboundary, z is
   defined on every triangle, and the sum of z over the triangles is
       sum over k < l of <s_k cup s_l>   mod 2
   (the Whitney sum formula, w2 = sum_{k<l} x_k x_l).  With L the nontrivial line bundle on RP^2:
       L + 1: w1 = a, w2 = 0;   L + L: w1 = 0, w2 = 1;   3L: w1 = a, w2 = 1;   4L: w1 = 0, w2 = 0,
   and on T^2: La + Lb: w2 = 1;  La + La: w2 = 0.  The bundle L + L on RP^2 can be oriented but is
   not trivial.  On a torus x cup x = 0 for every class, so that such an example does not exist on
   the periodic cubic lattice.
4. The sum does not change under a gauge transformation, or when the vertices are renamed (with
   the transpose on the edges whose order is reversed).
5. It does not change when the edge variables are deformed, as long as no holonomy of a triangle
   gets an eigenvalue -1 on the way (the trace of the lifted loop is then 0).
6. SO(2): for the rotations by the angles t_ij in (-pi, pi), with t_01 + t_12 - t_02 = F + 2 pi n
   and F in (-pi, pi), z = n mod 2 on every triangle.  On an oriented surface, with the signs
   eps = +1 or -1 of the triangles, c = sum eps F / 2 pi = - sum eps n is an integer (the first
   Chern number of the lattice field), and the sum of z is c mod 2 (w2 = c1 mod 2).  On RP^2 both
   values of the sum occur.  On the boundary of the tetrahedron the sum of z is the coboundary
   of z on the tetrahedron: the Z_2 monopole is the parity of the U(1) monopole.
7. The numbers of the tests in Tests/NonAbelian.wlt.

The matrices are floating point; what is compared are integers mod 2.  Only the standard library
is used.  The run takes a few seconds.
"""

import itertools
import math
import random

import so3flux_reference as so3
import pinflux_reference as pin
import swmonopole_reference as sw
import whitney_reference as wh
import simplexflux_reference as sx
from sunflux_reference import matmul

PI = math.pi

SURFACES = {
    "S^2": [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)],
    "RP^2": [(0, 1, 3), (0, 1, 5), (0, 2, 3), (0, 2, 4), (0, 4, 5),
             (1, 2, 4), (1, 2, 5), (1, 3, 4), (2, 3, 5), (3, 4, 5)],
    "T^2": sorted(tuple(sorted(((i + a) % 7, (i + b) % 7, (i + c) % 7)))
                  for i in range(7) for a, b, c in ((0, 1, 3), (0, 2, 3))),
}


def edges_of(tris):
    return sorted({e for t in tris for e in itertools.combinations(t, 2)})


def vertices_of(tris):
    return sorted({v for t in tris for v in t})


def closed_surface(tris):
    """every edge in two triangles, and the link of every vertex one cycle"""
    edges = edges_of(tris)
    if any(sum(1 for t in tris if set(e) <= set(t)) != 2 for e in edges):
        return False
    for v in vertices_of(tris):
        link = [tuple(u for u in t if u != v) for t in tris if v in t]
        start = link[0][0]
        seen, here, used = [start], start, set()
        while True:
            step = [k for k, e in enumerate(link) if here in e and k not in used]
            if not step:
                break
            used.add(step[0])
            here = link[step[0]][0] if link[step[0]][1] == here else link[step[0]][1]
            if here == start:
                break
            seen.append(here)
        if len(used) != len(link) or here != start:
            return False
    return True


def orientation(tris):
    """signs of the triangles with which every edge appears twice with opposite signs in the boundary; None if there are none"""
    def sign_in(e, t):
        return -1 if e == (t[0], t[2]) else 1

    eps = {tris[0]: 1}
    todo = [tris[0]]
    while todo:
        t = todo.pop()
        for e in itertools.combinations(t, 2):
            for other in tris:
                if other != t and set(e) <= set(other):
                    want = -eps[t] * sign_in(e, t) * sign_in(e, other)
                    if other not in eps:
                        eps[other] = want
                        todo.append(other)
                    elif eps[other] != want:
                        return None
    return eps


def reduce_gf2(rows, n):
    """row reduction over Z_2: (reduced rows, pivot columns)"""
    rows = [r[:] for r in rows]
    pivots = []
    for col in range(n):
        k = next((k for k in range(len(pivots), len(rows)) if rows[k][col]), None)
        if k is None:
            continue
        rows[len(pivots)], rows[k] = rows[k], rows[len(pivots)]
        for j in range(len(rows)):
            if j != len(pivots) and rows[j][col]:
                rows[j] = [(a + b) % 2 for a, b in zip(rows[j], rows[len(pivots)])]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def rank_gf2(rows, n):
    return len(reduce_gf2(rows, n)[1]) if rows else 0


def cocycles_and_coboundaries(tris):
    """bases of the closed 1-cochains and of the coboundaries, as lists of 0 and 1 on the edges"""
    edges, verts = edges_of(tris), vertices_of(tris)
    delta1 = [[1 if set(e) <= set(t) else 0 for e in edges] for t in tris]
    reduced, pivots = reduce_gf2(delta1, len(edges))
    closed = []
    for free in (c for c in range(len(edges)) if c not in pivots):
        v = [0] * len(edges)
        v[free] = 1
        for k, pc in enumerate(pivots):
            if reduced[k][free]:
                v[pc] = 1
        closed.append(v)
    exact = [[1 if v in e else 0 for e in edges] for v in verts]
    return closed, exact


def span(basis, n):
    out = []
    for coeffs in itertools.product((0, 1), repeat=len(basis)):
        v = [0] * n
        for c, b in zip(coeffs, basis):
            if c:
                v = [(x + y) % 2 for x, y in zip(v, b)]
        out.append(tuple(v))
    return sorted(set(out))


def class_representatives(tris):
    """for a basis of H^1 with Z_2 coefficients, the cocycles with the fewest edges (the first of them in the order of the lists)"""
    edges = edges_of(tris)
    closed, exact = cocycles_and_coboundaries(tris)
    exact_all = span(exact, len(edges))
    chosen, have = [], [list(v) for v in exact]
    for v in closed:
        if rank_gf2(have + [v], len(edges)) > rank_gf2(have, len(edges)):
            have.append(v)
            members = sorted((tuple((x + y) % 2 for x, y in zip(v, b)) for b in exact_all),
                             key=lambda m: (sum(m), [-t for t in m]))
            chosen.append(dict(zip(edges, members[0])))
    return chosen


def cup_sum(tris, x, y):
    return sum(x[(t[0], t[1])] * y[(t[1], t[2])] for t in tris) % 2


def add(*cochains):
    return {e: sum(c[e] for c in cochains) % 2 for e in cochains[0]}


def zero(tris):
    return {e: 0 for e in edges_of(tris)}


def bundle(tris, cocycles, g):
    """the edge variables g_i diag((-1)^s_k) g_j^T of a sum of line bundles"""
    r = len(cocycles)
    out = {}
    for e in edges_of(tris):
        d = [[(1.0 if i != j else 0.0) * 0 + ((-1.0) ** cocycles[i][e] if i == j else 0.0) for j in range(r)]
             for i in range(r)]
        out[e] = matmul(matmul(g[e[0]], d), wh.transpose(g[e[1]]))
    return {e: [[t.real if isinstance(t, complex) else t for t in row] for row in w] for e, w in out.items()}


def flux_sum(tris, links):
    """(s on the edges, z on the triangles, sum of z mod 2, smallest |Re tr| / dim on the triangles)"""
    s, lifts = sx.block(links)
    values = [sx.tri_flux(lifts, t) for t in tris]
    return s, [v[0] for v in values], sum(v[0] for v in values) % 2, min(v[1] for v in values)


def exact_q(tris, s):
    closed, exact = cocycles_and_coboundaries(tris)
    edges = edges_of(tris)
    v = [s[e] for e in edges]
    return rank_gf2(exact + [v], len(edges)) == rank_gf2(exact, len(edges))


def closed_q(tris, s):
    return all((s[(t[0], t[1])] + s[(t[1], t[2])] + s[(t[0], t[2])]) % 2 == 0 for t in tris)


def principal(t):
    """the angle in (-pi, pi]"""
    return t - 2 * PI * math.ceil((t - PI) / (2 * PI))


def angle_field(tris, angles):
    """the SO(2) edge variables with these angles; the integers n and the angles F of the triangles"""
    links = {e: sx.rotation2(t) for e, t in angles.items()}
    n, f = [], []
    for t in tris:
        raw = angles[(t[0], t[1])] + angles[(t[1], t[2])] - angles[(t[0], t[2])]
        f.append(principal(raw))
        n.append(round((raw - f[-1]) / (2 * PI)))
    return links, n, f


def o2(t, flip):
    return wh.reflect_first(sx.rotation2(t)) if flip else sx.rotation2(t)


def o3(t, axis, flip):
    return wh.reflect_first(so3.rotation(t, axis)) if flip else so3.rotation(t, axis)


def test_gauge2(tris, start, flips):
    """the O(2) gauge transformation of the tests: the rotation by start + 1.3 i, times the reflection for i in flips"""
    return {i: o2(start + 1.3 * i, i in flips) for i in vertices_of(tris)}


def test_gauge3(tris, flips):
    """the O(3) gauge transformation of the tests"""
    return {i: o3(0.7 + i, (1.0, 0.4 * i + 1.0, i - 1.2), i in flips) for i in vertices_of(tris)}


def test_angles(tris, amplitude, p, q, phase):
    return {e: amplitude * math.sin(p * e[0] + q * e[1] + phase) for e in edges_of(tris)}


def main():
    rng = random.Random(61)

    # 1. the surfaces
    print("1. the surfaces (vertices, edges, triangles; Euler number; closed surface; can be oriented; dim H^1(Z_2)):")
    expected = {"S^2": (2, True, 0), "RP^2": (1, False, 1), "T^2": (0, True, 2)}
    reps, signs = {}, {}
    for name, tris in SURFACES.items():
        edges, verts = edges_of(tris), vertices_of(tris)
        closed, exact = cocycles_and_coboundaries(tris)
        h1 = len(closed) - rank_gf2(exact, len(edges))
        signs[name] = orientation(tris)
        reps[name] = class_representatives(tris)
        euler = len(verts) - len(edges) + len(tris)
        print("   %-5s %d, %2d, %2d; %d; %s; %s; %d" % (name, len(verts), len(edges), len(tris), euler,
                                                       closed_surface(tris), signs[name] is not None, h1))
        assert closed_surface(tris)
        assert (euler, signs[name] is not None, h1) == expected[name]
        assert len(reps[name]) == h1 and all(closed_q(tris, x) and not exact_q(tris, x) for x in reps[name])
    a = reps["RP^2"][0]
    ta, tb = reps["T^2"]
    print("   the cocycle a on RP^2 is 1 on the edges", [e for e in edges_of(SURFACES["RP^2"]) if a[e]])
    print("   the cocycles a, b on T^2 are 1 on the edges", [e for e in edges_of(SURFACES["T^2"]) if ta[e]])
    print("      and", [e for e in edges_of(SURFACES["T^2"]) if tb[e]])
    print("   the signs of the triangles of T^2:", [signs["T^2"][t] for t in SURFACES["T^2"]])

    # 2. the cup product on the classes
    print("2. the sum of x cup y over the triangles, for all pairs of cocycles (pairs; it depends only on the classes):")
    for name, tris in SURFACES.items():
        edges = edges_of(tris)
        closed, exact = cocycles_and_coboundaries(tris)
        basis = reps[name]
        table = {}
        count = 0
        cocycles = [dict(zip(edges, v)) for v in span(closed, len(edges))]
        exact_all = [dict(zip(edges, v)) for v in span(exact, len(edges))]

        def label(x):
            for coeffs in itertools.product((0, 1), repeat=len(basis)):
                target = add(x, *[b for c, b in zip(coeffs, basis) if c]) if any(coeffs) else x
                if exact_q(tris, target):
                    return coeffs
            raise AssertionError

        labels = [label(x) for x in cocycles]
        for x in cocycles:
            for t in tris:
                half = (x[(t[0], t[1])] + x[(t[1], t[2])] - x[(t[0], t[2])]) // 2
                assert 2 * half == x[(t[0], t[1])] + x[(t[1], t[2])] - x[(t[0], t[2])]
                assert half == x[(t[0], t[1])] * x[(t[1], t[2])]
        for (x, lx), (y, ly) in itertools.product(zip(cocycles, labels), repeat=2):
            value = cup_sum(tris, x, y)
            assert table.setdefault((lx, ly), value) == value
            count += 1
        classes = sorted({lx for lx, ly in table})
        print("   %-5s %d; classes %s; values %s" % (name, count, [list(c) for c in classes],
                                                    [[table[(x, y)] for y in classes] for x in classes]))
        if name == "RP^2":
            assert table[((1,), (1,))] == 1 and table[((0,), (1,))] == 0
        if name == "T^2":
            assert table[((1, 0), (1, 0))] == 0 and table[((0, 1), (0, 1))] == 0
            assert table[((1, 0), (0, 1))] == 1 and table[((0, 1), (1, 0))] == 1
            assert table[((1, 1), (1, 1))] == 0

    # 3., 4. sums of line bundles
    print("3., 4. sums of line bundles (classes of the summands; w1 = class of s; predicted w2; sum of z; samples;")
    print("   smallest |Re tr| / dim on the triangles, and of the lifts on the edges):")
    total = 0
    for name, tris in SURFACES.items():
        edges, verts = edges_of(tris), vertices_of(tris)
        basis = reps[name]
        closed, exact = cocycles_and_coboundaries(tris)
        exact_all = [dict(zip(edges, v)) for v in span(exact, len(edges))]
        classes = list(itertools.product((0, 1), repeat=len(basis)))
        for r in (2, 3, 4):
            for combo in itertools.combinations_with_replacement(classes, r):
                margin, edge_margin, sums = 1.0, 1.0, set()
                for _ in range(4):
                    cocycles = []
                    for coeffs in combo:
                        x = rng.choice(exact_all)
                        for c, b in zip(coeffs, basis):
                            if c:
                                x = add(x, b)
                        cocycles.append(x)
                    g = {i: pin.random_orthogonal(rng, r) for i in verts}
                    links = bundle(tris, cocycles, g)
                    s, z, zsum, m = flux_sum(tris, links)
                    predicted = sum(cup_sum(tris, cocycles[k], cocycles[l])
                                    for k in range(r) for l in range(k + 1, r)) % 2
                    assert closed_q(tris, s) and exact_q(tris, add(s, *cocycles))
                    assert zsum == predicted, (name, combo, zsum, predicted)
                    # 4. another gauge, and the vertices renamed
                    h = {i: pin.random_orthogonal(rng, r) for i in verts}
                    moved = {e: matmul(matmul(h[e[0]], w), wh.transpose(h[e[1]])) for e, w in links.items()}
                    moved = {e: [[t.real if isinstance(t, complex) else t for t in row] for row in w]
                             for e, w in moved.items()}
                    assert flux_sum(tris, moved)[2] == zsum
                    sigma = dict(zip(verts, rng.sample(verts, len(verts))))
                    renamed = sx.relabel(links, sigma)
                    images = [tuple(sorted(sigma[v] for v in t)) for t in tris]
                    s2, z2, zsum2, m2 = flux_sum(images, renamed)
                    assert z2 == z and zsum2 == zsum
                    margin = min(margin, m, m2)
                    edge_margin = min(edge_margin, wh.block_margin(links), wh.block_margin(moved))
                    sums.add(zsum)
                    total += 1
                w1 = tuple(sum(c[k] for c in combo) % 2 for k in range(len(basis)))
                assert len(sums) == 1
                if name == "RP^2" or (name == "T^2" and r == 2):
                    print("   %-5s %s; %s; %d; %d; 4; %.3f, %.1e" % (name, [list(c) for c in combo], list(w1), predicted,
                                                                  sums.pop(), margin, edge_margin))
    print("   in all %d fields (r = 2, 3, 4), each also after a gauge transformation and with the vertices renamed" % total)

    # 5. deformations
    print("5. deformations g_i R_ij(t) D_ij g_j^T of the bundles of 3., R(t) with angles in (-t, t), t = 0, ..., 1.8 in")
    print("   120 steps (r; paths; steps; steps at which the sum of z changes; the smallest, over those steps, of the")
    print("   largest Theta / pi of a triangle before or after the step; paths with the sum of 3. up to t = 0.3, 0.6, 1.8):")
    steps, last = 120, 1.8
    for r, paths in ((2, 12), (3, 8)):
        changes, closest, kept = 0, None, [0, 0, 0]
        for trial in range(paths):
            name = ("RP^2", "T^2")[trial % 2]
            tris = SURFACES[name]
            edges, verts = edges_of(tris), vertices_of(tris)
            cocycles = [rng.choice(reps[name] + [zero(tris)]) for _ in range(r)]
            g = {i: pin.random_orthogonal(rng, r) for i in verts}
            seed = rng.randrange(10 ** 9)
            flat = flux_sum(tris, bundle(tris, cocycles, g))[2]
            before, same_so_far = None, True
            for k in range(steps + 1):
                size = last * k / steps
                local = random.Random(seed)
                links = {}
                for e in edges:
                    d = [[((-1.0) ** cocycles[i][e] if i == j else 0.0) for j in range(r)] for i in range(r)]
                    w = matmul(matmul(matmul(g[e[0]], sw.random_rotation(local, r, size)), d), wh.transpose(g[e[1]]))
                    links[e] = [[t.real if isinstance(t, complex) else t for t in row] for row in w]
                zsum = flux_sum(tris, links)[2]
                largest = max(sx.theta_tri(links, t) for t in tris)
                if k == 0:
                    assert zsum == flat
                elif zsum != before[0]:
                    # a triangle is within one step of an eigenvalue -1 of its holonomy
                    near = max(largest, before[1]) / PI
                    assert near > 1 - 0.15 / PI, (r, name, size, near)
                    changes += 1
                    closest = near if closest is None else min(closest, near)
                same_so_far = same_so_far and zsum == flat
                for j, mark in enumerate((0.3, 0.6, 1.8)):
                    if abs(size - mark) < 1e-9 and same_so_far:
                        kept[j] += 1
                before = (zsum, largest)
        print("   %d; %d; %d; %d; %s; %d, %d, %d" % (r, paths, paths * steps, changes,
                                                  "-" if closest is None else "%.3f" % closest, kept[0], kept[1], kept[2]))

    # 6. SO(2)
    print("6. SO(2) fields with random angles (size of the angles / pi; fields; triangles with z = n mod 2 / all;")
    print("   sums of z equal to c mod 2 / fields; values of c; fields with the sum of z = 1):")
    for name, tris in SURFACES.items():
        for size in (0.3, 0.6, 0.99):
            good = same = ones = fields = triangles = 0
            charges = set()
            for _ in range(200):
                angles = {e: rng.uniform(-size * PI, size * PI) for e in edges_of(tris)}
                links, n, f = angle_field(tris, angles)
                if min(PI - abs(t) for t in f) < 1e-6:
                    continue
                s, z, zsum, m = flux_sum(tris, links)
                fields += 1
                triangles += len(tris)
                good += sum(1 for k in range(len(tris)) if z[k] == n[k] % 2)
                ones += zsum
                if signs[name] is not None:
                    c = sum(signs[name][t] * f[k] for k, t in enumerate(tris)) / (2 * PI)
                    assert abs(c - round(c)) < 1e-9
                    assert round(c) == -sum(signs[name][t] * n[k] for k, t in enumerate(tris))
                    charges.add(round(c))
                    same += zsum == round(c) % 2
            assert good == triangles
            if signs[name] is not None:
                assert same == fields
            print("   %-5s %.2f; %d; %d / %d; %s; %s; %d" % (
                name, size, fields, good, triangles,
                "%d / %d" % (same, fields) if signs[name] is not None else "-",
                sorted(charges) if charges else "-", ones))

    # 7. the numbers of the tests
    print("7. the tests:")
    tris = SURFACES["RP^2"]
    edges = edges_of(tris)
    loop = ((0, 1), (1, 2), (0, 2))
    assert (0, 1, 2) not in tris
    print("   RP^2: the triangles", tris)
    print("   a is 1 on", [e for e in edges if a[e]], "; <a cup a> =", cup_sum(tris, a, a),
          "; a on the loop 0-1-2:", sum(a[e] for e in loop) % 2)
    g2 = test_gauge2(tris, 0.5, (1, 4))
    g3 = test_gauge3(tris, (1, 4))
    nothing = zero(tris)
    rows = []
    for label, cocycles, g in (("1 + 1", (nothing, nothing), g2), ("L + 1", (a, nothing), g2), ("L + L", (a, a), g2),
                               ("L + 1 + 1", (a, nothing, nothing), g3), ("L + L + 1", (a, a, nothing), g3),
                               ("L + L + L", (a, a, a), g3)):
        links = bundle(tris, cocycles, g)
        s, z, zsum, m = flux_sum(tris, links)
        sigma = dict(zip(range(6), (4, 2, 5, 0, 3, 1)))
        renamed = sx.relabel(links, sigma)
        images = [tuple(sorted(sigma[v] for v in t)) for t in tris]
        s2, z2, zsum2, m2 = flux_sum(images, renamed)
        assert z2 == z
        rows.append((zsum, sum(s[e] for e in loop) % 2))
        print("   %-9s sum of z %d, s on the loop %d, z %s; margins %.3f (triangles), %.3f (edges), %.3f (renamed)"
              % (label, zsum, rows[-1][1], z, m, wh.block_margin(links), wh.block_margin(renamed)))
    assert rows == [(0, 0), (0, 1), (1, 0), (0, 1), (1, 0), (1, 1)]

    tris = SURFACES["T^2"]
    edges = edges_of(tris)
    print("   T^2: the triangles", tris)
    print("   a is 1 on", [e for e in edges if ta[e]])
    print("   b is 1 on", [e for e in edges if tb[e]])
    print("   <a cup a>, <a cup b>, <b cup a>, <b cup b> =",
          [cup_sum(tris, x, y) for x, y in ((ta, ta), (ta, tb), (tb, ta), (tb, tb))])
    g2 = test_gauge2(tris, 0.4, (1, 3, 6))
    rows = []
    for label, cocycles in (("La + Lb", (ta, tb)), ("Lb + La", (tb, ta)), ("La + La", (ta, ta)), ("Lb + Lb", (tb, tb)),
                            ("La + 1", (ta, zero(tris)))):
        links = bundle(tris, cocycles, g2)
        s, z, zsum, m = flux_sum(tris, links)
        rows.append(zsum)
        print("   %-8s sum of z %d, z %s; margins %.3f (triangles), %.3f (edges)"
              % (label, zsum, z, m, wh.block_margin(links)))
    assert rows == [1, 1, 0, 0, 0]
    eps = [signs["T^2"][t] for t in tris]
    print("   the signs of the triangles:", eps)
    charges = []
    for amplitude, p, q, phase in ((1.5, 1.7, 0.7, 3.8), (1.8, 2.3, 1.9, 0.1)):
        angles = test_angles(tris, amplitude, p, q, phase)
        links, n, f = angle_field(tris, angles)
        s, z, zsum, m = flux_sum(tris, links)
        c = sum(e * t for e, t in zip(eps, f)) / (2 * PI)
        charges.append((zsum, round(c)))
        print("   angles %.1f sin(%.1f i + %.1f j + %.1f): z %s, n %s, sum of z %d, c = %.6f;"
              % (amplitude, p, q, phase, z, n, zsum, c))
        print("      smallest pi - |F| %.3f, smallest pi - |t| %.3f, margin %.3f"
              % (min(PI - abs(t) for t in f), min(PI - abs(t) for t in angles.values()), m))
        assert z == [k % 2 for k in n] and zsum == round(c) % 2
    assert charges == [(1, 1), (0, 2)]

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
