"""
Reference for the Stiefel-Whitney cochains on simplices (SimplexLiftedFlux
and SimplexStiefelWhitneyFlux of Operadica`NonAbelian`): Shiozaki and Chen,
arXiv:2412.18796, Sec. II B, C and E, Eqs. (11)-(15), (21)-(25).

The paper.  On a triangulation with a branching structure (an order of the
vertices), with w_ij in O(r) on the edges i < j:

    (-1)^s_01 = det w_01                                        (5)
    W~_012 = u(w_01) u(w_12) u(w_20),  u(w_20) = u(w_02)^-1     (12), (14)
    z_012 = 0 or 1 when W~_012 is close to 1 or to -1           (15)

u(w^T) = u(w)^-1 (11), so z does not depend on the branching structure,
and "can be defined similarly for decompositions other than triangles":
on a plaquette W~ = u(w_01) u(w_12) u(w_23) u(w_30) (24), (25).  The lift
u~ = u u' of a direct sum has u~(w^T) = (-1)^(s s') u~(w)^-1 (footnote 7),
depends on the branching structure, and gives z + z' + s' cup s (23).

What is expected (written before the numbers were computed).

 1. (23) on triangles, exactly: z~_012 = z_012 + z'_012 + s'_01 s_12 mod 2
    whenever s and s' are closed on the triangle; the last term is the cup
    product on simplices.  In the other order z + z' + s_01 s'_12, and the
    difference is the coboundary of the product s s' on the edges, the
    cup-1 product on simplices.
 2. The branching structure.  Let sigma be a permutation of the vertices
    and put on the edge sigma(i) sigma(j) the variable w_ij, transposed if
    sigma reverses the order of i and j.  With the lift u, z of the new
    complex on sigma(triangle) is z of the old one on the triangle.  With
    the lift u~ the two differ by the sum of s s' over the edges of the
    triangle whose order is reversed, mod 2: the change of the lift is
    (-1)^(s s') on those edges.
 3. The cubic lattice and the triangles.  Cut the plaquette with the
    corners 0 = x, 1 = x + mu, 2 = x + nu, 3 = x + mu + nu (mu < nu) by the
    diagonal 03 and put on it + or - the product of the lifts of 01 and 13.
    Then z of the plaquette (24), (25) is z_013 + z_023 mod 2, for either
    sign, and the cup product s' cup s of the cubic lattice on the
    plaquette is the sum of the cup products on the two triangles.
 4. A tetrahedron.  The four lifted loops of its faces, carried to one
    vertex, multiply to 1, so by the argument of swmonopole_reference.py
    delta z = 0 mod 2 on a tetrahedron whose four angles
    Theta = 2 arcsin(sqrt(r - tr W) / 2) add up to less than 2 pi (in
    particular when each is below pi / 2).

Checked here:
 a. u(w^T) = u(w)^-1 and u~(w^T) = (-1)^(s s') u~(w)^-1;
 b. 1. on the triangles of the complex with all the simplices on 5
    vertices, for random edge variables with reflections, r, r' = 1, 2, 3;
 c. 2. for all the 120 permutations of the 5 vertices;
 d. 3. on the plaquettes of the fields of whitney_reference.py;
 e. 4.: random edge variables of several sizes on 5 vertices;
 f. the numbers of the tests.

Run:  python3 reference/simplexflux_reference.py      (about 10 seconds)
"""

import itertools
import math
import random
import sys

import so3flux_reference as so3
import pinflux_reference as pin
import swmonopole_reference as sw
import whitney_reference as wh
from sunflux_reference import matmul, dagger, trace, scale

PI = math.pi
VERTICES = (0, 1, 2, 3, 4)
EDGES = list(itertools.combinations(VERTICES, 2))
TRIANGLES = list(itertools.combinations(VERTICES, 3))
TETRAHEDRA = list(itertools.combinations(VERTICES, 4))


def tri_flux(lifts, tri):
    """(z, |Re tr| / dim) of the loop u_01 u_12 u_02^-1 on the ordered triangle"""
    a, b, c = tri
    w = matmul(matmul(lifts[(a, b)], lifts[(b, c)]), dagger(lifts[(a, c)]))
    t = trace(w).real / len(w)
    return (0 if t > 0 else 1), abs(t)


def block(links):
    """s on the edges, and the lifts u(w) in the gamma matrices of the block (any r >= 1)"""
    g = pin.gammas(len(next(iter(links.values()))))
    lifted = {key: wh.lift_in(w, g) for key, w in links.items()}
    return {key: v[1] for key, v in lifted.items()}, {key: v[0] for key, v in lifted.items()}


def edge_field(rng, r, size):
    """edge variables g_i R_ij g_j^T on the 5 vertices: rotations R of that size, g in O(r)"""
    if r == 1:
        g = {i: [[rng.choice((-1.0, 1.0))]] for i in VERTICES}
        return {(i, j): [[g[i][0][0] * g[j][0][0]]] for i, j in EDGES}
    g = {i: pin.random_orthogonal(rng, r) for i in VERTICES}
    return {(i, j): matmul(matmul(g[i], sw.random_rotation(rng, r, size)), wh.transpose(g[j])) for i, j in EDGES}


def relabel(links, sigma):
    """the edge variables of the complex with the vertices renamed by sigma"""
    out = {}
    for (i, j), w in links.items():
        a, b = sigma[i], sigma[j]
        out[(a, b) if a < b else (b, a)] = w if a < b else wh.transpose(w)
    return out


def rotation2(t):
    return [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]


def test_edges(phase, ga, flips):
    """the O(2) edge variables of the tests: g_i R_ij g_j^T with R_ij the rotation by
    0.4 sin(1.1 i + 2.3 j + phase) and g_i the rotation by ga[0] + ga[1] i, times the reflection for i in flips"""
    g = {i: (wh.reflect_first(rotation2(ga[0] + ga[1] * i)) if i in flips else rotation2(ga[0] + ga[1] * i))
         for i in VERTICES}
    return {(i, j): matmul(matmul(g[i], rotation2(0.4 * math.sin(1.1 * i + 2.3 * j + phase))), wh.transpose(g[j]))
            for i, j in EDGES}


def theta_tri(links, tri):
    a, b, c = tri
    return sw.theta(matmul(matmul(links[(a, b)], links[(b, c)]), wh.transpose(links[(a, c)])))


def main():
    rng = random.Random(60)

    # a. the lifts and the transpose
    worst, worst_sum, count = 0.0, 0.0, 0
    for r, rp in itertools.product((1, 2, 3), repeat=2):
        g = pin.gammas(r)
        for _ in range(6):
            w = [[rng.choice((-1.0, 1.0))]] if r == 1 else pin.random_orthogonal(rng, r)
            wp = [[rng.choice((-1.0, 1.0))]] if rp == 1 else pin.random_orthogonal(rng, rp)
            u = wh.lift_in(w, g)[0]
            ut = wh.lift_in(wh.transpose(w), g)[0]
            worst = max(worst, max(abs(ut[a][b] - dagger(u)[a][b]) for a in range(len(u)) for b in range(len(u))))
            s, sp = wh.det_sign(w), wh.det_sign(wp)
            both = wh.sum_lift(w, wp)
            both_t = wh.sum_lift(wh.transpose(w), wh.transpose(wp))
            target = scale(dagger(both), (-1) ** (s * sp))
            worst_sum = max(worst_sum, max(abs(both_t[a][b] - target[a][b])
                                           for a in range(len(both)) for b in range(len(both))))
            count += 1
    print("a. %d pairs, r, r' = 1, 2, 3: u(w^T) = u(w)^-1 (largest deviation %.1e);" % (count, worst))
    print("   u~(w^T) = (-1)^(s s') u~(w)^-1 (largest deviation %.1e)" % worst_sum)
    assert worst < 1e-9 and worst_sum < 1e-9

    # b., c. the triangles of the complex on 5 vertices
    print("b., c. random edge variables on 5 vertices (r, r'; triangles with s' cup s odd, with z~ = 1, where the")
    print("   two orders differ; True for: z~ = z + z' + s' cup s; the other order; the difference = delta(s s');")
    print("   then, over the 120 permutations: z does not change; z~ changes by the sum of s s' over the reversed")
    print("   edges; and the number of pairs (permutation, triangle) where z~ changes):")
    for r, rp in ((2, 2), (3, 2), (2, 3), (3, 3), (1, 2), (2, 1), (1, 1)):
        links, linksp = edge_field(rng, r, 0.5), edge_field(rng, rp, 0.5)
        s, lifts = block(links)
        sp, liftsp = block(linksp)
        sums = {key: wh.sum_lift(links[key], linksp[key]) for key in links}
        sums_other = {key: wh.sum_lift(linksp[key], links[key]) for key in links}
        first = second = third = True
        odd = ones = differ = 0
        z, zp, zt = {}, {}, {}
        for tri in TRIANGLES:
            a, b, c = tri
            assert (s[(a, b)] + s[(b, c)] + s[(a, c)]) % 2 == 0 and (sp[(a, b)] + sp[(b, c)] + sp[(a, c)]) % 2 == 0
            z[tri], m1 = tri_flux(lifts, tri)
            zp[tri], m2 = tri_flux(liftsp, tri)
            zt[tri], m3 = tri_flux(sums, tri)
            zo, m4 = tri_flux(sums_other, tri)
            assert min(m1, m2, m3, m4) > 1e-3
            cup = sp[(a, b)] * s[(b, c)]
            cup_other = s[(a, b)] * sp[(b, c)]
            eta = {e: s[e] * sp[e] for e in ((a, b), (b, c), (a, c))}
            first = first and (zt[tri] - z[tri] - zp[tri] - cup) % 2 == 0
            second = second and (zo - z[tri] - zp[tri] - cup_other) % 2 == 0
            third = third and (zt[tri] - zo - (eta[(b, c)] - eta[(a, c)] + eta[(a, b)])) % 2 == 0
            odd += cup % 2
            ones += zt[tri]
            differ += (zt[tri] - zo) % 2
        same = changed_ok = True
        changed = 0
        for perm in itertools.permutations(VERTICES):
            sigma = dict(zip(VERTICES, perm))
            _, new_lifts = block(relabel(links, sigma))
            new_links, new_linksp = relabel(links, sigma), relabel(linksp, sigma)
            new_sums = {key: wh.sum_lift(new_links[key], new_linksp[key]) for key in new_links}
            for tri in TRIANGLES:
                image = tuple(sorted(sigma[v] for v in tri))
                same = same and tri_flux(new_lifts, image)[0] == z[tri]
                reversed_edges = [(i, j) for i, j in itertools.combinations(tri, 2) if sigma[i] > sigma[j]]
                shift = sum(s[e] * sp[e] for e in reversed_edges)
                value = tri_flux(new_sums, image)[0]
                changed_ok = changed_ok and (value - zt[tri] - shift) % 2 == 0
                changed += (value - zt[tri]) % 2
        print("   %d, %d; %d, %d, %d; %s, %s, %s; %s, %s, %d"
              % (r, rp, odd, ones, differ, first, second, third, same, changed_ok, changed))
        assert first and second and third and same and changed_ok

    # d. the plaquettes of the cubic lattice and their two triangles
    print("d. the plaquettes of the fields of whitney_reference.py, cut by a diagonal (lattice; plaquettes; True")
    print("   for: z of the plaquette = z_013 + z_023 with + and with - the product on the diagonal, for the")
    print("   lifts u of each field and for u~; the cup product s' cup s of the plaquette = that of the two triangles):")
    for dims, a, b in (((4, 4), wh.test_field2((4, 4), 0.0, 1, lambda x: x[1], (0.3, 0.1, -0.2, 0.1)),
                        wh.test_field2((4, 4), 0.8, 2, lambda x: x[0] * x[1] + x[1], (0.2, 0.15, -0.1, 0.05))),
                       ((3, 3, 3), wh.test_field3((3, 3, 3), 1, lambda x: x[1] + x[0] * x[2], (0.2, 0.15, -0.2, 0.1)),
                        wh.test_field2((3, 3, 3), 0.8, 3, lambda x: x[0] * x[1] + x[2], (0.2, 0.15, -0.1, 0.05)))):
        s, la = block(a)
        sp, lb = block(b)
        sums = {key: wh.sum_lift(a[key], b[key]) for key in a}
        cup = wh.cup11(dims, sp, s)
        ok = cup_ok = True
        count = 0
        for lifts in (la, lb, sums):
            z, _ = wh.lifted_flux(dims, lifts)
            for x in so3.points(dims):
                for mu, nu in sw.planes(dims):
                    x1, x2 = so3.shift(x, mu, dims), so3.shift(x, nu, dims)
                    for sign in (1, -1):
                        square = {(0, 1): lifts[(x, mu)], (1, 3): lifts[(x1, nu)], (0, 2): lifts[(x, nu)],
                                  (2, 3): lifts[(x2, mu)],
                                  (0, 3): scale(matmul(lifts[(x, mu)], lifts[(x1, nu)]), sign)}
                        za, zb = tri_flux(square, (0, 1, 3))[0], tri_flux(square, (0, 2, 3))[0]
                        assert za == (0 if sign == 1 else 1)
                        ok = ok and (za + zb - z[(x, (mu, nu))]) % 2 == 0
                    count += 1
        for x in so3.points(dims):
            for mu, nu in sw.planes(dims):
                x1, x2 = so3.shift(x, mu, dims), so3.shift(x, nu, dims)
                two = sp[(x, mu)] * s[(x1, nu)] + sp[(x, nu)] * s[(x2, mu)]
                cup_ok = cup_ok and (two - cup[(x, (mu, nu))]) % 2 == 0
        print("   %s; %d; %s; %s" % ("x".join(str(n) for n in dims), count, ok, cup_ok))
        assert ok and cup_ok

    # e. tetrahedra
    print("e. random edge variables on 5 vertices (r, size of the rotations; tetrahedra; with the sum of the four")
    print("   Theta below 2 pi; of them with delta z odd; with delta z odd; smallest sum / 2 pi on those):")
    worst_identity = 0.0
    for r, sizes in ((2, (0.5, 1.5, 3.0)), (3, (0.4, 1.2, 2.4)), (4, (0.3, 0.9, 1.8))):
        for size in sizes:
            below = bad = odd = total_count = 0
            smallest = None
            for _ in range(12):
                links = edge_field(rng, r, size)
                s, lifts = block(links)
                for tet in TETRAHEDRA:
                    faces = [tuple(v for k, v in enumerate(tet) if k != omit) for omit in range(4)]
                    values = [tri_flux(lifts, f) for f in faces]
                    if min(v[1] for v in values) < 1e-6:
                        continue
                    dz = sum((-1) ** k * values[k][0] for k in range(4))
                    angle = sum(theta_tri(links, f) for f in faces)
                    # the four lifted loops carried to the first vertex: (123 carried by 01) (013) = (012) (023)
                    p, q, m, n = tet
                    loop = lambda t: matmul(matmul(lifts[(t[0], t[1])], lifts[(t[1], t[2])]), dagger(lifts[(t[0], t[2])]))
                    left = matmul(matmul(matmul(lifts[(p, q)], loop((q, m, n))), dagger(lifts[(p, q)])), loop((p, q, n)))
                    right = matmul(loop((p, q, m)), loop((p, m, n)))
                    worst_identity = max(worst_identity, max(abs(left[i][j] - right[i][j])
                                                             for i in range(len(left)) for j in range(len(left))))
                    total_count += 1
                    odd += dz % 2
                    if angle < 2 * PI * (1 - sw.TOL):
                        below += 1
                        bad += dz % 2
                    if dz % 2:
                        smallest = angle if smallest is None else min(smallest, angle)
            print("   %d, %.1f; %d; %d; %d; %d; %s" % (r, size, total_count, below, bad, odd,
                                                    "-" if smallest is None else "%.3f" % (smallest / (2 * PI))))
            assert bad == 0
    print("   the identity of the four lifted loops: largest deviation %.1e" % worst_identity)
    assert worst_identity < 1e-9

    # f. the numbers of the tests
    print("f. the numbers of the tests:")
    e1 = test_edges(0.0, (0.5, 0.9), (1, 4))
    e2 = test_edges(0.8, (0.5, 0.9), (1, 2))
    s, l1 = block(e1)
    sp, l2 = block(e2)
    sums = {key: wh.sum_lift(e1[key], e2[key]) for key in e1}
    sums_other = {key: wh.sum_lift(e2[key], e1[key]) for key in e1}
    z = {tri: tri_flux(l1, tri) for tri in TRIANGLES}
    zp = {tri: tri_flux(l2, tri) for tri in TRIANGLES}
    zt = {tri: tri_flux(sums, tri) for tri in TRIANGLES}
    zo = {tri: tri_flux(sums_other, tri) for tri in TRIANGLES}
    margin = min(min(v[1] for v in c.values()) for c in (z, zp, zt, zo))
    link_margin = min(wh.block_margin(e1), wh.block_margin(e2))
    print("   two O(2) fields on the 5 vertices, with reflections at the vertices (1, 4) and (1, 2)")
    print("   (smallest |Re tr| / dim on the triangles: %.3f; on the edges: %.3f):" % (margin, link_margin))
    assert margin > 0.3 and link_margin > 0.3
    assert any(v[0] for v in z.values()) and any(v[0] for v in zp.values())
    cups = {tri: sp[(tri[0], tri[1])] * s[(tri[1], tri[2])] for tri in TRIANGLES}
    for tri in TRIANGLES:
        assert (zt[tri][0] - z[tri][0] - zp[tri][0] - cups[tri]) % 2 == 0
    print("   s on the edges 01, 02, ..., 34:  %s" % [s[e] for e in EDGES])
    print("   s' on the edges:                 %s" % [sp[e] for e in EDGES])
    print("   on the triangles 012, 013, ..., 234:")
    print("   z:               %s" % [z[t][0] for t in TRIANGLES])
    print("   z':              %s" % [zp[t][0] for t in TRIANGLES])
    print("   s' cup s:        %s" % [cups[t] for t in TRIANGLES])
    print("   z~:              %s" % [zt[t][0] for t in TRIANGLES])
    print("   the other order: %s" % [zo[t][0] for t in TRIANGLES])
    sigma = dict(zip(VERTICES, (3, 0, 4, 1, 2)))
    n1, n2 = relabel(e1, sigma), relabel(e2, sigma)
    _, nl1 = block(n1)
    nsums = {key: wh.sum_lift(n1[key], n2[key]) for key in n1}
    images = [tuple(sorted(sigma[v] for v in tri)) for tri in TRIANGLES]
    print("   after renaming the vertices 0, ..., 4 as 3, 0, 4, 1, 2, on the images of the triangles:")
    print("   z:               %s" % [tri_flux(nl1, im)[0] for im in images])
    print("   z~:              %s" % [tri_flux(nsums, im)[0] for im in images])
    shift = [sum(s[e] * sp[e] for e in itertools.combinations(tri, 2) if sigma[e[0]] > sigma[e[1]]) % 2 for tri in TRIANGLES]
    print("   sum of s s' over the reversed edges, mod 2: %s" % shift)
    print("   triangles where z~ changes: %d" % sum((tri_flux(nsums, im)[0] - zt[t][0]) % 2 for im, t in zip(images, TRIANGLES)))
    assert [tri_flux(nl1, im)[0] for im in images] == [z[t][0] for t in TRIANGLES]
    assert all((tri_flux(nsums, im)[0] - zt[t][0] - sh) % 2 == 0 for im, t, sh in zip(images, TRIANGLES, shift))
    dz = []
    for tet in TETRAHEDRA:
        faces = [tuple(v for k, v in enumerate(tet) if k != omit) for omit in range(4)]
        dz.append(sum((-1) ** k * zt[faces[k]][0] for k in range(4)))
    print("   delta z~ on the tetrahedra 0123, 0124, 0134, 0234, 1234: %s" % dz)
    print("   largest Theta / pi on the triangles: %.4f and %.4f"
          % (max(theta_tri(e1, t) for t in TRIANGLES) / PI, max(theta_tri(e2, t) for t in TRIANGLES) / PI))

    dims = (2, 2)
    a = wh.test_field2(dims, 0.0, 0, lambda x: x[1], (0.3, 0.1, -0.2, 0.1))
    b = wh.test_field2(dims, 0.8, 0, lambda x: x[0] * x[1] + x[1], (0.2, 0.15, -0.1, 0.05))
    sums = {key: wh.sum_lift(a[key], b[key]) for key in a}
    zsq, m = wh.lifted_flux(dims, sums)
    print("   the two O(2) fields of whitney_reference.py on 2 x 2, without the twists (smallest |Re tr| / dim %.3f,"
          " on the links %.3f):" % (m, min(wh.block_margin(a), wh.block_margin(b))))
    print("   z~ on the plaquettes (0, 0), (0, 1), (1, 0), (1, 1): %s" % [zsq[(x, (1, 2))] for x in so3.points(dims)])
    rows = []
    for x in so3.points(dims):
        x1, x2 = so3.shift(x, 1, dims), so3.shift(x, 2, dims)
        sign = -1 if x[0] % 2 else 1
        square = {(0, 1): sums[(x, 1)], (1, 3): sums[(x1, 2)], (0, 2): sums[(x, 2)], (2, 3): sums[(x2, 1)],
                  (0, 3): scale(matmul(sums[(x, 1)], sums[(x1, 2)]), sign)}
        rows.append((tri_flux(square, (0, 1, 3))[0], tri_flux(square, (0, 2, 3))[0]))
    print("   (z_013, z_023) with the diagonal (-1)^x1 times the product: %s" % rows)
    assert all((r[0] + r[1] - zsq[(x, (1, 2))]) % 2 == 0 for r, x in zip(rows, so3.points(dims)))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
