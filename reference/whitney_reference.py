"""
Reference for the Whitney sum formula on the level of cochains
(WhitneySumLift and LiftedFlux of Operadica`NonAbelian`): Shiozaki and Chen,
arXiv:2412.18796, Sec. II C, Eqs. (21)-(23), on the periodic cubic lattice.

The paper (on triangles).  For w in O(r) and w' in O(r') the direct sum is
lifted to u~(w + w') = u(w) u'(w') in Pin+(r + r'): u(w) is the lift of
Eq. (10) in the gamma matrices 1, ..., r with the reflection gamma_1, and
u'(w') the same in the gamma matrices r + 1, ..., r + r' with the reflection
gamma_(r+1).  Then u u' = (-1)^(s s') u' u (Eq. (21)), and the 2-cochain of
the direct sum is z + z' + s' cup s (Eq. (23)).  Footnote 7: this lift does
not satisfy u(w^T) = u(w)^-1, so it depends on the branching structure.

What is expected (written before the numbers were computed).

 1. On the cubic lattice, for the plaquette at x in the plane mu < nu with
    the links a = (x, mu), b = (x + mu, nu), c = (x + nu, mu), e = (x, nu)
    and the loop u_a u_b u_c^-1 u_e^-1: moving the factors u' to the right
    costs the sign (-1)^(s'_a s_b + s'_e s_c) when delta s' = 0, so

        z~ = z + z' + s'_a s_b + s'_e s_c   mod 2,

    and the last two terms are the cup product s' cup s of the cubic
    lattice (Cup of Operadica`Lattice`) mod 2.  The loop of the direct sum
    is then the product of the two loops, whose multiples with positive
    trace have a product with positive trace, so this holds on every
    plaquette, with no condition on the size of the plaquettes.
 2. With the two fields in the other order the same formula gives
    z + z' + s cup s'.  The lifts differ by (-1)^(s s') on each link
    (Eq. (21)), and the product s s' on the links is the cup-1 product of
    the 1-cochains s and s' mod 2.  So the two cochains differ by
    delta(s cup_1 s') = s' cup s + s cup s' mod 2 (for closed s, s'): the
    dependence on the order of the summands is the homotopy cup_1 between
    the two cup products.
 3. Multiplying lifts by signs (-1)^eta changes the 2-cochain by delta eta
    mod 2 (Sec. II B).
 4. For g_x in O(r + r'), the lift of the paper (PinLift) of
    g_x (w + w') g_y^T is (-1)^eta u(g_x) u~(w + w') u(g_y)^-1 for some eta
    on the links (Eq. (18)), so its 2-cochain is z~ + delta eta mod 2
    (Eq. (19)).

Checked here (all on every plaquette, as equalities of integers mod 2):
 a. the lift: u~ gamma_i u~^-1 = (-1)^(s + s') sum_j gamma_j (w + w')_ji,
    and Eq. (21), for r, r' = 1, 2, 3;
 b. 1. for random fields with reflections and with twisted s, s', on 4 x 4
    and 3 x 3 x 3, for r, r' = 1, 2, 3;
 c. 2.: the other order, and the difference delta(s s');
 d. 3.: random signs on the links;
 e. 4.: generic gauge transformations in O(r + r') with reflections;
 f. two real line bundles (r = r' = 1): z~ = s' cup s exactly, and its sum
    over the two-torus is 1 for the two Moebius bundles;
 g. the numbers of the tests.

Run:  python3 reference/whitney_reference.py      (a few seconds)
"""

import itertools
import math
import random
import sys

import so3flux_reference as so3
import pinflux_reference as pin
import swmonopole_reference as sw
from sunflux_reference import matmul, dagger, trace, scale

PI = math.pi


def identity(n):
    return [[1.0 * (i == j) for j in range(n)] for i in range(n)]


def transpose(m):
    return [[m[j][i] for j in range(len(m))] for i in range(len(m))]


def det_sign(w):
    """0 for determinant 1, 1 for determinant -1"""
    return 0 if pin.det(w).real > 0 else 1


def reflect_first(w):
    """w R1, R1 the reflection of the first coordinate"""
    return [[-w[i][j] if j == 0 else w[i][j] for j in range(len(w))] for i in range(len(w))]


def spin_lift_in(q, g):
    """the element with positive trace over q in SO(r), in the gamma matrices g (r of them)"""
    r, dim = len(q), len(g[0])
    gp = [[[sum(g[j][a][b] * q[j][i] for j in range(r)) for b in range(dim)] for a in range(dim)] for i in range(r)]
    total = [[0j] * dim for _ in range(dim)]
    for size in range(r + 1):
        for sub in itertools.combinations(range(r), size):
            term = matmul(pin.product([gp[i] for i in sub], dim), pin.product([g[i] for i in reversed(sub)], dim))
            total = [[total[a][b] + term[a][b] for b in range(dim)] for a in range(dim)]
    norm = math.sqrt(sum(abs(t) ** 2 for row in total for t in row) / dim)
    return scale(total, 1 / norm)


def lift_in(w, g):
    """(u(w), s) in the gamma matrices g, with the reflection g[0]"""
    s = det_sign(w)
    u = spin_lift_in(reflect_first(w) if s else w, g)
    return (matmul(u, g[0]) if s else u), s


def sum_lift(w, wp):
    """u(w) u'(w') in Pin+(r + r')"""
    r = len(w)
    g = pin.gammas(r + len(wp))
    return matmul(lift_in(w, g[:r])[0], lift_in(wp, g[r:])[0])


def direct_sum(w, wp):
    r, rp = len(w), len(wp)
    out = [[0.0] * (r + rp) for _ in range(r + rp)]
    for i in range(r):
        for j in range(r):
            out[i][j] = w[i][j]
    for i in range(rp):
        for j in range(rp):
            out[r + i][r + j] = wp[i][j]
    return out


def lifted_flux(dims, lifts):
    """z from lifted links: {(x, (mu, nu)): 0 or 1}, and the smallest |Re tr| / dim"""
    z, margin = {}, 1.0
    for x in so3.points(dims):
        for mu, nu in sw.planes(dims):
            w = matmul(matmul(lifts[(x, mu)], lifts[(so3.shift(x, mu, dims), nu)]),
                       matmul(dagger(lifts[(so3.shift(x, nu, dims), mu)]), dagger(lifts[(x, nu)])))
            t = trace(w).real / len(w)
            z[(x, (mu, nu))] = 0 if t > 0 else 1
            margin = min(margin, abs(t))
    return z, margin


def block_flux(dims, links):
    """s, z and the smallest |Re tr| / dim of one field, with its own gamma matrices (any r >= 1)"""
    g = pin.gammas(len(next(iter(links.values()))))
    lifted = {key: lift_in(w, g) for key, w in links.items()}
    z, margin = lifted_flux(dims, {key: v[0] for key, v in lifted.items()})
    return {key: v[1] for key, v in lifted.items()}, z, margin


def cup11(dims, a, b):
    """the cup product of two 1-cochains on the plaquettes: a(x; mu) b(x + mu; nu) - a(x; nu) b(x + nu; mu)"""
    return {(x, (mu, nu)): a[(x, mu)] * b[(so3.shift(x, mu, dims), nu)] - a[(x, nu)] * b[(so3.shift(x, nu, dims), mu)]
            for x in so3.points(dims) for mu, nu in sw.planes(dims)}


def delta1(dims, eta):
    """the coboundary of a 1-cochain"""
    return {(x, (mu, nu)): eta[(so3.shift(x, mu, dims), nu)] - eta[(x, nu)] - eta[(so3.shift(x, nu, dims), mu)] + eta[(x, mu)]
            for x in so3.points(dims) for mu, nu in sw.planes(dims)}


def closed(dims, s):
    return all(v % 2 == 0 for v in delta1(dims, s).values())


def equal_mod2(a, b):
    return all((a[key] - b[key]) % 2 == 0 for key in a)


def transform(dims, links, g):
    return {(x, mu): matmul(matmul(g[x], w), transpose(g[so3.shift(x, mu, dims)])) for (x, mu), w in links.items()}


def real(m):
    return [[t.real if isinstance(t, complex) else t for t in row] for row in m]


def twist(dims, links, direction):
    """multiply the links in that direction that leave the lattice by the reflection R1 (direction 0: none)"""
    out = dict(links)
    if direction:
        for (x, mu), w in links.items():
            if mu == direction and x[mu - 1] == dims[mu - 1] - 1:
                out[(x, mu)] = reflect_first(w)
    return out


def random_field(rng, dims, r, size, direction):
    """rotations of that size, twisted in a direction, after a gauge transformation with reflections"""
    d = len(dims)
    if r == 1:
        links = {(x, mu): [[1.0]] for x in so3.points(dims) for mu in range(1, d + 1)}
        g = {x: [[rng.choice((-1.0, 1.0))]] for x in so3.points(dims)}
    else:
        links = {(x, mu): sw.random_rotation(rng, r, size) for x in so3.points(dims) for mu in range(1, d + 1)}
        g = sw.random_gauge(rng, dims, r)
    return transform(dims, twist(dims, links, direction), g)


def sum_flux(dims, links, linksp):
    """z~ of the lifts u(w) u'(w'), and the smallest |Re tr| / dim"""
    return lifted_flux(dims, {key: sum_lift(links[key], linksp[key]) for key in links})


# ---- the fields of the tests ---------------------------------------------

def rotation2(t):
    return [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]


def test_field2(dims, phase, direction, parity, ga):
    """an O(2) field on a lattice with two or three directions: rotations, twisted in one direction, after a
    gauge transformation by rotations by ga[0] + ga[1] x1 + ga[2] x2 + ga[3] x3, and by a reflection where
    parity(x) is odd"""
    d = len(dims)
    third = lambda x: x[2] if d > 2 else 0
    links = {(x, mu): rotation2(0.5 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.9 * third(x) + 0.7 * mu + phase))
             for x in so3.points(dims) for mu in range(1, d + 1)}
    g = {}
    for x in so3.points(dims):
        m = rotation2(ga[0] + ga[1] * x[0] + ga[2] * x[1] + ga[3] * third(x))
        g[x] = reflect_first(m) if parity(x) % 2 else m
    return transform(dims, twist(dims, links, direction), g)


def test_field3(dims, direction, parity, ga):
    """an O(3) field on a lattice with three directions, made in the same way"""
    links = {(x, mu): so3.rotation(0.5 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.9 * x[2] + 0.7 * mu),
                                   (math.cos(x[0] + mu), math.sin(2 * x[1] + mu), 0.5 + 0.2 * x[2]))
             for x in so3.points(dims) for mu in (1, 2, 3)}
    g = {}
    for x in so3.points(dims):
        m = so3.rotation(ga[0] + ga[1] * x[0] + ga[2] * x[1] + ga[3] * x[2], (1.0, x[0] + 1.0, x[1] - 1.5 + 0.5 * x[2]))
        g[x] = reflect_first(m) if parity(x) % 2 else m
    return transform(dims, twist(dims, links, direction), g)


def block_margin(links):
    """the smallest |tr u| / dim over the lifts of the links, without the reflection (0 at an eigenvalue -1)"""
    g = pin.gammas(len(next(iter(links.values()))))
    best = 1.0
    for w in links.values():
        u = spin_lift_in(reflect_first(w) if det_sign(w) else w, g)
        best = min(best, abs(trace(u).real) / len(u))
    return best


def main():
    rng = random.Random(59)

    # a. the lift
    worst_cover, worst_comm, count = 0.0, 0.0, 0
    for r, rp in itertools.product((1, 2, 3), repeat=2):
        g = pin.gammas(r + rp)
        dim = len(g[0])
        for _ in range(6):
            w = [[rng.choice((-1.0, 1.0))]] if r == 1 else pin.random_orthogonal(rng, r)
            wp = [[rng.choice((-1.0, 1.0))]] if rp == 1 else pin.random_orthogonal(rng, rp)
            s, sp = det_sign(w), det_sign(wp)
            u, up = lift_in(w, g[:r])[0], lift_in(wp, g[r:])[0]
            both = sum_lift(w, wp)
            total = direct_sum(w, wp)
            inv = dagger(both)
            for i in range(r + rp):
                lhs = matmul(matmul(both, g[i]), inv)
                rhs = [[(-1) ** (s + sp) * sum(g[j][a][b] * total[j][i] for j in range(r + rp)) for b in range(dim)]
                       for a in range(dim)]
                worst_cover = max(worst_cover, max(abs(lhs[a][b] - rhs[a][b]) for a in range(dim) for b in range(dim)))
            other = matmul(up, u)
            worst_comm = max(worst_comm, max(abs(both[a][b] - (-1) ** (s * sp) * other[a][b])
                                             for a in range(dim) for b in range(dim)))
            count += 1
    print("a. %d pairs, r, r' = 1, 2, 3: u~ covers the direct sum (largest deviation %.1e);" % (count, worst_cover))
    print("   u u' = (-1)^(s s') u' u (largest deviation %.1e)" % worst_comm)
    assert worst_cover < 1e-9 and worst_comm < 1e-9

    # b., c., d. random fields
    print("b.-d. random fields with reflections (lattice, r, r', twists; plaquettes; of them with s' cup s odd,")
    print("   with z~ = 1; then True for: z~ = z + z' + s' cup s; the other order = z + z' + s cup s';")
    print("   the difference = delta(s s'); random signs eta on the links change z~ by delta eta):")
    plaquettes = 0
    for dims, cases in (((4, 4), ((2, 2, 1, 2), (3, 2, 2, 1), (2, 3, 1, 1), (3, 3, 2, 2), (1, 2, 1, 2), (2, 1, 0, 2))),
                        ((3, 3, 3), ((2, 2, 1, 3), (3, 2, 2, 3), (1, 3, 3, 1)))):
        for r, rp, t, tp in cases:
            links = random_field(rng, dims, r, 0.5, t)
            linksp = random_field(rng, dims, rp, 0.5, tp)
            s, z, m1 = block_flux(dims, links)
            sp, zp, m2 = block_flux(dims, linksp)
            assert closed(dims, s) and closed(dims, sp)
            zt, m3 = sum_flux(dims, links, linksp)
            zo, m4 = sum_flux(dims, linksp, links)
            assert min(m1, m2, m3, m4) > 1e-3
            cup = cup11(dims, sp, s)
            cup_other = cup11(dims, s, sp)
            first = equal_mod2(zt, {key: z[key] + zp[key] + cup[key] for key in zt})
            second = equal_mod2(zo, {key: z[key] + zp[key] + cup_other[key] for key in zt})
            prod = delta1(dims, {key: s[key] * sp[key] for key in s})
            third = equal_mod2({key: zt[key] - zo[key] for key in zt}, prod)
            eta = {key: rng.randrange(2) for key in links}
            flipped, _ = lifted_flux(dims, {key: scale(sum_lift(links[key], linksp[key]), (-1) ** eta[key])
                                           for key in links})
            d_eta = delta1(dims, eta)
            fourth = equal_mod2(flipped, {key: zt[key] + d_eta[key] for key in zt})
            print("   %s, %d, %d, (%d, %d); %d; %d, %d; %s, %s, %s, %s"
                  % ("x".join(str(n) for n in dims), r, rp, t, tp, len(zt), sum(v % 2 for v in cup.values()),
                     sum(zt.values()), first, second, third, fourth))
            assert first and second and third and fourth
            plaquettes += len(zt)
    print("   (%d plaquettes in all)" % plaquettes)

    # e. the lift of the paper after a generic gauge transformation
    print("e. the lift of the paper for g (w + w') g^T, g generic in O(r + r') with reflections (lattice, r, r';")
    print("   links with eta = 1; True for: its z = z~ + delta eta; sum of z, of z~, mod 2):")
    for dims, r, rp, t, tp in (((4, 4), 2, 2, 1, 2), ((4, 4), 3, 2, 2, 1), ((3, 3, 3), 2, 2, 1, 3)):
        links = random_field(rng, dims, r, 0.5, t)
        linksp = random_field(rng, dims, rp, 0.5, tp)
        zt, _ = sum_flux(dims, links, linksp)
        gauge = sw.random_gauge(rng, dims, r + rp)
        total = {key: direct_sum(links[key], linksp[key]) for key in links}
        moved = transform(dims, total, gauge)
        lifted_gauge = {x: pin.pin_lift(m)[0] for x, m in gauge.items()}
        eta, worst = {}, 0.0
        standard = {}
        for (x, mu), w in moved.items():
            standard[(x, mu)] = pin.pin_lift(real(w))[0]
            carried = matmul(matmul(lifted_gauge[x], sum_lift(links[(x, mu)], linksp[(x, mu)])),
                             dagger(lifted_gauge[so3.shift(x, mu, dims)]))
            overlap = trace(matmul(dagger(carried), standard[(x, mu)])).real / len(carried)
            worst = max(worst, abs(abs(overlap) - 1))
            eta[(x, mu)] = 0 if overlap > 0 else 1
        zs, margin = lifted_flux(dims, standard)
        d_eta = delta1(dims, eta)
        ok = equal_mod2(zs, {key: zt[key] + d_eta[key] for key in zt})
        _, z_sw, _, _ = sw.flux(dims, {key: real(w) for key, w in moved.items()})
        assert z_sw == zs and worst < 1e-9 and margin > 1e-3
        print("   %s, %d, %d; %d of %d; %s; %d, %d"
              % ("x".join(str(n) for n in dims), r, rp, sum(eta.values()), len(eta), ok,
                 sum(zs.values()) % 2, sum(zt.values()) % 2))
        assert ok

    # f. two line bundles
    dims = (4, 4)
    l1 = twist(dims, {(x, mu): [[1.0]] for x in so3.points(dims) for mu in (1, 2)}, 1)
    l2 = twist(dims, {(x, mu): [[1.0]] for x in so3.points(dims) for mu in (1, 2)}, 2)
    s, z, _ = block_flux(dims, l1)
    sp, zp, _ = block_flux(dims, l2)
    zt, _ = sum_flux(dims, l1, l2)
    zo, _ = sum_flux(dims, l2, l1)
    cup = cup11(dims, sp, s)
    assert not any(z.values()) and not any(zp.values())
    assert all(zt[key] == cup[key] % 2 for key in zt)
    print("f. the two Moebius bundles on 4 x 4 (r = r' = 1): z = z' = 0, z~ = s' cup s on every plaquette;")
    print("   z~ by rows of x1: %s" % [[zt[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    print("   in the other order: %s" % [[zo[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    same = sum_flux(dims, l1, l1)[0]
    print("   twice the same bundle: sum of z~ = %d" % sum(same.values()))
    assert sum(zt.values()) == 1 and sum(zo.values()) == 1 and sum(same.values()) % 2 == 0

    # g. the numbers of the tests
    print("g. the numbers of the tests:")

    def report(dims, a, b):
        s, z, m1 = block_flux(dims, a)
        sp, zp, m2 = block_flux(dims, b)
        zt, m3 = sum_flux(dims, a, b)
        zo, m4 = sum_flux(dims, b, a)
        cup, cup_other = cup11(dims, sp, s), cup11(dims, s, sp)
        assert closed(dims, s) and closed(dims, sp)
        assert equal_mod2(zt, {key: z[key] + zp[key] + cup[key] for key in zt})
        assert equal_mod2(zo, {key: z[key] + zp[key] + cup_other[key] for key in zt})
        assert equal_mod2({key: zt[key] - zo[key] for key in zt}, delta1(dims, {key: s[key] * sp[key] for key in s}))
        assert sw.flux(dims, a)[1] == z and sw.flux(dims, b)[1] == zp     # the lifts of pinflux_reference.py
        margins = (m1, m2, m3, m4, block_margin(a), block_margin(b))
        assert min(margins) > 0.3
        print("      smallest |Re tr| / dim on the plaquettes: %.3f, %.3f, %.3f, %.3f; on the links: %.3f, %.3f" % margins)
        print("      plaquettes with s' cup s odd: %d; with s cup s' odd: %d; where z~ and the other order differ: %d"
              % (sum(v % 2 for v in cup.values()), sum(v % 2 for v in cup_other.values()),
                 sum((zt[key] - zo[key]) % 2 for key in zt)))
        print("      sums of z, z', z~, the other order: %d, %d, %d, %d"
              % (sum(z.values()), sum(zp.values()), sum(zt.values()), sum(zo.values())))
        return s, sp, zt, zo

    dims = (4, 4)
    e1 = test_field2(dims, 0.0, 1, lambda x: x[1], (0.3, 0.1, -0.2, 0.1))
    e2 = test_field2(dims, 0.8, 2, lambda x: x[0] * x[1] + x[1], (0.2, 0.15, -0.1, 0.05))
    print("   two O(2) fields on 4 x 4, twisted in the directions 1 and 2:")
    s, sp, zt, zo = report(dims, e1, e2)
    print("      sums of s around the two directions: %s and %s"
          % ([sum(s[((i, 0), 1)] for i in range(4)) % 2, sum(s[((0, j), 2)] for j in range(4)) % 2],
             [sum(sp[((i, 0), 1)] for i in range(4)) % 2, sum(sp[((0, j), 2)] for j in range(4)) % 2]))
    eta = {key: 0 for key in e1}
    eta[((1, 1), 1)] = eta[((2, 3), 2)] = 1
    flipped, _ = lifted_flux(dims, {key: scale(sum_lift(e1[key], e2[key]), (-1) ** eta[key]) for key in e1})
    print("      after changing the sign of the lifts on the links (1, 1; 1) and (2, 3; 2): z~ changes on %s"
          % sorted(key[0] for key in zt if flipped[key] != zt[key]))
    assert equal_mod2(flipped, {key: zt[key] + delta1(dims, eta)[key] for key in zt})

    dims = (3, 3, 3)
    f1 = test_field3(dims, 1, lambda x: x[1] + x[0] * x[2], (0.2, 0.15, -0.2, 0.1))
    f2 = test_field2(dims, 0.8, 3, lambda x: x[0] * x[1] + x[2], (0.2, 0.15, -0.1, 0.05))
    print("   an O(3) and an O(2) field on 3 x 3 x 3, twisted in the directions 1 and 3:")
    report(dims, f1, f2)

    g = pin.gammas(2)
    for w, wp, name in (([[-1.0]], [[1.0]], "gamma_1"), ([[1.0]], [[-1.0]], "gamma_2"), ([[-1.0]], [[-1.0]], "gamma_1 gamma_2")):
        u = sum_lift(w, wp)
        expected = {"gamma_1": g[0], "gamma_2": g[1], "gamma_1 gamma_2": matmul(g[0], g[1])}[name]
        assert max(abs(u[a][b] - expected[a][b]) for a in range(2) for b in range(2)) < 1e-12
    print("   r = r' = 1: the lifts of (-1, 1), (1, -1), (-1, -1) are gamma_1, gamma_2, gamma_1 gamma_2 = %s"
          % [[complex(round(t.real), round(t.imag)) for t in row] for row in matmul(g[0], g[1])])
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
