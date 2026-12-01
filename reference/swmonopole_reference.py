"""
Reference for the Z_2 monopoles of an O(r) lattice gauge field, the bound
on the plaquettes under which there are none, and the cochain of the third
integral Stiefel-Whitney class (PlaquetteAngle, StiefelWhitneyAdmissibleQ,
CenterMonopoles and BocksteinCochain of Operadica`NonAbelian`).

The paper.  Shiozaki and Chen, arXiv:2412.18796, Sec. II D: "when the
lattice is sufficiently fine" the 2-cochain z of Eqs. (13)-(15), (24), (25)
satisfies delta z = 0 mod 2; then, with the lift Z of z with the values 0
and 1, delta Z / 2 is an integer cochain, and its class is the third
integral Stiefel-Whitney class W_3.  The paper gives no bound for
"sufficiently fine".

What is expected (written before the numbers were computed).

 1. For a cube with the links lifted to Pin+(r), the six lifted plaquette
    loops W~, each carried to one corner, multiply to 1 in a suitable order
    (an identity in the free group of the twelve edges).  With
    W~ = (-1)^z u(W), u(W) the lift with positive trace of the holonomy W in
    SO(r), this gives

        (-1)^(delta z on the cube) = product of the six u(W), carried to
                                     one corner.

    So delta z mod 2 on a cube depends only on the six holonomies, not on
    the lifts of the links, and does not change under gauge transformations.

 2. The bound (derived here; it is not in the paper).  Let theta_a be the
    angles of W in its planes of rotation, each in (-pi, pi).  In the
    bi-invariant metric of Spin(r) in which a rotation by t in one plane
    has the length |t|, u(W) is at the distance sqrt(sum of theta_a^2) from
    1, and -1 is at the distance 2 pi.  By the triangle inequality, if the
    six distances add up to less than 2 pi, the product in 1. is 1 and not
    -1: delta z = 0 mod 2 on the cube.  With

        Theta(W) = 2 arcsin(sqrt(r - tr W) / 2)       (r - tr W <= 4)

    one has sqrt(sum of theta_a^2) <= Theta(W), with equality for a
    rotation in one plane (r - tr W = 4 sum of sin^2(theta_a / 2), and
    t -> (2 arcsin sqrt t)^2 is convex and vanishes at 0).  So:

        sum of Theta over the six faces < 2 pi   =>   delta z = 0 mod 2,

    in particular when tr W > r - 1 (Theta < pi / 3) on the six faces.
    (Where r - tr W > 4 the code puts Theta = pi.  The statement stays
    true: an element of Spin(r) at a distance below pi from 1 has a positive
    trace, so when the other five distances add up to less than pi, the six
    lifts with positive trace cannot multiply to -1.)  A holonomy with
    determinant -1 has tr W <= r - 2, so tr W > r - 1 on all plaquettes
    also gives delta s = 0 mod 2.
    For rotations about one axis Theta is the absolute value of the reduced
    plaquette angle, z is the integer n of the Villain form mod 2, and the
    bound is the admissibility bound pi / 3 of the U(1) field.

 3. The bound cannot be improved for one cube.  The U(1) field with the
    angle 5 a / 4 on the four links around the bottom face of a cube and
    a / 4 on the four links around its top face has the outward plaquette
    angles a on the top and on the four sides and -5 a on the bottom.  For
    pi / 5 < a < 2 pi / 5 the reduced angle of the bottom is 2 pi - 5 a: the
    cube has a monopole and the six angles add up to exactly 2 pi.  At
    a = pi / 3 all six are pi / 3.

 4. On the periodic lattice delta Z / 2 is the coboundary of an integer
    cochain (the integer cohomology of a torus has no torsion), so its sum
    over a three-torus is 0: W_3 is trivial there, and the function gives a
    cochain, not a new invariant.

Checked here:
 a. 1.: the product of the six lifted loops is 1, and the product of the
    six lifts with positive trace is (-1)^(delta z), for r = 2, ..., 5 and
    random links in O(r) with delta s = 0;
 b. 2.: random fields of several sizes on 4^3 for r = 2, ..., 5: no cube
    with the sum of Theta below 2 pi has a monopole; the smallest sum on a
    cube with a monopole (for r = 2 it is exactly 2 pi whenever the six
    reduced angles of a cube with a monopole have one sign, so the
    comparison is made with a tolerance);
 c. 2., a search: on one cube, starting from a monopole, random steps that
    lower the sum of Theta while keeping the monopole do not get below 2 pi
    (r = 3 and r = 4);
 d. gauge transformations in O(r), with reflections: Theta does not change,
    the cubes with a monopole do not change;
 e. rotations about one axis (r = 2): Theta is the absolute value of the
    reduced plaquette angle, and delta z = delta n mod 2 on every cube;
 f. 3.: the field of one cube for a / pi = 0.05, 0.18, 0.22 and 1.001 / 3,
    in SO(3) after a gauge transformation and in O(2) after a gauge
    transformation with reflections;
 g. 4.: delta Z / 2 for a field with tr W > r - 1, after a gauge
    transformation with large angles (which makes z = 1 on some
    plaquettes): an integer on every cube, not 0 on some, with the sum 0;
 h. the numbers of the tests: Theta of the uniform flux on the two-torus
    and of a reflected link; delta z and delta Z / n of two cochains given
    by hand.

Run:  python3 reference/swmonopole_reference.py      (about 20 seconds)
"""

import itertools
import math
import random
import sys

import so3flux_reference as so3
import pinflux_reference as pin
from sunflux_reference import matmul, dagger, trace

PI = math.pi
TOL = 1e-9          # "below 2 pi" means below 2 pi (1 - TOL): for r = 2 the sum is exactly 2 pi on some cubes


def transpose(m):
    return [[m[j][i] for j in range(len(m))] for i in range(len(m))]


def identity(n):
    return [[1.0 * (i == j) for j in range(n)] for i in range(n)]


def planes(dims):
    return list(itertools.combinations(range(1, len(dims) + 1), 2))


def theta(w):
    """2 arcsin(min(1, sqrt(r - tr w) / 2)), with r - tr w computed as |w - 1|^2 / 2 (no cancellation near 1)"""
    r = len(w)
    norm2 = sum((w[i][j] - (i == j)) ** 2 for i in range(r) for j in range(r))
    return 2 * math.asin(min(1.0, math.sqrt(norm2 / 8)))


def plaquette(dims, links, lifted, x, mu, nu):
    """z (None where delta s is odd), Theta and |tr W~| / dim of one plaquette; lifted[key] = pin.pin_lift(links[key])"""
    a, b = (x, mu), (so3.shift(x, mu, dims), nu)
    c, d = (so3.shift(x, nu, dims), mu), (x, nu)
    hol = matmul(matmul(links[a], links[b]), matmul(transpose(links[c]), transpose(links[d])))
    if (lifted[a][1] + lifted[b][1] + lifted[c][1] + lifted[d][1]) % 2:
        return None, theta(hol), None
    w = matmul(matmul(lifted[a][0], lifted[b][0]), matmul(dagger(lifted[c][0]), dagger(lifted[d][0])))
    t = trace(w).real / len(w)
    return (0 if t > 0 else 1), theta(hol), abs(t)


def flux(dims, links):
    """s on the links; z (None where delta s is odd), Theta and |tr W~| / dim on the plaquettes"""
    lifted = {key: pin.pin_lift(w) for key, w in links.items()}
    s = {key: v[1] for key, v in lifted.items()}
    z, angle, margin = {}, {}, {}
    for x in so3.points(dims):
        for mu, nu in planes(dims):
            z[(x, (mu, nu))], angle[(x, (mu, nu))], t = plaquette(dims, links, lifted, x, mu, nu)
            if t is not None:
                margin[(x, (mu, nu))] = t
    return s, z, angle, margin


def cubes(dims):
    return [(x, tri) for x in so3.points(dims) for tri in itertools.combinations(range(1, len(dims) + 1), 3)]


def faces(dims, x, tri):
    """the six faces of a cube with their signs in the coboundary"""
    out = []
    for k in range(3):
        rest = tuple(t for i, t in enumerate(tri) if i != k)
        sign = (-1) ** k
        out.append((sign, (so3.shift(x, tri[k], dims), rest)))
        out.append((-sign, (x, rest)))
    return out


def coboundary(dims, z):
    """delta z on the cubes (the convention of Coboundary of Operadica`Lattice`)"""
    return {(x, tri): sum(sign * z[face] for sign, face in faces(dims, x, tri)) for x, tri in cubes(dims)}


def angle_sum(dims, angle, x, tri):
    return sum(angle[face] for _, face in faces(dims, x, tri))


def transform(dims, links, g):
    return {(x, mu): matmul(matmul(g[x], w), transpose(g[so3.shift(x, mu, dims)])) for (x, mu), w in links.items()}


def real(m):
    return [[t.real if isinstance(t, complex) else t for t in row] for row in m]


def random_rotation(rng, r, size):
    """a product of rotations by angles in (-size, size) in the coordinate planes"""
    q = identity(r)
    for i in range(r):
        for j in range(i + 1, r):
            t = rng.uniform(-size, size)
            g = identity(r)
            g[i][i], g[i][j], g[j][i], g[j][j] = math.cos(t), -math.sin(t), math.sin(t), math.cos(t)
            q = matmul(q, g)
    return real(q)


def random_gauge(rng, dims, r):
    return {x: pin.random_orthogonal(rng, r) for x in so3.points(dims)}


# ---- 1.: the six loops of a cube -----------------------------------------

def cube_identity(dims, links, x):
    """the product of the six lifted loops carried to x, and the product of
    their multiples with positive trace (both should be +1 or -1 times 1)"""
    lifted = {key: pin.pin_lift(w)[0] for key, w in links.items()}
    dim = len(next(iter(lifted.values())))

    def loop(y, mu, nu):
        return matmul(matmul(lifted[(y, mu)], lifted[(so3.shift(y, mu, dims), nu)]),
                      matmul(dagger(lifted[(so3.shift(y, nu, dims), mu)]), dagger(lifted[(y, nu)])))

    def far(mu, nu):
        rho = 6 - mu - nu
        tail = lifted[(x, rho)]
        return matmul(matmul(tail, loop(so3.shift(x, rho, dims), mu, nu)), dagger(tail))

    # P12 . [U2 P13(x+2) U2^-1] . P23 . [U3 P12(x+3) U3^-1]^-1 . P13^-1 . [U1 P23(x+1) U1^-1]^-1 = 1
    factors = [loop(x, 1, 2), far(1, 3), loop(x, 2, 3), dagger(far(1, 2)), dagger(loop(x, 1, 3)), dagger(far(2, 3))]
    full = [[1.0 * (i == j) for j in range(dim)] for i in range(dim)]
    positive = [[1.0 * (i == j) for j in range(dim)] for i in range(dim)]
    for f in factors:
        full = matmul(full, f)
        sign = 1.0 if trace(f).real > 0 else -1.0
        positive = matmul(positive, [[sign * t for t in row] for row in f])
    return full, positive


def deviation(m, sign):
    return max(abs(m[i][j] - sign * (i == j)) for i in range(len(m)) for j in range(len(m)))


# ---- 3.: the field of one cube -------------------------------------------

def cube_angles(dims, x0, a):
    """link angles: 5 a / 4 around the bottom face of the cube at x0, a / 4 around its top face"""
    ang = {(x, mu): 0.0 for x in so3.points(dims) for mu in (1, 2, 3)}
    for base, t in ((x0, 5 * a / 4), (so3.shift(x0, 3, dims), a / 4)):
        ang[(base, 1)] = t
        ang[(so3.shift(base, 1, dims), 2)] = t
        ang[(so3.shift(base, 2, dims), 1)] = -t
        ang[(base, 2)] = -t
    return ang


def rotation2(t):
    return [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]


def test_gauge3(dims):
    """the gauge transformation of the tests in SO(3)"""
    return {x: so3.rotation(0.5 + 0.3 * x[0] - 0.5 * x[1] + 0.2 * x[2], (1.0, x[0] + 1.0, x[1] - 1.5 + 0.5 * x[2]))
            for x in so3.points(dims)}


def test_gauge3_large(dims):
    """a gauge transformation in SO(3) with large angles: it changes z on some plaquettes"""
    return {x: so3.rotation(2.5 * math.sin(0.2 + 2.6 * x[0] + 0.5 * x[1] + 0.6 * x[2]),
                            (math.cos(x[0] + 0.3), math.sin(x[1] + 2 * x[2] + 0.5), 0.4 + 0.3 * x[2]))
            for x in so3.points(dims)}


def test_gauge2(dims):
    """the gauge transformation of the tests in O(2): a rotation, and a reflection where x1 + x2 x3 is odd"""
    out = {}
    for x in so3.points(dims):
        g = rotation2(0.3 + 0.2 * x[0] - 0.25 * x[1] - 0.3 * x[2])
        if (x[0] + x[1] * x[2]) % 2:
            g = [[-g[i][0], g[i][1]] for i in range(2)]
        out[x] = g
    return out


def test_smooth(dims):
    """the smooth field of the tests in SO(3), before the gauge transformation"""
    return {(x, mu): so3.rotation(0.3 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.9 * x[2] + 0.7 * mu),
                                  (math.cos(x[0] + mu), math.sin(2 * x[1] + mu), 0.5 + 0.2 * x[2]))
            for x in so3.points(dims) for mu in (1, 2, 3)}


def link_margin(links):
    """the smallest |tr u| / dim over the lifts of the links (0 at an eigenvalue -1)"""
    best = 1.0
    for w in links.values():
        r = len(w)
        s = 0 if pin.det(w).real > 0 else 1
        q = [[-w[i][j] if (s and j == 0) else w[i][j] for j in range(r)] for i in range(r)]
        u = pin.spin_lift(q)
        # the unnormalized sum is 2^r tr(u^-1) / dim times u; its size shows how far q is from an eigenvalue -1
        best = min(best, abs(trace(u).real) / len(u))
    return best


def monopoles(dims, z):
    return sorted((x, tri, v % 2) for (x, tri), v in coboundary(dims, z).items() if v % 2)


def main():
    rng = random.Random(58)

    # a. the identity of the six loops
    worst_full, worst_pos, count = 0.0, 0.0, 0
    for r in (2, 3, 4, 5):
        dims = (2, 2, 2)
        for _ in range(6):
            links = {(x, mu): random_rotation(rng, r, 1.2) for x in so3.points(dims) for mu in (1, 2, 3)}
            links = transform(dims, links, random_gauge(rng, dims, r))
            s, z, angle, margin = flux(dims, links)
            assert None not in z.values()
            dz = coboundary(dims, z)
            for x in so3.points(dims):
                full, positive = cube_identity(dims, links, x)
                worst_full = max(worst_full, deviation(full, 1.0))
                worst_pos = max(worst_pos, deviation(positive, (-1.0) ** dz[(x, (1, 2, 3))]))
                count += 1
    print("a. %d cubes, r = 2, ..., 5: the six lifted loops multiply to 1 (largest deviation %.1e);" % (count, worst_full))
    print("   the six lifts with positive trace multiply to (-1)^(delta z) (largest deviation %.1e)" % worst_pos)
    assert worst_full < 1e-9 and worst_pos < 1e-9

    # b. the bound on random fields
    dims = (4, 4, 4)
    print("b. random fields on 4^3 (r, size of the links, cubes, cubes with sum of Theta < 2 pi, of them with a")
    print("   monopole, cubes with a monopole, smallest sum of Theta / 2 pi on a cube with a monopole):")
    smallest_all = None
    for r, sizes in ((2, (0.4, 0.8, 1.6)), (3, (0.3, 0.6, 1.2)), (4, (0.2, 0.4, 0.8)), (5, (0.15, 0.3))):
        for size in sizes:
            links = {(x, mu): random_rotation(rng, r, size) for x in so3.points(dims) for mu in (1, 2, 3)}
            links = transform(dims, links, random_gauge(rng, dims, r))
            s, z, angle, margin = flux(dims, links)
            assert None not in z.values()
            dz = coboundary(dims, z)
            below = bad = mono = 0
            smallest = None
            for x, tri in cubes(dims):
                total = angle_sum(dims, angle, x, tri)
                odd = dz[(x, tri)] % 2
                mono += odd
                if total < 2 * PI * (1 - TOL):
                    below += 1
                    bad += odd
                if odd:
                    smallest = total if smallest is None else min(smallest, total)
            assert bad == 0 and mono % 2 == 0
            if smallest is not None:
                smallest_all = smallest if smallest_all is None else min(smallest_all, smallest)
            print("   %d, %.2f, %d, %d, %d, %d, %s"
                  % (r, size, len(cubes(dims)), below, bad, mono, "-" if smallest is None else "%.3f" % (smallest / (2 * PI))))
    assert smallest_all is not None and smallest_all >= 2 * PI * (1 - TOL)

    # c. a search on one cube
    print("c. one cube, a search for a monopole with a small sum of Theta (r, steps accepted, sum of Theta / 2 pi")
    print("   at the start and at the end):")
    dims = (2, 2, 2)
    origin = (0, 0, 0)
    cube_links = [((0, 0, 0), 1), ((1, 0, 0), 2), ((0, 1, 0), 1), ((0, 0, 0), 2),
                  ((0, 0, 1), 1), ((1, 0, 1), 2), ((0, 1, 1), 1), ((0, 0, 1), 2),
                  ((0, 0, 0), 3), ((1, 0, 0), 3), ((0, 1, 0), 3), ((1, 1, 0), 3)]
    six = [face for _, face in faces(dims, origin, (1, 2, 3))]

    def on_cube(links, lifted):
        """(delta z mod 2, sum of Theta, smallest |tr W~| / dim) on the cube at the origin"""
        rows = [plaquette(dims, links, lifted, x, pl[0], pl[1]) for x, pl in six]
        return sum(row[0] for row in rows) % 2, sum(row[1] for row in rows), min(row[2] for row in rows)

    for r, steps in ((3, 6000), (4, 6000)):
        while True:
            links = {(x, mu): identity(r) for x in so3.points(dims) for mu in (1, 2, 3)}
            for key in cube_links:
                links[key] = random_rotation(rng, r, 1.5)
            lifted = {key: pin.pin_lift(w) for key, w in links.items()}
            odd, start, _ = on_cube(links, lifted)
            if odd:
                break
        best, accepted = start, 0
        for step in range(steps):
            key = cube_links[rng.randrange(12)]
            old = links[key], lifted[key]
            links[key] = real(matmul(links[key], random_rotation(rng, r, 0.15 * (0.2 + rng.random()))))
            lifted[key] = pin.pin_lift(links[key])
            odd, total, smallest = on_cube(links, lifted)
            if odd and total < best and smallest > 1e-6:
                best, accepted = total, accepted + 1
            else:
                links[key], lifted[key] = old
        print("   %d, %d, %.4f, %.6f" % (r, accepted, start / (2 * PI), best / (2 * PI)))
        assert best >= 2 * PI * (1 - TOL)

    # d. gauge transformations with reflections
    dims = (3, 3, 3)
    worst, same = 0.0, True
    total_mono = 0
    for r in (2, 3, 4):
        links = {(x, mu): random_rotation(rng, r, 1.0) for x in so3.points(dims) for mu in (1, 2, 3)}
        s0, z0, angle0, _ = flux(dims, links)
        new = transform(dims, links, random_gauge(rng, dims, r))
        s1, z1, angle1, _ = flux(dims, new)
        assert None not in z1.values() and any(s1.values())
        worst = max(worst, max(abs(angle0[key] - angle1[key]) for key in angle0))
        same = same and monopoles(dims, z0) == monopoles(dims, z1)
        total_mono += len(monopoles(dims, z0))
    print("d. gauge transformations with reflections on 3^3, r = 2, 3, 4: Theta changes by at most %.1e;" % worst)
    print("   the %d cubes with a monopole are the same before and after: %s" % (total_mono, same))
    assert worst < 1e-9 and same and total_mono > 0

    # e. rotations about one axis
    dims = (4, 4, 4)
    ang = {(x, mu): rng.uniform(-3.0, 3.0) for x in so3.points(dims) for mu in (1, 2, 3)}
    links = {key: rotation2(t) for key, t in ang.items()}
    s, z, angle, margin = flux(dims, links)
    n, worst = {}, 0.0
    for x in so3.points(dims):
        for mu, nu in planes(dims):
            total = ang[(x, mu)] + ang[(so3.shift(x, mu, dims), nu)] - ang[(so3.shift(x, nu, dims), mu)] - ang[(x, nu)]
            n[(x, (mu, nu))] = round(total / (2 * PI))
            worst = max(worst, abs(abs(total - 2 * PI * n[(x, (mu, nu))]) - angle[(x, (mu, nu))]))
            assert z[(x, (mu, nu))] == n[(x, (mu, nu))] % 2
    dn, dz = coboundary(dims, n), coboundary(dims, z)
    assert all((dn[key] - dz[key]) % 2 == 0 for key in dn)
    print("e. r = 2 on 4^3: Theta is the absolute value of the reduced plaquette angle (largest difference %.1e);" % worst)
    print("   z = n mod 2; cubes with delta n not 0: %d, with delta n odd: %d, with delta z odd: %d"
          % (sum(1 for v in dn.values() if v), sum(v % 2 for v in dn.values()), sum(v % 2 for v in dz.values())))
    assert worst < 1e-9

    # f. the field of one cube
    dims = (3, 3, 3)
    x0 = (1, 1, 1)
    print("f. the field of one cube at (1, 1, 1) on 3^3 (a / pi; then, in SO(3) after the gauge transformation of the")
    print("   tests: sum of Theta / pi over its six faces, largest Theta / pi on them, largest Theta / pi on the")
    print("   lattice, cubes with a monopole; the same cubes in O(2) with reflections):")
    for a in (0.05 * PI, 0.18 * PI, 0.22 * PI, 1.001 * PI / 3):
        ang = cube_angles(dims, x0, a)
        links3 = transform(dims, {key: so3.rotation(t, (0, 0, 1)) for key, t in ang.items()}, test_gauge3(dims))
        links2 = transform(dims, {key: rotation2(t) for key, t in ang.items()}, test_gauge2(dims))
        s3, z3, angle3, margin3 = flux(dims, links3)
        s2, z2, angle2, margin2 = flux(dims, links2)
        assert None not in z3.values() and None not in z2.values() and any(s2.values()) and not any(s3.values())
        six = [angle3[face] for _, face in faces(dims, x0, (1, 2, 3))]
        m3, m2 = monopoles(dims, z3), monopoles(dims, z2)
        assert m3 == m2
        assert max(abs(angle3[key] - angle2[key]) for key in angle3) < 1e-12
        assert so3.flux(dims, links3)[0] == z3
        print("   %.6f: %.9f, %.6f, %.6f, %s" % (a / PI, sum(six) / PI, max(six) / PI, max(angle3.values()) / PI,
                                                [(x, v) for x, _, v in m3]))
        print("      smallest |tr W~| / dim: %.3f and %.3f; smallest |tr u| / dim on the links: %.3f and %.3f;"
              " tr W > r - 1 everywhere: %s"
              % (min(margin3.values()), min(margin2.values()), link_margin(links3), link_margin(links2),
                 max(angle3.values()) < PI / 3))
        expected = 10 * a if 5 * a < PI else 2 * PI
        assert abs(sum(six) - expected) < 1e-12
        assert (len(m3) == 2) == (5 * a > PI)
        assert min(margin3.values()) > 0.1 and min(margin2.values()) > 0.1
        assert link_margin(links3) > 0.5 and link_margin(links2) > 0.5

    # g. delta Z / 2
    links = transform(dims, test_smooth(dims), test_gauge3_large(dims))
    s, z, angle, margin = flux(dims, links)
    dz = coboundary(dims, z)
    assert max(angle.values()) < PI / 3 and all(v % 2 == 0 for v in dz.values())
    half = {key: v // 2 for key, v in dz.items()}
    nonzero = sorted((x, v) for (x, _), v in half.items() if v)
    print("g. the smooth field of the tests on 3^3 after a gauge transformation with large angles (largest")
    print("   Theta / pi = %.4f, smallest |tr W~| / dim = %.3f, smallest |tr u| / dim on the links = %.3f):"
          % (max(angle.values()) / PI, min(margin.values()), link_margin(links)))
    print("   %d plaquettes with z = 1; delta Z / 2 is an integer on every cube, with the sum %d, and not 0 on:"
          % (sum(z.values()), sum(half.values())))
    print("   %s" % nonzero)
    assert sum(half.values()) == 0 and nonzero and link_margin(links) > 0.1
    assert so3.flux(dims, links)[0] == z        # the lift of so3flux_reference.py gives the same z
    plain = flux(dims, transform(dims, test_smooth(dims), test_gauge3(dims)))[1]
    print("   (after the gauge transformation of f. the same field has %d plaquettes with z = 1)" % sum(plain.values()))

    # h. the numbers of the tests
    print("h. the numbers of the tests:")
    for c in (1, 2, 3, 4):
        links = so3.uniform((5, 4), c)
        vals = list(flux((5, 4), links)[2].values())
        moved = list(flux((5, 4), so3.transform((5, 4), links, so3.test_gauge((5, 4))))[2].values())
        target = 2 * PI * c / 20
        assert max(abs(v - target) for v in vals + moved) < 1e-12
        print("   uniform flux %d on 5 x 4, before and after the gauge transformation: Theta = 2 pi %d / 20 on every"
              " plaquette; below pi / 3: %s; below 0.39 pi: %s; below 0.41 pi: %s"
              % (c, c, target < PI / 3, target < 0.39 * PI, target < 0.41 * PI))
    small = (3, 3)
    links = {(x, mu): identity(2) for x in so3.points(small) for mu in (1, 2)}
    links[((1, 1), 1)] = [[-1.0, 0.0], [0.0, 1.0]]
    s, z, angle, _ = flux(small, links)
    print("   the links 1 on 3 x 3 in O(2), one of them diag(-1, 1): Theta / pi by rows of x1: %s; delta s odd on %d"
          % ([[round(angle[((i, j), (1, 2))] / PI, 9) for j in range(3)] for i in range(3)],
             sum(1 for v in z.values() if v is None)))

    def full(p, data):
        cells = [(x, pl) for x in so3.points(dims) for pl in itertools.combinations((1, 2, 3), p)]
        return {cell: data.get(cell, 0) for cell in cells}

    def delta1(eta):
        """the coboundary of a 1-cochain"""
        out = {}
        for x in so3.points(dims):
            for mu, nu in planes(dims):
                out[(x, (mu, nu))] = (eta[(so3.shift(x, mu, dims), (nu,))] - eta[(x, (nu,))]
                                      - eta[(so3.shift(x, nu, dims), (mu,))] + eta[(x, (mu,))])
        return out

    one = full(2, {((1, 1, 1), (1, 2)): 1})
    d_one = coboundary(dims, one)
    print("   z = 1 on the plaquette (1, 1, 1; 1 2) only: delta z not 0 on %s"
          % sorted((x, v) for (x, _), v in d_one.items() if v))
    print("      mod 2: %s; mod 3: %s" % (sorted((x, v % 2) for (x, _), v in d_one.items() if v % 2),
                                         sorted((x, v % 3) for (x, _), v in d_one.items() if v % 3)))
    eta = full(1, {((1, 1, 1), (3,)): 1})
    for n in (2, 3):
        lift = {key: v % n for key, v in delta1(eta).items()}
        d_lift = coboundary(dims, lift)
        assert all(v % n == 0 for v in d_lift.values())
        print("   eta = 1 on the link (1, 1, 1; 3) only, Z = delta eta mod %d with the values 0, ..., %d: Z not 0 on %s;"
              % (n, n - 1, sorted((x, pl, v) for (x, pl), v in lift.items() if v)))
        print("      delta Z / %d not 0 on %s, with the sum %d"
              % (n, sorted((x, v // n) for (x, _), v in d_lift.items() if v), sum(v // n for v in d_lift.values())))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
