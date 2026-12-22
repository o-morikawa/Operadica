"""
Reference for the Z_2 2-cochain of an SO(3) lattice gauge field
(SO3SpinLift and SO3CenterFlux of Operadica`NonAbelian`): the case r = 3,
orientable, of the discrete second Stiefel-Whitney class of Shiozaki and
Chen, arXiv:2412.18796, Eqs. (13)-(15), on a periodic square or cubic
lattice.

A link variable is R in SO(3) with a rotation angle below pi.  Its lift
u(R) is the element of SU(2) over R with positive trace (the logarithm with
angles in (-pi, pi) of the paper).  For a plaquette with the links
1, 2, 3, 4 around it,

    W~ = u(R1) u(R2) u(R3)^-1 u(R4)^-1,     z = 0 if Re tr W~ > 0, 1 if < 0:

W~ is +u(W) or -u(W) for the SO(3) plaquette W.  z is a 2-cochain with
values in Z_2, as the integer n of the Villain form is for U(1).

Elements of SU(2) are unit quaternions (a, b, c, d) here.

Checked here:
 a. the lift: it covers R, has a > 0, and u(R^T) = u(R)^-1 (Eq. (11));
 b. rotations about one axis: z is the integer n of the U(1) field mod 2,
    where the sum of the four angles in (-pi, pi) is the plaquette angle in
    (-pi, pi) plus 2 pi n;
 c. a gauge transformation R(x, mu) -> g(x) R(x, mu) g(x + mu)^T changes z
    by the coboundary of eta, where (-1)^eta compares u(g R g'^T) with
    u(g) u(R) u(g')^-1 on each link (Eq. (19)); the sum of z over the
    two-torus does not change;
 d. the uniform flux c on the two-torus (rotations about one axis, the
    't Hooft twist): the sum of z is c mod 2, also after a random gauge
    transformation;
 e. three dimensions: delta z = 0 mod 2 on every cube for a smooth field;
    for random links there are cubes with delta z = 1 (Z_2 monopoles), an
    even number of them;
 f. the numbers of the tests.

Run:  python3 reference/so3flux_reference.py      (about a second)
"""

import itertools
import math
import random
import sys


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def qinv(q):
    return (q[0], -q[1], -q[2], -q[3])


def rotation(theta, axis):
    """the rotation by theta about the axis (counterclockwise): RotationMatrix[theta, axis]"""
    norm = math.sqrt(sum(t * t for t in axis))
    n = [t / norm for t in axis]
    c, s = math.cos(theta), math.sin(theta)
    cross = [[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]]
    return [[c * (i == j) + s * cross[i][j] + (1 - c) * n[i] * n[j] for j in range(3)] for i in range(3)]


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(a):
    return [[a[j][i] for j in range(3)] for i in range(3)]


def lift(r):
    a = math.sqrt(1 + r[0][0] + r[1][1] + r[2][2]) / 2
    return (a, (r[2][1] - r[1][2]) / (4 * a), (r[0][2] - r[2][0]) / (4 * a), (r[1][0] - r[0][1]) / (4 * a))


def cover(q):
    """the rotation x -> q x q^-1"""
    a, v = q[0], q[1:]
    eps = lambda i, j, k: (i - j) * (j - k) * (k - i) / 2
    return [[(a * a - sum(t * t for t in v)) * (i == j) + 2 * v[i] * v[j]
             - 2 * a * sum(eps(i, j, k) * v[k] for k in range(3)) for j in range(3)] for i in range(3)]


def points(dims):
    return list(itertools.product(*[range(n) for n in dims]))


def shift(x, mu, dims):
    y = list(x)
    y[mu - 1] = (y[mu - 1] + 1) % dims[mu - 1]
    return tuple(y)


def loop(dims, links, x, mu, nu):
    u = lambda y, d: lift(links[(y, d)])
    return qmul(qmul(u(x, mu), u(shift(x, mu, dims), nu)), qmul(qinv(u(shift(x, nu, dims), mu)), qinv(u(x, nu))))


def flux(dims, links):
    """z: {(x, (mu, nu)): 0 or 1}, and the smallest |Re W~|"""
    z, margin = {}, 1.0
    for x in points(dims):
        for mu, nu in itertools.combinations(range(1, len(dims) + 1), 2):
            w = loop(dims, links, x, mu, nu)
            z[(x, (mu, nu))] = 0 if w[0] > 0 else 1
            margin = min(margin, abs(w[0]))
    return z, margin


def transform(dims, links, g):
    return {(x, mu): matmul(matmul(g[x], r), transpose(g[shift(x, mu, dims)])) for (x, mu), r in links.items()}


def random_rotation(rng, size=math.pi):
    return rotation(rng.uniform(-size, size) * 0.999, [rng.gauss(0, 1) for _ in range(3)])


def uniform(dims, c):
    l1, l2 = dims
    links = {}
    for x in points(dims):
        links[(x, 1)] = rotation(-2 * math.pi * c * x[1] / (l1 * l2), (0, 0, 1))
        links[(x, 2)] = rotation(2 * math.pi * c * x[0] / l1 if x[1] == l2 - 1 else 0.0, (0, 0, 1))
    return links


def test_field(dims):
    return {(x, mu): rotation(2.5 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.7 * mu),
                              (math.cos(x[0] + mu), math.sin(2 * x[1] + mu), 0.5))
            for x in points(dims) for mu in (1, 2)}


def test_gauge(dims):
    return {x: rotation(1.1 + 0.7 * x[0] - 0.4 * x[1], (1.0, x[0] + 1.0, x[1] - 1.5)) for x in points(dims)}


def main():
    rng = random.Random(7)
    worst = 0.0
    for _ in range(200):
        r = random_rotation(rng)
        q = lift(r)
        back = cover(q)
        worst = max(worst, max(abs(back[i][j] - r[i][j]) for i in range(3) for j in range(3)))
        worst = max(worst, max(abs(s + t) for s, t in zip(lift(transpose(r))[1:], q[1:])))
        assert q[0] > 0
    print("a. the lift covers R and u(R^T) = u(R)^-1: largest difference %.2e" % worst)
    assert worst < 1e-8                 # angles up to 0.999 pi: the lift loses digits near pi

    dims = (6, 6)
    angles = {(x, mu): rng.uniform(-3.1, 3.1) for x in points(dims) for mu in (1, 2)}
    links = {key: rotation(t, (0, 0, 1)) for key, t in angles.items()}
    z, _ = flux(dims, links)
    for x in points(dims):
        total = angles[(x, 1)] + angles[(shift(x, 1, dims), 2)] - angles[(shift(x, 2, dims), 1)] - angles[(x, 2)]
        assert z[(x, (1, 2))] == round(total / (2 * math.pi)) % 2
    print("b. rotations about one axis: z = n mod 2 on all %d plaquettes (%d of them 1)" % (len(z), sum(z.values())))

    links = {(x, mu): random_rotation(rng, 2.0) for x in points(dims) for mu in (1, 2)}
    g = {x: random_rotation(rng) for x in points(dims)}
    new = transform(dims, links, g)
    z0, z1 = flux(dims, links)[0], flux(dims, new)[0]
    eta = {}
    for (x, mu), r in links.items():
        a, b = lift(new[(x, mu)]), qmul(qmul(lift(g[x]), lift(r)), qinv(lift(g[shift(x, mu, dims)])))
        eta[(x, mu)] = 0 if sum(s * t for s, t in zip(a, b)) > 0 else 1
    changed = 0
    for x in points(dims):
        d_eta = eta[(x, 1)] + eta[(shift(x, 1, dims), 2)] + eta[(shift(x, 2, dims), 1)] + eta[(x, 2)]
        assert (z1[(x, (1, 2))] - z0[(x, (1, 2))] - d_eta) % 2 == 0
        changed += z1[(x, (1, 2))] != z0[(x, (1, 2))]
    assert sum(z0.values()) % 2 == sum(z1.values()) % 2
    print("c. a gauge transformation: z changes on %d plaquettes, by the coboundary of eta; the sum mod 2 stays %d"
          % (changed, sum(z0.values()) % 2))

    dims = (5, 4)
    row = []
    for c in (1, 2, 3):
        links = uniform(dims, c)
        z, margin = flux(dims, links)
        g = {x: random_rotation(rng) for x in points(dims)}
        z2, _ = flux(dims, transform(dims, links, g))
        zt, _ = flux(dims, transform(dims, links, test_gauge(dims)))
        row.append((c, sum(z.values()), sum(z2.values()) % 2, sum(zt.values()), margin))
        assert sum(z.values()) % 2 == c % 2 == sum(z2.values()) % 2 == sum(zt.values()) % 2
    print("d. uniform flux c on 5 x 4: (c, sum of z, the same mod 2 after a random gauge transformation,")
    print("   the sum after the gauge transformation of the tests, smallest |Re W~|):")
    for item in row:
        print("   %d, %d, %d, %d, %.3f" % item)

    dims = (4, 4, 4)
    def cubes(z):
        count = 0
        for x in points(dims):
            tot = 0
            for mu, nu in ((1, 2), (1, 3), (2, 3)):
                rho = 6 - mu - nu
                tot += z[(x, (mu, nu))] + z[(shift(x, rho, dims), (mu, nu))]
            count += tot % 2
        return count
    g = {x: random_rotation(rng) for x in points(dims)}
    smooth = {(x, mu): random_rotation(rng, 0.3) for x in points(dims) for mu in (1, 2, 3)}
    smooth = transform(dims, smooth, g)
    rough = {(x, mu): random_rotation(rng) for x in points(dims) for mu in (1, 2, 3)}
    n_smooth, n_rough = cubes(flux(dims, smooth)[0]), cubes(flux(dims, rough)[0])
    print("e. 4^3: cubes with delta z = 1: %d for a smooth field (after a random gauge transformation), %d for random links"
          % (n_smooth, n_rough))
    assert n_smooth == 0 and n_rough > 0 and n_rough % 2 == 0

    dims = (4, 4)
    z, margin = flux(dims, test_field(dims))
    zg, margin2 = flux(dims, transform(dims, test_field(dims), test_gauge(dims)))
    print("f. the field of the tests on 4 x 4: z by rows of x1 (smallest |Re W~| = %.3f):" % margin)
    print("   %s" % [[z[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    print("   after the gauge transformation of the tests (smallest |Re W~| = %.3f):" % margin2)
    print("   %s" % [[zg[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    assert margin > 0.05 and margin2 > 0.05 and sum(z.values()) % 2 == sum(zg.values()) % 2
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
