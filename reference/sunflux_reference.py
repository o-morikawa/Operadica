"""
Reference for the Z_N 2-cochain of a PSU(N) = SU(N) / Z_N lattice gauge
field (SUNCenterFlux of Operadica`NonAbelian`): the extension of
so3flux_reference.py from SU(2) -> SO(3) to SU(N) -> PSU(N), the second
step of the stage 2 in the notes on the constructions of J.-Y. Chen
(the center flux of Mack and Petkova).

A link variable is an element of PSU(N), given by any U in U(N) over it
with a nonzero trace.  Its lift is

    lift(U) = V exp(-2 pi i m / N),   V = U / det(U)^(1/N),
    m = round(N arg(tr V) / (2 pi)),

so that lift(U) is in SU(N) and arg(tr lift(U)) lies between -pi / N and
pi / N.  The lift does not depend on the representative U.  For
a plaquette with the links 1, 2, 3, 4 around it,

    W~ = lift(U1) lift(U2) lift(U3)^-1 lift(U4)^-1,
    z = round(N arg(tr W~) / (2 pi)) mod N.

For N = 2 this is the z of so3flux_reference.py for the rotations
R_ij = tr(sigma_i U sigma_j U^-1) / 2.

Checked here:
 a. the lift is in SU(N), covers the same element of PSU(N), and does not
    change when U is multiplied by a phase;
 b. N = 2: z equals the z of so3flux_reference.py for the rotations of the
    links (6 x 6, random);
 c. N = 3: a gauge transformation changes z by the coboundary of a
    1-cochain eta mod 3, and the sum of z over the two-torus mod 3 does
    not change;
 d. N = 3: the uniform flux c on the two-torus in the direction
    T = diag(1, 1, -2) / 3 (exp(2 pi i T) is the element exp(2 pi i / 3) of
    the center): the sum of z is -c mod 3.  The sign is that of the integer
    n of the Villain form, (sum of the four angles) = (plaquette angle)
    + 2 pi n, whose sum over the torus is -c; z is n mod N;
 e. N = 3, three dimensions: the cubes where the coboundary of z is not 0
    mod 3 (Z_3 monopoles): none for a smooth field, some for random links,
    and their charges add up to 0 mod 3;
 f. the numbers of the tests.

Run:  python3 reference/sunflux_reference.py      (about a second)
"""

import cmath
import itertools
import math
import random
import sys

import so3flux_reference as so3

TWO_PI = 2 * math.pi


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def dagger(a):
    n = len(a)
    return [[a[j][i].conjugate() for j in range(n)] for i in range(n)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def det(a):
    n = len(a)
    if n == 1:
        return a[0][0]
    return sum((-1) ** j * a[0][j] * det([row[:j] + row[j + 1:] for row in a[1:]]) for j in range(n))


def scale(a, c):
    return [[c * t for t in row] for row in a]


def sector(value, n):
    """round(n arg(value) / (2 pi)) and the distance to the nearest boundary of the sector"""
    t = n * cmath.phase(value) / TWO_PI
    return round(t), 0.5 - abs(t - round(t))


def lift(u):
    n = len(u)
    v = scale(u, det(u) ** (-1.0 / n))
    m, _ = sector(trace(v), n)
    return scale(v, cmath.exp(-1j * TWO_PI * m / n))


def random_unitary(rng, n, size=1.0):
    """exp(i size H) for a random traceless hermitian H, by the series"""
    h = [[0j] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            if i == j:
                h[i][i] = complex(rng.gauss(0, 1))
            else:
                h[i][j] = complex(rng.gauss(0, 1), rng.gauss(0, 1))
                h[j][i] = h[i][j].conjugate()
    t = trace(h) / n
    a = [[1j * size * (h[i][j] - (t if i == j else 0)) / 64 for j in range(n)] for i in range(n)]
    term = [[1.0 * (i == j) for j in range(n)] for i in range(n)]
    out = [row[:] for row in term]
    for k in range(1, 25):
        term = scale(matmul(term, a), 1.0 / k)
        out = [[out[i][j] + term[i][j] for j in range(n)] for i in range(n)]
    for _ in range(6):
        out = matmul(out, out)
    return out


def flux(dims, links, n):
    """z: {(x, (mu, nu)): 0, ..., n - 1}, and the smallest distance to a boundary of a sector"""
    lifts = {key: lift(u) for key, u in links.items()}
    margin = min(sector(trace(scale(u, det(u) ** (-1.0 / n))), n)[1] for u in links.values())
    z = {}
    for x in so3.points(dims):
        for mu, nu in itertools.combinations(range(1, len(dims) + 1), 2):
            w = matmul(matmul(lifts[(x, mu)], lifts[(so3.shift(x, mu, dims), nu)]),
                       matmul(dagger(lifts[(so3.shift(x, nu, dims), mu)]), dagger(lifts[(x, nu)])))
            m, d = sector(trace(w), n)
            z[(x, (mu, nu))] = m % n
            margin = min(margin, d)
    return z, margin


def transform(dims, links, g):
    return {(x, mu): matmul(matmul(g[x], u), dagger(g[so3.shift(x, mu, dims)])) for (x, mu), u in links.items()}


def adjoint(u):
    """R_ij = tr(sigma_i u sigma_j u^-1) / 2 for u in SU(2)"""
    sig = [[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
    return [[(trace(matmul(matmul(sig[i], u), matmul(sig[j], dagger(u)))) / 2).real for j in range(3)] for i in range(3)]


def uniform(dims, c):
    l1, l2 = dims
    def link(theta):
        return [[cmath.exp(1j * theta / 3), 0, 0], [0, cmath.exp(1j * theta / 3), 0], [0, 0, cmath.exp(-2j * theta / 3)]]
    links = {}
    for x in so3.points(dims):
        links[(x, 1)] = link(-TWO_PI * c * x[1] / (l1 * l2))
        links[(x, 2)] = link(TWO_PI * c * x[0] / l1 if x[1] == l2 - 1 else 0.0)
    return links


def test_matrix(a, b, c, d):
    """diag(e^(ia), e^(ib), e^(-i(a+b))) . G12(c) . G23(d)"""
    dm = [[cmath.exp(1j * a), 0, 0], [0, cmath.exp(1j * b), 0], [0, 0, cmath.exp(-1j * (a + b))]]
    g12 = [[math.cos(c), -math.sin(c), 0], [math.sin(c), math.cos(c), 0], [0, 0, 1]]
    g23 = [[1, 0, 0], [0, math.cos(d), -math.sin(d)], [0, math.sin(d), math.cos(d)]]
    return matmul(matmul(dm, g12), g23)


def test_field(dims):
    return {(x, mu): test_matrix(1.12 * math.sin(1.1 * x[0] + 0.6 * mu), 0.96 * math.cos(0.9 * x[1] + mu),
                                 0.64 * math.sin(x[0] + 2 * x[1] + mu), 0.56 * math.cos(1.7 * x[0] - x[1] + 0.3 * mu))
            for x in so3.points(dims) for mu in (1, 2)}


def test_gauge(dims):
    return {x: test_matrix(0.5 + 0.3 * x[0], 0.2 - 0.4 * x[1], 0.9 + 0.5 * x[0] * x[1], 1.3 - 0.6 * x[1]) for x in so3.points(dims)}


def main():
    rng = random.Random(11)
    worst = 0.0
    for n in (2, 3, 4):
        for _ in range(50):
            u = random_unitary(rng, n, 2.0)
            v = lift(u)
            w = lift(scale(u, cmath.exp(1j * rng.uniform(0, 7))))
            worst = max(worst, abs(det(v) - 1), max(abs(v[i][j] - w[i][j]) for i in range(n) for j in range(n)))
            ratio = [v[i][j] / u[i][j] for i in range(n) for j in range(n)]
            worst = max(worst, max(abs(r - ratio[0]) for r in ratio))
            assert abs(cmath.phase(trace(v))) <= math.pi / n + 1e-12
    print("a. the lift: largest deviation %.2e" % worst)
    assert worst < 1e-9

    dims = (6, 6)
    links = {(x, mu): random_unitary(rng, 2, 2.0) for x in so3.points(dims) for mu in (1, 2)}
    z2, _ = flux(dims, links, 2)
    zr, _ = so3.flux(dims, {key: adjoint(lift(u)) for key, u in links.items()})
    assert z2 == zr
    print("b. N = 2: equal to the z of the rotations on all %d plaquettes (%d of them 1)" % (len(z2), sum(z2.values())))

    links = {(x, mu): random_unitary(rng, 3, 1.5) for x in so3.points(dims) for mu in (1, 2)}
    g = {x: random_unitary(rng, 3, 2.0) for x in so3.points(dims)}
    new = transform(dims, links, g)
    z0, z1 = flux(dims, links, 3)[0], flux(dims, new, 3)[0]
    eta = {}
    for (x, mu), u in links.items():
        a = lift(new[(x, mu)])
        b = matmul(matmul(lift(g[x]), lift(u)), dagger(lift(g[so3.shift(x, mu, dims)])))
        eta[(x, mu)] = sector(trace(matmul(a, dagger(b))), 3)[0] % 3
    changed = 0
    for x in so3.points(dims):
        d_eta = eta[(x, 1)] + eta[(so3.shift(x, 1, dims), 2)] - eta[(so3.shift(x, 2, dims), 1)] - eta[(x, 2)]
        assert (z1[(x, (1, 2))] - z0[(x, (1, 2))] - d_eta) % 3 == 0
        changed += z1[(x, (1, 2))] != z0[(x, (1, 2))]
    assert sum(z0.values()) % 3 == sum(z1.values()) % 3
    print("c. N = 3: a gauge transformation changes z on %d plaquettes, by the coboundary of eta; the sum mod 3 stays %d"
          % (changed, sum(z0.values()) % 3))

    dims = (5, 4)
    row = []
    for c in (1, 2, 3, 4):
        z, margin = flux(dims, uniform(dims, c), 3)
        zt, _ = flux(dims, transform(dims, uniform(dims, c), test_gauge(dims)), 3)
        row.append((c, sum(z.values()), sum(zt.values())))
        assert sum(z.values()) % 3 == (-c) % 3 == sum(zt.values()) % 3 and margin > 0.05
    print("d. N = 3, uniform flux c on 5 x 4: (c, sum of z, sum of z after the gauge transformation of the tests): %s" % row)

    dims = (4, 4, 4)
    def monopoles(z):
        charges = []
        for x in so3.points(dims):
            tot = 0
            for (mu, nu), sign in (((1, 2), 1), ((1, 3), -1), ((2, 3), 1)):
                rho = 6 - mu - nu
                tot += sign * (z[(so3.shift(x, rho, dims), (mu, nu))] - z[(x, (mu, nu))])
            if tot % 3:
                charges.append(tot % 3)
        return charges
    g = {x: random_unitary(rng, 3, 2.0) for x in so3.points(dims)}
    smooth = transform(dims, {(x, mu): random_unitary(rng, 3, 0.15) for x in so3.points(dims) for mu in (1, 2, 3)}, g)
    rough = {(x, mu): random_unitary(rng, 3, 2.0) for x in so3.points(dims) for mu in (1, 2, 3)}
    c_smooth, c_rough = monopoles(flux(dims, smooth, 3)[0]), monopoles(flux(dims, rough, 3)[0])
    print("e. N = 3, 4^3: %d monopoles for a smooth field, %d for random links (sum of the charges mod 3: %d)"
          % (len(c_smooth), len(c_rough), sum(c_rough) % 3))
    assert not c_smooth and c_rough and sum(c_rough) % 3 == 0

    dims = (4, 4)
    z, margin = flux(dims, test_field(dims), 3)
    zg, margin2 = flux(dims, transform(dims, test_field(dims), test_gauge(dims)), 3)
    print("f. N = 3, the field of the tests on 4 x 4: z by rows of x1 (smallest margin %.3f):" % margin)
    print("   %s" % [[z[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    print("   after the gauge transformation of the tests (smallest margin %.3f):" % margin2)
    print("   %s" % [[zg[((i, j), (1, 2))] for j in range(4)] for i in range(4)])
    assert margin > 0.02 and margin2 > 0.02 and sum(z.values()) % 3 == sum(zg.values()) % 3
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
