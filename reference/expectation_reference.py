"""
Reference for the exact expectation values of the modified Villain theory as a
free field (VillainSelfEnergy, VillainFluxFactor, VillainExpectation,
RectangleSurface, VillainWilsonLoopExpectation of Operadica`Villain`).

The theory: a real p-cochain a and a closed integer (p+1)-cochain n on the
periodic lattice with the sides dims, with the weight exp(-(beta/2) |F|^2),
F = da - 2 pi n (monopoles are excluded: dn = 0).  The closed n are the
coboundaries plus the classes of the torus; the coboundaries are absorbed in a
(which becomes non-compact), and the class z contributes its harmonic
representative h_z (the constant z_S / L_S on the cells with the directions S,
L_S the product of the sides in S).  So F = da' - 2 pi h_z, the two parts are
orthogonal, and for every real (p+1)-cochain s

    < exp(i <s, F>) >  =  exp(-G(s) / (2 beta)) * prod_S theta_S,

    G(s) = |P_exact s|^2 = < d*s, (d*d)^+ d*s >,
    theta_S = sum_z exp(-2 pi^2 beta V z^2 / L_S^2) cos(2 pi z sigma_S / L_S) / (the same at sigma = 0),

with sigma_S the sum of s over the cells with the directions S and V the
number of sites.  For p = 1 and s the indicator of a surface, exp(i <s, F>) is
the Wilson loop of its boundary.

Checked here, with exact fractions:

 1. G(s) by the scalar Green function, component by component (the Hodge
    Laplacian of the periodic cubic lattice acts on each component as the
    scalar Laplacian), against the projection onto the exact cochains by
    linear algebra; degrees 1, 2, 3 and lattices with unequal sides;
 2. G(db) = |db|^2, G = 0 on closed-and-coclosed and on coexact cochains; in the
    top degree G(s) = sum s^2 - (sum s)^2 / V; the plaquette of a cubic lattice
    with equal sides has G = 2 (V - 1) / (d V);
 3. the harmonic representative: (the wall cochain of the class) - h_z is exact;

and with machine numbers:

 4. in two dimensions the formula agrees with the character expansion
    sum_m c_m^(V-A) c_(m+q)^A / sum_m c_m^V,  c_m = exp(-m^2 / (2 beta)).

Run:  python3 reference/expectation_reference.py      (about 30 seconds)
"""

import itertools
import math
import random
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns, classes


# --------------------------------------------------------------------------
# exact linear algebra
# --------------------------------------------------------------------------

def solve(mat, rhs):
    """a solution of mat x = rhs for a consistent, possibly singular system
    (free variables are set to 0); exact fractions"""
    n, m = len(mat), len(mat[0]) if mat else 0
    a = [[Fr(v) for v in row] + [Fr(r)] for row, r in zip(mat, rhs)]
    pivots, row = [], 0
    for col in range(m):
        piv = next((i for i in range(row, n) if a[i][col] != 0), None)
        if piv is None:
            continue
        a[row], a[piv] = a[piv], a[row]
        inv = 1 / a[row][col]
        a[row] = [v * inv for v in a[row]]
        for i in range(n):
            if i != row and a[i][col] != 0:
                f = a[i][col]
                a[i] = [u - f * v for u, v in zip(a[i], a[row])]
        pivots.append(col)
        row += 1
        if row == n:
            break
    assert all(a[i][m] == 0 for i in range(row, n)), "inconsistent system"
    x = [Fr(0)] * m
    for i, col in enumerate(pivots):
        x[col] = a[i][m]
    return x


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def self_energy_projection(lat, svec, p):
    """|P_exact s|^2 by the normal equations: s is a (p+1)-cochain (vector)"""
    cols = coboundary_columns(lat, p)                 # d of the basis p-cochains
    gram = [[dot(u, v) for v in cols] for u in cols]
    x = solve(gram, [dot(u, svec) for u in cols])
    proj = [sum(xi * col[r] for xi, col in zip(x, cols)) for r in range(len(svec))]
    return dot(svec, proj)


def self_energy(lat, svec, p):
    """VillainSelfEnergy: the current d*s and the scalar Green function with
    one site pinned, component by component"""
    vol = len(cells(lat, 0))
    if vol == 1:
        return Fr(0)
    current = [dot(col, svec) for col in coboundary_columns(lat, p)]
    comps = math.comb(lat.d, p)
    cols0 = coboundary_columns(lat, 0)
    lap = [[dot(u, v) for v in cols0] for u in cols0]
    pinned = [row[1:] for row in lap[1:]]
    tot = Fr(0)
    for t in range(comps):
        j = [current[site * comps + t] for site in range(vol)]
        assert sum(j) == 0
        x = [Fr(0)] + solve(pinned, j[1:])
        tot += dot(j, x)
    return tot


def vector(lat, s):
    return [s(x, S) for x, S in cells(lat, s.p)]


def rectangle(lat, q, mu, r, nu, t):
    """RectangleSurface times q: the vector on the 2-cells"""
    S = tuple(sorted((mu, nu)))
    count = {}
    for i in range(r):
        for j in range(t):
            x = [0] * lat.d
            x[mu - 1] = i % lat.dims[mu - 1]
            x[nu - 1] = j % lat.dims[nu - 1]
            count[(tuple(x), S)] = count.get((tuple(x), S), 0) + q
    return [count.get(c, 0) for c in cells(lat, 2)]


# --------------------------------------------------------------------------
# the flux sectors
# --------------------------------------------------------------------------

def theta_ratio(c, angle):
    """sum_z exp(-c z^2) cos(z angle) / sum_z exp(-c z^2); the terms beyond
    exp(-600) are dropped"""
    cut = int(math.sqrt(600.0 / c)) if c < 600 else 0
    num = sum(math.exp(-c * z * z) * math.cos(z * angle) for z in range(-cut, cut + 1))
    den = sum(math.exp(-c * z * z) for z in range(-cut, cut + 1))
    return num / den


def flux_factor(lat, beta, svec, p):
    """VillainFluxFactor"""
    vol = len(cells(lat, 0))
    cs = cells(lat, p + 1)
    out = 1.0
    for S in itertools.combinations(range(1, lat.d + 1), p + 1):
        area = 1
        for mu in S:
            area *= lat.dims[mu - 1]
        sigma = sum(v for v, c in zip(svec, cs) if c[1] == S)
        out *= theta_ratio(2 * math.pi ** 2 * beta * vol / area ** 2, 2 * math.pi * float(sigma) / area)
    return out


def expectation(lat, beta, svec, p):
    """VillainExpectation"""
    return math.exp(-float(self_energy(lat, svec, p)) / (2 * beta)) * flux_factor(lat, beta, svec, p)


def characters_2d(beta, q, area, vol, cut=8):
    """two dimensions: sum_m c_m^(V-A) c_(m+q)^A / sum_m c_m^V"""
    c = lambda m: math.exp(-m * m / (2.0 * beta))
    num = sum(c(m) ** (vol - area) * c(m + q) ** area for m in range(-cut, cut + 1))
    den = sum(c(m) ** vol for m in range(-cut, cut + 1))
    return num / den


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_green(rng):
    """1: the scalar Green function against the projection"""
    count = 0
    for dims, p in (((3, 4), 0), ((3, 4), 1), ((2, 5), 1), ((3, 3, 3), 1), ((2, 3, 4), 0), ((2, 3, 4), 1),
                    ((2, 3, 4), 2), ((2, 2, 3), 2), ((2, 2, 2, 2), 1)):
        lat = Torus(dims)
        for trial in range(2):
            svec = vector(lat, lat.random_cochain(p + 1, rng, bound=3))
            assert self_energy(lat, svec, p) == self_energy_projection(lat, svec, p)
            count += 1
    return count


def check_properties(rng):
    """2, 3"""
    for dims, p in (((3, 4), 1), ((2, 3, 4), 1), ((3, 3, 3), 1), ((2, 3, 4), 0), ((2, 3, 4), 2)):
        lat = Torus(dims)
        cols = coboundary_columns(lat, p)
        # G(db) = |db|^2
        b = [rng.randint(-2, 2) for _ in cols]
        db = [sum(bi * col[r] for bi, col in zip(b, cols)) for r in range(len(cells(lat, p + 1)))]
        assert self_energy(lat, db, p) == dot(db, db)
        # constants (harmonic): G = 0
        for S in itertools.combinations(range(1, lat.d + 1), p + 1):
            const = [1 if c[1] == S else 0 for c in cells(lat, p + 1)]
            assert self_energy(lat, const, p) == 0
        # coexact: s = d*(c), c a (p+2)-cochain  ->  G = 0
        if p + 2 <= lat.d:
            cols2 = coboundary_columns(lat, p + 1)
            c2 = [rng.randint(-2, 2) for _ in cells(lat, p + 2)]
            coexact = [dot(col, c2) for col in cols2]
            assert self_energy(lat, coexact, p) == 0
        # 3: the wall representative of a class minus the harmonic one is exact:
        #    G(wall - h) = |wall - h|^2
        vol = len(cells(lat, 0))
        for wall, S in zip(classes(lat, p + 1), itertools.combinations(range(1, lat.d + 1), p + 1)):
            area = 1
            for mu in S:
                area *= lat.dims[mu - 1]
            diff = [Fr(w) - (Fr(1, area) if c[1] == S else 0) for w, c in zip(wall, cells(lat, p + 1))]
            assert self_energy(lat, diff, p) == dot(diff, diff)
    # the top degree: G = sum s^2 - (sum s)^2 / V
    for dims in ((3, 4), (2, 3, 2)):
        lat = Torus(dims)
        p = lat.d - 1
        svec = vector(lat, lat.random_cochain(lat.d, rng, bound=4))
        assert self_energy(lat, svec, p) == dot(svec, svec) - Fr(sum(svec) ** 2, len(svec))
    # the plaquette of a lattice with equal sides: 2 (V - 1) / (d V)
    for dims in ((3, 3), (4, 4, 4), (3, 3, 3), (2, 2, 2, 2), (3, 3, 3, 3)):
        lat = Torus(dims)
        vol = len(cells(lat, 0))
        assert self_energy(lat, rectangle(lat, 1, 1, 1, 2, 1), 1) == Fr(2 * (vol - 1), lat.d * vol)
    return True


def check_two_dimensions():
    """4: the formula against the character expansion"""
    worst = 0.0
    for dims in ((3, 4), (4, 4), (2, 5)):
        lat = Torus(dims)
        vol = dims[0] * dims[1]
        for beta in (0.8, 2.0, 5.0):
            for q, r, t in ((1, 1, 1), (1, 2, 3), (2, 1, 2), (3, 2, 2), (1, dims[0], 1)):
                if r > dims[0] or t > dims[1]:
                    continue
                svec = rectangle(lat, q, 1, r, 2, t)
                worst = max(worst, abs(expectation(lat, beta, svec, 1) - characters_2d(beta, q, r * t, vol)))
    assert worst < 1e-12, worst
    return worst


# --------------------------------------------------------------------------
# the numbers of the tests of the package
# --------------------------------------------------------------------------

def test_numbers():
    out = {}
    lat = Torus((3, 4))
    out["3x4: G of the 1x1 and the 2x3 rectangle"] = [str(self_energy(lat, rectangle(lat, 1, 1, r, 2, t), 1))
                                                      for r, t in ((1, 1), (2, 3))]
    link = [1 if c == ((0, 0), (1,)) else 0 for c in cells(lat, 1)]
    out["3x4: G of one link in the direction 1 and in the direction 2 (p = 0)"] = [
        str(self_energy(lat, link, 0)),
        str(self_energy(lat, [1 if c == ((0, 0), (2,)) else 0 for c in cells(lat, 1)], 0))]
    lat = Torus((4, 4, 4))
    out["4^3: G of the 1x1, 1x2, 2x2 rectangles and of the 4x1 strip"] = [
        str(self_energy(lat, rectangle(lat, 1, 1, r, 2, t), 1)) for r, t in ((1, 1), (1, 2), (2, 2), (4, 1))]
    out["4^3, beta = 1: Wilson loops 1x1, 2x2, charge 2 1x1; flux factors"] = [
        (expectation(lat, 1.0, rectangle(lat, q, 1, r, 2, t), 1), flux_factor(lat, 1.0, rectangle(lat, q, 1, r, 2, t), 1))
        for q, r, t in ((1, 1, 1), (1, 2, 2), (2, 1, 1))]
    lat = Torus((3, 4, 5))
    out["3x4x5: G of the plaquettes in the planes (1,2), (1,3), (2,3) and of the 2x3 rectangle in (1,3)"] = [
        str(self_energy(lat, rectangle(lat, 1, mu, r, nu, t), 1))
        for mu, r, nu, t in ((1, 1, 2, 1), (1, 1, 3, 1), (2, 1, 3, 1), (1, 2, 3, 3))]
    out["3x4x5, beta = 2: Wilson loop 2x3 in (1,3)"] = expectation(lat, 2.0, rectangle(lat, 1, 1, 2, 3, 3), 1)
    lat = Torus((3, 3, 3, 3))
    out["3^4: G of the plaquette and of the 2x2 rectangle"] = [
        str(self_energy(lat, rectangle(lat, 1, 1, r, 2, t), 1)) for r, t in ((1, 1), (2, 2))]
    out["3^4, beta = 1/2: Wilson loop 1x1; flux factor"] = (
        expectation(lat, 0.5, rectangle(lat, 1, 1, 1, 2, 1), 1), flux_factor(lat, 0.5, rectangle(lat, 1, 1, 1, 2, 1), 1))
    lat = Torus((3, 4))
    out["3x4, beta = 2: Wilson loops (q, r, t) = (1,1,1), (1,2,3), (2,1,2), (3,2,2)"] = [
        expectation(lat, 2.0, rectangle(lat, q, 1, r, 2, t), 1) for q, r, t in ((1, 1, 1), (1, 2, 3), (2, 1, 2), (3, 2, 2))]
    return out


def main():
    rng = random.Random(20261205)
    print("the scalar Green function against the projection onto the exact cochains  True", check_green(rng))
    print("G(db) = |db|^2, G = 0 on harmonic and coexact cochains, classes, top degree, plaquettes  True",
          check_properties(rng))
    print("two dimensions: the formula against the character expansion  True   largest error %.1e" % check_two_dimensions())
    for key, val in test_numbers().items():
        print(" ", key, ":", val)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
