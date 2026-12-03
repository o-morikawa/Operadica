#!/usr/bin/env python3
"""Operadica reference: what is fixed and what is not when the cup product of the lattice
Chern-Simons-Maxwell theory changes with the place (continuation of cslayer_reference.py;
Section 7 of Xu and Chen, arXiv:2410.11034).

A. The term of the field strength (integers; cupconvention_reference.py has the general
   statement, prediction 6 there).
   1. The homotopy H = CupHomotopy[eps, mu] of Operadica`Lattice` on two 2-cochains F and G is
      a 3-cochain.  For eps = (1, 1, 1) and mu = 1, on the cube with the corner o,
          H(F, G)(o) = F_13(o) G_12(o + e3) - F_12(o) G_13(o + e2),
      and for eps = (-1, 1, 1) and mu = 2 (the second change of the cycle of four),
          H(F, G)(o) = F_23(o + e1) G_12(o + e3) - F_12(o) G_23(o).
   2. For a 1-cochain A, every function chi, every eps and mu,
          InterpolatedCup[chi, eps, mu](A, dA)
              = DisplacedCup[eps](A, dA) + d(chi H(A, dA)) + chi H(dA, dA).
      So the action with a cup product that changes with the place is the action with one cup
      product plus the sum of chi H(dA, dA), a term of the field strength in the region
      where chi is not zero.  The boundary of the region has no term of its own.
   3. The list of terms of cslayer_reference.py (rule F: a slab, and the four changes) gives
      the same sum as 2., with one function chi for every change.  The rule read from
      Fig. 21b (F') is F plus the sum of (dA)_13(o) (dA)_12(o + e3) over the cubes of the layer:
      the first of the two terms of H, on one more layer of cubes.

B. The flux of a static line by quadrants (the theory with one convention, in momentum
   space, with the functions of cscup_reference.py).
   4. The flux in the four quadrants around a line along tau, in units of the flux of the
      line: the two quadrants of the diagonal carry the same flux, and so do the two others;
      the four add up to 1.  With the convention (-1, 1, 1) the two kinds are exchanged.
   5. e = (diagonal) - (antidiagonal) is the number x - y of cslayer_reference.py: the phase
      of a rectangle in the (x, tau) plane minus that of a rectangle in the (y, tau) plane,
      across one layer, times k / pi, for both rules of the layer.  (Predicted there from the
      conservation of flux; here e is computed without a layer and to more digits.)
   6. The flux in the two quadrants off the diagonal is the weight of the two pairs of
      displacements off the diagonal in the phase of one loop (statement 3 of
      csspin_reference.py): the curve with the self-linking numbers 0, 0, -1, -1 has the
      phase (pi / k) times this flux.  The weights were read from the phases there; here the
      same number is measured as a flux.  The curve is finite (28^3, side 8, height 4), so
      that the two numbers agree to its finite-size effects only.

C. The part that depends on the rule (cslayer_reference.py, statement 5).
   7. u = -y / (x - y) for the rules F and F' at beta / k = 0.1, 0.2, 0.3: the two values
      approach each other and grow when beta / k grows.
   Found with a faster version (numpy, lattices up to 64 x 64 x 96, not part of the
   repository): with m = k / (2 pi beta), the mass in units of the lattice,
       beta / k     0.3     0.5     0.7     1.0
       u (F)        0.343   0.377   0.396   0.410
       u (F')       0.348   0.379   0.397
       (x + y) / m^2  0.074   0.076   0.075   0.075     (F)
       (x - y) / m^2  0.236   0.309   0.360   0.415
   x + y is about 0.075 m^2 for both rules, and x - y = e grows like m^2 log(1 / m) / (2 pi),
   so that u approaches 1 / 2 slowly: when the mass is small, the flux that leaves the
   quadrants of the diagonal crosses the two planes through the line in nearly equal parts.

8. The numbers of the tests in Tests/Lattice.wlt and Tests/Villain.wlt.

Statements 1-6 were written before the computation of this file (5 and 6 after the
exploration with the faster version).

Run:  python3 reference/csquadrant_reference.py      (about 15 seconds)
Only the standard library is used.
"""

import cmath
import itertools
import math
import random

import cubical_reference as cr
import cupconvention_reference as cu
import cscup_reference as cc
import cslayer_reference as cl
import csspin_reference as sp
from cswilson_reference import currents, solve

EPS = list(itertools.product((1, -1), repeat=3))


# ---------------------------------------------------------------------------------------------
# A. the term of the field strength
# ---------------------------------------------------------------------------------------------

def random_cochain(lat, p, rng):
    return cu.table_cochain(lat, p, lambda x, cell: rng.randint(-4, 4))


def check_homotopy_formula(rng):
    lat = cr.Lattice(3, 3)
    f, g = random_cochain(lat, 2, rng), random_cochain(lat, 2, rng)
    top = (1, 2, 3)
    first, second = cu.cup_homotopy((1, 1, 1), 1, f, g), cu.cup_homotopy((-1, 1, 1), 2, f, g)
    for x in itertools.product(range(3), repeat=3):
        assert first(x, top) == (f(x, (1, 3)) * g(lat.shift(x, [3]), (1, 2))
                                 - f(x, (1, 2)) * g(lat.shift(x, [2]), (1, 3)))
        assert second(x, top) == (f(lat.shift(x, [1]), (2, 3)) * g(lat.shift(x, [3]), (1, 2))
                                  - f(x, (1, 2)) * g(x, (2, 3)))
    print("1. H(F, G) on a cube, for ((1, 1, 1), 1) and ((-1, 1, 1), 2): the two formulas hold on 3 x 3 x 3")


def check_identity(rng):
    lat = cr.Lattice(3, 3)
    a, chi = random_cochain(lat, 1, rng), random_cochain(lat, 0, rng)
    da = cr.delta(a)
    top = (1, 2, 3)
    for eps in EPS:
        for mu in (1, 2, 3):
            left = cu.interpolated_cup(chi, eps, mu, a, da)
            right = cr.comb(lat, 3, [(1, cu.displaced_cup(eps, a, da)),
                                     (1, cr.delta(cr.cup(chi, cu.cup_homotopy(eps, mu, a, da)))),
                                     (1, cr.cup(chi, cu.cup_homotopy(eps, mu, da, da)))])
            assert all(left(x, top) == right(x, top) for x in itertools.product(range(3), repeat=3))
            assert cu.integrate(lat, left) == (cu.integrate(lat, cu.displaced_cup(eps, a, da))
                                               + cu.integrate(lat, cr.cup(chi, cu.cup_homotopy(eps, mu, da, da))))
    print("2. InterpolatedCup(A, dA) = DisplacedCup(A, dA) + d(chi H(A, dA)) + chi H(dA, dA) on every cube,")
    print("   for the 8 conventions and the 3 directions, with random integers for chi and A")


def term_sum(lat, product, a, da):
    """the sum over the cubes of the terms of cslayer_reference.Product"""
    total = 0
    for x in itertools.product(range(lat.L), repeat=3):
        for coef, mu, off_a, plane, off_b in product.cube_terms(x[2]):
            xa = tuple((c + o) % lat.L for c, o in zip(x, off_a))
            xb = tuple((c + o) % lat.L for c, o in zip(x, off_b))
            total += coef * a(xa, (mu,)) * da(xb, plane)
    return total


def slab(lat, lower, upper):
    return cu.table_cochain(lat, 0, lambda x, cell: 1 if lower <= x[2] < upper else 0)


def check_terms(rng):
    size = 6
    lat = cr.Lattice(3, size)
    a = random_cochain(lat, 1, rng)
    da = cr.delta(a)
    plain = cu.integrate(lat, cr.cup(a, da))
    # one slab, rule F
    lower, upper = 2, 5
    chi = slab(lat, lower, upper)
    extra = cu.integrate(lat, cr.cup(chi, cu.cup_homotopy((1, 1, 1), 1, da, da)))
    rule_f = term_sum(lat, cl.Product(size, [(lower, upper, 1)]), a, da)
    assert rule_f == plain + extra
    assert rule_f == cu.integrate(lat, cu.interpolated_cup(chi, (1, 1, 1), 1, a, da))
    # the rule of Fig. 21b on the lower layer
    rule_g = term_sum(lat, cl.Product(size, [(lower, upper, 1)], cl.figure_21b(lower - 1)), a, da)
    layer = sum(da((i, j, lower - 1), (1, 3)) * da((i, j, lower), (1, 2)) for i in range(size) for j in range(size))
    assert rule_g == rule_f + layer
    # the two terms of H separately: F' is the first of them on one more layer
    one = sum(da((i, j, t), (1, 3)) * da((i, j, (t + 1) % size), (1, 2))
              for i in range(size) for j in range(size) for t in range(lower, upper))
    two = sum(da((i, j, t), (1, 2)) * da((i, (j + 1) % size, t), (1, 3))
              for i in range(size) for j in range(size) for t in range(lower, upper))
    assert extra == one - two and rule_g == plain + (one + layer) - two
    # four changes (x, y, x, y), each with its own chi
    changes = [(1, 5, 1), (2, 5, 2), (3, 5, 1), (4, 5, 2)]
    eps, total = (1, 1, 1), plain
    for lo, up, c in changes:
        total += cu.integrate(lat, cr.cup(slab(lat, lo, up), cu.cup_homotopy(eps, c, da, da)))
        eps = cl.flip(eps, c)
    assert eps == (1, 1, 1)
    four = term_sum(lat, cl.Product(size, changes), a, da)
    assert four == total
    print("3. 6 x 6 x 6, random A: sum of A cup dA %d; the slab 2 <= tau < 5 with rule F %d = %d + (sum of chi H(dA, dA) = %d);"
          % (plain, rule_f, plain, extra))
    print("   rule F' %d = rule F + (sum over the layer of (dA)_13(o) (dA)_12(o + e3) = %d);" % (rule_g, layer))
    print("   the two terms of H: %d and %d; four changes %d = %d + (sum of the four terms)" % (one, -two, four, plain))


# ---------------------------------------------------------------------------------------------
# B. quadrants
# ---------------------------------------------------------------------------------------------

def pairing(beta, level, ja, jb, sigma):
    """J_a^T M^+ J_b with the convention sigma"""
    total = 0j
    for q in ja:
        g = [cmath.exp(1j * x) - 1 for x in q]
        m = cc.kernel(q, beta, level / (4 * math.pi), sigma)
        x = solve([[m[i][j] + g[i] * g[j].conjugate() for j in range(3)] for i in range(3)], jb[q])
        total += sum(ja[q][i].conjugate() * x[i] for i in range(3))
    return total


def strip(dims, corner):
    """two static lines at (corner, corner) and (corner + L1 / 2, corner)"""
    return {((i, corner, z), (1, 3)): 1 for i in range(corner, corner + dims[0] // 2) for z in range(dims[2])}


def region(corner, size, sx, sy):
    return {((i, j, 0), (1, 2)): 1
            for i in (range(corner, corner + size) if sx > 0 else range(corner - size, corner))
            for j in (range(corner, corner + size) if sy > 0 else range(corner - size, corner))}


def quadrants(dims, ratio, level, sigma, size):
    """the flux of the line at (size, size) in the four quadrants of size x size plaquettes, in units of 2 pi / k"""
    js = currents(dims, strip(dims, size))
    out = {}
    for sx in (1, -1):
        for sy in (1, -1):
            jr = currents(dims, region(size, size, sx, sy))
            out[(sx, sy)] = -pairing(ratio * level, level, jr, js, sigma).imag * level / (2 * math.pi)
    return out


def difference(q):
    return q[(1, 1)] + q[(-1, -1)] - q[(1, -1)] - q[(-1, 1)]


def check_quadrants():
    level = 2
    dims, size = (28, 28, 2), 6
    q = quadrants(dims, 0.1, level, (1, 1, 1), size)
    r = quadrants(dims, 0.1, level, (-1, 1, 1), size)
    print("4. 28 x 28 x 2, beta / k = 0.1, quadrants of 6 x 6 plaquettes: ++ %.6f, -- %.6f, +- %.6f, -+ %.6f, sum %.6f"
          % (q[(1, 1)], q[(-1, -1)], q[(1, -1)], q[(-1, 1)], sum(q.values())))
    print("   with the convention (-1, 1, 1): ++ %.6f, -- %.6f, +- %.6f, -+ %.6f"
          % (r[(1, 1)], r[(-1, -1)], r[(1, -1)], r[(-1, 1)]))
    assert abs(q[(1, 1)] - q[(-1, -1)]) < 1e-9 and abs(q[(1, -1)] - q[(-1, 1)]) < 1e-9
    assert abs(sum(q.values()) - 1) < 1e-5 and q[(1, 1)] > q[(1, -1)] + 0.1
    assert all(abs(r[(sx, sy)] - q[(-sx, sy)]) < 1e-9 for sx in (1, -1) for sy in (1, -1))
    e = difference(q)

    # 5. the layer
    lx, lt, w, h = 16, 24, 8, 14
    lower = lt // 2
    rules = {"F": cl.Product(lt, [(lower, lt, 1)]), "F'": cl.Product(lt, [(lower, lt, 1)], cl.figure_21b(lower - 1))}
    ry, rx = cl.rect((2, 3), (3, 3, lower - h // 2), w, h), cl.rect((1, 3), (3, 3, lower - h // 2), w, h)
    table = {}
    for ratio in (0.1, 0.2, 0.3):
        for name in ("F", "F'"):
            table[(ratio, name)] = [t.imag * level / math.pi
                                    for t in cl.responses((lx, lx, lt), rules[name], ratio * level, level, [ry, rx])]
    (y1, x1), (y2, x2) = table[(0.1, "F")], table[(0.1, "F'")]
    print("5. e = %.6f; the layer on 16 x 16 x 24 (rectangles 8 x 14): x - y = %.6f (F), %.6f (F')" % (e, x1 - y1, x2 - y2))
    assert abs(x1 - y1 - e) < 3e-5 and abs(x2 - y2 - e) < 3e-5
    other = difference(quadrants((56, 56, 2), 0.2, level, (1, 1, 1), 13))
    wide = cl.Product(32, [(16, 32, 1)])
    y, x = [t.imag * level / math.pi
            for t in cl.responses((24, 24, 32), wide, 0.2 * level, level,
                                  [cl.rect((2, 3), (3, 3, 8), 10, 16), cl.rect((1, 3), (3, 3, 8), 10, 16)])]
    print("   beta / k = 0.2: e = %.5f (56 x 56 x 2, quadrants of 13 x 13), x - y = %.5f (F, 24 x 24 x 32, rectangles 10 x 16)"
          % (other, x - y))
    assert abs(x - y - other) < 1.5e-4

    # 6. the weight
    cube = (28, 28, 28)
    whole = sp.curl(cube, 11, 8, 4, 8)
    assert [sp.linking(cube, whole, whole, s) for s in cc.CONVENTIONS] == [0, 0, -1, -1]
    phase = cc.log_wilson(0.1 * level, level, currents(cube, whole)).imag * level / math.pi
    off = q[(1, -1)] + q[(-1, 1)]
    print("6. the flux in the two quadrants off the diagonal %.6f; the phase k / pi of the curve with the numbers" % off)
    print("   0, 0, -1, -1 (28^3, side 8, height 4) %.6f; difference %.1e" % (phase, phase - off))
    assert abs(phase - off) < 1e-3
    print("   the weights of the four pairs: %.4f for the pair of the cup product, %.4f for each of the three others"
          % ((1 + 3 * e) / 4, (1 - e) / 4))
    return table


def check_split(table):
    print("7. u = -y / (x - y) on 16 x 16 x 24:")
    us = {}
    for ratio in (0.1, 0.2, 0.3):
        row = []
        for name in ("F", "F'"):
            y, x = table[(ratio, name)]
            us[(ratio, name)] = -y / (x - y)
            row.append("%s %.3f (x + y %+.4f)" % (name, us[(ratio, name)], x + y))
        print("   beta / k = %.1f: %s" % (ratio, ", ".join(row)))
    for name in ("F", "F'"):
        assert us[(0.1, name)] < us[(0.2, name)] < us[(0.3, name)] < 0.5
    gaps = [abs(us[(ratio, "F")] - us[(ratio, "F'")]) for ratio in (0.1, 0.2, 0.3)]
    assert gaps[0] > gaps[1] > gaps[2]


def test_numbers():
    level = 2
    dims, size = (24, 24, 4), 6
    js = strip(dims, size)
    logs = {}

    def log_w(surface, sigma):
        return cc.log_wilson(0.1 * level, level, currents(dims, surface), sigma)

    def flux(sx, sy, sigma):
        r = region(size, size, sx, sy)
        both = dict(js)
        both.update(r)
        return (log_w(both, sigma) - log_w(js, sigma) - log_w(r, sigma)).imag / math.pi

    values = [flux(1, 1, (1, 1, 1)), flux(1, -1, (1, 1, 1)), flux(-1, 1, (1, 1, 1)), flux(-1, -1, (1, 1, 1))]
    turned = flux(1, 1, (-1, 1, 1))
    print("8. Villain-chern-simons-maxwell-quadrants (24 x 24 x 4, beta = 0.2, k = 2, quadrants of 6 x 6):")
    print("   ++ %.16g, +- %.16g," % (values[0], values[1]))
    print("   -+ %.16g, -- %.16g," % (values[2], values[3]))
    print("   sum - 1 = %.1e, ++ with (-1, 1, 1) %.16g," % (sum(values) - 1, turned))
    print("   (+-) + (-+) - 0.5781141475488848 * 2 / pi = %.1e" % (values[1] + values[2] - 0.5781141475488848 * 2 / math.pi))
    assert abs(sum(values) - 1) < 1e-4 and abs(turned - values[2]) < 1e-10
    assert abs(values[1] + values[2] - 0.5781141475488848 * 2 / math.pi) < 1e-3


def main():
    rng = random.Random(69)
    check_homotopy_formula(rng)
    check_identity(rng)
    check_terms(rng)
    table = check_quadrants()
    check_split(table)
    test_numbers()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
