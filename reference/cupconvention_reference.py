#!/usr/bin/env python3
"""Operadica reference: cup products with other conventions, the homotopies between them, and
a cup product that changes from place to place.

Xu and Chen (arXiv:2410.11034, Sec. 7.2 and Fig. 21) change the convention of the cup product
of the cubic lattice from place to place: the convention of Fig. 2, in which the plaquette is
displaced from the link by (x + y + t) / 2, below a layer of cubes, and the convention with
the displacement (-x + y + t) / 2 above it, with a rule for the layer in between (Fig. 21b)
that keeps the Leibniz rule.

Here the layer is obtained first from the general structure, and compared with Fig. 21b
afterwards.  The cochains of the cubic lattice are a tensor product over the directions.  In
one direction there are two products of cochains, f(x) a(x) and f(x + 1) a(x) for a function
f and a 1-cochain a (with a(x) f(x + 1) and a(x) f(x) in the other order), and the product of
two 1-cochains on the same link is a homotopy between them (the cup-1 product of the line).
So there are 2^d cup products, one for each list eps of d signs, and a homotopy H for every
change of one sign.  For a 0-cochain chi, the product

    F(a, b) = (1 - chi) (a cup_eps b) + chi (a cup_eps' b) + d chi cup H(a, b)
            = a cup_eps b + d (chi H(a, b)) + chi H(da, b) + (-1)^p chi H(a, db)

is cup_eps where chi = 0 and cup_eps' where chi = 1, and it satisfies the Leibniz rule for
every chi, because it differs from cup_eps by the "boundary" of the homotopy chi H.

Predictions, written before the computation:

1. cup_eps satisfies the Leibniz rule for all eps.  cup_(+...+) is the cup product of
   cubical_reference.py, and a cup_(-...-) b = (-1)^(p q) b cup a.  In every term the cell of b
   is displaced from the cell of a by (eps_1, ..., eps_d) / 2.
2. cup_eps with the sign of the direction mu changed is cup_eps carried by the reflection of
   the lattice in the direction mu.
3. For eps_mu = 1 and eps' = eps with eps_mu = -1:
   a cup_eps' b - a cup_eps b = d H(a, b) + H(da, b) + (-1)^p H(a, db).
4. Changing the signs one at a time in the order d, d - 1, ..., 1 from (+...+) to (-...-),
   the sum of the d homotopies is (-1)^(p + q) a cup_1 b, with the cup-1 product of
   cubical_reference.py.  (In the other order the sum is another homotopy.)
   Changing two directions mu, nu in turn, (+, +) -> (-, +) -> (-, -) -> (+, -) -> (+, +), the sum
   of the four homotopies is closed.  Because any two homotopies between the same products
   should differ by a boundary, it is predicted to be d K(a, b) - K(da, b) - (-1)^p K(a, db) for
   an operation K of degree -2; the candidate is the tensor product in which a and b both
   extend in both directions.
5. F satisfies the Leibniz rule for arbitrary integer chi, and the two expressions agree.
   The same holds when several changes are added, each with its own chi.
6. The action S[A] = sum over the cubes of F(A, dA) of a periodic three-dimensional lattice is
   invariant under A -> A + d phi for every chi, and
   S_chi[A] - S_0[A] = sum of chi H(dA, dA): changing the convention in a region adds a local
   term of the field strength.
7. Fig. 21b, read as: on a cube of the layer with the corner o, the link (o, x) times the
   plaquettes (o + x; y t) and (o + t; x y), the link (o, y) times the plaquette (o + y; x t),
   the link (o, t) times the plaquette (o - x + t; x y).  The signs are not read from the
   figure.  With the convention of Fig. 2 below the layer and that of Fig. 21a above it, the
   sum of (d phi cup dA) over the cubes vanishes for every phi (gauge invariance) for exactly
   one choice of the four signs.  With these signs the rule of Fig. 21b and F with a step
   function chi differ, in the action, by a local term of the field strength on the layer.
8. The numbers of the tests in Tests/Lattice.wlt.

All numbers are integers.  Only the standard library is used.
"""

import itertools
import random

import cubical_reference as cr


def sign_of(eps, nu):
    return eps[nu - 1] if nu <= len(eps) else 1


def flip(eps, mu):
    return tuple(-e if k + 1 == mu else e for k, e in enumerate(eps))


def displaced_cup(eps, a, b):
    """the cup product with the convention eps: in the direction nu of a, b is one step further iff eps_nu = 1;
    in the direction nu of b, a is one step further iff eps_nu = -1"""
    lat = a.lat
    p, q = a.p, b.p

    def f(x, cell):
        total = 0
        for front in itertools.combinations(cell, p):
            back = tuple(m for m in cell if m not in front)
            shift_a = [nu for nu in back if sign_of(eps, nu) == -1]
            shift_b = [nu for nu in front if sign_of(eps, nu) == 1]
            total += cr.perm_sign(front + back) * a(lat.shift(x, shift_a), front) * b(lat.shift(x, shift_b), back)
        return total
    return cr.Cochain(lat, p + q, f)


def homotopy_sign(dirs_a, dirs_b, mu):
    """the sign of the tensor product: the directions of b carried past those of a, and the operation of degree -1
    in the direction mu carried past the directions before mu"""
    return (-1) ** (sum(1 for i in dirs_a for j in dirs_b if i > j)
                    + sum(1 for i in dirs_a if i < mu) + sum(1 for j in dirs_b if j < mu))


def cup_homotopy(eps, mu, a, b):
    """H(a, b), of degree p + q - 1: a and b both extend in the direction mu, and the other directions are as in
    cup_eps; times eps_mu, so that cup_eps' - cup_eps = d H + H d for eps' = eps with the sign of mu changed"""
    lat = a.lat
    p, q = a.p, b.p

    def f(x, cell):
        if mu not in cell or p < 1 or q < 1:
            return 0
        rest = tuple(m for m in cell if m != mu)
        total = 0
        for part in itertools.combinations(rest, p - 1):
            dirs_a = tuple(sorted(part + (mu,)))
            dirs_b = tuple(sorted(tuple(m for m in rest if m not in part) + (mu,)))
            shift_a = [nu for nu in dirs_b if nu != mu and sign_of(eps, nu) == -1]
            shift_b = [nu for nu in dirs_a if nu != mu and sign_of(eps, nu) == 1]
            total += homotopy_sign(dirs_a, dirs_b, mu) * a(lat.shift(x, shift_a), dirs_a) * b(lat.shift(x, shift_b), dirs_b)
        return sign_of(eps, mu) * total
    return cr.Cochain(lat, p + q - 1, f)


def double_homotopy(eps, mu, nu, a, b):
    """K(a, b), of degree p + q - 2: a and b both extend in the directions mu and nu"""
    lat = a.lat
    p, q = a.p, b.p

    def f(x, cell):
        if mu not in cell or nu not in cell or p < 2 or q < 2:
            return 0
        rest = tuple(m for m in cell if m not in (mu, nu))
        total = 0
        for part in itertools.combinations(rest, p - 2):
            dirs_a = tuple(sorted(part + (mu, nu)))
            dirs_b = tuple(sorted(tuple(m for m in rest if m not in part) + (mu, nu)))
            shift_a = [n for n in dirs_b if n not in (mu, nu) and sign_of(eps, n) == -1]
            shift_b = [n for n in dirs_a if n not in (mu, nu) and sign_of(eps, n) == 1]
            sign = (-1) ** (sum(1 for i in dirs_a for j in dirs_b if i > j)
                            + sum(1 for i in dirs_a if i < mu) + sum(1 for j in dirs_b if j < mu)
                            + sum(1 for i in dirs_a if i < nu) + sum(1 for j in dirs_b if j < nu))
            total += sign * a(lat.shift(x, shift_a), dirs_a) * b(lat.shift(x, shift_b), dirs_b)
        return total
    return cr.Cochain(lat, p + q - 2, f)


def homotopy_boundary(eps, mu, a, b):
    """d H(a, b) + H(da, b) + (-1)^p H(a, db)"""
    lat = a.lat
    return cr.comb(lat, a.p + b.p, [(1, cr.delta(cup_homotopy(eps, mu, a, b))),
                                     (1, cup_homotopy(eps, mu, cr.delta(a), b)),
                                     ((-1) ** a.p, cup_homotopy(eps, mu, a, cr.delta(b)))])


def interpolated_cup(chi, eps, mu, a, b):
    """(1 - chi) cup_eps + chi cup_eps' + d chi cup H"""
    lat = a.lat
    n = a.p + b.p
    first, second = displaced_cup(eps, a, b), displaced_cup(flip(eps, mu), a, b)
    return cr.comb(lat, n, [(1, first), (1, cr.cup(chi, cr.comb(lat, n, [(1, second), (-1, first)]))),
                            (1, cr.cup(cr.delta(chi), cup_homotopy(eps, mu, a, b)))])


def interpolated_cup_exact(chi, eps, mu, a, b):
    """cup_eps + d (chi H(a, b)) + chi H(da, b) + (-1)^p chi H(a, db)"""
    lat = a.lat
    n = a.p + b.p
    return cr.comb(lat, n, [(1, displaced_cup(eps, a, b)),
                            (1, cr.delta(cr.cup(chi, cup_homotopy(eps, mu, a, b)))),
                            (1, cr.cup(chi, cup_homotopy(eps, mu, cr.delta(a), b))),
                            ((-1) ** a.p, cr.cup(chi, cup_homotopy(eps, mu, a, cr.delta(b))))])


def reflect(c, mu):
    """the cochain carried by the reflection x_mu -> -x_mu of the periodic lattice"""
    lat = c.lat

    def f(x, cell):
        y = list(x)
        y[mu - 1] = (-x[mu - 1] - (1 if mu in cell else 0)) % lat.L
        return (-1 if mu in cell else 1) * c(tuple(y), cell)
    return cr.Cochain(lat, c.p, f)


def integrate(lat, c):
    top = tuple(range(1, lat.d + 1))
    return sum(c(x, top) for x in itertools.product(range(lat.L), repeat=lat.d))


def table_cochain(lat, p, f):
    values = {cell: f(*cell) for cell in lat.cells(p)}
    return cr.Cochain(lat, p, lambda x, cell: values[(x, cell)])


# ---------------------------------------------------------------------------------------------
# Fig. 21b of arXiv:2410.11034, in three dimensions with the directions 1, 2, 3 = x, y, t
# ---------------------------------------------------------------------------------------------

def back(lat, x, mu):
    y = list(x)
    y[mu - 1] = (y[mu - 1] - 1) % lat.L
    return tuple(y)


def layered_product(a, b, layer, signs):
    """(a cup b) on the cubes for a 1-cochain a and a 2-cochain b: the convention (+, +, +) for the cubes with
    t < layer, (-, +, +) for t > layer, and on the cubes with t = layer the four pairs of Fig. 21b with the
    signs given"""
    lat = a.lat
    below, above = displaced_cup((1, 1, 1), a, b), displaced_cup((-1, 1, 1), a, b)

    def f(x, cell):
        if x[2] < layer:
            return below(x, cell)
        if x[2] > layer:
            return above(x, cell)
        return (signs[0] * a(x, (1,)) * b(lat.shift(x, [1]), (2, 3))
                + signs[1] * a(x, (2,)) * b(lat.shift(x, [2]), (1, 3))
                + signs[2] * a(x, (3,)) * b(lat.shift(back(lat, x, 1), [3]), (1, 2))
                + signs[3] * a(x, (1,)) * b(lat.shift(x, [3]), (1, 2)))
    return cr.Cochain(lat, 3, f)


def inner_function(lat, rng):
    """a random function that vanishes on the first and on the last layer of vertices"""
    return table_cochain(lat, 0, lambda x, cell: 0 if x[2] in (0, lat.L - 1) else rng.randint(-5, 5))


def test_fields(dims_l):
    """the fields of the tests: a 1-cochain, a function and the function chi of a slab, on the lattice of side dims_l"""
    lat = cr.Lattice(3, dims_l)
    a = table_cochain(lat, 1, lambda x, cell: (3 * x[0] + 5 * x[1] + 7 * x[2] + 2 * cell[0] + x[0] * x[1] * cell[0]) % 7 - 3)
    phi = table_cochain(lat, 0, lambda x, cell: (2 * x[0] + 3 * x[1] * x[2] + x[2]) % 5 - 2)
    chi = table_cochain(lat, 0, lambda x, cell: 1 if 1 <= x[2] <= 2 else 0)
    return lat, a, phi, chi


def main():
    rng = random.Random(63)

    # 1.-4. the products and the homotopies
    count = [0, 0, 0, 0]
    differs = []
    for d, size in ((2, 3), (3, 3), (4, 2)):
        lat = cr.Lattice(d, size)
        every = list(itertools.product((1, -1), repeat=d))
        plus, minus = every[0], every[-1]
        for p in range(d + 1):
            for q in range(d + 1 - p):
                a, b = lat.random_cochain(p, rng), lat.random_cochain(q, rng)
                assert cr.equal(lat, displaced_cup(plus, a, b), cr.cup(a, b), p + q)
                assert cr.equal(lat, displaced_cup(minus, a, b), cr.comb(lat, p + q, [((-1) ** (p * q), cr.cup(b, a))]), p + q)
                for eps in every:
                    m = displaced_cup(eps, a, b)
                    rhs = cr.comb(lat, p + q + 1, [(1, displaced_cup(eps, cr.delta(a), b)),
                                                   ((-1) ** p, displaced_cup(eps, a, cr.delta(b)))])
                    assert cr.equal(lat, cr.delta(m), rhs, p + q + 1), ("Leibniz", eps, p, q)
                    count[0] += 1
                    for mu in range(1, d + 1):
                        other = flip(eps, mu)
                        # 2. the reflection
                        carried = reflect(displaced_cup(eps, reflect(a, mu), reflect(b, mu)), mu)
                        assert cr.equal(lat, carried, displaced_cup(other, a, b), p + q), ("reflection", eps, mu, p, q)
                        count[1] += 1
                        # 3. the homotopy
                        diff = cr.comb(lat, p + q, [(1, displaced_cup(other, a, b)), (-1, m)])
                        assert cr.equal(lat, diff, homotopy_boundary(eps, mu, a, b), p + q), ("homotopy", eps, mu, p, q)
                        count[2] += 1
                # 4. the path from (+...+) to (-...-), changing the last direction first
                terms, other_terms = [], []
                eps = plus
                for mu in range(d, 0, -1):
                    terms.append((1, cup_homotopy(eps, mu, a, b)))
                    eps = flip(eps, mu)
                assert eps == minus
                eps = plus
                for mu in range(1, d + 1):
                    other_terms.append((1, cup_homotopy(eps, mu, a, b)))
                    eps = flip(eps, mu)
                if p + q >= 1:
                    cup1 = cr.comb(lat, p + q - 1, [((-1) ** (p + q), cr.higher_cup(1, a, b))])
                    assert cr.equal(lat, cr.comb(lat, p + q - 1, terms), cup1, p + q - 1), ("cup-1", d, p, q)
                    count[3] += 1
                    if not cr.equal(lat, cr.comb(lat, p + q - 1, other_terms), cup1, p + q - 1):
                        differs.append((d, p, q))
    print("1. the Leibniz rule for cup_eps: %d cases (d = 2, 3, 4; all eps, p, q); cup_(+...+) is the cup product and" % count[0])
    print("   a cup_(-...-) b = (-1)^(p q) b cup a")
    print("2. cup_eps with one sign changed is cup_eps carried by the reflection in that direction: %d cases" % count[1])
    print("3. cup_eps' - cup_eps = d H + H d: %d cases (all eps, directions, p, q)" % count[2])
    print("4. the sum of the homotopies along the path d, d - 1, ..., 1 is (-1)^(p + q) a cup_1 b: %d cases;" % count[3])
    print("   along the path 1, ..., d it is another cochain for (d, p, q) =", differs)
    assert differs

    # the cycle of four changes in two directions
    cycles = nonzero = 0
    for d, size in ((2, 3), (3, 3), (4, 2)):
        lat = cr.Lattice(d, size)
        for mu, nu in itertools.combinations(range(1, d + 1), 2):
            for start in itertools.product((1, -1), repeat=d):
                if start[mu - 1] != 1 or start[nu - 1] != 1:
                    continue
                for p in range(d + 1):
                    for q in range(d + 1):
                        if p + q < 1 or p + q - 1 > d:
                            continue
                        a, b = lat.random_cochain(p, rng), lat.random_cochain(q, rng)
                        e1 = flip(start, mu)
                        e2 = flip(e1, nu)
                        e3 = flip(e2, mu)
                        assert flip(e3, nu) == start
                        loop = cr.comb(lat, p + q - 1, [(1, cup_homotopy(start, mu, a, b)), (1, cup_homotopy(e1, nu, a, b)),
                                                        (1, cup_homotopy(e2, mu, a, b)), (1, cup_homotopy(e3, nu, a, b))])
                        boundary = cr.comb(lat, p + q - 1, [(1, cr.delta(double_homotopy(start, mu, nu, a, b))),
                                                            (-1, double_homotopy(start, mu, nu, cr.delta(a), b)),
                                                            (-(-1) ** p, double_homotopy(start, mu, nu, a, cr.delta(b)))])
                        assert cr.equal(lat, loop, boundary, p + q - 1), ("cycle", d, mu, nu, start, p, q)
                        cycles += 1
                        nonzero += not cr.equal(lat, loop, cr.comb(lat, p + q - 1, []), p + q - 1)
    print("   the four homotopies of a cycle of changes in two directions add up to d K - K d: %d cases, in %d of them"
          % (cycles, nonzero))
    print("   the sum is not zero")

    # the displacement
    for d in (2, 3, 4):
        for eps in itertools.product((1, -1), repeat=d):
            for p in range(d + 1):
                cell = tuple(range(1, d + 1))
                for front in itertools.combinations(cell, p):
                    rest = tuple(m for m in cell if m not in front)
                    for nu in cell:
                        center_a = (1 if (nu in rest and eps[nu - 1] == -1) else 0) + (0.5 if nu in front else 0.0)
                        center_b = (1 if (nu in front and eps[nu - 1] == 1) else 0) + (0.5 if nu in rest else 0.0)
                        assert center_b - center_a == eps[nu - 1] / 2
    print("   in every term of a cup_eps b on a cell of top degree, the center of the cell of b minus that of a is eps / 2")

    # the components used in the tests, and the form of the action used in cscup_reference.py
    lat = cr.Lattice(3, 3)
    a, b, c = lat.random_cochain(1, rng), lat.random_cochain(2, rng), lat.random_cochain(1, rng)
    for x in itertools.product(range(3), repeat=3):
        rotated = displaced_cup((-1, 1, 1), a, b)
        assert rotated(x, (1, 2, 3)) == (a(x, (1,)) * b(x, (2, 3)) - a(lat.shift(x, [1]), (2,)) * b(lat.shift(x, [2]), (1, 3))
                                         + a(lat.shift(x, [1]), (3,)) * b(lat.shift(x, [3]), (1, 2)))
        assert cup_homotopy((1, 1, 1), 1, a, b)(x, (1, 2)) == a(x, (1,)) * b(x, (1, 2))
        assert cup_homotopy((1, 1, 1), 1, a, b)(x, (2, 3)) == 0
        assert cup_homotopy((1, 1, -1), 2, b, c)(x, (2, 3)) == -b(x, (2, 3)) * c(x, (2,))
    for eps in itertools.product((1, -1), repeat=3):
        total = 0
        for x in itertools.product(range(3), repeat=3):
            moved = tuple((x[k] + (eps[k] - 1) // 2) % 3 for k in range(3))
            total += (a(x, (1,)) * b(lat.shift(moved, [1]), (2, 3)) - a(x, (2,)) * b(lat.shift(moved, [2]), (1, 3))
                      + a(x, (3,)) * b(lat.shift(moved, [3]), (1, 2)))
        assert total == integrate(lat, displaced_cup(eps, a, b))
    print("   the components of the convention (-, +, +) on a cube are those of Fig. 21a; summed over the cubes,")
    print("   a cup_eps b is the sum of eps(mu, nu, rho) a_mu(x) b_(nu rho)(x + (eps - 1) / 2 + e_mu) of cscup_reference.py")

    # 5. the product that changes from place to place
    cases = 0
    for d, size in ((2, 3), (3, 3)):
        lat = cr.Lattice(d, size)
        for eps in itertools.product((1, -1), repeat=d):
            for mu in range(1, d + 1):
                chi = lat.random_cochain(0, rng, 3)
                for p in range(d + 1):
                    for q in range(d + 1 - p):
                        a, b = lat.random_cochain(p, rng), lat.random_cochain(q, rng)
                        f = interpolated_cup(chi, eps, mu, a, b)
                        assert cr.equal(lat, f, interpolated_cup_exact(chi, eps, mu, a, b), p + q)
                        rhs = cr.comb(lat, p + q + 1, [(1, interpolated_cup(chi, eps, mu, cr.delta(a), b)),
                                                       ((-1) ** p, interpolated_cup(chi, eps, mu, a, cr.delta(b)))])
                        assert cr.equal(lat, cr.delta(f), rhs, p + q + 1), ("Leibniz of F", eps, mu, p, q)
                        cases += 1
    # several changes, each with its own chi: the four quarter turns of the directions 1 and 2
    lat = cr.Lattice(3, 3)
    turns = [((1, 1, 1), 1), ((-1, 1, 1), 2), ((-1, -1, 1), 1), ((1, -1, 1), 2)]

    def turned(chis, a, b):
        n = a.p + b.p
        terms = [(1, displaced_cup((1, 1, 1), a, b))]
        for chi, (eps, mu) in zip(chis, turns):
            terms.append((1, interpolated_cup(chi, eps, mu, a, b)))
            terms.append((-1, displaced_cup(eps, a, b)))
        return cr.comb(lat, n, terms)

    several = 0
    for p in range(4):
        for q in range(4 - p):
            chis = [lat.random_cochain(0, rng, 2) for _ in turns]
            a, b = lat.random_cochain(p, rng), lat.random_cochain(q, rng)
            rhs = cr.comb(lat, p + q + 1, [(1, turned(chis, cr.delta(a), b)), ((-1) ** p, turned(chis, a, cr.delta(b)))])
            assert cr.equal(lat, cr.delta(turned(chis, a, b)), rhs, p + q + 1)
            one = table_cochain(lat, 0, lambda x, cell: 1)
            none = table_cochain(lat, 0, lambda x, cell: 0)
            for k in range(5):
                # the first k changes done everywhere: the convention after k quarter turns
                eps = turns[k][0] if k < 4 else (1, 1, 1)
                assert cr.equal(lat, turned([one] * k + [none] * (4 - k), a, b), displaced_cup(eps, a, b), p + q)
            several += 1
    print("5. F = (1 - chi) cup_eps + chi cup_eps' + d chi cup H satisfies the Leibniz rule for random integer chi:")
    print("   %d cases (d = 2, 3; all eps, directions, p, q); F = cup_eps + d(chi H) + chi H d" % cases)
    print("   four changes added, each with its own chi (the quarter turns (+, +) -> (-, +) -> (-, -) -> (+, -) -> (+, +)")
    print("   of the directions 1 and 2): the Leibniz rule, and the convention after k turns where the first k chi are 1")
    print("   and the others 0: %d cases" % several)

    # 6. the action
    lat = cr.Lattice(3, 4)
    cases = 0
    for eps in ((1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)):
        for mu in (1, 2, 3):
            chi = lat.random_cochain(0, rng, 2)
            a, phi = lat.random_cochain(1, rng), lat.random_cochain(0, rng)
            moved = cr.comb(lat, 1, [(1, a), (1, cr.delta(phi))])
            action = integrate(lat, interpolated_cup(chi, eps, mu, a, cr.delta(a)))
            assert integrate(lat, interpolated_cup(chi, eps, mu, moved, cr.delta(moved))) == action
            plain = integrate(lat, displaced_cup(eps, a, cr.delta(a)))
            local = integrate(lat, cr.cup(chi, cup_homotopy(eps, mu, cr.delta(a), cr.delta(a))))
            assert action - plain == local
            cases += 1
    print("6. S[A] = sum of F(A, dA) on the 4^3 lattice: S[A + d phi] = S[A], and S_chi[A] - S_0[A] = sum of chi H(dA, dA):")
    print("   %d cases (random integer chi, A, phi)" % cases)

    # 7. Fig. 21b
    lat = cr.Lattice(3, 6)
    layer = 2
    samples = [(inner_function(lat, rng), lat.random_cochain(1, rng)) for _ in range(3)]
    good = []
    for signs in itertools.product((1, 0, -1), repeat=4):
        if all(integrate(lat, layered_product(cr.delta(phi), cr.delta(a), layer, signs)) == 0 for phi, a in samples):
            good.append(signs)
    print("7. Fig. 21b on the 6^3 lattice, layer at t = 2, functions phi that vanish at t = 0 and 5: of the 81 choices of the")
    print("   four coefficients in {1, 0, -1}, the sum of (d phi cup dA) vanishes for", good)
    assert good == [(1, -1, 1, 1)]
    signs = good[0]
    step = table_cochain(lat, 0, lambda x, cell: 1 if x[2] > layer else 0)
    worst = 0
    for trial in range(4):
        a = lat.random_cochain(1, rng)
        b = lat.random_cochain(2, rng)
        ours = interpolated_cup(step, (1, 1, 1), 1, a, b)
        theirs = layered_product(a, b, layer, signs)
        top = (1, 2, 3)
        for x in itertools.product(range(lat.L), repeat=3):
            if x[2] in (0, 1, 3, 4):
                assert ours(x, top) == theirs(x, top)
        da = cr.delta(a)
        for x in itertools.product(range(lat.L), repeat=3):
            if x[2] != layer:
                continue
            up = lat.shift(x, [3])
            # on the layer: ours is the convention (+, +, +) plus a(o + t; x) b(o + t; x y)
            plain = displaced_cup((1, 1, 1), a, b)
            assert ours(x, top) == plain(x, top) + a(up, (1,)) * b(up, (1, 2))
            # theirs - ours = da(o; x t) b(o + t; x y) + g(o) - g(o + x),  g(v) = a(v; t) b(v - x + t; x y)
            def g(v):
                return a(v, (3,)) * b(lat.shift(back(lat, v, 1), [3]), (1, 2))
            assert theirs(x, top) - ours(x, top) == da(x, (1, 3)) * b(up, (1, 2)) + g(x) - g(lat.shift(x, [1]))
        fa = cr.delta(a)
        difference = sum(layered_product(a, fa, layer, signs)(x, top) - interpolated_cup(step, (1, 1, 1), 1, a, fa)(x, top)
                         for x in itertools.product(range(lat.L), repeat=3) if x[2] == layer)
        local = sum(fa(x, (1, 3)) * fa(lat.shift(x, [3]), (1, 2))
                    for x in itertools.product(range(lat.L), repeat=3) if x[2] == layer)
        assert difference == local
        worst = max(worst, abs(local))
    print("   with these signs: away from the layer and from the last layer of cubes, the rule of the figure and F with the")
    print("   step function chi are the same; on a cube of the layer, F is the convention (+, +, +) plus")
    print("   a(o + t; x) b(o + t; x y), and the rule of the figure is F plus dA(o; x t) b(o + t; x y) plus a difference")
    print("   in the direction x; in the action the two differ by the sum of dA(o; x t) dA(o + t; x y) over the layer")
    print("   (4 random fields; the largest such sum %d)" % worst)

    # 8. the numbers of the tests
    print("8. the tests:")
    lat, a, phi, chi = test_fields(4)
    moved = cr.comb(lat, 1, [(1, a), (1, cr.delta(phi))])
    fa = cr.delta(a)
    for eps, mu in (((1, 1, 1), 1), ((-1, 1, 1), 2)):
        action = integrate(lat, interpolated_cup(chi, eps, mu, a, fa))
        shifted = integrate(lat, interpolated_cup(chi, eps, mu, moved, cr.delta(moved)))
        plain = integrate(lat, displaced_cup(eps, a, fa))
        local = integrate(lat, cr.cup(chi, cup_homotopy(eps, mu, fa, fa)))
        print("   4^3 lattice, eps = %s, direction %d, chi = 1 for t = 1, 2: S = %d, after A -> A + d phi %d, S_0 = %d,"
              % (eps, mu, action, shifted, plain))
        print("      S - S_0 = %d, sum of chi H(dA, dA) = %d" % (action - plain, local))
        assert shifted == action and action - plain == local
    print("   standard: %d, rotated: %d" % (integrate(lat, cr.cup(a, fa)), integrate(lat, displaced_cup((-1, 1, 1), a, fa))))

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
