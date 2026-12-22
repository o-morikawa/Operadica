"""
Reference for the abelian limit of Eq. (49) of Zhang and Chen,
arXiv:2411.07195 (version 4), against the cup products of Operadica`Lattice`,
and for Eqs. (24)-(26) of Chen, arXiv:2406.06673 (Sec. 2.2), in the
conventions of Operadica`Villain`.  On top of cubical_reference.py,
cupconvention_reference.py, su2axes_reference.py and su2grid_reference.py;
no new function of the package.

Dictionary (the U(1) variables of Chen's Sec. 2.2 and the package).  The
flux f = da + 2 pi s is the curvature da - 2 pi n of VillainField[a, n], with
s = -n.  C_c of Eq. (25), (1 / 2 pi)(a u da + a u 2 pi s + 2 pi s u a), is
VillainConnection[DeligneProduct[A, A]]; I_h of Eq. (24) is
Cup[F, F] / (4 pi^2), which is VillainThetaTerm[2][A]; the cup product of
footnote 22 is Cup, that is DisplacedCup[{1, 1, 1, 1}].  Eq. (25),
I_h = (dC)_h / 2 pi + (s u s)_h for ds = 0, is the curvature of the Deligne
product, and Eq. (26) says that the sum of I_h over a closed lattice is the
sum of s u s, an integer (even on the 4-torus).  VillainChernSimons[k] has
k / 2 times this connection.

What was found (the predictions were written first; one of them failed).

 1. For links exp(i a sigma_3) let f be the plaquette angles: the curvature
    da - 2 pi n with n the integers nearest to da / 2 pi (here dn = 0).  The
    limit of Eq. (49) is

       (d alpha)_h = (1 / 2 pi) [ mean over the 16 conventions eps of
                                  (f u_eps f)_h  -  (dM)_h ],
       M(c) = m_ab(c) m_bg(c)  for the cube c with the directions
                               al < be < ga,

    where m_ab is the mean of the two al-be plaquettes of the cube and m_bg
    that of its two be-ga plaquettes.  This is an identity of quadratic
    forms in the 32 links of the hypercube (exact, with fractions).  The mean
    over the conventions is the form of the multilinear interpolation of
    v0.88.0, (1 / pi)(F12 F34 - F13 F24 + F14 F23) with every F the mean of
    the four parallel plaquettes.  Among the products of two means of a cube
    the weights are fixed: -1 for m_ab m_bg, 0 for the others.
 2. Eq. (49) is none of the 16 cup products DisplacedCup[eps] and no linear
    combination of them.  (For one 2-cochain the conventions eps and -eps
    agree; the 8 forms that are left have rank 7.)
 3. The mean over the conventions is the cup product plus a coboundary,

       mean of (f u_eps f)_h = (f u f)_h + (dN)_h,
       N(c) = (- m_ab d_ag + m_ag d_ab + m_bg d_ab) / 2,

    with d_ab the difference of the two al-be plaquettes of the cube (the
    one further along ga minus the other).  Among the products of a mean and
    a difference of two planes, N is fixed up to six weights on the fields
    tried, as many as there are terms c_ab f_ab^2 of the plaquettes, whose
    coboundaries are of this kind.  So

       (d alpha)_h = (1 / 2 pi)(f u f)_h + (dG)_h,   G = (N - M) / 2 pi,

    with G a gauge invariant term of the cube.  Put into Eq. (25),

       (d alpha)_h / 2 pi = d(C + G)_h / 2 pi + (s u s)_h,

    which has the shape of Eq. (7) of Zhang and Chen,
    q_h = (d alpha)_h / 2 pi + s_h, with C + G where alpha stands and
    (s u s)_h where s_h stands.  This compares the shapes of two formulas;
    nothing more is claimed.  Neither M nor N alone will do: Eq. (49) minus
    the cup product is not a coboundary of products of means only, nor of
    products of a mean and a difference only.
 4. The dependence on the list of directions found in v0.88.0 is all in M:
    for the list d the same formula holds with the sign of d before the mean
    over the conventions and with the directions of each cube in the order
    of the roles (M = m(first, middle) m(middle, last)).
 5. With the flux (1, 1) on 2^4 and a noise on the angles (plaquette angles
    up to 2.37, eight plaquettes with n = -1) the number from the SU(2)
    functions agrees with the formula on each of the 16 hypercubes: to
    1.5e-5 extrapolated from 8 intervals, and 16 times better for each
    doubling.  The sum over the lattice of the formula, over 2 pi, is 2, the
    sum of s u s of Eq. (26); on single hypercubes the formula and
    (1 / 2 pi)(f u f)_h differ by up to 0.35.

The prediction that failed: that the limit of Eq. (49) could be written with
products of plaquettes in complementary planes only (two parallel plaquettes
each).  It cannot; the term dM has products of plaquettes that share a
direction.

Not looked at: fields with dn != 0 (monopoles), where Eq. (25) has more
terms and the interpolation has singular places; what M is for non-abelian
links.

Checked here:
 a. Eqs. (24)-(26) with fractions, for the 16 conventions, on 2^4 and 3^4;
 b. Eq. (49) against the 16 conventions; their mean;
 c. the two coboundaries as identities of quadratic forms; what fixes M and
    N; the 24 lists; the prediction that failed;
 d. the SU(2) functions against the formula: the abelian field of v0.88.0
    and the flux with noise;
 e. the numbers of the tests.

With the argument long: the flux with noise extrapolated from 16 and from 32
intervals (about 40 seconds more).

Run:  python3 reference/su2abelian_reference.py      (about 15 seconds)
      python3 reference/su2abelian_reference.py long

Standard library only; fractions for the identities, floating point for the
SU(2) functions.  Prints ALL CHECKS PASSED.
"""

import itertools
import math
import random
import sys
from fractions import Fraction

import cubical_reference as cr
import cupconvention_reference as cc
import su2axes_reference as ax
import su2grid_reference as grid
import su2interpolation_reference as su2
from su2axes_reference import DIMS, DIRS, LISTS, ORIGIN, closed_form, hypercube_links, multilinear
from su2saddle_reference import nano, wrap

LAT = cr.Lattice(4, 2)
TOP = (1, 2, 3, 4)
EPS = list(itertools.product((1, -1), repeat=4))
SITES = list(su2.sites(DIMS))
PLANES = list(itertools.combinations(DIRS, 2))


# ------------------------------------------------------------ cochains

def scaled(c, factor):
    return cr.Cochain(c.lat, c.p, lambda x, s: factor * c(x, s))


def added(*cs):
    return cr.Cochain(cs[0].lat, cs[0].p, lambda x, s: sum(c(x, s) for c in cs))


def flux_cochain(lat, z):
    """THooftFluxCochain: z[mu][nu] on the plaquettes of the plane (mu, nu) at the sites whose mu and nu
    coordinates are both maximal"""
    top = lat.L - 1
    return cr.Cochain(lat, 2, lambda x, s: z[s[0] - 1][s[1] - 1] if x[s[0] - 1] == top and x[s[1] - 1] == top else 0)


def pfaffian(z):
    return z[0][1] * z[2][3] - z[0][2] * z[1][3] + z[0][3] * z[1][2]


def curvature(ang, villain):
    """(f, n): f = da - 2 pi n for the link angles ang; n = 0, or the integers nearest to da / 2 pi"""
    da = cr.delta(cr.Cochain(LAT, 1, lambda x, s: ang[(x, s[0])]))
    if not villain:
        return da, cr.Cochain(LAT, 2, lambda x, s: 0)
    n = cr.Cochain(LAT, 2, lambda x, s: round(da(x, s) / (2 * math.pi)))
    return cr.Cochain(LAT, 2, lambda x, s: da(x, s) - 2 * math.pi * n(x, s)), n


def half(f, x, plane, third):
    return (f(x, plane) + f(f.lat.shift(x, [third]), plane)) / 2


def step(f, x, plane, third):
    return f(f.lat.shift(x, [third]), plane) - f(x, plane)


def middle(f):
    """M(c) = m_ab m_bg for the cube with the directions al < be < ga"""
    return cr.Cochain(f.lat, 3, lambda x, s: half(f, x, (s[0], s[1]), s[2]) * half(f, x, (s[1], s[2]), s[0]))


def between(f):
    """N(c) = (- m_ab d_ag + m_ag d_ab + m_bg d_ab) / 2"""
    def value(x, s):
        ab, ag, bg = (s[0], s[1]), (s[0], s[2]), (s[1], s[2])
        return (-half(f, x, ab, s[2]) * step(f, x, ag, s[1]) + half(f, x, ag, s[1]) * step(f, x, ab, s[2])
                + half(f, x, bg, s[0]) * step(f, x, ab, s[2])) / 2
    return cr.Cochain(f.lat, 3, value)


def mean_cup(f):
    cups = [cc.displaced_cup(eps, f, f) for eps in EPS]
    return cr.Cochain(f.lat, 4, lambda x, s: sum(c(x, s) for c in cups) / 16)


def formula(f):
    """2 pi times the limit of Eq. (49): the mean over the conventions minus dM"""
    mean, edge = mean_cup(f), cr.delta(middle(f))
    return cr.Cochain(f.lat, 4, lambda x, s: mean(x, s) - edge(x, s))


def role_formula(ang, n, d):
    """pi times the limit of Eq. (49) for the list d: the sign of d times the multilinear form, minus half the
    coboundary of M with the directions of each cube in the order of the roles"""
    def phi(m, a, b):
        return ax.plaquette_angle(ang, m, a, b)

    def mean(base, a, b, third):
        return (phi(base, a, b) + phi(ax.shifted(base, [third]), a, b)) / 2

    total = cr.perm_sign(tuple(d)) * multilinear(ang, n)
    for i in range(4):
        al, be, ga = [d[j] for j in range(4) if j != i]
        up = ax.shifted(n, [d[i]])
        total -= Fraction(1, 2) * (-1) ** i * (mean(up, al, be, ga) * mean(up, be, ga, al)
                                               - mean(n, al, be, ga) * mean(n, be, ga, al))
    return total


# ----------------------------------------------- exact linear algebra

def solve(rows, rhs):
    """(a solution or None, the rank, the number of free weights) of rows . w = rhs, with fractions"""
    m, n = len(rows), len(rows[0])
    a = [list(r) + [b] for r, b in zip(rows, rhs)]
    pivots, r = [], 0
    for c in range(n):
        piv = next((i for i in range(r, m) if a[i][c] != 0), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = 1 / a[r][c]
        a[r] = [v * inv for v in a[r]]
        for i in range(m):
            if i != r and a[i][c] != 0:
                fac = a[i][c]
                a[i] = [v - fac * w for v, w in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    if any(a[i][n] != 0 for i in range(r, m)):
        return None, r, n - r
    sol = [Fraction(0)] * n
    for i, c in enumerate(pivots):
        sol[c] = a[i][n]
    return sol, r, n - r


def random_angles(rng, bound=5):
    return {(x, mu): Fraction(rng.randint(-bound, bound)) for x in SITES for mu in DIRS}


def cube_variables(f, x, s):
    """m_ab, m_ag, m_bg, d_ab, d_ag, d_bg of the cube {x, s}"""
    ab, ag, bg = (s[0], s[1]), (s[0], s[2]), (s[1], s[2])
    return [half(f, x, ab, s[2]), half(f, x, ag, s[1]), half(f, x, bg, s[0]),
            step(f, x, ab, s[2]), step(f, x, ag, s[1]), step(f, x, bg, s[0])]


def cube_row(f, unknowns):
    """the coefficients, in (dG)(h) at the origin, of the weights of G = sum of w v_i v_j, one set of weights for
    each normal direction mu of the cube; unknowns is a list of (mu, i, j)"""
    values = {}
    for mu in DIRS:
        s = tuple(d for d in DIRS if d != mu)
        values[mu] = (cube_variables(f, LAT.shift(ORIGIN, [mu]), s), cube_variables(f, ORIGIN, s))
    return [(-1) ** (mu - 1) * (values[mu][0][i] * values[mu][0][j] - values[mu][1][i] * values[mu][1][j])
            for mu, i, j in unknowns]


def identity(left, right):
    """whether two quadratic forms in the link angles agree: on every pair of the 32 links of the hypercube"""
    links = hypercube_links(ORIGIN)
    zero = {(x, mu): Fraction(0) for x in SITES for mu in DIRS}
    for i, first in enumerate(links):
        for second in links[i:]:
            ang = dict(zero)
            ang[first] += 1
            ang[second] += 1
            if left(ang) != right(ang):
                return False
    return True


# ------------------------------------------------------- the flux field

def flux_angle(x, mu, n12, n34):
    f, g = 2 * math.pi * n12 / 4, 2 * math.pi * n34 / 4
    return {1: -f * 2 * x[1] if x[0] == 1 else 0.0, 2: f * x[0],
            3: -g * 2 * x[3] if x[2] == 1 else 0.0, 4: g * x[2]}[mu]


def noisy_flux(n12, n34, strength):
    return {(x, mu): flux_angle(x, mu, n12, n34)
            + strength * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.7 * x[2] + 1.9 * x[3] + 0.9 * mu)
            for x in SITES for mu in DIRS}


def code_terms(ang, size):
    """{site: (W, P)} from the SU(2) functions, extrapolated from the grid that follows the field"""
    field = ax.abelian_field(ang)
    out = {}
    for n in SITES:
        field._loop.clear()
        field._cube.clear()
        out[n] = grid.extrapolated(field, n, DIRS, grid.adapted_grids(field, n, DIRS, size))[2]
    return out


# ------------------------------------------------------------------ checks

def main(long_run):
    # a. Eqs. (24)-(26) of Chen, in units of 2 pi: a = 2 pi alpha
    zs = (((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 1), (0, 0, -1, 0)),
          ((0, 1, 2, -1), (-1, 0, 3, 5), (-2, -3, 0, 7), (1, -5, -7, 0)))
    print("a. Eqs. (24)-(26) of arXiv:2406.06673 with fractions (a = 2 pi alpha; s closed, with the flux z):")
    for size, z in ((2, zs[0]), (2, zs[1]), (3, zs[1])):
        lat = cr.Lattice(4, size)
        rng = random.Random(20261222 + size)
        table = {cell: Fraction(rng.randint(-9, 9), 3) for cell in lat.cells(1)}
        alpha = cr.Cochain(lat, 1, lambda x, s, table=table: table[(x, s)])
        s_flux = added(flux_cochain(lat, z), cr.delta(lat.random_cochain(1, rng)))
        assert all(cr.delta(s_flux)(x, c) == 0 for x, c in lat.cells(3))
        flux = added(cr.delta(alpha), s_flux)                       # f / 2 pi
        sums = set()
        for eps in EPS:
            def cup(u, v, eps=eps):
                return cc.displaced_cup(eps, u, v)
            density = cup(flux, flux)                                # I
            chern = added(cup(alpha, cr.delta(alpha)), cup(alpha, s_flux), cup(s_flux, alpha))    # C / 2 pi
            right = added(cr.delta(chern), cup(s_flux, s_flux))
            assert all(density(x, c) == right(x, c) for x, c in lat.cells(4))
            total, integer = cc.integrate(lat, density), cc.integrate(lat, cup(s_flux, s_flux))
            assert total == integer == 2 * pfaffian(z)
            sums.add(total)
        standard = cr.cup(flux, flux)
        assert all(standard(x, c) == cc.displaced_cup((1, 1, 1, 1), flux, flux)(x, c) for x, c in lat.cells(4))
        print("   %d^4, Pfaffian of z %+d: I_h = (dC)_h / 2 pi + (s u s)_h on all %d hypercubes, for each of the 16 "
              "conventions; sum of I_h = sum of (s u s)_h = %s"
              % (size, pfaffian(z), size ** 4, ", ".join(str(v) for v in sorted(sums))))

    # b. Eq. (49) against the 16 conventions
    rng = random.Random(5)
    trials = [random_angles(rng, 9) for _ in range(40)]
    target = [2 * closed_form(t, ORIGIN, DIRS) for t in trials]              # 2 pi times the limit of Eq. (49)
    cups = {}
    for eps in EPS:
        cups[eps] = [cc.displaced_cup(eps, f, f)(ORIGIN, TOP) for f in (curvature(t, False)[0] for t in trials)]
    classes = {}
    for eps in EPS:
        classes.setdefault(tuple(cups[eps]), []).append(eps)
    assert all(tuple(-e for e in eps) in members for members in classes.values() for eps in members)
    reps = [members[0] for members in classes.values()]
    rows = [[cups[eps][k] for eps in reps] for k in range(40)]
    solution, rank, _ = solve(rows, target)
    print("b. 40 fields of integer link angles on 2^4, the hypercube at the origin (2 pi times the limit of Eq. (49) "
          "against (f u_eps f)_h):")
    print("   conventions equal to Eq. (49) on all fields: %d of 16; different forms among the 16: %d (eps and -eps "
          "agree); their rank %d; Eq. (49) a linear combination of them: %s"
          % (sum(1 for eps in EPS if cups[eps] == target), len(classes), rank, "no" if solution is None else "yes"))
    assert not any(cups[eps] == target for eps in EPS) and len(classes) == 8 and rank == 7 and solution is None
    same = identity(lambda t: mean_cup(curvature(t, False)[0])(ORIGIN, TOP), lambda t: 2 * multilinear(t, ORIGIN))
    print("   the mean over the 16 conventions is 2 pi times the multilinear form (1 / pi)(F12 F34 - F13 F24 + F14 F23): "
          "%s (an identity: all 528 pairs of the 32 links of the hypercube)" % same)
    assert same
    slopes = ((0, 1, 4, 2), (0, 0, 3, 7), (0, 0, 0, 5), (0, 0, 0, 0))
    constant = {(x, mu): Fraction(sum(slopes[mu - 1][nu - 1] * x[nu - 1] for nu in DIRS)) for x in SITES for mu in DIRS}
    flat = curvature(constant, False)[0]
    values = {cc.displaced_cup(eps, flat, flat)(ORIGIN, TOP) for eps in EPS}
    print("   plaquette angles the same over the hypercube (a_mu = B_mu,nu x_nu on the links of the hypercube): the 16 "
          "conventions %s, Eq. (49) %s"
          % (", ".join(str(v) for v in sorted(values)), 2 * closed_form(constant, ORIGIN, DIRS)))
    assert values == {2 * closed_form(constant, ORIGIN, DIRS)}

    # c. the two coboundaries
    first = identity(lambda t: 2 * closed_form(t, ORIGIN, DIRS), lambda t: formula(curvature(t, False)[0])(ORIGIN, TOP))

    def with_n(t):
        f = curvature(t, False)[0]
        return cr.cup(f, f)(ORIGIN, TOP) + cr.delta(between(f))(ORIGIN, TOP)

    second = identity(lambda t: mean_cup(curvature(t, False)[0])(ORIGIN, TOP), with_n)
    print("c. identities of quadratic forms (528 pairs of links each):")
    print("   2 pi x Eq. (49) = mean over the conventions - dM, M = m_ab m_bg: %s" % first)
    print("   mean over the conventions = f u f + dN, N = (- m_ab d_ag + m_ag d_ab + m_bg d_ab) / 2: %s" % second)
    assert first and second
    angles = [random_angles(random.Random(3000 + k)) for k in range(60)]
    fields = [curvature(t, False)[0] for t in angles]
    minus_m = [2 * closed_form(t, ORIGIN, DIRS) - mean_cup(f)(ORIGIN, TOP) for t, f in zip(angles, fields)]
    n_term = [mean_cup(f)(ORIGIN, TOP) - cr.cup(f, f)(ORIGIN, TOP) for f in fields]
    whole = [a + b for a, b in zip(minus_m, n_term)]
    every = [(mu, i, j) for mu in DIRS for i in range(6) for j in range(i, 6)]
    kinds = {
        "means of two planes": [u for u in every if u[2] < 3 and u[1] != u[2]],
        "means": [u for u in every if u[2] < 3],
        "a mean and a difference": [u for u in every if u[1] < 3 <= u[2]],
        "a mean and a difference of two planes": [u for u in every if u[1] < 3 <= u[2] and u[2] != u[1] + 3],
        "means, and a mean and a difference": [u for u in every if u[1] < 3],
        "all products": every,
    }
    results = {}
    for label, right in (("Eq. (49) - mean", minus_m), ("mean - cup", n_term), ("Eq. (49) - cup", whole)):
        for kind, unknowns in kinds.items():
            results[(label, kind)] = solve([cube_row(f, unknowns) for f in fields], right)
    weights, rank, free = results[("Eq. (49) - mean", "means of two planes")]
    print("   Eq. (49) minus the mean as dG with G a sum of products of the means of two planes of the cube: %d weights, "
          "rank %d, free %d; the weights: %s for m_ab m_bg in each of the four cubes, 0 for the others"
          % (len(kinds["means of two planes"]), rank, free, weights[1]))
    assert free == 0 and all(w == (-1 if (i, j) == (0, 2) else 0)
                             for (mu, i, j), w in zip(kinds["means of two planes"], weights))
    line = []
    for label in ("Eq. (49) - mean", "mean - cup", "Eq. (49) - cup"):
        for kind in ("means", "a mean and a difference", "means, and a mean and a difference", "all products"):
            sol, rank, free = results[(label, kind)]
            line.append("%s by %s: %s" % (label, kind, "no" if sol is None else "yes (free %d)" % free))
    print("   as a coboundary of products of the six numbers m, d of the cube (one set of weights for each normal "
          "direction):\n      " + ";\n      ".join(line))
    assert results[("Eq. (49) - mean", "means")][0] is not None
    assert results[("Eq. (49) - mean", "a mean and a difference")][0] is None
    assert results[("mean - cup", "means")][0] is None
    assert results[("mean - cup", "a mean and a difference")][0] is not None
    assert results[("mean - cup", "a mean and a difference of two planes")][2] == 6
    assert results[("Eq. (49) - cup", "means")][0] is None
    assert results[("Eq. (49) - cup", "a mean and a difference")][0] is None
    assert results[("Eq. (49) - cup", "means, and a mean and a difference")][0] is not None
    sol, rank, free = results[("Eq. (49) - cup", "all products")]
    print("   Eq. (49) minus the cup product by all 84 products: rank %d; by a mean and a difference of two planes for "
          "the mean minus the cup product: free %d (the six kinds of plaquettes)"
          % (rank, results[("mean - cup", "a mean and a difference of two planes")][2]))
    assert sol is not None and rank == 54
    lists = [d for d in LISTS if all(closed_form(t, ORIGIN, d) == role_formula(t, ORIGIN, d) for t in angles[:12])]
    three = all(identity(lambda t, d=d: closed_form(t, ORIGIN, d), lambda t, d=d: role_formula(t, ORIGIN, d))
                for d in ((2, 1, 3, 4), (3, 1, 4, 2), (4, 3, 2, 1)))
    print("   the list d: Eq. (49) = sign(d) x mean - dM / 2 pi with M = m(first, middle) m(middle, last) in the order of "
          "the roles: %d of the 24 lists on 12 fields; as an identity for 2 1 3 4, 3 1 4 2, 4 3 2 1: %s"
          % (len(lists), three))
    assert len(lists) == 24 and three
    unknowns = []
    for (plane, other), sign in zip((((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))), (1, -1, 1)):
        for at in itertools.product((0, 1), repeat=4):
            unknowns.append((plane, other, sign, at))

    def pair_row(f):
        row = []
        for plane, other, sign, at in unknowns:
            x = LAT.shift(ORIGIN, [d for d, bit in zip(other, at[:2]) if bit])
            y = LAT.shift(ORIGIN, [d for d, bit in zip(plane, at[2:]) if bit])
            row.append(sign * f(x, plane) * f(y, other))
        return row

    more = [random_angles(random.Random(100 + k)) for k in range(60)]
    sol, rank, free = solve([pair_row(curvature(t, False)[0]) for t in angles + more],
                            [2 * closed_form(t, ORIGIN, DIRS) for t in angles + more])
    print("   (the prediction that failed) Eq. (49) with products of plaquettes in complementary planes only, 48 "
          "weights: %s (rank %d)" % ("no solution" if sol is None else "a solution", rank))
    assert sol is None

    # d. the SU(2) functions against the formula
    print("d. the SU(2) functions (W, P of Eq. (49), extrapolated) against the formula from the plaquette angles:")
    ang = {(x, mu): ax.test_angle(x, mu) for x in SITES for mu in DIRS}
    f, n = curvature(ang, True)
    assert all(n(x, s) == 0 for x in SITES for s in PLANES)
    w, p = code_terms(ang, 8)[ORIGIN]
    value = formula(f)(ORIGIN, TOP) / (2 * math.pi)
    print("   the abelian field of v0.88.0 (no flux), the hypercube at the origin: formula %+.12f; closed form of "
          "v0.88.0 minus it %.0e; P from 8 intervals minus it %+.1e; W %.0e"
          % (value, abs(closed_form(ang, ORIGIN, DIRS) / math.pi - value), p - value, abs(w)))
    assert abs(closed_form(ang, ORIGIN, DIRS) / math.pi - value) < 1e-14 and abs(p - value) < 2e-7 and abs(w) < 1e-12
    for n12, n34, sizes in ((1, 1, (4, 8) + ((16, 32) if long_run else ())), (1, -1, (8,))):
        ang = noisy_flux(n12, n34, 0.3)
        f, n = curvature(ang, True)
        da = cr.delta(cr.Cochain(LAT, 1, lambda x, s, ang=ang: ang[(x, s[0])]))
        margin = min(abs(abs(da(x, s) / (2 * math.pi) - n(x, s)) - 0.5) for x in SITES for s in PLANES)
        closed = all(cr.delta(n)(x, c) == 0 for x, c in LAT.cells(3))
        charge = cc.integrate(LAT, cr.cup(n, n))
        form, cup, mean = formula(f), cr.cup(f, f), mean_cup(f)
        print("   flux (%d, %d) on 2^4 with the noise 0.3 sin(1.3 x1 + 2.1 x2 + 0.7 x3 + 1.9 x4 + 0.9 mu): plaquette "
              "angles up to %.3f; plaquettes with n != 0: %d; da / 2 pi at least %.3f from a half-integer; dn = 0: %s; "
              "sum of n u n: %d"
              % (n12, n34, max(abs(f(x, s)) for x in SITES for s in PLANES),
                 sum(1 for x in SITES for s in PLANES if n(x, s)), margin, closed, charge))
        assert closed and charge == 2 * n12 * n34 and margin > 0.1
        totals = [sum(c(x, TOP) for x in SITES) / (4 * math.pi ** 2) for c in (form, cup, mean)]
        print("      sums over the lattice / 2 pi: formula %.10f, (1 / 2 pi) f u f %.10f, mean over the conventions "
              "%.10f; on one hypercube: formula / pi from %.4f to %.4f; |formula - (1 / 2 pi) f u f| up to %.4f, "
              "|dM| / 2 pi up to %.4f, |dN| / 2 pi up to %.4f"
              % (totals[0], totals[1], totals[2],
                 min(form(x, TOP) for x in SITES) / (2 * math.pi ** 2), max(form(x, TOP) for x in SITES) / (2 * math.pi ** 2),
                 max(abs(form(x, TOP) - cup(x, TOP)) for x in SITES) / (2 * math.pi),
                 max(abs(form(x, TOP) - mean(x, TOP)) for x in SITES) / (2 * math.pi),
                 max(abs(mean(x, TOP) - cup(x, TOP)) for x in SITES) / (2 * math.pi)))
        assert all(abs(t - charge) < 1e-12 for t in totals)
        errors = []
        for size in sizes:
            terms = code_terms(ang, size)
            worst = max(abs(wrap(terms[x][1] - form(x, TOP) / (2 * math.pi))) for x in SITES)
            unwrapped = max(abs(terms[x][1] - form(x, TOP) / (2 * math.pi)) for x in SITES)
            total = sum(terms[x][1] for x in SITES) / (2 * math.pi)
            errors.append(worst)
            print("      extrapolated from %2d intervals, the 16 hypercubes: largest |P - formula| %.2e (the same "
                  "without mod 2 pi: %s); largest |W| %.0e; sum of P / 2 pi %.8f"
                  % (size, worst, abs(unwrapped - worst) < 1e-12, max(abs(terms[x][0]) for x in SITES), total))
            assert max(abs(terms[x][0]) for x in SITES) < 1e-12 and abs(unwrapped - worst) < 1e-12
            assert abs(total - charge) < 30 * worst + 1e-9
        assert errors[-1] < 1e-4 if len(errors) == 1 else all(12 < a / b < 20 for a, b in zip(errors, errors[1:]))

    # e. the numbers of the tests
    print("e. the numbers of the tests:")
    z = zs[1]
    print("   Villain-Chen-abelian-instanton-number: the sums of I_h and of (s u s)_h for the flux z of the test are "
          "2 Pf(z) = %d; the number of different values among the 16 conventions for a closed 2-cochain: 8" % (2 * pfaffian(z)))
    ang = noisy_flux(1, 1, 0.3)
    f, n = curvature(ang, True)
    form, cup, mean = formula(f), cr.cup(f, f), mean_cup(f)
    terms = code_terms(ang, 8)
    different = len({nano(cc.displaced_cup(eps, f, f)(ORIGIN, TOP) / (2 * math.pi)) for eps in EPS})
    print("   NonAbelian-su2-abelian-cup-product (flux (1, 1) with the noise): largest |W| %.0e; largest |P - formula| "
          "mod 2 pi %.2e (bound of the test 10^-4); dn = 0; sum of n u n %d; |sum of the formula / 2 pi - 2| %.0e; "
          "|sum of P / 2 pi - 2| %.1e (bound 10^-4)"
          % (max(abs(terms[x][0]) for x in SITES),
             max(abs(wrap(terms[x][1] - form(x, TOP) / (2 * math.pi))) for x in SITES),
             cc.integrate(LAT, cr.cup(n, n)),
             abs(sum(form(x, TOP) for x in SITES) / (4 * math.pi ** 2) - 2),
             abs(sum(terms[x][1] for x in SITES) / (2 * math.pi) - 2)))
    numbers = [nano(c(ORIGIN, TOP) / (2 * math.pi)) for c in (form, cup, mean)]
    print("   at the origin, in 10^-9: formula %d, (1 / 2 pi) f u f %d, mean over the conventions %d; different values "
          "among the 16 conventions: %d" % (numbers[0], numbers[1], numbers[2], different))
    assert numbers == [936535776, 846250813, 820660870] and different == 8
    for eps in EPS:
        assert abs((1e9 * cc.displaced_cup(eps, f, f)(ORIGIN, TOP) / (2 * math.pi)) % 1 - 0.5) > 0.01
    for c in (form, cup, mean):
        assert abs((1e9 * c(ORIGIN, TOP) / (2 * math.pi)) % 1 - 0.5) > 0.05
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long")
