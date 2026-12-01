"""
Reference for the comparison of GuWenGrassmannSign of Operadica`Villain` with
the Grassmann integral of Chen and Tata, Eqs. (51), (52) of arXiv:2106.05274,
in three dimensions (ChenTataGrassmannSign).

Chen and Tata: for a 2-cochain alpha modulo 2 on the cubic lattice,

    sigma(alpha) = integral over the faces e with alpha(e) = 1 of d theta_e d theta-bar_e
                   of the product over the cubes c of u(c),
    u(c) = theta_(3+) theta_(2-) theta_(1+) theta-bar_(3-) theta-bar_(2+) theta-bar_(1-)   (d odd),

where i+ and i- are the faces of the cube in the directions +x_i and -x_i,
and a variable is present when alpha is 1 on its face.  Every face has
theta in one of its two cubes and theta-bar in the other.

Their text does not say which of theta-bar theta and theta theta-bar has the
integral 1.  The two choices differ by (-1)^(number of faces of alpha), which
is 1 on coboundaries and (-1)^(L_rho) on a straight flux tube in the
direction rho.  So:

    weight 1 for theta-bar theta:  sigma = GuWenGrassmannSign[dims]            (periodic)
    weight 1 for theta theta-bar:  sigma = GuWenGrassmannSign[dims, {(-1)^L1, (-1)^L2, (-1)^L3}]

and on a lattice with even sides there is no difference.

Checked here (the integral is coded from the formula above, apart from the
existing grassmann_reference.py):

 a. the two equalities, on all eight flux classes and on random closed
    cochains (3x3x3, 3x3x4, 3x4x5, 4x4x4, 2x3x4);
 b. their Eq. (48), sigma(a) sigma(b) = sigma(a + b) (-1)^(sum of a cup_1 b);
    Eq. (49), +1 on the coboundary of a link; Eq. (50) for d = 3,
    sigma(d lambda) = (-1)^(sum of lambda cup d lambda);
 c. the numbers of the tests.

The same for the fermion path integral of J.-Y. Chen, Eqs. (82), (83) of
arXiv:1902.06756, the sign z_chi[s] of the odd levels in arXiv:2410.11034
(ChenFermionSign).  There a cube contributes

    psi(+x) psi(-z) psi(+y) psi-bar(-x) psi-bar(+z) psi-bar(-y),

and the mass factor 1 + psi-bar psi fixes the measure: the integral of
psi-bar psi is 1.  Coded from this formula, it equals GuWenGrassmannSign[dims]
on the same cochains (check a).

Run:  python3 reference/chentata_reference.py      (a few seconds)
"""

import itertools
import random
import sys

import cubical_reference as cr
from oddlevel_reference import Torus, thooft, add, integrate
from cech_reference import addv, unit
from grassmann_reference import COMP, perm_sign, site_index, grassmann, gu_wen, closed_sample

ORDER = ("F3", "B2", "F1", "B3", "F2", "B1")       # 3+, 2-, 1+, 3-, 2+, 1-
THETA = ("F3", "B2", "F1")                         # these carry theta, the others theta-bar


def chen_tata(lat, n, bar_first=True):
    """Eqs. (51), (52) for d = 3.  bar_first: theta-bar theta has the integral 1"""
    dims = lat.dims
    seq = []
    for x in lat.points():
        for slot in ORDER:
            mu = int(slot[1])
            y = addv(x, unit(mu), dims) if slot[0] == "F" else x
            if n(y, COMP[mu]) % 2:
                is_theta = slot in THETA
                seq.append(2 * (3 * site_index(y, dims) + mu - 1) + int(is_theta == bar_first))
    return perm_sign(seq)


CHEN = ("F1", "B3", "F2", "B1", "F3", "B2")        # +x, -z, +y, -x, +z, -y
PSI = ("F1", "B3", "F2")                           # these carry psi, the others psi-bar


def chen_fermion(lat, n):
    """Eqs. (82), (83) of arXiv:1902.06756; psi-bar psi has the integral 1"""
    dims = lat.dims
    seq = []
    for x in lat.points():
        for slot in CHEN:
            mu = int(slot[1])
            y = addv(x, unit(mu), dims) if slot[0] == "F" else x
            if n(y, COMP[mu]) % 2:
                seq.append(2 * (3 * site_index(y, dims) + mu - 1) + int(slot in PSI))
    return perm_sign(seq)


def flux_classes(lat):
    return [thooft(lat, {(1, 2): b[0], (1, 3): b[1], (2, 3): b[2]}) for b in itertools.product((0, 1), repeat=3)]


def check_equal(rng):
    """a"""
    count = 0
    for dims in ((3, 3, 3), (3, 3, 4), (3, 4, 5), (4, 4, 4), (2, 3, 4)):
        lat = Torus(dims)
        twisted = gu_wen(lat, tuple((-1) ** L for L in dims))
        fields = flux_classes(lat) + [closed_sample(lat, rng) for _ in range(40)]
        for n in fields:
            assert chen_tata(lat, n, True) == grassmann(lat, n), dims
            assert chen_tata(lat, n, False) == twisted(n), dims
            assert chen_fermion(lat, n) == grassmann(lat, n), dims
            count += 1
    return count


def check_properties(rng):
    """b"""
    count = 0
    for dims in ((3, 3, 3), (3, 3, 4), (4, 4, 4)):
        lat = Torus(dims)
        for bar_first in (True, False):
            for mu in (1, 2, 3):
                link = lat.table(1, {((1, 0, 2), (mu,)): 1})
                assert chen_tata(lat, cr.delta(link), bar_first) == 1
            S = [closed_sample(lat, rng) for _ in range(6)]
            for a, b in itertools.combinations(S, 2):
                cup1 = integrate(lat, cr.higher_cup(1, a, b)) % 2
                lhs = chen_tata(lat, a, bar_first) * chen_tata(lat, b, bar_first)
                assert lhs == chen_tata(lat, add(lat, 2, a, b), bar_first) * (-1) ** cup1
                count += 1
            for _ in range(8):
                lam = lat.random_cochain(1, rng, 1)
                expo = integrate(lat, cr.higher_cup(0, lam, cr.delta(lam))) % 2
                assert chen_tata(lat, cr.delta(lam), bar_first) == (-1) ** expo
                count += 1
    return count


def test_numbers():
    out = []
    for dims in ((3, 3, 3), (3, 3, 4), (4, 4, 4)):
        lat = Torus(dims)
        out.append((dims, [chen_tata(lat, n, True) for n in flux_classes(lat)],
                    [chen_tata(lat, n, False) for n in flux_classes(lat)]))
    return out


def main():
    rng = random.Random(20261204)
    print("a. the two equalities with GuWenGrassmannSign: %d cochains" % check_equal(rng))
    print("b. Eqs. (48), (49), (50) of Chen and Tata: %d cases" % check_properties(rng))
    for dims, first, second in test_numbers():
        print("   %s: the eight flux classes (z12, z13, z23 = 000, 001, ..., 111)" % (dims,))
        print("      theta-bar theta:", first)
        print("      theta theta-bar:", second)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
