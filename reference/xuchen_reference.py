"""
Reference for the first comparison with the lattice Chern-Simons-Maxwell
theory of Xu and Chen (arXiv:2410.11034, arXiv:2601.04318):
CoboundaryPseudoDeterminant, TorusReidemeisterTorsion of Operadica`Villain`
and GaussMilgramSum of Operadica`EnCategories`.

1. Eq. (5.12) of arXiv:2410.11034: on the three-torus

       R = det'(d_2) det'(d_0) / det'(d_1) = 1,      det'(d_2) = det'(d_0^T),

   det' the product of the nonzero eigenvalues (for d_k: of the nonzero
   singular values, the square root of det'(d_k^T d_k)).  Here, on a periodic
   lattice with d directions, V sites and tau spanning trees
   (monopole_reference.py):

       det'(d_k^T d_k) = (V tau)^binom(d - 1, k),

   so the alternating product of det'(d_k) is (V tau)^(sum of (-1)^k binom(d - 1, k) / 2),
   which is 1 for d >= 2, and binom(2, 2) = binom(2, 0) gives det'(d_2) = det'(d_0).

2. Eq. (2) of arXiv:2601.04318 (Gauss-Milgram): the sum of exp(2 pi i h) over
   the lines is sqrt(N) exp(2 pi i c / 8).  For U(1) at an even level k > 0 the
   lines j = 0, ..., k - 1 have h = j^2 / (2 k), and the sum is
   sqrt(k) exp(2 pi i / 8): c = 1 modulo 8.  At an odd level the lines are
   j = 0, ..., 2 k - 1 and the sum is 0, because the line k is a transparent fermion.

3. Eqs. (2.6), (2.8), (2.9) of arXiv:2410.11034: with the Lagrangian
       L(A, s) = (k / (4 pi)) (A cup dA - A cup 2 pi s - 2 pi s cup A),
   under A -> A + 2 pi n, s -> s + dn (their n is the m of VillainLargeGaugeTransform,
   their s the integer field n of VillainField):
       L -> L - (k / 2) d(n cup A) - k pi (n cup s + s cup n + dn cup n),
   as cochains, for every s (closed or not).

Checked here: 1 with exact determinants on lattices with one to four
directions; 2 for the levels 1 to 12; 3 on random integer fields with an
integer T in the place of 2 pi (the common factor k / (2 T) left out).

Run:  python3 reference/xuchen_reference.py      (a few seconds)
"""

import cmath
import math
import sys
from fractions import Fraction as Fr

import random

import cubical_reference as cr
from oddlevel_reference import Torus
from duality_reference import cells
from monopole_reference import volume, binom, spanning_trees, pseudo_det_laplacian


def check_torsion():
    out = []
    for dims in ((3,), (5,), (2, 3), (3, 3), (3, 4), (2, 2, 2), (2, 2, 3), (2, 3, 4), (3, 3, 3), (2, 2, 2, 2)):
        lat = Torus(dims)
        d, base = lat.d, volume(lat) * spanning_trees(lat)
        dets = [pseudo_det_laplacian(lat, k) for k in range(d)]
        for k in range(d):
            assert dets[k] == base ** binom(d - 1, k), (dims, k)
        squared = Fr(1)
        for k in range(d):
            squared *= Fr(dets[k]) ** ((-1) ** k)
        assert squared == (1 if d >= 2 else base), dims
        if d == 3:
            assert dets[2] == dets[0]
        out.append((dims, [int(v) for v in dets]))
    return out


def gauss_milgram(level):
    count = level if level % 2 == 0 else 2 * level
    return sum(cmath.exp(2j * math.pi * Fr(j * j, 2 * level)) for j in range(count))


def check_gauss():
    worst = 0.0
    for level in range(1, 13):
        value = gauss_milgram(level)
        expected = math.sqrt(level) * cmath.exp(2j * math.pi / 8) if level % 2 == 0 else 0
        worst = max(worst, abs(value - expected))
    return worst


def check_action(rng):
    count = 0
    for dims in ((3, 3, 3), (2, 3, 4)):
        lat = Torus(dims)
        for T in (1, 5, 7):
            for _ in range(3):
                a, m = lat.random_cochain(1, rng, 2), lat.random_cochain(1, rng, 2)
                s = lat.random_cochain(2, rng, 2)

                def lagrangian(conn, flux):
                    cup = cr.higher_cup
                    return cr.comb(lat, 3, [(1, cup(0, conn, cr.delta(conn))), (-T, cup(0, conn, flux)),
                                            (-T, cup(0, flux, conn))])

                moved_a = cr.comb(lat, 1, [(1, a), (T, m)])
                moved_s = cr.comb(lat, 2, [(1, s), (1, cr.delta(m))])
                lhs = cr.comb(lat, 3, [(1, lagrangian(moved_a, moved_s)), (-1, lagrangian(a, s))])
                cup = cr.higher_cup
                rhs = cr.comb(lat, 3, [(-T, cr.delta(cup(0, m, a))), (-T * T, cup(0, m, s)), (-T * T, cup(0, s, m)),
                                       (-T * T, cup(0, cr.delta(m), m))])
                assert all(lhs(x, S) == rhs(x, S) for x, S in cells(lat, 3))
                count += 1
    return count


def main():
    print("3. the change of the Chern-Simons term of Eq. (2.6) under the 1-form gauge transformation: %d fields"
          % check_action(random.Random(20261205)))
    table = check_torsion()
    print("1. det'(d_k^T d_k) = (V tau)^binom(d-1, k) and the torsion: %d lattices" % len(table))
    for dims, dets in table:
        if dims in ((2, 3), (2, 2, 2), (2, 2, 3)):
            print("   %s: %s" % (dims, dets))
    worst = check_gauss()
    print("2. the Gauss-Milgram sums of the levels 1 to 12: largest difference %.2e" % worst)
    assert worst < 1e-12
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
