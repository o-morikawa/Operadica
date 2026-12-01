#!/usr/bin/env python3
"""
Reference checks (pure Python, exact rational arithmetic) for the identities of
the notebooks in Templates/ that are not already in Tests/*.wlt.

L_k(a, n, phi) is the modified Villain Chern-Simons Lagrangian (ModifiedVillainCS
of Operadica`Gauge`), q(m, n) = m cup n + n cup m + m cup_1 dn + dm cup m is
ChernSimonsLargeGaugeAnomaly.  Checked for random cochains on a hypercubic
lattice and on simplices, with 2 pi replaced by several integers (the
identities are polynomial in pi):

  template 1   the 0-form gauge transformation a -> a + d lambda, phi -> phi - k lambda
               on simplices (on cubes it is the test Gauge-Villain-CS-0form):
                   L_k(a + d lambda, n, phi - k lambda) - L_k(a, n, phi)
                     = d[ (k / 4 pi) lambda cup da - k lambda cup n + (k / 2) d lambda cup_1 n ]

  template 2   the background field B of the Z_N 1-form symmetry as a fractional flux,
               and the background gauge transformation a -> a + (2 pi / N) beta, B -> B + d beta.
               cross term     beta cup n + n cup beta + beta cup_1 dn
                                = 2 n cup beta + d(beta cup_1 n) - d beta cup_1 n + 2 beta cup_1 dn
                                = 2 beta cup n - d(beta cup_1 n) + d beta cup_1 n
               minimal        L_k(a', n + B' / N, phi) - L_k(a, n + B / N, phi)
                                = d[ -(k / 2N) beta cup a ] - k pi (cross / N + q(beta, B) / N^2)
                                = -(k / 2N) d(beta cup a) + (k pi / N) d(beta cup_1 n)
                                  - (2 pi k / N) beta cup n - (k pi / N) d beta cup_1 n
                                  - (k pi / N^2) q(beta, B)
               counterterm    with G = L_k(a, n + B / N, phi) + (k pi / N) B cup_1 n:
                                G' - G = d[ -(k / 2N) beta cup a + (k pi / N) beta cup_1 n ]
                                         - 2 pi (k / N) beta cup n - 2 pi (k / 2 N^2) q(beta, B)
                              for all cochains: no condition on dn, dB or d beta.

  candidates   the lists of candidates that the templates give to CochainLinearSolve are
               linearly independent as cochains (so the solutions are unique): their
               values on one random configuration have full rank.

Run:  python3 reference/templates_reference.py
"""

import random
from fractions import Fraction as Fr

import cubical_reference as cr
import simplicial_reference as sr
from villain_reference import Calc, chern_simons


def q(C, m, n):
    """ChernSimonsLargeGaugeAnomaly[m, n]"""
    return C.lin(3, (1, C.cup(m, n)), (1, C.cup(n, m)), (1, C.cup(m, C.d(n), 1)), (1, C.cup(C.d(m), m)))


def values(C, u, deg):
    """the values of a cochain on all cells of the lattice, or on the simplex"""
    if C.kind == "cube":
        return [u.f(x, S) for x, S in C.lat.cells(deg)]
    return sr.vec(u, C.n)


def rank(rows):
    rows = [list(map(Fr, r)) for r in rows]
    rk, col, ncol = 0, 0, len(rows[0])
    while rk < len(rows) and col < ncol:
        piv = next((i for i in range(rk, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            col += 1
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col] / rows[rk][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
        col += 1
    return rk


def check_gauge(C, k, tau, rng):
    """template 1: the 0-form gauge transformation"""
    a, n, phi, lam = C.rand(1, rng), C.rand(2, rng), C.rand(0, rng), C.rand(0, rng)
    a2 = C.lin(1, (1, a), (1, C.d(lam)))
    phi2 = C.lin(0, (1, phi), (-k, lam))
    change = C.lin(3, (1, chern_simons(C, k, a2, n, phi2, tau)), (-1, chern_simons(C, k, a, n, phi, tau)))
    prim = C.lin(2, (Fr(k, 2 * tau), C.cup(lam, C.d(a))), (-k, C.cup(lam, n)), (Fr(k, 2), C.cup(C.d(lam), n, 1)))
    assert C.equal(change, C.d(prim), 3)


def check_background(C, k, N, tau, rng):
    """template 2: the background gauge transformation, without and with the counterterm"""
    a, n, phi = C.rand(1, rng), C.rand(2, rng), C.rand(0, rng)
    beta, B = C.rand(1, rng), C.rand(2, rng)
    a3 = C.lin(1, (1, a), (Fr(tau, N), beta))
    B3 = C.lin(2, (1, B), (1, C.d(beta)))

    cross = C.lin(3, (1, C.cup(beta, n)), (1, C.cup(n, beta)), (1, C.cup(beta, C.d(n), 1)))
    assert C.equal(cross, C.lin(3, (2, C.cup(n, beta)), (1, C.d(C.cup(beta, n, 1))), (-1, C.cup(C.d(beta), n, 1)),
                                (2, C.cup(beta, C.d(n), 1))), 3)
    assert C.equal(cross, C.lin(3, (2, C.cup(beta, n)), (-1, C.d(C.cup(beta, n, 1))), (1, C.cup(C.d(beta), n, 1))), 3)

    def minimal(aa, BB):
        return chern_simons(C, k, aa, C.lin(2, (1, n), (Fr(1, N), BB)), phi, tau)

    change = C.lin(3, (1, minimal(a3, B3)), (-1, minimal(a, B)))
    assert C.equal(change, C.lin(3, (Fr(-k, 2 * N), C.d(C.cup(beta, a))), (Fr(-k * tau, 2 * N), cross),
                                 (Fr(-k * tau, 2 * N * N), q(C, beta, B))), 3)
    cands = [C.d(C.cup(beta, a)), C.d(C.cup(beta, n, 1)), C.cup(beta, n), C.cup(C.d(beta), n, 1), q(C, beta, B)]
    coeffs = [Fr(-k, 2 * N), Fr(k * tau, 2 * N), Fr(-k * tau, N), Fr(-k * tau, 2 * N), Fr(-k * tau, 2 * N * N)]
    assert C.equal(change, C.lin(3, *zip(coeffs, cands)), 3)

    def gauged(aa, BB):
        return C.lin(3, (1, minimal(aa, BB)), (Fr(k * tau, 2 * N), C.cup(BB, n, 1)))

    change = C.lin(3, (1, gauged(a3, B3)), (-1, gauged(a, B)))
    prim = C.lin(2, (Fr(-k, 2 * N), C.cup(beta, a)), (Fr(k * tau, 2 * N), C.cup(beta, n, 1)))
    assert C.equal(change, C.lin(3, (1, C.d(prim)), (Fr(-k * tau, N), C.cup(beta, n)),
                                 (Fr(-k * tau, 2 * N * N), q(C, beta, B))), 3)


def check_candidates(rng):
    """the candidate lists of the templates are linearly independent"""
    C = Calc("cube", cr.Lattice(3, 2))
    a, n, phi = C.rand(1, rng), C.rand(2, rng), C.rand(0, rng)
    lam, beta, B = C.rand(0, rng), C.rand(1, rng), C.rand(2, rng)
    lists = {
        "template 1, 4.3": [C.d(C.cup(lam, C.d(a))), C.d(C.cup(lam, n)), C.d(C.cup(C.d(lam), n, 1))],
        "template 1, 4.5": [C.cup(C.d(lam), C.d(n), 1), C.d(C.cup(lam, C.d(a))), C.d(C.cup(lam, n)),
                            C.d(C.cup(C.d(lam), n, 1))],
        "template 2, 4.1": [C.d(C.cup(beta, a)), C.d(C.cup(beta, n, 1)), C.cup(beta, n), C.cup(C.d(beta), n, 1),
                            q(C, beta, B)],
        "template 5, 4.2": [C.cup(a, C.d(n), 1), C.cup(phi, C.d(n))],
    }
    ranks = {}
    for name, cands in lists.items():
        columns = list(zip(*[values(C, u, 3) for u in cands]))
        ranks[name] = rank([list(c) for c in columns])
        assert ranks[name] == len(cands), name
    return ranks


def main():
    rng = random.Random(20261201)

    cnt = 0
    for tau in (3, 5, 7):
        for C in (Calc("cube", cr.Lattice(3, 2)), Calc("simplex", n=3)):
            for k in (1, 2, 3):
                check_gauge(C, k, tau, rng)
                cnt += 1
    print("template 1: the 0-form gauge transformation is a total derivative, on cubes and on simplices"
          " (%d cases)  True" % cnt)

    cnt = 0
    for tau in (3, 5, 7):
        for C in (Calc("cube", cr.Lattice(3, 2)), Calc("simplex", n=3)):
            for k in (1, 2, 4):
                for N in (2, 3):
                    check_background(C, k, N, tau, rng)
                    cnt += 1
    print("template 2: the background gauge transformation: cross term, minimal coupling and its decomposition,"
          " the cup-1 counterterm (%d cases)  True" % cnt)

    print("candidates of CochainLinearSolve are linearly independent, ranks:", check_candidates(rng), " True")


if __name__ == "__main__":
    main()
