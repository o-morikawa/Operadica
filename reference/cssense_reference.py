#!/usr/bin/env python3
"""Operadica reference: the sense of the turn of the cup product -- the reversed cycle, and the net
flux of a static line around the line during the cycle (continuation of cscycle_reference.py and
csflow_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034, Fig. 22).

cscycle_reference.py: the conventions (1, 1), (-1, 1), (-1, -1), (1, -1), (1, 1) of the first two
directions follow each other along tau, and X, Y are the phases (units of pi / k) of rectangles in
the (x, tau) and (y, tau) planes through the whole cycle.  The displacement (e_x, e_y) / 2 of the
cup product turns in the sense E -> N -> W -> S.

csflow_reference.py: the phase of a rectangle is minus twice the flux of one static line that
crosses a half plane through the line (E: y = Y0, x > X0; N: x = X0, y > Y0; W; S), summed over
tau, in units of the total flux of the line and positive in the sense E -> N -> W -> S.

Statements 1-3 were written before the computation, 4 as a guess.

1. The reversed cycle (1, 1), (1, -1), (-1, -1), (-1, 1), (1, 1) obeys the recursion of
   cscycle_reference.py with the other sign of the term of the slices, +i (m/2) h_n^2 (rise of chi),
   and its phases are minus those of the cycle with the two directions exchanged,
   X_reversed(L1, L2) = -Y(L2, L1) and Y_reversed(L1, L2) = -X(L2, L1): the reflection x <-> y turns
   the cycle into the reversed one and k into -k, and the phases in units of pi / k do not depend on
   the sign of k.  Checked with the Gaussian integral of the reversed cycle (the flux to 10^-13;
   on 16 x 16 x 40, width 6, beta / k = 0.1: -0.284088027 and -0.284088025, the chain -0.284088026).

2. During the cycle the flux of the line crosses each of the four half planes with the same net
   amount c = -X / 2.  From the field of the Gaussian integral (24 x 24, the four changes on four
   consecutive slices, the half planes up to the distance 6):

       beta / k    c_E        c_N        c_W        c_S        -X / 2 (chain; width 6, 12)
       0.1         -0.14195   -0.14204   -0.14195   -0.14204   -0.14204, -0.14195
       1/64        -0.97703   -0.97690   -0.97704   -0.97690   -0.97690, -0.97704

   X is positive, so c is negative: measured by the net flux, the flux of the line goes around the
   line against the turn of the displacement.  At beta / k = 1/64 it does so 0.98 times.

3. Flux tubes that follow the displacement once around the line cross every half plane once in
   the positive sense: c = 1 and X = -2.  (For one change, statement 5 of csflow_reference.py:
   c_N = (1 + e) / 4 and c_E = (1 - e) / 4; over the cycle every half plane gets both twice.)
   In the terms of Eq. (7.7) of the paper a change of the linking number by 1 is X = -2 or X = 2;
   the value 2 that X passes between beta / k = 1/64 and 1/80 (cscycle_reference.py) is that of a
   turn against the displacement.

4. Most of the crossing is next to the line (a guess from one layer; found): by the distance 0, 1,
   2, 3, 4 from the line the half plane E is crossed by -0.0554, -0.0640, -0.0194, -0.0034,
   -0.0001 at beta / k = 0.1 and by -0.8795, -0.1654, +0.0457, +0.0200, +0.0021 at 1/64.

5. The numbers of the test Villain-chern-simons-maxwell-cycle-sense.

Run:  python3 reference/cssense_reference.py      (about 11 seconds)
Only the standard library is used.
"""

import math

import cslayer_reference as cl
import csslow_reference as cs
import cschain_reference as cc
import csflow_reference as cfl
import cscycle_reference as cy

LEVEL = 2


def phases(ratio, sizes, width, steps, between, sense=1):
    """X and Y (units of pi / k) of the cycle (sense = 1) or of the reversed cycle (sense = -1): the reversed cycle
    at the momentum (q_x, q_y) is the cycle at (q_y, q_x) with the other sign of the term of the slices"""
    m = 1 / (2 * math.pi * ratio)
    lx, ly = sizes
    layers, rises = cy.layout(steps, between)
    x = y = 0.0
    for i in range(lx):
        for j in range(ly):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / lx, 2 * math.pi * j / ly)
            g = cy.solve(q, m, layers, rises)[0] if sense == 1 else cy.solve((q[1], q[0]), m, layers, rises, 1.0)[0]
            g /= 4 - 2 * math.cos(q[0]) - 2 * math.cos(q[1])
            x += (2 - 2 * math.cos(q[0] * width)) * g
            y += (2 - 2 * math.cos(q[1] * width)) * g
    return m * x / (lx * ly), m * y / (lx * ly)


def reversed_cycle(length, first, steps, between):
    """the reversed cycle on a periodic lattice: the changes flip the directions 2, 1, 2, 1"""
    firsts = [first + k * (steps + between - 1) for k in range(4)]
    ramps = [(c, (lambda tau, start=start: min(1.0, max(0.0, (tau - start) / steps)))) for c, start in zip((2, 1, 2, 1), firsts)]
    return cs.Cycle(length, ramps), firsts


def crossings(ratio, size, length, first, reach, margin):
    """c_E, c_N, c_W, c_S by the distance from the line, for the cycle on four consecutive slices"""
    product, firsts = cy.lattice_cycle(length, first, 1, 1)
    flux = cfl.static_line(ratio, size, length, product)
    taus = range(firsts[0] + 1 - margin, firsts[0] + 4 + margin)
    return {"E": [-sum(flux(d, 0, t, (1, 3)) for t in taus) for d in range(reach)],
            "W": [sum(flux(-1 - d, 0, t, (1, 3)) for t in taus) for d in range(reach)],
            "N": [-sum(flux(0, d, t, (2, 3)) for t in taus) for d in range(reach)],
            "S": [sum(flux(0, -1 - d, t, (2, 3)) for t in taus) for d in range(reach)]}


def main():
    beta = 0.2
    m = LEVEL / (2 * math.pi * beta)

    # 1. the reversed cycle
    product, firsts = reversed_cycle(40, 17, 1, 1)
    assert cl.gauge_defect(40, product) < 1e-13
    layers, rises = cy.layout(1, 1)
    worst = 0.0
    for q in cc.MOMENTA:
        field = cc.kernel_flux(q, 40, product, beta)
        flux = cy.solve((q[1], q[0]), m, layers, rises, 1.0)[1]
        worst = max(worst, max(abs(value - field[firsts[0] + 1 + j]) for j, value in enumerate(flux)))
    print("1. the reversed cycle: the flux against the Gaussian field %.1e" % worst)
    assert worst < 1e-13
    rx, ry = cl.rect((1, 3), (1, 1, 6), 6, 28), cl.rect((2, 3), (1, 1, 6), 6, 28)
    direct = [value.imag * LEVEL / math.pi for value in cl.responses((16, 16, 40), product, beta, LEVEL, [rx, ry])]
    back = phases(0.1, (16, 16), 6, 1, 1, -1)
    print("   16 x 16, width 6: chain X = %.9f, Y = %.9f; Gaussian integral %.9f, %.9f" % (back[0], back[1], direct[0], direct[1]))
    assert abs(back[0] - direct[0]) < 5e-9 and abs(back[1] - direct[1]) < 5e-9
    turn, other = phases(0.03, (12, 16), 5, 1, 1), phases(0.03, (16, 12), 5, 1, 1, -1)
    print("   12 x 16, width 5, beta / k = 0.03: X = %.12f, Y = %.12f; reversed on 16 x 12: %.12f, %.12f" % (turn + other))
    assert abs(other[0] + turn[1]) < 1e-13 and abs(other[1] + turn[0]) < 1e-13

    # 2., 4. the net flux across the half planes
    known = {0.1: (-0.14195, -0.14204), 1 / 64: (-0.97703, -0.97690)}
    for ratio, length, first, margin in ((0.1, 40, 17, 12), (1 / 64, 72, 33, 28)):
        found = crossings(ratio, 24, length, first, 6, margin)
        total = {key: sum(values) for key, values in found.items()}
        narrow, wide = phases(ratio, (24, 24), 6, 1, 1)[0], phases(ratio, (24, 24), 12, 1, 1)[0]
        print("2. beta / k = %.5f, 24 x 24 x %d: c_E %+.5f, c_N %+.5f, c_W %+.5f, c_S %+.5f; -X / 2 = %+.5f (width 6), %+.5f (width 12)"
              % (ratio, length, total["E"], total["N"], total["W"], total["S"], -narrow / 2, -wide / 2))
        print("   the half plane E by the distance from the line: " + ", ".join("%+.4f" % value for value in found["E"]))
        assert all(abs(total[key] + narrow / 2) < 3e-4 for key in total)
        assert abs(total["E"] - known[ratio][0]) < 2e-5 and abs(total["N"] - known[ratio][1]) < 2e-5
        assert abs(sum(found["E"][:2])) > 0.8 * abs(total["E"])
    print("3. flux tubes that follow the displacement once around the line: c = 1, X = -2")

    # 5. the numbers of the test
    print("5. phases(beta = 0.06, k = 2, {1, 1, -1}, 16 x 12, w = 5) = %.12f, %.12f" % other)
    print("   phases(beta = 0.2, k = 2, {1, 1, -1}, 16 x 16, w = 6) = %.12f, %.12f" % phases(0.1, (16, 16), 6, 1, 1, -1))
    print("   phases(beta = 0.2, k = 2, {2, 2, -1}, 16 x 16, w = 6) = %.12f, %.12f" % phases(0.1, (16, 16), 6, 2, 2, -1))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
