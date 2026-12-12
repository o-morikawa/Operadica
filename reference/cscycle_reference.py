#!/usr/bin/env python3
"""Operadica reference: the cycle of four changes of the cup product as one chain for the flux
(continuation of cschain_reference.py and csprofile_reference.py; Section 7.2 of Xu and Chen,
arXiv:2410.11034, Figs. 21 and 22).

The cycle (csslow_reference.CHANGES): the conventions DisplacedCup[(1, 1, 1)], [(-1, 1, 1)],
[(-1, -1, 1)], [(1, -1, 1)] and again [(1, 1, 1)] follow each other along tau; the four changes flip
the directions 1, 2, 1, 2 (rule F, the product InterpolatedCup of Operadica`Lattice`).  A convention
with the signs (e_x, e_y) has phi = e^{i (e_x q_x + e_y q_y)/2}, C = Re phi and the static flux
b = -m C / (lam + m^2 C^2); on a layer where a change is in progress, phi = (1 - chi) phi_before +
chi phi_after.  Notation of cschain_reference.py.

Statements 1-6 were written before the computation (6 as a guess); 7 was found with this program.

1. For every change of the cycle the flux obeys the recursion of cschain_reference.py with the term
   -i (m/2) h_n^2 (rise of chi) on the slices where chi rises, n the direction that is not flipped:

     t_tau B_{tau+1} + conj(t_{tau-1}) B_{tau-1}
       - [lam + 2 - i (m/2) h_n^2 dchi_tau + (m^2/4)(|phi_tau|^2 + |phi_{tau-1}|^2)] B_tau
       = (m/2)(phi_tau + conj(phi_{tau-1})).

   (The form follows from the first change by the symmetry x <-> y and from the vanishing of the
   divergence of the two space equations; the signs were then checked.)  So the whole cycle, with
   ramps over T layers and with layers of a fixed convention between the changes, is one tridiagonal
   system.  The flux on all its slices agrees with the field of the Gaussian integral
   (csslow_reference.Cycle) to 10^-13; with the other sign of the term it is off by 0.1.

2. The phases X and Y (units of pi / k) of rectangles in the (x, tau) and (y, tau) planes through
   the whole cycle are m sum |j|^2 G / lam (the two ends have the same convention, so there is no
   second term).  On 16 x 16 with the width 6 at beta / k = 0.1 (Gaussian integral on 16 x 16 x 40
   and 16 x 16 x 48):

       changes                                   X = Y (chain)   Gaussian integral
       one layer each, on consecutive slices     0.284088026     0.284088025, 0.284088027
       one layer each, 3 layers between          0.298609910     0.298609910, 0.298609910
       ramps of 2 layers, 2 layers between       0.308783024     0.308783023, 0.308783024

   and ramps of 4 and 8 layers with 5 layers between give 0.317618 and 0.319925, where statement 7
   of csslow_reference.py has 0.317616 and 0.319924 from lattices of the length 48 and 64.

3. X = Y for a wide rectangle: the sum over the layers of h x E is i (b_after - b_before) = 0.

4. With many layers between the changes X tends to 2 (x + y) of one change.  Infinite lattice,
   wide rectangle, one layer for each change:

       layers between    1          2          3          4          6          8          12
       beta / k = 0.1    0.283896   0.293920   0.298427   0.299788   0.300184   0.300197   0.300196
       beta / k = 1/64   1.954355   2.485068   2.707216   2.786685   2.826076   2.829481   2.828362

   (2 (x + y) = 0.300196 and 2.828110; the second row with numpy.)

5. Large m, one layer for each change, a fixed number of layers between them:
   X + Y = m / 5 + O(1), that is X = Y = m / 10.  (Changes far apart: 2 x 0.136688 m; slow changes:
   m / sqrt 2.)  Derivation: on the curve q_x + q_y = pi (lam = 4, u = m C) the layers of the first
   and the third convention are resonant.  With D_l = (m/2)(phi_l B_l + conj(phi_l) B_{l-1}) + 1 on
   the layers, the equations are to leading order phi_{j+1} D_{j+1} + conj(phi_j) D_j = i h_n^2 B_j
   on the four slices of the changes, and B_l = -conj(phi_l)^2 B_{l-1}.  Eliminating the layers
   between gives D_above = D_below + 2 lam B_0; with D_below = 4/(4 + u^2) + 2 i a,
   D_above = 4/(4 + u^2) - 2 i a and B_0 = b + a this is a = -2 b / (2 + i), and
   G = -(2 m u/(4 + u^2)) Im a = (4 m / 5) u^2/(4 + u^2)^2 for every q_x on the curve.  Then
   4 m int d^2q/(2 pi)^2 G / lam = m / 5.  The number of layers between drops out.  Found:

       m                    20      50      100     200     500     1000    2000
       X + Y - m/5, 1       2.811   4.279   5.072   5.538   5.839   5.942   5.994
                    2       4.864   8.067   10.078  11.363  12.227  12.529  12.682
                    3       6.038   11.054  14.580  17.004  18.702  19.305  19.613

   (1, 2, 3 layers between; m <= 50 is computed here, the rest with a C version of this program).

6. Small m: X + Y -> m^2 / pi, four times the value m^2 / (4 pi) of one change, for every number
   of layers between (a guess: to lowest order in m the four changes add).  Found at beta / k = 2:
   (X + Y) / m^2 = 0.31702 for the cycle on consecutive slices and 0.31703 for four separate
   changes; 1 / pi = 0.31831.

7. The cycle on four consecutive slices (found; infinite lattice, wide rectangle):

       beta / k      2          1          0.5        0.3        0.1        0.05
       X             0.001004   0.003982   0.015573   0.041617   0.283896   0.702549
       2 (x + y)     0.001004   0.003983   0.015596   0.041847   0.300196   0.813333
       beta / k      0.03       0.02       1/64       1/80       1/100      1/125
       X             1.146424   1.601111   1.954355   2.345066   2.819231   3.390390
       2 (x + y)     1.461030   2.213579   2.828110   3.524173   4.391364   5.474556

   In the terms of Eq. (7.7) of the paper a change of the linking number by 1 would give X = 2.
   X depends on beta / k and passes 2 between 1/64 and 1/80; it is 1.95 at 1/64, the value of
   Fig. 18(b), and 1.60 and 2.35 on either side.

8. The sum of the four homotopies.  The product of the test,
   InterpolatedCup[chi_0, s_0, 1] + sum_{k=1}^{3} (InterpolatedCup[chi_k, s_k, c_k] - DisplacedCup[s_k])
   with chi_k = 1 on the sites with tau >= tau_k, is the cycle; on a periodic lattice every chi_k
   falls back to 0 at tau = 0, and there the four terms of the homotopies add up to
   (dA)_xy(o + tau)^2, the square of the flux through the plaquette, with the coefficient of the
   Chern-Simons term.  The numbers of the tests Villain-chern-simons-maxwell-cycle-phases and
   Villain-chern-simons-maxwell-cycle-position.

Run:  python3 reference/cscycle_reference.py      (about 10 seconds)
Only the standard library is used.
"""

import cmath
import math

import cslayer_reference as cl
import csramp_reference as cr
import csslow_reference as cs
import cschain_reference as cc

LEVEL = 2
EPS = ((1, 1), (-1, 1), (-1, -1), (1, -1), (1, 1))
FLIP = (1, 2, 1, 2)


def layout(steps, between):
    """layers (k, chi) with phi = (1 - chi) phi_k + chi phi_{k+1}, from the layer below the first change to the
    layer above the last; rises: for every slice between two layers, (the direction that is not flipped, the rise
    of chi) or None.  steps: layers of every ramp (1: one layer); between: layers of a fixed convention between
    two changes (at least 1)"""
    layers, rises = [(0, 0.0)], []
    for k in range(4):
        for j in range(1, steps + 1):
            layers.append((k, j / steps) if j < steps else (k + 1, 0.0))
            rises.append((3 - FLIP[k], 1.0 / steps))
        if k < 3:
            for _ in range(between - 1):
                layers.append((k + 1, 0.0))
                rises.append(None)
    return layers, rises


def layer_phase(q, layer):
    k, chi = layer
    before = cmath.exp(1j * (EPS[k][0] * q[0] + EPS[k][1] * q[1]) / 2)
    if chi == 0.0:
        return before
    return (1 - chi) * before + chi * cmath.exp(1j * (EPS[k + 1][0] * q[0] + EPS[k + 1][1] * q[1]) / 2)


def solve(q, m, layers, rises, sign=-1.0):
    """(G, the flux on the slices between the layers, (b, w, z)): the first and the last layer continue as uniform
    chains; sign is the sign of the term i (m/2) h_n^2 (rise of chi) in the bracket of statement 1"""
    hx, hy = 2 * math.sin(q[0] / 2), 2 * math.sin(q[1] / 2)
    lam = hx * hx + hy * hy
    squares = {1: hx * hx, 2: hy * hy}
    kappa = lam + 2 + m * m / 2
    phis = [layer_phase(q, layer) for layer in layers]
    hops = [1 - (m * m / 4) * phi * phi for phi in phis]
    count = len(rises)
    c, cp = phis[0].real, phis[-1].real
    b, bp = -m * c / (lam + m * m * c * c), -m * cp / (lam + m * m * cp * cp)
    low = (kappa - math.sqrt(lam * (lam + 4) + m * m * (lam + 4 * c * c))) / 2
    high = (kappa - math.sqrt(lam * (lam + 4) + m * m * (lam + 4 * cp * cp))) / 2
    w, z = 2 * hops[0] / (2 * kappa - 2 * low), 2 * hops[-1].conjugate() / (2 * kappa - 2 * high)
    diag, rhs = [], []
    for j in range(count):
        term = 0.0 if rises[j] is None else sign * 1j * (m / 2) * squares[rises[j][0]] * rises[j][1]
        diag.append(-(lam + 2 + term + (m * m / 4) * (abs(phis[j + 1]) ** 2 + abs(phis[j]) ** 2)))
        rhs.append((m / 2) * (phis[j + 1] + phis[j].conjugate()))
    diag[0] += low
    rhs[0] -= b * (hops[0].conjugate() - low)
    diag[-1] += high
    rhs[-1] -= bp * (hops[-1] - high)
    for j in range(1, count):
        factor = hops[j].conjugate() / diag[j - 1]
        diag[j] -= factor * hops[j]
        rhs[j] -= factor * rhs[j - 1]
    flux = [0j] * count
    flux[-1] = rhs[-1] / diag[-1]
    for j in range(count - 2, -1, -1):
        flux[j] = (rhs[j] - hops[j + 1] * flux[j + 1]) / diag[j]
    total = (flux[0] - b) * (phis[0] + phis[0].conjugate() * w) / (1 - w)
    for j in range(1, count):
        total += phis[j] * flux[j] + phis[j].conjugate() * flux[j - 1]
    total += (flux[-1] - bp) * (phis[-1] * z + phis[-1].conjugate()) / (1 - z)
    return -(m / 2) * total.imag, flux, (b, w, z)


def phases(ratio, sizes, width, steps, between):
    """X and Y (units of pi / k) for rectangles of the given width through the whole cycle; the lattice is
    infinite along tau"""
    m = 1 / (2 * math.pi * ratio)
    lx, ly = sizes
    layers, rises = layout(steps, between)
    x = y = 0.0
    for i in range(lx):
        for j in range(ly):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / lx, 2 * math.pi * j / ly)
            g = solve(q, m, layers, rises)[0] / (4 - 2 * math.cos(q[0]) - 2 * math.cos(q[1]))
            x += (2 - 2 * math.cos(q[0] * width)) * g
            y += (2 - 2 * math.cos(q[1] * width)) * g
    return m * x / (lx * ly), m * y / (lx * ly)


def wide_sum(m, grid, steps, between):
    """X + Y for a wide rectangle on an infinite lattice (midpoint rule in q): 4 m <G / lam>"""
    points = [(i + 0.5) * 2 * math.pi / grid - math.pi for i in range(grid)]
    layers, rises = layout(steps, between)
    value = 0.0
    for qx in points:
        for qy in points:
            value += solve((qx, qy), m, layers, rises)[0] / (4 - 2 * math.cos(qx) - 2 * math.cos(qy))
    return 4 * m * value / grid ** 2


def lattice_cycle(length, first, steps, between):
    """the cycle on a periodic lattice (csslow_reference.Cycle): the k-th change rises on the slices
    firsts[k] + 1, ..., firsts[k] + steps"""
    firsts = [first + k * (steps + between - 1) for k in range(4)]
    ramps = [(c, (lambda tau, start=start: min(1.0, max(0.0, (tau - start) / steps)))) for (c, _), start in zip(cs.CHANGES, firsts)]
    return cs.Cycle(length, ramps), firsts


def gaussian_phases(ratio, size, length, first, steps, between, width, bottom, height):
    product, _ = lattice_cycle(length, first, steps, between)
    rx, ry = cl.rect((1, 3), (1, 1, bottom), width, height), cl.rect((2, 3), (1, 1, bottom), width, height)
    return [value.imag * LEVEL / math.pi for value in cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [rx, ry])]


class Sum(cl.Product):
    """the product of the test (statement 8): chi_k = 1 on the sites with firsts[k] <= tau < lt"""

    def __init__(self, lt, firsts):
        self.lt = lt
        self.parts = [cr.Ramp(lt, (lambda tau, first=first: 1.0 if tau >= first else 0.0), c=c, start=start)
                      for (c, start), first in zip(cs.CHANGES, firsts)]

    def cube_terms(self, tau):
        terms = []
        for k, part in enumerate(self.parts):
            terms += part.cube_terms(tau)
            if k:
                terms += [(-term[0],) + term[1:] for term in cl.uniform_terms(cs.CHANGES[k][1])]
        return terms


def main():
    beta = 0.2
    m = LEVEL / (2 * math.pi * beta)

    # 1. the recursion for the whole cycle
    for steps, between in ((1, 1), (1, 3), (2, 1), (3, 2)):
        product, firsts = lattice_cycle(40, 10, steps, between)
        assert cl.gauge_defect(40, product) < 1e-13
        layers, rises = layout(steps, between)
        worst = {-1.0: 0.0, 1.0: 0.0}
        for q in cc.MOMENTA:
            field = cc.kernel_flux(q, 40, product, beta)
            for sign in worst:
                _, flux, (b, w, z) = solve(q, m, layers, rises, sign)
                here = max(abs(value - field[firsts[0] + 1 + j]) for j, value in enumerate(flux))
                for away in range(1, 4):
                    here = max(here, abs(b + (flux[0] - b) * w ** away - field[firsts[0] + 1 - away]),
                               abs(b + (flux[-1] - b) * z ** away - field[firsts[0] + len(flux) + away]))
                worst[sign] = max(worst[sign], here)
        print("1. ramps of %d layers, %d layers between (%2d slices): the flux against the Gaussian field %.1e; with the other sign %.2f"
              % (steps, between, len(rises), worst[-1.0], worst[1.0]))
        assert worst[-1.0] < 1e-13 and worst[1.0] > 0.05

    # 2., 3. the phases against the Gaussian integral
    table = {}
    for steps, between, length, first, height in ((1, 1, 40, 17, 28), (1, 3, 48, 18, 36), (2, 2, 48, 17, 36)):
        direct = gaussian_phases(0.1, 16, length, first, steps, between, 6, 6, height)
        table[(steps, between)] = x, y = phases(0.1, (16, 16), 6, steps, between)
        print("2. beta / k = 0.10, 16 x 16, width 6, ramps of %d, %d between: chain X = %.9f, Y = %.9f; Gaussian integral %.9f, %.9f"
              % (steps, between, x, y, direct[0], direct[1]))
        assert abs(x - direct[0]) < 5e-9 and abs(y - direct[1]) < 5e-9 and abs(x - y) < 1e-12
    for steps, known in ((4, 0.317616), (8, 0.319924)):
        x, y = phases(0.1, (16, 16), 6, steps, 5)
        print("   ramps of %d layers, 5 between: X = %.6f (csslow_reference.py, finite lattice: %.6f)" % (steps, x, known))
        assert abs(x - known) < 4e-6 and abs(x - y) < 1e-12
    uneven = phases(0.1, (12, 16), 5, 1, 1)
    print("3. 12 x 16, width 5: X = %.9f, Y = %.9f" % uneven)

    # 4. layers between the changes
    one = 2 * cc.wide(m, 48, "F")[0] + 2 * cc.wide(m, 48, "F")[1]
    sums = {between: wide_sum(m, 48, 1, between) / 2 for between in (1, 2, 3, 4, 6, 8, 12)}
    print("4. beta / k = 0.10 (grid 48): X = " + ", ".join("%.6f" % sums[between] for between in sorted(sums))
          + " (1, 2, 3, 4, 6, 8, 12 layers between); 2 (x + y) of one layer = %.6f" % one)
    known = {1: 0.283896, 2: 0.293920, 3: 0.298427, 4: 0.299788, 6: 0.300184, 8: 0.300197, 12: 0.300196}
    assert all(abs(sums[between] - known[between]) < 2e-6 for between in known) and abs(one - 0.300196) < 2e-6

    # 5. large m
    for mass, grid in ((20.0, 96), (50.0, 256)):
        values = [wide_sum(mass, grid, 1, between) for between in ((1, 2, 3) if mass < 30 else (1,))]
        print("5. m = %g (grid %d): X + Y - m / 5 = " % (mass, grid) + ", ".join("%.4f" % (value - mass / 5) for value in values))
        table[mass] = values
    assert all(abs(value - 4.0 - known) < 3e-3 for value, known in zip(table[20.0], (2.8105, 4.8635, 6.0380)))
    assert abs(table[50.0][0] - 10.0 - 4.2791) < 3e-3

    # 6. small m
    small = 1 / (4 * math.pi)
    ratio = wide_sum(small, 192, 1, 1) / small ** 2
    apart = 4 * sum(cc.wide(small, 192, "F")) / small ** 2
    print("6. beta / k = 2: (X + Y) / m^2 = %.5f; four separate changes %.5f; 1 / pi = %.5f" % (ratio, apart, 1 / math.pi))
    assert abs(ratio - 0.31702) < 5e-5 and abs(apart - 0.31703) < 5e-5

    # 7. the cycle on consecutive slices
    known = {0.3: 0.041617, 0.1: 0.283896, 0.05: 0.702549}
    for ratio in known:
        value = wide_sum(1 / (2 * math.pi * ratio), 64, 1, 1) / 2
        print("7. beta / k = %.2f (grid 64): X = %.6f" % (ratio, value))
        assert abs(value - known[ratio]) < 3e-6

    # 8. the product of the test, and the numbers of the tests
    first, wider, ramps = phases(0.1, (16, 16), 6, 1, 1), phases(0.1, (16, 16), 6, 1, 3), phases(0.1, (16, 16), 6, 2, 2)
    print("8. phases(beta = 0.2, k = 2, {1, 1}, 16 x 16, w = 6) = %.12f, %.12f" % first)
    print("   phases(beta = 0.2, k = 2, {1, 3}, 16 x 16, w = 6) = %.12f, %.12f" % wider)
    print("   phases(beta = 0.2, k = 2, {2, 2}, 16 x 16, w = 6) = %.12f, %.12f" % ramps)
    print("   phases(beta = 0.06, k = 2, {1, 1}, 12 x 16, w = 5) = %.12f, %.12f" % phases(0.03, (12, 16), 5, 1, 1))
    mirror = phases(-0.1, (16, 16), 6, 1, 1)
    print("   with k = -2, {1, 1}: %.12f, %.12f" % mirror)
    assert max(abs(a - b) for a, b in zip(first, mirror)) < 1e-12
    dims, firsts = (4, 4, 20), (8, 9, 10, 11)
    rx, ry = cl.rect((1, 3), (1, 1, 4), 2, 11), cl.rect((2, 3), (1, 1, 4), 2, 11)
    product = Sum(dims[2], firsts)
    assert cl.gauge_defect(dims[2], product) < 1e-13
    logs = cl.responses(dims, product, beta, LEVEL, [rx, ry])
    plain = cl.responses(dims, lattice_cycle(dims[2], 7, 1, 1)[0], beta, LEVEL, [rx, ry])
    small_chain = phases(0.1, (4, 4), 2, 1, 1)
    px, py = [value.imag * LEVEL / math.pi for value in logs]
    print("   4 x 4, w = 2, {1, 1}: chain X = %.12f, Y = %.12f" % small_chain)
    print("   4 x 4 x 20, the product of the test with chi_k = 1 for tau >= 8, 9, 10, 11, rectangles 2 x 11 from tau = 4:")
    print("      log W = %.12f %+.12f i and %.12f %+.12f i; X = %.9f, Y = %.9f"
          % (logs[0].real, logs[0].imag, logs[1].real, logs[1].imag, px, py))
    print("      differences from the chain: %.1e, %.1e; from the cycle without the term at tau = 0: %.1e, %.1e"
          % (abs(px - small_chain[0]), abs(py - small_chain[1]),
             abs(logs[0] - plain[0]), abs(logs[1] - plain[1])))
    assert abs(px - small_chain[0]) < 2e-3 and abs(py - small_chain[1]) < 2e-3
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
