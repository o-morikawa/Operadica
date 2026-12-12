#!/usr/bin/env python3
"""Operadica reference: a profile of the cup product over several layers, solved as a chain for the
flux (continuation of cschain_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034, Fig. 21).

cschain_reference.py solved the change of the cup product on one layer.  The recursion of that file
for the flux B on the slices of tau holds for every value of chi on the layers (rule F, the product
InterpolatedCup of Operadica`Lattice`).  Here chi is 0 below, chi_1, ..., chi_{T-1} on T - 1
consecutive layers, and 1 above; T = 1 is one layer, and chi_j = j / T is the ramp of
csramp_reference.py.  Notation of cschain_reference.py: for a momentum q,

  h = (2 sin(q_x/2), 2 sin(q_y/2)),  lam = |h|^2,  m = k / (2 pi beta),  kappa = lam + 2 + m^2 / 2,
  phi_j = (1 - chi_j) e^{i (q_x + q_y)/2} + chi_j e^{i (q_y - q_x)/2},   t_j = 1 - (m^2/4) phi_j^2
  (chi_0 = 0, chi_T = 1; phi = phi_0, phi' = phi_T, and b, b', Delta, Delta', w, z' as there).

Statements 1-4 were written before the computation (4 without the coefficients).  Of the three
statements that were written for large m, one held in part and two were wrong; 5 says what was found.

1. The flux on the T slices where chi rises (the junctions j = 0, ..., T - 1; the layer below the
   junction j has chi_j, the layer above it chi_{j+1}) solves the tridiagonal system

     t_{j+1} B_{j+1} + conj(t_j) B_{j-1} - d_j B_j = (m/2) (phi_{j+1} + conj(phi_j)),
     d_j = lam + 2 - i (m/2) h_y^2 (chi_{j+1} - chi_j) + (m^2/4) (|phi_{j+1}|^2 + |phi_j|^2),

   where B_{-1} = b + w (B_0 - b) and B_T = b' + z' (B_{T-1} - b'): the diagonal gets
   (kappa - Delta)/2 at j = 0 and (kappa - Delta')/2 at j = T - 1, the right side
   -b (conj(t_0) - (kappa - Delta)/2) and -b' (t_T - (kappa - Delta')/2).  For T = 1 this is the
   formula of cschain_reference.py.  Checked with the field of the Gaussian integral for ramps of
   2 and 5 layers (the junctions and 4 slices on either side, 2 x 10^-7).

2. With

     G = -(m/2) Im[ (B_0 - b) (phi + conj(phi) w) / (1 - w)
                    + sum_{j=1}^{T-1} (phi_j B_j + conj(phi_j) B_{j-1})
                    + (B_{T-1} - b') (phi' z' + conj(phi')) / (1 - z') ]

   the phases are those of cschain_reference.py:  Im sum E_x = (h_x G - h_y (b' - b)) / lam,
   Im sum E_y = (h_y G + h_x (b' - b)) / lam.  On 16 x 16 with the width 6 at beta / k = 0.1:

       T    x (chain)     y (chain)      x (Gaussian)  y (Gaussian)
       1    0.2074708    -0.0572965      0.2074708    -0.0572965
       2    0.2103119    -0.0545106      0.2103119    -0.0545106
       4    0.2118245    -0.0530106      0.2118245    -0.0530106

   (Gaussian integral: csramp_reference.phases on 16 x 16 x 40; T = 8 on 16 x 16 x 56 gave
   0.2124007 and -0.0524368 from both.)

3. x - y does not contain the profile: the sum over the layers of h x E is i (b' - b) for every
   profile.  So x - y = e, the difference of the flux of a static line between two quadrants
   (csframing_reference.py), for every T.

4. For T -> infinity at fixed m the sum x + y of a ramp tends to the value of a slow change
   (csslow_reference.py), and the difference falls like 1 / T^2.  On an infinite lattice with a
   wide rectangle:

       beta / k    T = 1      2          4          8          16         32         slow
       0.1         0.150098   0.155779   0.158807   0.159961   0.160303   0.160394   0.160426
       0.05        0.406667   0.469526   0.503323   0.516014   0.519796   0.520804   0.521148
       0.02        1.106790   1.470493   1.764340   1.915657   1.972613   1.989581   1.995609
       1/64        1.414055   1.898477   2.332044   2.589649   2.698241   2.732769   2.745409

   T^2 (slow - (x + y)) tends to 0.0330, 0.357, 6.30 and 13.3 in these four rows, and to about
   0.0127 m^3 for large m.  (0.1 is computed here; the other rows with a C version of this
   program.  The values at T = 16 are those of csramp_reference.py from Gaussian integrals.)

5. Large m (found with this program and its C version).

   (a) T fixed: x + y = c1 m + ... with the coefficient c1 = 0.136688 of one layer.  This was
       predicted, for the reason that near the curve q_x + q_y = pi the layers above the first
       junction enter only through B_1 / B_0, to first order in 1 / m.  But the remainder was
       predicted to be bounded, and it is not when T is even (2, 4, 6 and 8 were computed):

           m        20      50      100     200     500     1000    2000
           T = 1    0.018   0.008   0.003   0.001  -0.001  -0.002  -0.002
           T = 2    0.874   1.455   2.011   2.741   4.131   5.670   7.831
           T = 3    1.446   2.384   3.033   3.545   3.968   4.137   4.228
           T = 4    1.783   2.986   3.915   4.942   6.624   8.322  10.599
           T = 5    2.080   3.706   4.989   6.272   7.714   8.457   8.913

       (T = 2 is about 0.165 sqrt(m) + 0.4).  An explanation, found afterwards: the expansion in
       1 / m needs m |phi_j|^2 >> 1, and |phi_j|^2 = 1 - 4 chi_j (1 - chi_j) sin^2(q_x / 2).  A
       layer with chi = 1/2 has phi = 0 at q_x = pi, where it does not couple the two slices at
       leading order; for odd T the smallest |phi_j|^2 is 1 / T^2.  That odd T gives a bounded
       remainder was computed after this explanation (T = 3, 5 at m >= 500).

   (b) The slow value is reached when T is large against m.  The prediction was m^2: a momentum
       passes the resonance m C_chi = O(1) in about T / m layers, and the flux relaxes over
       about m layers.  That estimate is right for the flux (example below) but not for the
       phase: (x + y) / (slow value) is a function of T / m,

           T / m     0.04    0.08    0.16    0.32    0.64    1.28    2.56    5.12
           m = 50    0.4962  0.5878  0.7136  0.8431  0.9357  0.9795  0.9944  0.9986
           m = 100   0.5116  0.6020  0.7220  0.8473  0.9375  0.9801  0.9945  0.9986
           m = 200   0.5208  0.6088  0.7260  0.8494  0.9383  0.9804  0.9946  0.9986
           m = 400   0.5255  0.6119  0.7280  0.8505  0.9387  0.9805  0.9947  0.9986

       (at fixed T it tends to c1 / (1 / (2 sqrt 2)) = 0.3866 for large m, by (a)).  Example:
       m = 40, q = (2.0, 2.2).  At T = 160 the sum G(q) + G(-q) is 1.1941, within 0.6 per cent
       of its value 1.2003 at T = 2560, while the flux on the junctions is up to 0.118 away
       from the static flux of the layer below, whose largest value is 0.204; at T = 2560 it
       is 0.014 away.  A reason (an argument with a model of one pole, psi' = -(g + i v tau) psi
       + s, whose integral over tau is pi s / v for every g; not derived for the chain): the
       phase is a sum over the layers, and for a pole that is passed at a constant rate the sum
       of the response does not depend on the rate.  The function of T / m depends on the shape
       of the profile: with chi = s^2 (3 - 2 s) at m = 100 it is 0.7950 and 0.9676 at
       T / m = 0.32 and 1.28.
   (c) x + y grows with T at every m that was computed (the guess of a decrease for large m was
       wrong).

6. The numbers of the tests Villain-chern-simons-maxwell-profile-phases and
   Villain-chern-simons-maxwell-profile-position.

Run:  python3 reference/csprofile_reference.py      (about 6 seconds)
Only the standard library is used.
"""

import math

import cslayer_reference as cl
import csframing_reference as cf
import csramp_reference as cr
import csslow_reference as cs
import cschain_reference as cc

LEVEL = 2


def linear(steps):
    """chi on the layers between: 1/T, ..., (T - 1)/T"""
    return [j / steps for j in range(1, steps)]


def solve(q, m, chis):
    """for the profile 0, chis..., 1: (G, the pieces of cschain_reference, the flux on the junctions)"""
    p = cc.pieces(q, m)
    lam, kappa, hy, b, bp = p["lam"], p["kappa"], p["hy"], p["b"], p["bp"]
    levels = [0.0] + list(chis) + [1.0]
    phis = [(1 - chi) * p["phi"] + chi * p["phip"] for chi in levels]
    hops = [1 - (m * m / 4) * phi * phi for phi in phis]
    count = len(levels) - 1
    low, high = (kappa - p["delta"]) / 2, (kappa - p["deltap"]) / 2
    diag = [-(lam + 2 - 1j * (m / 2) * hy * hy * (levels[j + 1] - levels[j])
              + (m * m / 4) * (abs(phis[j + 1]) ** 2 + abs(phis[j]) ** 2)) for j in range(count)]
    rhs = [(m / 2) * (phis[j + 1] + phis[j].conjugate()) for j in range(count)]
    diag[0] += low
    rhs[0] -= b * (hops[0].conjugate() - low)
    diag[-1] += high
    rhs[-1] -= bp * (hops[-1] - high)
    # the row j has conj(hops[j]) below the diagonal and hops[j + 1] above it
    for j in range(1, count):
        factor = hops[j].conjugate() / diag[j - 1]
        diag[j] -= factor * hops[j]
        rhs[j] -= factor * rhs[j - 1]
    flux = [0j] * count
    flux[-1] = rhs[-1] / diag[-1]
    for j in range(count - 2, -1, -1):
        flux[j] = (rhs[j] - hops[j + 1] * flux[j + 1]) / diag[j]
    w, zp = p["w"], p["zp"]
    total = (flux[0] - b) * (p["phi"] + p["phi"].conjugate() * w) / (1 - w)
    for j in range(1, count):
        total += phis[j] * flux[j] + phis[j].conjugate() * flux[j - 1]
    total += (flux[-1] - bp) * (p["phip"] * zp + p["phip"].conjugate()) / (1 - zp)
    return -(m / 2) * total.imag, p, flux


def phases(ratio, sizes, width, chis):
    """x and y (units of pi / k) for rectangles of the given width; the lattice is infinite along tau"""
    m = 1 / (2 * math.pi * ratio)
    lx, ly = sizes
    x = y = 0.0
    for i in range(lx):
        for j in range(ly):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / lx, 2 * math.pi * j / ly)
            g, p, _ = solve(q, m, chis)
            diff = p["bp"] - p["b"]
            if i != 0:
                x += (2 - 2 * math.cos(q[0] * width)) * (g - (p["hy"] / p["hx"]) * diff) / p["lam"]
            if j != 0:
                y += (2 - 2 * math.cos(q[1] * width)) * (g + (p["hx"] / p["hy"]) * diff) / p["lam"]
    return m * x / (lx * ly), m * y / (lx * ly)


def wide_sum(m, grid, chis):
    """x + y for a wide rectangle on an infinite lattice (midpoint rule in q): 4 m <G / lam>"""
    points = [(i + 0.5) * 2 * math.pi / grid - math.pi for i in range(grid)]
    value = 0.0
    for qx in points:
        for qy in points:
            g, p, _ = solve((qx, qy), m, chis)
            value += g / p["lam"]
    return 4 * m * value / grid ** 2


def static_flux(q, m, chi):
    """the flux of a static line per unit J / beta when chi is the same on all layers"""
    c = (1 - chi) * math.cos((q[0] + q[1]) / 2) + chi * math.cos((q[1] - q[0]) / 2)
    lam = 4 - 2 * math.cos(q[0]) - 2 * math.cos(q[1])
    return -m * c / (lam + m * m * c * c)


def finite_phases(dims, beta, chi, width, bottom, height):
    """(x, y) in units of pi / k and log W on a finite lattice, chi a function of the site along tau (the
    product of ChernSimonsMaxwellWilsonLoop with InterpolatedCup)"""
    rx, ry = cl.rect((1, 3), (1, 1, bottom), width, height), cl.rect((2, 3), (1, 1, bottom), width, height)
    logs = cl.responses(dims, cr.Ramp(dims[2], chi), beta, LEVEL, [rx, ry])
    return [value.imag * LEVEL / math.pi for value in logs], logs


def main():
    beta = 0.2
    m = LEVEL / (2 * math.pi * beta)

    # 1. the tridiagonal system
    worst = 0.0
    for q in cc.MOMENTA:
        for mass in (0.5, m, 10.0, 50.0):
            worst = max(worst, abs(solve(q, mass, [])[0] - cc.step(q, mass, "F")[0]) / mass)
    print("1. one layer against cschain_reference.step (3 momenta, 4 values of m): %.1e" % worst)
    assert worst < 1e-13
    worst = 0.0
    for steps in (2, 5):
        chi = cr.linear(16, steps)
        first = 16 - (steps + 1) // 2
        for q in cc.MOMENTA:
            field = cc.kernel_flux(q, 32, cr.Ramp(32, chi), beta)
            _, p, flux = solve(q, m, linear(steps))
            here = max(abs(value - field[first + 1 + j]) for j, value in enumerate(flux))
            for away in range(1, 5):
                here = max(here, abs(p["b"] + (flux[0] - p["b"]) * p["w"] ** away - field[first + 1 - away]),
                           abs(p["bp"] + (flux[-1] - p["bp"]) * p["zp"] ** away - field[first + steps + away]))
            worst = max(worst, here)
    print("   ramps of 2 and 5 layers: the flux on the junctions and 4 slices on either side against the Gaussian field: %.1e" % worst)
    assert worst < 5e-7

    # 2. the phases against the Gaussian integral
    table = {}
    for steps in (1, 2, 4):
        y_direct, x_direct = cr.phases(0.1, 16, 40, steps, 0.0, 6, 28)
        x, y = phases(0.1, (16, 16), 6, linear(steps))
        table[steps] = (x, y)
        print("2. beta / k = 0.10, 16 x 16, width 6, T = %d: chain x = %.7f, y = %.7f; Gaussian integral %.7f, %.7f"
              % (steps, x, y, x_direct, y_direct))
        assert abs(x - x_direct) < 2e-7 and abs(y - y_direct) < 2e-7
    assert max(abs(a - b) for a, b in zip(table[1], cc.phases(0.1, (16, 16), 6, "F"))) < 1e-13

    # 3. x - y
    e_here = cf.quadrant_difference(0.1, 128)
    values = [phases(0.1, (32, 32), 14, linear(steps)) for steps in (1, 2, 4, 8)]
    print("3. 32 x 32, width 14: x - y = " + ", ".join("%.8f" % (x - y) for x, y in values) + " (T = 1, 2, 4, 8); e = %.8f" % e_here)
    assert all(abs(x - y - e_here) < 1e-7 for x, y in values)
    assert max(abs((x - y) - (values[0][0] - values[0][1])) for x, y in values) < 1e-9

    # 4. the slow value
    slow = cs.wide(m, 48)
    sums = {steps: wide_sum(m, 48, linear(steps)) for steps in (1, 2, 4, 8, 16, 32)}
    print("4. beta / k = 0.10 (grid 48): x + y = " + ", ".join("%.6f" % sums[steps] for steps in sorted(sums))
          + " (T = 1, ..., 32); a slow change %.6f" % slow)
    print("   T^2 (slow - (x + y)) = " + ", ".join("%.4f" % (steps * steps * (slow - sums[steps])) for steps in sorted(sums)))
    known = {1: 0.150098, 2: 0.155779, 4: 0.158807, 8: 0.159961, 16: 0.160303, 32: 0.160394}
    assert all(abs(sums[steps] - known[steps]) < 2e-6 for steps in known) and abs(slow - 0.160426) < 2e-6
    assert 0.0310 < 256 * (slow - sums[16]) < 1024 * (slow - sums[32]) < 0.0330

    # 5. large m
    slope = cc.coefficient()
    small = {steps: wide_sum(20.0, 96, linear(steps)) for steps in (1, 2, 3, 4, 8)}
    print("5. m = 20 (grid 96): x + y - c1 m = " + ", ".join("%.4f" % (small[steps] - 20 * slope) for steps in (1, 2, 3))
          + " (T = 1, 2, 3)")
    assert all(abs(small[steps] - 20 * slope - value) < 2e-3 for steps, value in ((1, 0.0179), (2, 0.8744), (3, 1.4456)))
    slow20, slow40 = cs.wide(20.0, 96), cs.wide(40.0, 192)
    large = {steps: wide_sum(40.0, 192, linear(steps)) for steps in (8, 16)}
    print("   (x + y) / (slow value) at T = 0.2 m and 0.4 m: %.4f, %.4f (m = 20), %.4f, %.4f (m = 40)"
          % (small[4] / slow20, small[8] / slow20, large[8] / slow40, large[16] / slow40))
    assert abs(small[4] / slow20 - 0.7349) < 1e-3 and abs(small[8] / slow20 - 0.8685) < 1e-3
    assert abs(large[8] / slow40 - 0.7534) < 1e-3 and abs(large[16] / slow40 - 0.8768) < 1e-3
    assert small[1] < small[2] < small[3] < small[4] < small[8] < slow20
    q = (2.0, 2.2)
    for steps in (160, 2560):
        chis = linear(steps)
        g, _, flux = solve(q, 40.0, chis)
        g_back = solve((-q[0], -q[1]), 40.0, chis)[0]
        static = [static_flux(q, 40.0, chi) for chi in [0.0] + chis]
        gap = max(abs(value - fixed) for value, fixed in zip(flux, static))
        print("   m = 40, q = (2.0, 2.2), T = %4d: G(q) + G(-q) = %.5f; the largest static flux %.4f, the largest distance of the flux from it %.4f"
              % (steps, g + g_back, max(abs(value) for value in static), gap))
        table[("flow", steps)] = (g + g_back, gap, max(abs(value) for value in static))
    (g_short, gap_short, top), (g_long, gap_long, _) = table[("flow", 160)], table[("flow", 2560)]
    assert abs(g_short / g_long - 1) < 0.006 and gap_short > 0.5 * top and gap_long < 0.08 * top

    # 6. the numbers of the tests
    half, quarters = phases(0.1, (16, 16), 6, [0.5]), phases(0.1, (16, 16), 6, [0.25, 0.5, 0.75])
    print("6. phases(beta = 0.2, k = 2, {1/2}, 16 x 16, w = 6) = %.12f, %.12f" % half)
    print("   phases(beta = 0.2, k = 2, {1/4, 1/2, 3/4}, 16 x 16, w = 6) = %.12f, %.12f" % quarters)
    uneven = phases(0.03, (12, 16), 5, [0.2, 0.9])
    print("   phases(beta = 0.06, k = 2, {0.2, 0.9}, 12 x 16, w = 5) = %.12f, %.12f" % uneven)
    mirror = phases(-0.1, (16, 16), 6, [0.5])
    print("   with k = -2, {1/2}: %.12f, %.12f" % mirror)
    assert max(abs(a - b) for a, b in zip(half, mirror)) < 1e-12
    wider = phases(0.1, (32, 32), 14, [0.5])
    print("   phases(beta = 0.2, k = 2, {1/2}, 32 x 32, w = 14) = %.12f, %.12f; x - y = %.8f" % (wider[0], wider[1], wider[0] - wider[1]))
    small_chain = phases(0.1, (4, 4), 2, [0.5])
    (px, py), logs = finite_phases((4, 4, 16), 0.2, lambda tau: 0.0 if tau < 8 else (0.5 if tau == 8 else 1.0), 2, 4, 8)
    print("   4 x 4, w = 2, {1/2}: chain x = %.12f, y = %.12f" % small_chain)
    print("   4 x 4 x 16, chi = 1/2 at tau = 8 and 1 for tau >= 9, rectangles 2 x 8 from tau = 4:")
    print("      log W = %.12f %+.12f i and %.12f %+.12f i; x = %.9f, y = %.9f"
          % (logs[0].real, logs[0].imag, logs[1].real, logs[1].imag, px, py))
    print("      differences from the chain: %.1e, %.1e" % (abs(px - small_chain[0]), abs(py - small_chain[1])))
    assert abs(px - small_chain[0]) < 1e-3 and abs(py - small_chain[1]) < 1e-3
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
