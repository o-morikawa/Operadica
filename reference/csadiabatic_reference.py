#!/usr/bin/env python3
"""Operadica reference: the phase of a slow change of the cup product, as a formula
(continuation of csramp_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034).

csramp_reference.py lets chi rise from 0 to 1 over T layers and finds that the sum x + y of
the two phases approaches a value that does not depend on the rule of the layer when T
grows.  Here that value is computed from the theories with constant chi, without a ramp.

Notation.  chi depends on tau only.  For every momentum (q_x, q_y):
  M_chi(omega)       the 3 x 3 kernel of the theory with constant chi, with the gauge term,
                     between plane waves exp(i omega tau); G_chi(omega) is its inverse;
  P(omega', omega'') the 3 x 3 matrix of the change of the kernel when chi is raised by 1 on
                     one layer of cubes, between a plane wave of the frequency omega'' and
                     one of the frequency omega'; P(omega, omega) = d M_chi / d chi.
Both are read from cslayer_reference.kernel_block on a lattice of 8 layers.

Written before the computation: the formula of 2, its agreement with the numbers of
csramp_reference.py (statement 4), E(sigma') = -E(sigma) in 3, statement 5, and a guess for
6 (about 2.7 at beta / k = 1 / 64; the formula gives 2.745).  Found in the computation:
E_y = -E_x, so that the ends drop out of x + y, and the way x + y depends on the lattice
(statement 4).  The values of 6 were found with a numpy version of this program (not in
the repository).

1. P(omega, omega) = M_1(omega) - M_0(omega), and the kernel of 16 layers applied to a plane
   wave gives M_chi(omega) times the wave (checks of the notation).
2. In a chi that changes slowly, the field of a static source J is
       A(tau) = a_chi + (d chi / d tau) b_chi + ...,       a_chi = i G_chi(0) J,
       b_chi = i d/d omega [ G_chi(omega) P(omega, 0) ] a_chi   at omega = 0,
   with chi = chi(tau).  The first term follows chi; the second is the field in transit.
   For a rectangle of the width w with two long sides along tau, through the layers where
   chi rises from 0 to 1, this gives
       Im log W = integral from 0 to 1 of Phi(chi) d chi + E(sigma') - E(sigma),
       Phi(chi) = -(1/2) sum over q of (2 - 2 cos(q w)) / (L_x L_y)
                  Re [ d/d omega (G_chi(omega) P(omega, 0)) G_chi(0) ]_(tau tau)   at omega = 0,
   where E(sigma) is the part of the phase of a flat rectangle, in the theory with the one
   cup product sigma, that comes from the links of its upper half.  The whole phase of a
   flat rectangle is 0 for every constant chi (checked here for chi = 0.3 and 0.7), so the
   long sides contribute only through the term with d chi / d tau.
   The rule F' of csramp_reference.py has the same limit: its term has a factor d chi, and
   the part of it that enters the phase vanishes for the static field, so that it is of
   first order in d chi / d tau.
3. E_x(sigma') = -E_x(sigma) = E_y(sigma) = -E_y(sigma') for the rectangles in the (x, tau)
   and (y, tau) planes: the reflection of x takes sigma to sigma' and k to -k, and the
   exchange of x and y keeps sigma and takes k to -k.  So the ends drop out of the sum,
       x + y = (k / pi) integral from 0 to 1 of (Phi_x + Phi_y) d chi,
   and they are needed for x - y = e.  Phi_x and Phi_y are the same at chi and at 1 - chi.
4. With the ends, x and y of the formula agree with csramp_reference.phases, extrapolated
   in 1 / T^2, on the same lattices.  At a given width, x + y of the formula is the same on
   16 x 16 and on 32 x 32 lattices to 10^-7 (Phi_x and Phi_y are not), and it settles
   quickly when the width grows: at beta / k = 0.1 the widths 4, 5, 6 and 7 give 0.15975,
   0.16036, 0.160428 and 0.160429.
5. The formula does not contain the shape of the ramp.  So a ramp of another shape,
   chi = s^2 (3 - 2 s) with s = (tau - first) / T, approaches the same value (written before
   the computation): at beta / k = 0.1, x + y extrapolated from T = 8 and 16 is 0.16041 for
   F and 0.16040 for F', against 0.16043 of the formula.
6. The value of x + y for a slow change (64 x 64 to 128 x 128 lattices, widths 30 to 62):
       beta / k    1        0.5       0.3      0.2      0.1     0.05    0.03   0.02
       x + y       0.00199  0.00779   0.02094  0.04517  0.1604  0.5211  1.138  1.996
       beta / k    1/64     1/80      1/100    1/125
       x + y       2.745    3.618     4.720    6.109
   Only 0.1 and 0.05 are computed here.  The digits shown are the same on two lattices and
   widths, except at 0.3, 0.2 and 1 / 80, where one lattice was used (64 x 64 with the
   width 30, and 96 x 96 with the width 46).  The width has to be large against 1 / m,
   m = k / (2 pi beta): at beta / k = 1 the widths 30, 46, 62 and 94 give 0.00191, 0.00198,
   0.00199 and 0.00199.  At beta / k = 1 / 125 the widths 30 and 46 give 6.1097 and 6.1088.

Run:  python3 reference/csadiabatic_reference.py      (about 45 s)
Only the standard library is used.
"""

import cmath
import math

import cslayer_reference as cl
import csframing_reference as cf
import csramp_reference as cr

LEVEL = 2
LAYERS = 8
MIDDLE = 4
STEP = 1e-5


def offset(tau):
    d = (tau - MIDDLE) % LAYERS
    return d - LAYERS if d >= LAYERS // 2 else d


def block(matrix, t1, t2):
    return [[matrix[3 * t1 + a][3 * t2 + b] for b in range(3)] for a in range(3)]


def symbol_kernel(matrix, omega):
    """the 3 x 3 kernel between plane waves exp(i omega tau), from the row of the middle layer"""
    out = [[0j] * 3 for _ in range(3)]
    for t2 in range(LAYERS):
        phase = cmath.exp(1j * omega * offset(t2))
        for a in range(3):
            for b in range(3):
                out[a][b] += matrix[3 * MIDDLE + a][3 * t2 + b] * phase
    return out


def symbol_vertex(matrix, out_omega, in_omega):
    """P(omega', omega'') from the change of the kernel for one layer"""
    out = [[0j] * 3 for _ in range(3)]
    for t1 in range(LAYERS):
        for t2 in range(LAYERS):
            piece = block(matrix, t1, t2)
            if any(abs(v) > 0 for row in piece for v in row):
                phase = cmath.exp(-1j * out_omega * offset(t1) + 1j * in_omega * offset(t2))
                for a in range(3):
                    for b in range(3):
                        out[a][b] += piece[a][b] * phase
    return out


def mat_mul(m1, m2):
    return [[sum(m1[a][c] * m2[c][b] for c in range(3)) for b in range(3)] for a in range(3)]


def mat_inv(m):
    return [list(col) for col in zip(*cl.solve([list(row) for row in m], [[1, 0, 0], [0, 1, 0], [0, 0, 1]]))]


def combine(m0, m1, chi):
    return [[m0[a][b] + chi * (m1[a][b] - m0[a][b]) for b in range(3)] for a in range(3)]


def momentum_data(q, beta):
    """M_0, M_1 and P(omega, 0) at omega = 0, STEP, -STEP"""
    cc = LEVEL / (4 * math.pi)
    zero = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 0.0), beta, cc)
    one = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 1.0), beta, cc)
    bump = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 1.0 if tau == MIDDLE else 0.0), beta, cc)
    change = [[bump[i][j] - zero[i][j] for j in range(3 * LAYERS)] for i in range(3 * LAYERS)]
    omegas = (0.0, STEP, -STEP)
    return ([symbol_kernel(zero, om) for om in omegas], [symbol_kernel(one, om) for om in omegas],
            [symbol_vertex(change, om, 0.0) for om in omegas])


def transit(m0, m1, vertex, chi):
    """Re [ d/d omega (G P)(omega, 0) G(0) ]_(tau tau) at omega = 0"""
    g = [mat_inv(combine(m0[j], m1[j], chi)) for j in range(3)]
    plus, minus = mat_mul(g[1], vertex[1]), mat_mul(g[2], vertex[2])
    slope = [[(plus[a][b] - minus[a][b]) / (2 * STEP) for b in range(3)] for a in range(3)]
    return mat_mul(slope, g[0])[2][2].real


def rates(ratio, size, width, chis):
    """Phi_x(chi) and Phi_y(chi) for the values chis"""
    beta = ratio * LEVEL
    out = [[0.0, 0.0] for _ in chis]
    for a in range(size):
        for b in range(size):
            if a == 0 and b == 0:
                continue
            q = (2 * math.pi * a / size, 2 * math.pi * b / size)
            wx = (2 - 2 * math.cos(q[0] * width)) / size ** 2
            wy = (2 - 2 * math.cos(q[1] * width)) / size ** 2
            m0, m1, vertex = momentum_data(q, beta)
            for i, chi in enumerate(chis):
                value = -0.5 * transit(m0, m1, vertex, chi)
                out[i][0] += value * wx
                out[i][1] += value * wy
    return out


def gauss_legendre(n):
    """nodes and weights on (0, 1)"""
    nodes, weights = [], []
    for i in range(n):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(60):
            p0, p1 = 1.0, x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            slope = n * (x * p1 - p0) / (x * x - 1)
            x -= p1 / slope
        p0, p1 = 1.0, x
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        slope = n * (x * p1 - p0) / (x * x - 1)
        nodes.append((x + 1) / 2)
        weights.append(1 / ((1 - x * x) * slope * slope))
    return nodes, weights


def slow_change(ratio, size, width, count=12):
    """(k / pi) times the integral of Phi_x and of Phi_y over chi, and the values of Phi at the nodes"""
    nodes, weights = gauss_legendre(count)
    values = rates(ratio, size, width, nodes)
    scale = LEVEL / math.pi
    return ([scale * sum(w * v[c] for w, v in zip(weights, values)) for c in (0, 1)], nodes, values)


def smooth(lower, steps):
    """as csramp_reference.linear, with chi = s^2 (3 - 2 s)"""
    first = lower - (steps + 1) // 2

    def chi(tau):
        s = min(1.0, max(0.0, (tau - first) / steps))
        return s * s * (3 - 2 * s)
    return chi


def smooth_phases(ratio, size, length, steps, extra, width, height):
    """as csramp_reference.phases, for the ramp of the other shape"""
    lower = length // 2
    start = lower - height // 2
    ry, rx = cl.rect((2, 3), (3, 3, start), width, height), cl.rect((1, 3), (3, 3, start), width, height)
    product = cr.Ramp(length, smooth(lower, steps), extra=extra)
    return [t.imag * LEVEL / math.pi for t in cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [ry, rx])]


def upper_half(ratio, size, length, width, height, plane, changed):
    """E: half of the sum of J Re A over the links of the upper half of a flat rectangle, with one cup product;
    also half of the sum over all links, which is the phase"""
    start = (length - height) // 2
    surface = cl.rect(plane, (3, 3, start), width, height)
    product = cl.Product(length, [(0, length, 1)]) if changed else cl.Product(length, [])
    _, field = cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [surface], fields=True)
    current = cl.boundary((size, size, length), surface)
    upper = sum(v * field(x, mu).real for (x, mu), v in current.items() if x[2] >= length // 2) / 2
    whole = sum(v * field(x, mu).real for (x, mu), v in current.items()) / 2
    return upper, whole


def main():
    # 1. the notation
    q = (2 * math.pi * 3 / 16, 2 * math.pi * 5 / 16)
    beta = 0.2
    cc = LEVEL / (4 * math.pi)
    zero = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 0.0), beta, cc)
    one = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 1.0), beta, cc)
    bump = cl.kernel_block(q, LAYERS, cr.Ramp(LAYERS, lambda tau: 1.0 if tau == MIDDLE else 0.0), beta, cc)
    change = [[bump[i][j] - zero[i][j] for j in range(3 * LAYERS)] for i in range(3 * LAYERS)]
    worst = 0.0
    for omega in (0.0, 0.37, -1.2):
        left = symbol_vertex(change, omega, omega)
        m0, m1 = symbol_kernel(zero, omega), symbol_kernel(one, omega)
        worst = max(worst, max(abs(left[a][b] - m1[a][b] + m0[a][b]) for a in range(3) for b in range(3)))
    long_lattice = 16
    big = cl.kernel_block(q, long_lattice, cr.Ramp(long_lattice, lambda tau: 0.3), beta, cc)
    omega = 2 * math.pi * 3 / long_lattice
    wave = [cmath.exp(1j * omega * (i // 3)) if i % 3 == 1 else 0j for i in range(3 * long_lattice)]
    image = [sum(big[i][j] * wave[j] for j in range(3 * long_lattice)) for i in range(15, 18)]
    symbol = combine(symbol_kernel(zero, omega), symbol_kernel(one, omega), 0.3)
    wave_error = max(abs(image[a] - symbol[a][1] * cmath.exp(1j * omega * 5)) for a in range(3))
    print("1. P(omega, omega) - (M_1 - M_0): %.1e; the kernel of 16 layers on a plane wave against the symbol: %.1e" % (worst, wave_error))
    assert worst < 1e-12 and wave_error < 1e-12

    # 2. a flat rectangle in a theory with a constant chi
    flat = []
    for value in (0.3, 0.7):
        product = cr.Ramp(24, lambda tau, value=value: value)
        surfaces = [cl.rect((1, 3), (2, 2, 6), 4, 12), cl.rect((2, 3), (2, 2, 6), 4, 12)]
        flat += [abs(t.imag) for t in cl.responses((12, 12, 24), product, 0.2, LEVEL, surfaces)]
    print("2. flat rectangles with a constant chi = 0.3 and 0.7: the largest phase %.1e" % max(flat))
    assert max(flat) < 1e-10

    # 2.-4.
    formula = {}
    for ratio, size, length, width, height, steps in ((0.1, 16, 40, 6, 28, (4, 8)), (0.05, 20, 48, 8, 36, (8, 16))):
        e_here = cf.quadrant_difference(ratio, 128)
        (ix, iy), nodes, values = slow_change(ratio, size, width)
        ends = {(name, changed): upper_half(ratio, size, 48, width, 28, plane, changed)
                for plane, name in (((1, 3), "x"), ((2, 3), "y")) for changed in (False, True)}
        assert max(abs(whole) for _, whole in ends.values()) < 1e-10
        ex, ey = ends[("x", False)][0], ends[("y", False)][0]
        print("2.-4. beta / k = %.2f, %d x %d, width %d; e = %.5f" % (ratio, size, size, width, e_here))
        print("   3. the ends: E_x(sigma) %+.6f, E_x(sigma') %+.6f, E_y(sigma) %+.6f, E_y(sigma') %+.6f"
              % (ex, ends[("x", True)][0], ey, ends[("y", True)][0]))
        assert abs(ends[("x", True)][0] + ex) < 1e-8 and abs(ey + ex) < 1e-8 and abs(ends[("y", True)][0] + ey) < 1e-8
        assert max(abs(a[c] - b[c]) for a, b in zip(values, reversed(values)) for c in (0, 1)) < 1e-8
        scale = LEVEL / math.pi
        x_slow = ix + scale * (ends[("x", True)][0] - ex)
        y_slow = iy + scale * (ends[("y", True)][0] - ey)
        print("   2. the formula: (k / pi) integral of Phi_x %.5f, of Phi_y %.5f; with the ends x = %.5f, y = %.5f; x - y = %.5f"
              % (ix, iy, x_slow, y_slow, x_slow - y_slow))
        assert abs(x_slow - y_slow - e_here) < 1e-3
        ramp = {}
        for name, extra in (("F", 0.0), ("F'", 1.0)):
            coarse = cr.phases(ratio, size, length, steps[0], extra, width, height)
            fine = cr.phases(ratio, size, length, steps[1], extra, width, height)
            ramp[name] = [(4 * b - a) / 3 for a, b in zip(coarse, fine)]
            y_ramp, x_ramp = ramp[name]
            print("   4. csramp_reference, %-2s, T = %d and %d, extrapolated: x = %.5f, y = %.5f, x + y = %.5f"
                  % (name, steps[0], steps[1], x_ramp, y_ramp, x_ramp + y_ramp))
            assert abs(x_ramp - x_slow) < 1.5e-3 and abs(y_ramp - y_slow) < 1.5e-3
        print("      the formula: x + y = %.5f" % (ix + iy))
        other = slow_change(ratio, size, width - 1)[0]
        print("      with the width %d: x + y = %.6f against %.6f" % (width - 1, sum(other), ix + iy))
        assert abs(sum(other) - ix - iy) < 1e-4
        expected = {0.1: 0.16043, 0.05: 0.52115}[ratio]
        assert abs(ix + iy - expected) < 5e-5
        formula[ratio] = (ix + iy, e_here)

    # 5. another shape of the ramp
    for name, extra in (("F", 0.0), ("F'", 1.0)):
        coarse = smooth_phases(0.1, 16, 40, 8, extra, 6, 28)
        fine = smooth_phases(0.1, 16, 40, 16, extra, 6, 28)
        limit = (4 * sum(fine) - sum(coarse)) / 3
        print("5. chi = s^2 (3 - 2 s), %-2s: x + y = %.5f (T = 8), %.5f (T = 16), extrapolated %.5f; the formula %.5f"
              % (name, sum(coarse), sum(fine), limit, formula[0.1][0]))
        assert abs(limit - formula[0.1][0]) < 1e-4
        assert abs(fine[1] - fine[0] - formula[0.1][1]) < 1e-3 and abs(coarse[1] - coarse[0] - formula[0.1][1]) < 1e-3
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
