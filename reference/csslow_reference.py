#!/usr/bin/env python3
"""Operadica reference: the phase of a slow change of the cup product in closed form
(continuation of csadiabatic_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034).

csadiabatic_reference.py computes the phase from the kernels of the theories with a constant
chi, read as numbers.  Here the same quantity is written in closed form.  Notation: hats
qh = 2 sin(q / 2), lambda = qh_x^2 + qh_y^2, m = k / (2 pi beta), and for a change of the sign
of the direction c that starts from the cup product displaced along eps (eps' is eps with
the sign of c changed)
    C_chi(q) = (1 - chi) cos(q . eps / 2) + chi cos(q . eps' / 2)        (q = (q_x, q_y)),
    b_chi(q) = m^2 C_chi / (lambda + m^2 C_chi^2).
b_chi is the flux of a static line in the theory with the constant chi, in units of its total
flux 2 pi / k: its Fourier transform over the plaquettes, up to a phase.

Derivation (DESIGN.ja.md has the steps).  Raising chi by 1 on one layer adds chi H(dA, dA)
to the action (csquadrant_reference.py), a product of the field strengths F_(x tau) in the
layer and F_xy on its two sides.  With the propagator of the theory with a constant chi,
(1 / beta) (P_T - (m C / lambda) N) / (lambda + m^2 C^2) on the transverse vectors (N v is
the cross product of the hats with v), the quantity of csadiabatic_reference.transit is, for
the first change,
    Re [ d/d omega (G P)(omega, 0) G(0) ]_(tau tau)
        = (m^2 / (2 beta)) [ -m C^2 qh_y^2 / lambda + qh_x c_1 + 2 m^2 C^2 S qh_x qh_y / D ] / D^2,
    D = lambda + m^2 C^2,   S = (1 - chi) sin((q_x + q_y)/2) + chi sin((q_y - q_x)/2),
    c_1 = (1 - chi) cos(q_y + q_x/2) + chi cos(q_y - q_x/2).
The last two terms are odd under q -> -q and drop out of every sum over the momenta.

Written before the computation (the file did not exist; predictions in the notes of the
session): the closed form of statement 1, the limits of statement 6 with their constants
1 / (4 pi) and 1 / (2 sqrt 2), and statement 7.  Found in the computation: that the two odd
terms vanish exactly, which gives statements 3 to 5, and the constant -1 in statement 6.

1. The closed form above agrees with csadiabatic_reference.transit at single momenta
   (10^-8), all three terms.
2. For each of the four changes that bring the cup product back, c = 1, 2, 1, 2 from
   (1, 1, 1), the part of that quantity that is even in q is
       -(m^3 / (2 beta)) (qh_n^2 / lambda) C^2 / D^2,      n the direction other than c.
3. So, in units of pi / k, the rate of the phase of the rectangle in the (x, tau) plane is
       r_x(chi) = (1 / (2 L_x L_y)) sum over q of (2 - 2 cos(q_x w)) (qh_y^2 / lambda) b_chi(q)^2
   and r_y has cos(q_y w) in place of cos(q_x w) (first change).  They agree with
   csadiabatic_reference.rates.
4. On a square lattice r_x + r_y is the overlap of the flux of a static line with itself,
       r_x + r_y = sum over plaquettes p of b(p) [ b(p) - b(p + w x) / 2 - b(p + w y) / 2 ],
   so that for a wide rectangle
       x + y = integral over chi from 0 to 1 of the sum over p of b_chi(p)^2.
   One tube with all the flux would give 1, the value of a quarter turn of the framing.
5. The same from the field of the Gaussian integral alone: the flux B of two static lines
   of opposite charge at the distance w, in the theory with a constant chi, gives
   r_x + r_y = (sum of B_x^2 + sum of B_y^2) / 4, and r_x = (1 / (2 L^2)) sum over q of
   (qh_y^2 / lambda) |B_x(q)|^2.  No frequency and no change of the kernel enters.
6. On an infinite lattice, x + y = m^4 int d chi int d^2q / (2 pi)^2 C^2 / (lambda + m^2 C^2)^2.
   For small m it is m^2 / (4 pi) (the flux is spread over an area of the order 1 / m^2).
   For large m it is m / (2 sqrt 2) - 1 + ...: the integral is concentrated on the curve
   C_chi = 0, where the flux has alternating signs along a diagonal, and the coefficient is
   (1 / (2 pi)) int over |q_x| + |q_y| > pi of |qh_y| / (|qh_x| lambda^(3/2))
   = (1 / (2 sqrt 2 pi)) (int_0^pi sqrt((1 + sin p) / sin p) dp - pi) = 1 / (2 sqrt 2).
   Values (the integral over chi in closed form, midpoint rule in q; numpy on finer grids
   gave the same digits):
       beta / k    2        1        0.5      0.1      1/64     (m = 50)
       m           0.0796   0.1592   0.3183   1.5915   10.186   50
       x + y       0.000502 0.001991 0.007792 0.160426 2.745409 16.7076
       (x + y)/m^2 0.07925  0.07860  0.07691
       (x + y) - m / (2 sqrt 2)                        -0.856   -0.970
   With numpy (not run here): (x + y)/m^2 = 0.079575 at m = 0.005; the last row is -0.985 at
   m = 100 and -0.9985 at m = 1000, and it approaches -1 like 1.5 / m.
7. The cycle.  The rotation by 90 degrees takes each change to the next and the (x, tau)
   plane to the (y, tau) plane, so that a rectangle through four slow changes has the
   phase 2 (x + y) pi / k; the ends cancel.  A rectangle through four ramps of T layers in
   one lattice (rule F), extrapolated in 1 / T^2 from T = 4 and 8, is compared with twice
   the sum of statement 3 on the same lattice (8 x 8, width 3).  With the same functions on
   16 x 16 with the width 6 (not run here): T = 4, 8, 16 give 0.317616, 0.319924, 0.320610
   for both planes, T = 8 and 16 extrapolate to 0.320838, and the formula gives 0.320857.
8. The numbers of the tests Villain-chern-simons-maxwell-slow-change-rate and
   Villain-chern-simons-maxwell-slow-change-overlap.

Run:  python3 reference/csslow_reference.py      (about 6 s)
Only the standard library is used.
"""

import cmath
import math

import cslayer_reference as cl
import csramp_reference as cr
import csadiabatic_reference as ca

LEVEL = 2
CHANGES = ((1, (1, 1, 1)), (2, (-1, 1, 1)), (1, (-1, -1, 1)), (2, (1, -1, 1)))
POINTS = (((0.786, 2.496), 1.0, 0.225), ((-1.256, 2.347), 0.03125, 0.005), ((2.018, 1.867), 0.2, 0.303),
          ((-1.392, -1.540), 0.06, 0.445), ((0.029, 0.336), 1.0, 0.793), ((0.094, -0.212), 0.2, 0.917))


def coefficient(q, chi, c=1, start=(1, 1, 1)):
    """C_chi(q)"""
    new = cl.flip(start, c)
    return ((1 - chi) * math.cos((q[0] * start[0] + q[1] * start[1]) / 2)
            + chi * math.cos((q[0] * new[0] + q[1] * new[1]) / 2))


def hats(q):
    return 2 - 2 * math.cos(q[0]), 2 - 2 * math.cos(q[1])


def flux(q, m, chi, c=1, start=(1, 1, 1)):
    """b_chi(q)"""
    hx2, hy2 = hats(q)
    cc = coefficient(q, chi, c, start)
    return m * m * cc / (hx2 + hy2 + m * m * cc * cc)


def summand(q, beta, chi):
    """Re [d/d omega (G P)(omega, 0) G(0)]_(tau tau) for the first change, all three terms"""
    m = LEVEL / (2 * math.pi * beta)
    hx, hy = 2 * math.sin(q[0] / 2), 2 * math.sin(q[1] / 2)
    lam = hx * hx + hy * hy
    cc = coefficient(q, chi)
    ss = (1 - chi) * math.sin((q[0] + q[1]) / 2) + chi * math.sin((q[1] - q[0]) / 2)
    c1 = (1 - chi) * math.cos(q[1] + q[0] / 2) + chi * math.cos(q[1] - q[0] / 2)
    den = lam + m * m * cc * cc
    top = -m * cc * cc * hy * hy / lam + hx * c1 + 2 * m * m * cc * cc * ss * hx * hy / den
    return (m * m / (2 * beta)) * top / (den * den)


def even_part(q, beta, chi, c, start):
    m = LEVEL / (2 * math.pi * beta)
    hx2, hy2 = hats(q)
    other = hy2 if c == 1 else hx2
    return -(1 / (2 * beta * m)) * (other / (hx2 + hy2)) * flux(q, m, chi, c, start) ** 2


def numerical(q, beta, chi, c, start):
    """csadiabatic_reference.transit for the change (c, start)"""
    cc = LEVEL / (4 * math.pi)
    lay, mid = ca.LAYERS, ca.MIDDLE
    blocks = [cl.kernel_block(q, lay, cr.Ramp(lay, shape, c=c, start=start), beta, cc)
              for shape in (lambda tau: 0.0, lambda tau: 1.0, lambda tau: 1.0 if tau == mid else 0.0)]
    change = [[blocks[2][i][j] - blocks[0][i][j] for j in range(3 * lay)] for i in range(3 * lay)]
    omegas = (0.0, ca.STEP, -ca.STEP)
    m0 = [ca.symbol_kernel(blocks[0], om) for om in omegas]
    m1 = [ca.symbol_kernel(blocks[1], om) for om in omegas]
    vertex = [ca.symbol_vertex(change, om, 0.0) for om in omegas]
    return ca.transit(m0, m1, vertex, chi)


def momenta(sizes):
    lx, ly = sizes
    return [(2 * math.pi * a / lx, 2 * math.pi * b / ly) for a in range(lx) for b in range(ly) if (a, b) != (0, 0)]


def rates(ratio, sizes, width, chi):
    """r_x and r_y, in units of pi / k per unit of chi (first change)"""
    m = 1 / (2 * math.pi * ratio)
    rx = ry = 0.0
    for q in momenta(sizes):
        hx2, hy2 = hats(q)
        value = (hy2 / (hx2 + hy2)) * flux(q, m, chi) ** 2
        rx += (2 - 2 * math.cos(q[0] * width)) * value
        ry += (2 - 2 * math.cos(q[1] * width)) * value
    return rx / (2 * sizes[0] * sizes[1]), ry / (2 * sizes[0] * sizes[1])


def overlap(ratio, size, width, chi):
    """sum over p of b(p) [b(p) - b(p + w x) / 2 - b(p + w y) / 2], from the momenta;
    without a width the sum over p of b(p)^2"""
    m = 1 / (2 * math.pi * ratio)
    if width is None:
        return (1 + sum(flux(q, m, chi) ** 2 for q in momenta((size, size)))) / size ** 2
    total = 0.0
    for q in momenta((size, size)):
        total += (1 - math.cos(q[0] * width) / 2 - math.cos(q[1] * width) / 2) * flux(q, m, chi) ** 2
    return total / size ** 2


def profile(ratio, size, chi, count=5):
    """the flux on the plaquettes of the diagonal, from the line outwards (first change)"""
    m = 1 / (2 * math.pi * ratio)
    out = []
    for n in range(count):
        total = 1.0
        for q in momenta((size, size)):
            total += flux(q, m, chi) * math.cos((q[0] + q[1]) * (n + 0.5))
        out.append(total / size ** 2)
    return out


def integrated(function, count=12):
    nodes, weights = ca.gauss_legendre(count)
    values = [function(chi) for chi in nodes]
    return [sum(w * v[i] for w, v in zip(weights, values)) for i in range(len(values[0]))]


def pair_flux(ratio, size, width, chi, plane, layers=4):
    """the flux (in units of 2 pi / k) of two static lines of opposite charge at the distance `width`,
    from the field of the Gaussian integral with a constant chi"""
    if plane == (1, 3):
        strip = {((i, 2, t), plane): 1 for i in range(2, 2 + width) for t in range(layers)}
    else:
        strip = {((2, j, t), plane): 1 for j in range(2, 2 + width) for t in range(layers)}
    product = cr.Ramp(layers, lambda tau: chi)
    _, field = cl.responses((size, size, layers), product, ratio * LEVEL, LEVEL, [strip], fields=True)
    norm = LEVEL / (2 * math.pi)
    return [[norm * cl.flux_xy(field, (i, j, 1)) for j in range(size)] for i in range(size)]


def projected(array):
    """(1 / (2 L^2)) sum over q of (qh_y^2 / lambda) |B(q)|^2"""
    size = len(array)
    total = 0.0
    for a in range(size):
        rows = [sum(array[i][j] * cmath.exp(-2j * math.pi * a * i / size) for i in range(size)) for j in range(size)]
        for b in range(size):
            if (a, b) == (0, 0):
                continue
            value = sum(rows[j] * cmath.exp(-2j * math.pi * b * j / size) for j in range(size))
            hx2, hy2 = hats((2 * math.pi * a / size, 2 * math.pi * b / size))
            total += (hy2 / (hx2 + hy2)) * abs(value) ** 2
    return total / (2 * size ** 2)


def wide(m, grid):
    """x + y on an infinite lattice for a wide rectangle; the integral over chi in closed form
    (u = C_chi runs from cos((q_x + q_y)/2) to cos((q_x - q_y)/2)), midpoint rule in q"""
    points = [(i + 0.5) * 2 * math.pi / grid - math.pi for i in range(grid)]
    total = 0.0
    for qx in points:
        for qy in points:
            lam = 4 - 2 * math.cos(qx) - 2 * math.cos(qy)
            root = math.sqrt(lam)
            u0, u1 = math.cos((qx + qy) / 2), math.cos((qx - qy) / 2)
            v0, v1 = m * u0, m * u1
            upper = -v1 / (2 * (lam + v1 * v1)) + math.atan(v1 / root) / (2 * root)
            lower = -v0 / (2 * (lam + v0 * v0)) + math.atan(v0 / root) / (2 * root)
            total += (upper - lower) / (u1 - u0)
    return m * total / grid ** 2


class Cycle(cl.Product):
    """several slow changes one after another: ramps is a list of (c, chi), chi a function of tau that is
    0 before its ramp and 1 after it; the ramps do not overlap and come in the order of the list"""

    def __init__(self, lt, ramps, start=(1, 1, 1)):
        self.lt, self.ramps, self.start = lt, ramps, start

    def cube_terms(self, tau):
        eps = self.start
        active = None
        for c, chi in self.ramps:
            value = chi(tau)
            step = chi(tau + 1) - value
            if value == 1 and step == 0:
                eps = cl.flip(eps, c)
            elif value != 0 or step != 0:
                active = (c, value, step)
                break
        terms = list(cl.uniform_terms(eps))
        if active:
            c, value, step = active
            new = cl.flip(eps, c)
            if value:
                terms += [(value * t[0],) + t[1:] for t in cl.uniform_terms(new)]
                terms += [(-value * t[0],) + t[1:] for t in cl.uniform_terms(eps)]
            if step:
                nu = 3 - c
                off_a = [0, 0, 1]
                if eps[nu - 1] == -1:
                    off_a[nu - 1] = 1
                terms.append((step * eps[c - 1], c, tuple(off_a), (1, 2), (0, 0, 1)))
        return terms


def cycle_phases(ratio, size, width, steps, gap=4, margin=8):
    """the phases (units of pi / k) of the rectangles in the (y, tau) and (x, tau) planes through four ramps"""
    period = steps + gap
    lt = 4 * period + 2 * margin
    firsts = [margin + gap // 2 + i * period for i in range(4)]
    ramps = [(c, (lambda tau, first=first: min(1.0, max(0.0, (tau - first) / steps))))
             for (c, _), first in zip(CHANGES, firsts)]
    product = Cycle(lt, ramps)
    bottom, top = margin // 2, lt - margin // 2
    ry = cl.rect((2, 3), (1, 1, bottom), width, top - bottom)
    rx = cl.rect((1, 3), (1, 1, bottom), width, top - bottom)
    defect = cl.gauge_defect(lt, product)
    return [t.imag * LEVEL / math.pi for t in cl.responses((size, size, lt), product, ratio * LEVEL, LEVEL, [ry, rx])], defect


def main():
    # 1. the closed form at single momenta
    worst = 0.0
    for q, beta, chi in POINTS:
        closed, number = summand(q, beta, chi), numerical(q, beta, chi, 1, (1, 1, 1))
        worst = max(worst, abs(closed - number) / abs(number))
    print("1. the closed form against csadiabatic_reference.transit at %d momenta: largest relative difference %.1e" % (len(POINTS), worst))
    assert worst < 1e-7

    # 2. the four changes
    worst = 0.0
    for n, (c, start) in enumerate(CHANGES):
        for q, beta, chi in POINTS[n:n + 2]:
            both = [numerical((s * q[0], s * q[1]), beta, chi, c, start) for s in (1, -1)]
            form = even_part(q, beta, chi, c, start)
            worst = max(worst, abs((both[0] + both[1]) / 2 - form) / abs(form))
        assert max(cl.gauge_defect(24, cr.Ramp(24, cr.linear(12, steps), c=c, start=start)) for steps in (1, 3, 8)) < 1e-13
    print("2. the even part for the four changes: largest relative difference %.1e" % worst)
    assert worst < 1e-7

    # 3. the rates
    worst = 0.0
    for chi in (0.1, 0.5, 0.8):
        old = ca.rates(0.1, 8, 3, [chi])[0]
        new = rates(0.1, (8, 8), 3, chi)
        worst = max(worst, max(abs(LEVEL / math.pi * old[i] - new[i]) for i in (0, 1)))
    print("3. r_x, r_y against csadiabatic_reference.rates (8 x 8, width 3, three values of chi): %.1e" % worst)
    assert worst < 1e-9
    rx, ry = integrated(lambda chi: rates(0.1, (16, 16), 6, chi))
    print("   beta / k = 0.1, 16 x 16, width 6: integral of r_x %.7f, of r_y %.7f, sum %.7f" % (rx, ry, rx + ry))
    assert abs(rx - 0.0747232) < 2e-7 and abs(ry - 0.0857052) < 2e-7
    same = [rates(0.1, (16, 16), 6, chi) for chi in (0.3, 0.7)]
    assert max(abs(same[0][i] - same[1][i]) for i in (0, 1)) < 1e-14

    # 4. the overlap of the flux with itself
    worst = max(abs(sum(rates(0.1, (16, 16), 6, chi)) - overlap(0.1, 16, 6, chi)) for chi in (0.0, 0.3, 1.0))
    print("4. r_x + r_y against the overlap of the flux (16 x 16): %.1e" % worst)
    assert worst < 1e-13
    norms = {ratio: [overlap(ratio, 48, None, chi) for chi in (0.0, 0.5)] for ratio in (0.1, 1 / 64)}
    for ratio in (0.1, 1 / 64):
        print("   beta / k = %.5f: sum of b^2 = %.4f at chi = 0, %.4f at chi = 1/2 (48 x 48)" % (ratio, norms[ratio][0], norms[ratio][1]))
    assert max(abs(a - b) for a, b in zip(norms[0.1] + norms[1 / 64], (0.17153, 0.15350, 2.42604, 2.74035))) < 2e-5
    diagonal = profile(1 / 64, 48, 0.0)
    print("   beta / k = 1/64, chi = 0: the flux on the diagonal " + ", ".join("%+.3f" % v for v in diagonal))
    assert max(abs(a - b) for a, b in zip(diagonal, (0.809, -0.548, 0.372, -0.252, 0.170))) < 1e-3

    # 5. from the field of the Gaussian integral
    def from_field(chi):
        bx = pair_flux(0.1, 16, 6, chi, (1, 3))
        by = pair_flux(0.1, 16, 6, chi, (2, 3))
        squares = (sum(v * v for row in bx for v in row) + sum(v * v for row in by for v in row)) / 4
        return squares, projected(bx), projected(by), abs(sum(v for row in bx for v in row))
    total, px, py, net = integrated(from_field)
    print("5. from the static flux of the Gaussian integral: integral of (sum B_x^2 + sum B_y^2) / 4 = %.7f; with the projection %.7f, %.7f"
          % (total, px, py))
    assert abs(total - rx - ry) < 1e-9 and abs(px - rx) < 1e-9 and abs(py - ry) < 1e-9 and net < 1e-12

    # 6. an infinite lattice and the two limits
    table = {}
    for ratio, grid in ((2.0, 256), (1.0, 128), (0.5, 128), (0.1, 64), (1 / 64, 128)):
        m = 1 / (2 * math.pi * ratio)
        table[ratio] = wide(m, grid)
        print("6. beta / k = %.5f, m = %.4f: x + y = %.7f, (x + y)/m^2 = %.5f" % (ratio, m, table[ratio], table[ratio] / m ** 2))
    assert abs(table[0.1] - 0.1604259) < 2e-7 and abs(table[1 / 64] - 2.7454088) < 2e-6
    small = [table[ratio] * (2 * math.pi * ratio) ** 2 for ratio in (0.5, 1.0, 2.0)]
    assert max(abs(a - b) for a, b in zip(small, (0.07691, 0.07860, 0.07925))) < 2e-5
    assert small[0] < small[1] < small[2] < 1 / (4 * math.pi)
    large = wide(50.0, 256)
    print("   m = 50: x + y = %.4f, (x + y)/m = %.5f, x + y - m / (2 sqrt 2) = %.4f" % (large, large / 50, large - 50 / (2 * math.sqrt(2))))
    assert abs(large - 16.70764) < 2e-4
    count = 4000
    edge = math.sqrt(math.pi / 2)
    half = sum(math.sqrt((1 + math.sin(t * t)) / math.sin(t * t)) * 2 * t for t in ((i + 0.5) * edge / count for i in range(count))) * edge / count
    limit = (2 * half - math.pi) / (2 * math.sqrt(2) * math.pi)
    print("   the coefficient of m for large m: %.7f (1 / (2 sqrt 2) = %.7f); for small m: 1 / (4 pi) = %.7f" % (limit, 1 / (2 * math.sqrt(2)), 1 / (4 * math.pi)))
    assert abs(limit - 1 / (2 * math.sqrt(2))) < 1e-6

    # 7. the cycle
    twice = 2 * sum(integrated(lambda chi: rates(0.1, (8, 8), 3, chi)))
    runs = {}
    for steps in (4, 8):
        runs[steps], defect = cycle_phases(0.1, 8, 3, steps)
        assert defect < 1e-13
    limit_y, limit_x = [(4 * b - a) / 3 for a, b in zip(runs[4], runs[8])]
    print("7. four slow changes, 8 x 8, width 3: T = 4: %.6f, %.6f; T = 8: %.6f, %.6f; extrapolated %.6f, %.6f; twice the formula %.6f"
          % (runs[4][1], runs[4][0], runs[8][1], runs[8][0], limit_x, limit_y, twice))
    assert abs(limit_x - twice) < 5e-4 and abs(limit_y - twice) < 5e-4 and abs(runs[8][0] - runs[8][1]) < 1e-4

    # 8. the numbers of the tests
    first = rates(0.1, (16, 16), 6, 0.3)
    second = rates(0.03, (12, 16), 5, 0.25)
    simpson = sum(w * sum(rates(0.1, (16, 16), 6, j / 8)) for j, w in enumerate((1, 4, 2, 4, 2, 4, 2, 4, 1))) / 24
    print("8. rates(beta = 0.2, k = 2, chi = 0.3, 16 x 16, w = 6) = %.12f, %.12f" % first)
    print("   rates(beta = 0.06, k = 2, chi = 0.25, 12 x 16, w = 5) = %.12f, %.12f" % second)
    print("   Simpson's rule with 8 intervals for r_x + r_y (16 x 16, w = 6): %.12f; Gauss-Legendre %.12f" % (simpson, rx + ry))
    print("   r_x + r_y on 16 x 16 and on 32 x 32 at chi = 0.3: %.3e apart" % abs(sum(first) - sum(rates(0.1, (32, 32), 6, 0.3))))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
