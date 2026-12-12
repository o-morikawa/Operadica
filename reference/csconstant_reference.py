#!/usr/bin/env python3
"""Operadica reference: the constant term of the phase of a slow change of the cup product for large m, and
how the flux crosses the half planes when the change is slow (continuation of csslow_reference.py,
csflow_reference.py and cssense_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034).

csslow_reference.py: for a slow change from the cup product displaced along (1, 1) to (-1, 1), a wide
rectangle and an infinite lattice, the sum of the two phases (units of pi / k) is
    x + y = int_0^1 dchi int d^2q / (2 pi)^2 b_chi(q)^2,     b_chi = m^2 C / (lambda + m^2 C^2),
    C = (1 - chi) c0 + chi c1,   c0 = cos((q_x + q_y) / 2),   c1 = cos((q_y - q_x) / 2),   m = k / (2 pi beta),
and for large m it is m / (2 sqrt 2) - 1 + ...: the coefficient 1 / (2 sqrt 2) was derived there, the
constant -1 was read from the numbers.  cssense_reference.py: flux tubes that follow the displacement of
the cup product would give x + y = -1 for one change (X = -2 for the cycle of four changes).

Statements 1, 3 and 4 were written before the computation (3: the derivation; the value -1 was known),
statement 6 was a guess written before the computation, and it failed.

1. The integral over chi in closed form, for one momentum:
       int_0^1 b_chi^2 dchi = [Phi(c1) - Phi(c0)] / (c1 - c0),
       Phi(C) = (m / 2) [arctan(m C / sqrt(lambda)) / sqrt(lambda) - m C / (lambda + m^2 C^2)]
   (b^2 itself where c1 = c0, that is q_x = 0 or q_y = 0).  With the weights of csslow_reference.rates
   it gives the integrals over chi of the two rates r_x and r_y on a finite lattice; they agree with the
   Gauss-Legendre integrals of the rates on 8 intervals of chi (10^-13).  For larger m the rates change
   faster with chi: with 12 points on one interval the integral is off by 10^-15 at beta / k = 0.1, by
   2 x 10^-6 at 0.03 and by 10^-4 at 1/64.  csslow_reference.wide used the closed form already.

2. With p = (q_x + q_y) / 2 and r = (q_y - q_x) / 2: c0 = cos p, c1 = cos r and lambda = 4 (1 - c0 c1), so
   that x + y is the mean of [Phi(cos r) - Phi(cos p)] / (cos r - cos p) over two independent angles.
   Phi changes over a width of 1 / m at p = pi / 2 and at r = pi / 2; the grid is refined there.  It agrees
   with csslow_reference.wide (10^-12), and the numbers for large m are

       m                         25         100        400        1600       3200
       x + y - m / (2 sqrt 2)    -0.940218  -0.985003  -0.996250  -0.999063  -0.999531
       m times (that + 1)        1.49454    1.49966    1.49998    1.50000    1.50000

   so x + y = m / (2 sqrt 2) - 1 + 3 / (2 m) + ...; the coefficient 3 / 2 is read from the numbers.

3. The constant is -1 exactly.  Phi = (1 / eps) f(C / eps) with eps = sqrt(lambda) / m and
   f(z) = (arctan z - z / (1 + z^2)) / 2 = (pi / 4) sgn z - 1 / z + ...  The first term gives
   m / (2 sqrt 2).  The second gives the integrand 1 / (c0 c1), a principal value on the lines c0 = 0 and
   c1 = 0, and its mean over the two angles is the product of two principal values of 1 / cos over a
   period, which is 0.  The expansion is not uniform at the point c0 = c1 = 0, that is at the momenta
   q = (0, pi) and q = (pi, 0), where the cup products of both ends and of all chi between have a zero.
   Near q = (0, pi), with q_x / 2 = eps0 a, q_y / 2 = pi / 2 + eps0 b and eps0 = 2 / m, the integrand
   minus its first term is [g(a - b) + g(a + b)] / (2 a) da db / pi^2 with g = f - (pi / 4) sgn, and on a
   disc of the radius R it is
       (1 / pi^2) int dP g(P) log |(s + P) / (s - P)|,   s = sqrt(R^2 - P^2),
   which tends to -(2 / pi^2) int_0^1 log((1 + t) / (1 - t)) dt / t = -(2 / pi^2) (pi^2 / 4) = -1/2.
   The two momenta give -1.  Checked: that integral is -0.4526, -0.4952, -0.49952, -0.499952 for
   R = 10, 100, 1000, 10000.  (Found with numpy, not run here: the integral of the integrand minus its
   first term over a disc of the radius 0.2 around p = r = pi / 2 is -0.952, -0.988, -0.997 for
   m = 200, 800, 3200, and outside the disc -0.040, -0.010, -0.003.)

4. The constant is the number of flux tubes that follow the displacement, with its sign: for the cycle
   of four slow changes X = m / sqrt 2 - 2 + 3 / m + ..., and in terms of the flux across the half planes
   (csflow_reference.py: x = -2 c_E, y = -2 c_N), c_N + c_E = 1/2 - m / (4 sqrt 2) - 3 / (4 m) + ...
   This is a statement about two numbers; statement 6 is about the flux.

5. For small m the same integral is m^2 / (4 pi) (csslow_reference.py); nothing is added here.

6. The guess: when the change is slow, the flux crosses the half plane N as rigid tubes would, at the
   distances d >= 2 from the line (c_N(d) -> the flux of the tube d of the arm NE), and the rest of
   c_N and c_E is next to the line.  It failed.  At beta / k = 1/64 (m = 10.2), ramps over T layers:

       32 x 32, numpy-free functions of csflow_reference.py (not run here):
       T     c_N(d) / (flux of the tube d),  d = 0 .. 7                    c_N      c_E      -2 (c_N + c_E)
       1     -0.18 +0.18 +0.32 +0.23 +0.26 +0.24 +0.25 +0.24               -0.157   -0.556   1.425
       4     -0.63 -0.09 +0.32 +0.30 +0.34 +0.32 +0.32 +0.31               -0.388   -0.785   2.346
       16    -0.85 -0.34 +0.12 +0.17 +0.25 +0.29 +0.32 +0.33               -0.480   -0.877   2.713

   (the tubes: +0.809 -0.548 +0.372 -0.252 +0.170 -0.115 +0.078 -0.053; the slow limit of the last
   column is 2.745).  The tubes far from the line (d = 6, 7) cross N with a quarter to a third of their
   flux for all T, those at d = 2 to 5 with less for T = 16 than for T = 4, and the net flux crosses next
   to the line, against the turn of the displacement: c_N(0) = -0.687, c_E(0) = -0.717 for T = 16, where
   rigid tubes would give +0.809 and +0.047.  So the flux does
   not turn as rigid tubes also when the change is slow, and the equality of statement 4 is not
   explained by it.  (T = 32 on 32 x 32 x 176 shows the same pattern, but there c_E and c_W differ by
   0.08, so its numbers are not quoted.)  Here: 24 x 24 x 96, T = 1 and T = 8.

7. The numbers of the test Villain-chern-simons-maxwell-slow-change-phases.

Run:  python3 reference/csconstant_reference.py      (about 20 seconds)
Only the standard library is used.
"""

import math

import csadiabatic_reference as ca
import csramp_reference as cr
import csslow_reference as cs
import csflow_reference as cfl
import cscycle_reference as cy


def closed(q, m):
    """the integral over chi from 0 to 1 of b_chi(q)^2 (first change)"""
    hx2, hy2 = cs.hats(q)
    lam = hx2 + hy2
    root = math.sqrt(lam)
    c0, c1 = math.cos((q[0] + q[1]) / 2), math.cos((q[1] - q[0]) / 2)
    if abs(c1 - c0) < 1e-12:
        return cs.flux(q, m, 0.0) ** 2

    def primitive(c):
        v = m * c
        return math.atan(v / root) / (2 * root) - v / (2 * (lam + v * v))

    return m * (primitive(c1) - primitive(c0)) / (c1 - c0)


def phases(ratio, sizes, width):
    """the integrals over chi of the rates r_x and r_y of csslow_reference.rates"""
    m = 1 / (2 * math.pi * ratio)
    rx = ry = 0.0
    for q in cs.momenta(sizes):
        hx2, hy2 = cs.hats(q)
        value = (hy2 / (hx2 + hy2)) * closed(q, m)
        rx += (2 - 2 * math.cos(q[0] * width)) * value
        ry += (2 - 2 * math.cos(q[1] * width)) * value
    return rx / (2 * sizes[0] * sizes[1]), ry / (2 * sizes[0] * sizes[1])


def composite(function, panels=8, order=12):
    """the integral of a pair of functions of chi over [0, 1], Gauss-Legendre on `panels` intervals"""
    nodes, weights = ca.gauss_legendre(order)
    out = [0.0, 0.0]
    for j in range(panels):
        for x, w in zip(nodes, weights):
            value = function((j + x) / panels)
            out[0] += w * value[0] / panels
            out[1] += w * value[1] / panels
    return out


def refined(m, panels, order):
    """cos p and the weight for points p of [0, pi], refined at pi / 2"""
    kappa = max(1.0, math.asinh(0.5 * m))
    nodes, weights = ca.gauss_legendre(order)
    out = []
    for j in range(panels):
        for x, w in zip(nodes, weights):
            s = -1 + 2 * (j + x) / panels
            p = math.pi / 2 + (math.pi / 2) * math.sinh(kappa * s) / math.sinh(kappa)
            out.append((math.cos(p), (2 * w / panels) * (math.pi / 2) * kappa * math.cosh(kappa * s) / math.sinh(kappa)))
    return out


def wide(m, panels=24, order=12):
    """x + y on an infinite lattice, as the mean over two independent angles"""
    points = refined(m, panels, order)
    total = 0.0
    for i, (c0, w0) in enumerate(points):
        for j, (c1, w1) in enumerate(points):
            eps2 = 4 * (1 - c0 * c1) / (m * m)
            eps = math.sqrt(eps2)
            if i == j:
                value = c0 * c0 / (eps2 + c0 * c0) ** 2
            else:
                value = 0.5 * ((math.atan(c1 / eps) - math.atan(c0 / eps)) / eps - c1 / (eps2 + c1 * c1) + c0 / (eps2 + c0 * c0)) / (c1 - c0)
            total += w0 * w1 * value
    return total / math.pi ** 2


def local(radius, count=400):
    """(1 / pi^2) times the integral over a disc of [g(a - b) + g(a + b)] / (2 a), reduced to one integral over
    P = radius sin(theta)"""
    def g(z):
        return 0.5 * (math.atan(z) - z / (1 + z * z)) - math.pi / 4

    nodes, weights = ca.gauss_legendre(16)
    total = 0.0
    for lo, hi in ((0.0, math.pi / 4), (math.pi / 4, math.pi / 2)):
        for j in range(count):
            for x, w in zip(nodes, weights):
                u = (j + x) / count
                theta = lo + (hi - lo) * (3 * u * u - 2 * u ** 3)
                weight = (hi - lo) * 6 * u * (1 - u) * w / count
                ratio = (math.cos(theta) + math.sin(theta)) / (math.cos(theta) - math.sin(theta))
                total += weight * radius * math.cos(theta) * g(radius * math.sin(theta)) * math.log(abs(ratio))
    return 2 * total / math.pi ** 2


def ramp_flux(ratio, size, length, steps, reach):
    """the flux across the half planes N and E by the distance, and the flux of the tubes of the arm NE below"""
    lower = length // 2
    flux = cfl.static_line(ratio, size, length, cr.Ramp(length, cr.linear(lower, steps)))
    half = steps // 2 + 26
    found = cfl.crossings(flux, lower, half, reach)
    tubes = [flux(d, d, lower - half - 4, (1, 2)) for d in range(reach)]
    return found, tubes


def main():
    root2 = math.sqrt(2)

    # 1. the integral over chi in closed form
    worst, coarse = 0.0, []
    for ratio, sizes, width in ((0.1, (16, 16), 6), (0.03, (12, 16), 5), (1 / 64, (12, 12), 4)):
        direct = composite(lambda chi: cs.rates(ratio, sizes, width, chi))
        single = cs.integrated(lambda chi: cs.rates(ratio, sizes, width, chi), 12)
        here = phases(ratio, sizes, width)
        worst = max(worst, abs(here[0] - direct[0]), abs(here[1] - direct[1]))
        coarse.append(max(abs(here[0] - single[0]), abs(here[1] - single[1])))
    print("1. the integrals of the rates over chi, closed form against Gauss-Legendre on 8 intervals: %.1e" % worst)
    print("   against 12 points on one interval, beta / k = 0.1, 0.03, 1/64: " + ", ".join("%.1e" % v for v in coarse))
    assert worst < 1e-13 and coarse[0] < 1e-13 and 1e-6 < coarse[1] < 1e-5 and 5e-5 < coarse[2] < 5e-4

    # 2. two independent angles; large m
    worst = max(abs(wide(m) - cs.wide(m, 256)) for m in (1 / (2 * math.pi * 0.1), 64 / (2 * math.pi)))
    print("2. the mean over two angles against csslow_reference.wide: %.1e" % worst)
    assert worst < 1e-12
    assert abs(wide(400.0) - wide(400.0, 32, 16)) < 1e-9
    known = {25: -0.940218, 100: -0.985003, 400: -0.996250, 1600: -0.999063, 3200: -0.999531}
    for m in sorted(known):
        rest = wide(float(m)) - m / (2 * root2)
        print("   m = %4d: x + y - m / (2 sqrt 2) = %+.6f, m times (that + 1) = %.5f" % (m, rest, m * (rest + 1)))
        assert abs(rest - known[m]) < 2e-6
        assert abs(m * (rest + 1) - 1.5) < 4.0 / m ** 2 + 2e-5

    # 3. the integral at the two momenta
    values = [local(radius) for radius in (10, 100, 1000, 10000)]
    print("3. the integral near q = (0, pi) on discs of the radius 10, 100, 1000, 10000: " + ", ".join("%.6f" % v for v in values))
    assert abs(values[-1] + 0.5) < 1e-4 and all(abs(v + 0.5) < 0.6 / radius for v, radius in zip(values, (10, 100, 1000, 10000)))
    series = 2 * sum(1 / n ** 2 for n in range(1, 200001, 2))
    print("   int_0^1 log((1 + t) / (1 - t)) dt / t = %.6f (pi^2 / 4 = %.6f); the two momenta give -1" % (series, math.pi ** 2 / 4))
    assert abs(series - math.pi ** 2 / 4) < 1e-5

    # 4. the two numbers
    m = 64 / (2 * math.pi)
    slow = wide(m)
    print("4. beta / k = 1/64: x + y = %.6f, m / (2 sqrt 2) - 1 + 3 / (2 m) = %.6f; c_N + c_E = %.4f, of rigid tubes 0.5"
          % (slow, m / (2 * root2) - 1 + 1.5 / m, -slow / 2))
    assert abs(slow - 2.745409) < 1e-6 and abs(slow - (m / (2 * root2) - 1 + 1.5 / m)) < 5e-3

    # 6. the flux across the half planes for ramps
    print("6. beta / k = 1/64, 24 x 24: the flux across the half planes N and E by the distance from the line")
    for steps, length in ((1, 96), (8, 96)):
        found, tubes = ramp_flux(1 / 64, 24, length, steps, 6)
        ratios = [a / b for a, b in zip(found["N"], tubes)]
        total_n, total_e = sum(found["N"]), sum(found["E"])
        print("   T = %d: c_N(d) / tube(d) = %s; c_N = %+.4f, c_E = %+.4f, -2 (c_N + c_E) = %.4f"
              % (steps, " ".join("%+.2f" % v for v in ratios), total_n, total_e, -2 * (total_n + total_e)))
        print("          c_N(d) = %s; c_E(d) = %s" % (" ".join("%+.3f" % v for v in found["N"]), " ".join("%+.3f" % v for v in found["E"])))
        assert all(0.1 < v < 0.4 for v in ratios[3:])
        assert abs(sum(found["E"][:2])) > 0.9 * abs(total_e) and total_e < 0 and total_n < 0
        print("          the tubes of the arm NE below: " + " ".join("%+.3f" % v for v in tubes))
        assert 0.75 < tubes[0] < 0.85 and all(a * b < 0 for a, b in zip(tubes, tubes[1:]))

    # 7. the numbers of the test
    a = phases(0.1, (16, 16), 6)
    b = phases(0.03, (12, 16), 5)
    print("7. phases(beta = 0.2, k = 2, 16 x 16, w = 6) = %.12f, %.12f (sum %.12f)" % (a[0], a[1], sum(a)))
    print("   phases(beta = 0.06, k = 2, 12 x 16, w = 5) = %.12f, %.12f" % b)
    n = 32
    weights = [1] + [4 if j % 2 else 2 for j in range(1, n)] + [1]
    rates = [cs.rates(0.1, (16, 16), 6, j / n) for j in range(n + 1)]
    simpson = [sum(w * v[i] for w, v in zip(weights, rates)) / (3 * n) for i in (0, 1)]
    print("   Simpson's rule with 32 intervals for the rates: %.12f, %.12f" % tuple(simpson))
    assert max(abs(simpson[i] - a[i]) for i in (0, 1)) < 1e-8
    c8, c16 = cy.phases(0.1, (16, 16), 6, 8, 1)[0], cy.phases(0.1, (16, 16), 6, 16, 1)[0]
    print("   the cycle with ramps of 8 and 16 layers (cscycle_reference.phases): %.12f, %.12f; (4 c16 - c8) / 3 = %.9f, twice the sum above %.9f"
          % (c8, c16, (4 * c16 - c8) / 3, 2 * sum(a)))
    assert abs((4 * c16 - c8) / 3 - 2 * sum(a)) < 5e-5
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
