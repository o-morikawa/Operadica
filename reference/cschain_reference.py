#!/usr/bin/env python3
"""Operadica reference: a change of the cup product on one layer, solved as a chain for the flux
(Section 7.2 and Fig. 21 of Xu and Chen, arXiv:2410.11034; continuation of cslayer_reference.py,
cstwist_reference.py and csslow_reference.py).

For fixed (q_x, q_y) write h = (2 sin(q_x / 2), 2 sin(q_y / 2)), lambda = h_x^2 + h_y^2,
m = k / (2 pi beta).  B_tau is the field strength F_xy on the slice tau and E_tau = (F_x,tau ,
F_y,tau) the one on the layer of cubes between the slices tau and tau + 1, both in Fourier
variables centred on the plaquettes.  The cup product changes from the one displaced along
(1, 1, 1) to the one along (-1, 1, 1); chi_tau is the value of chi on the layer tau, and
    phi_tau = (1 - chi_tau) e^{i (q_x + q_y) / 2} + chi_tau e^{i (q_y - q_x) / 2}.

Derivation (written before the computation; DESIGN.ja.md has the steps).  With the product
InterpolatedCup (the rule F of cslayer_reference.py) the equations of motion for a static
source J on the links along tau are
    (G)  h . E_tau + (m/2) (phi_tau B_(tau+1) + conj(phi_tau) B_tau) = -J / beta,
    (F)  h x E_tau = i (B_(tau+1) - B_tau),
    (x)  i h_y (1 - i (m/2) (chi_tau - chi_(tau-1))) B_tau + E_x,tau - E_x,tau-1
             - i (m/2) (phi_tau E_y,tau + conj(phi_(tau-1)) E_y,tau-1) = 0,
    (y)  -i h_x B_tau + E_y,tau - E_y,tau-1 + i (m/2) (phi_tau E_x,tau + conj(phi_(tau-1)) E_x,tau-1) = 0.
Every field strength is paired with the convention of its own layer, and the rule of the
layer leaves one trace, the factor 1 - i (m/2) (chi_tau - chi_(tau-1)) in (x).

1. So the flux obeys a recursion with three terms (a chain with a complex hopping):
       t_tau B_(tau+1) + conj(t_(tau-1)) B_(tau-1)
           - [lambda + 2 - i (m/2) h_y^2 (chi_tau - chi_(tau-1)) + (m^2/4) (|phi_tau|^2 + |phi_(tau-1)|^2)] B_tau
           = (m/2) (phi_tau + conj(phi_(tau-1))) J / beta,       t_tau = 1 - (m^2/4) phi_tau^2,
   for any chi, also with values between 0 and 1.  Checked with the field of the Gaussian
   integral (10^-13).  For a constant convention the solutions are z^tau with
   t z^2 - kappa z + conj(t) = 0, kappa = lambda + 2 + m^2 / 2; one root is inside the unit
   circle, z_in = 2 conj(t) / (kappa + Delta), Delta^2 = kappa^2 - 4 |t|^2
   = lambda (lambda + 4) + m^2 (lambda + 4 c^2), c = cos((q_x + q_y) / 2), and the other is
   1 / conj(z_in).  The static value is b = -m c / (lambda + m^2 c^2) (times J / beta).
2. A step on one layer.  Rule F: the chain of the convention sigma up to the slice s of the
   step, that of sigma' above it, and the term i (m/2) h_y^2 on the slice s.  With
   K = (kappa + Delta) / 2 and K' = (kappa - Delta') / 2 the flux on the slice of the step is
       B_s = [ (t - K) b - (t' - K') b' - i (m/2) h_x e^{i q_y / 2} ] / [ i (m/2) h_y^2 - (Delta + Delta') / 2 ],
   and B_tau = b + (B_s - b) w^(s - tau) below, b' + (B_s - b') z'^(tau - s) above, with
   w = 2 t / (kappa + Delta) and z' = 2 conj(t') / (kappa + Delta').
   Rule F' (the reading of Fig. 21b): the chains of sigma up to the slice s - 1 and of sigma'
   from the slice s, joined by a bond with the hoppings
   1 - (m^2/4) phi phi' + (m/2) h_y e^{i q_y / 2} (upwards) and
   1 - (m^2/4) conj(phi phi') - (m/2) h_y e^{-i q_y / 2} (downwards).
   Checked with the flux of the Gaussian integral on the slices around the step (10^-7).
3. The phases.  By Stokes' theorem the phase of a rectangle is half of the real part of the
   sum of its own field strength over its plaquettes.  With the field of two static lines
   this gives, in units of pi / k and without terms of the ends,
       x = m sum over q of |j_x|^2 Im(sum over tau of E_x) / h_x,
       Im sum E_x = (h_x G - h_y (b' - b)) / lambda,   Im sum E_y = (h_y G + h_x (b' - b)) / lambda,
   |j_x|^2 = (2 - 2 cos(q_x w)) / (L_x L_y), and the same for y; G is the imaginary part of the
   sum of h . E over the layers.  x and y agree, each by itself, with the Gaussian integral
   of csramp_reference.phases (one layer, rules F and F'; 10^-6 on 16 x 16 x 40).
4. On an infinite lattice with a wide rectangle (Gaussian integrals on lattices up to
   64 x 64 x 128 gave these numbers within 2 x 10^-3; here they come from a sum over the
   momenta only):
       beta / k   0.3      0.1      0.05     0.03     0.02     1/64     1/80     1/100    1/125
       F          0.02092  0.15010  0.40667  0.73052  1.10679  1.41406  1.76209  2.19568  2.73728
       F'         0.02018  0.12434  0.28182  0.46585  0.71890  0.95753  1.25092  1.63763  2.13989
   x - y is the same for the two rules and equals e of csframing_reference.py.
5. Limits.  For small m both rules approach m^2 / (4 pi), the value of the slow change:
   (x + y) / m^2 = 0.0793 (F) and 0.0792 (F') at beta / k = 2.  For large m both rules have
   x + y = c m + ..., with a coefficient that was derived before the numbers for m >= 100,
       c = (1 / pi) int from -pi to pi of cos^2(q/2) / [ (1 + sqrt(1 + sin^2 q))^2 + 4 cos^4(q/2) ] dq = 0.136688
   (from the momenta on the two curves q_x + q_y = pi and q_y - q_x = pi).  With numpy:
   x + y - c m = 0.008, 0.003, 0.0005, -0.001 for F and -0.689, -0.728, -0.748, -0.760 for F'
   at m = 50, 100, 200, 500.  The slow change has the coefficient 1 / (2 sqrt 2) = 0.3536.
   At large m the transient decays slowly, |z| = 1 - (2 / m) sqrt(lambda + 4 c^2) + ...,
   and it alternates in tau.
6. The numbers of the tests Villain-chern-simons-maxwell-layer-phases and
   Villain-chern-simons-maxwell-layer-position.  On a 4 x 4 x 16 lattice with rectangles of
   8 layers the Gaussian integral differs from the chain, which is infinite along tau, by
   4 x 10^-4.

Run:  python3 reference/cschain_reference.py      (about 7 s)
Only the standard library is used.
"""

import cmath
import math

import cslayer_reference as cl
import csframing_reference as cf
import csramp_reference as cr

LEVEL = 2
MOMENTA = ((0.7, 1.9), (2.4, -0.6), (-1.1, 0.3))


def pieces(q, m):
    hx, hy = 2 * math.sin(q[0] / 2), 2 * math.sin(q[1] / 2)
    lam = hx * hx + hy * hy
    phi, phip = cmath.exp(1j * (q[0] + q[1]) / 2), cmath.exp(1j * (q[1] - q[0]) / 2)
    c, cprime = math.cos((q[0] + q[1]) / 2), math.cos((q[1] - q[0]) / 2)
    out = dict(hx=hx, hy=hy, lam=lam, phi=phi, phip=phip, kappa=lam + 2 + m * m / 2,
               b=-m * c / (lam + m * m * c * c), bp=-m * cprime / (lam + m * m * cprime * cprime),
               t=1 - (m * m / 4) * phi ** 2, tp=1 - (m * m / 4) * phip ** 2,
               delta=math.sqrt(lam * (lam + 4) + m * m * (lam + 4 * c * c)),
               deltap=math.sqrt(lam * (lam + 4) + m * m * (lam + 4 * cprime * cprime)))
    out["w"] = 2 * out["t"] / (out["kappa"] + out["delta"])
    out["zp"] = 2 * out["tp"].conjugate() / (out["kappa"] + out["deltap"])
    return out


def step(q, m, rule):
    """for a step on one layer: (G, the pieces, the flux just below and just above the junction)"""
    p = pieces(q, m)
    hx, hy, phi, phip, b, bp, t, tp, kappa = (p[k] for k in ("hx", "hy", "phi", "phip", "b", "bp", "t", "tp", "kappa"))
    w, zp = p["w"], p["zp"]
    if rule == "F":
        lower = upper = ((t - (kappa + p["delta"]) / 2) * b - (tp - (kappa - p["deltap"]) / 2) * bp
                         - 1j * (m / 2) * hx * cmath.exp(1j * q[1] / 2)) / (1j * (m / 2) * hy * hy - (p["delta"] + p["deltap"]) / 2)
        total = (lower - b) * (phi + phi.conjugate() * w) / (1 - w) + (upper - bp) * (phip * zp + phip.conjugate()) / (1 - zp)
    else:
        up = 1 - (m * m / 4) * phi * phip + (m / 2) * hy * cmath.exp(1j * q[1] / 2)
        down = 1 - (m * m / 4) * (phi * phip).conjugate() - (m / 2) * hy * cmath.exp(-1j * q[1] / 2)
        # up (b' + a') = t (b + a / w),   down (b + a) = conj(t') (b' + a' / z');   t / w = (kappa + Delta) / 2
        m11, m12, r1 = -(kappa + p["delta"]) / 2, up, t * b - up * bp
        m21, m22, r2 = down, -(kappa + p["deltap"]) / 2, tp.conjugate() * bp - down * b
        det = m11 * m22 - m12 * m21
        lower, upper = b + (r1 * m22 - m12 * r2) / det, bp + (m11 * r2 - r1 * m21) / det
        total = ((lower - b) * (phi + phi.conjugate() * w) / (1 - w) + phip * upper + phi.conjugate() * lower
                 + (upper - bp) * (phip * zp + phip.conjugate()) / (1 - zp))
    return -(m / 2) * total.imag, p, lower, upper


def chain_flux(q, m, rule, tau):
    """B at the slice tau, with the step at the slice 0 (for F' the junction is between the slices -1 and 0)"""
    _, p, lower, upper = step(q, m, rule)
    last = 0 if rule == "F" else -1
    if tau <= last:
        return p["b"] + (lower - p["b"]) * p["w"] ** (last - tau)
    return p["bp"] + (upper - p["bp"]) * p["zp"] ** tau


def phases(ratio, sizes, width, rule):
    """x and y (units of pi / k) for one layer, rectangles of the given width; infinite along tau"""
    m = 1 / (2 * math.pi * ratio)
    lx, ly = sizes
    x = y = 0.0
    for i in range(lx):
        for j in range(ly):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / lx, 2 * math.pi * j / ly)
            g, p, _, _ = step(q, m, rule)
            diff = p["bp"] - p["b"]
            if i != 0:
                x += (2 - 2 * math.cos(q[0] * width)) * (g - (p["hy"] / p["hx"]) * diff) / p["lam"]
            if j != 0:
                y += (2 - 2 * math.cos(q[1] * width)) * (g + (p["hx"] / p["hy"]) * diff) / p["lam"]
    return m * x / (lx * ly), m * y / (lx * ly)


def wide(m, grid, rule):
    """x and y for a wide rectangle on an infinite lattice (midpoint rule in q)"""
    points = [(i + 0.5) * 2 * math.pi / grid - math.pi for i in range(grid)]
    x = y = 0.0
    for qx in points:
        for qy in points:
            g, p, _, _ = step((qx, qy), m, rule)
            diff = p["bp"] - p["b"]
            x += (g - (p["hy"] / p["hx"]) * diff) / p["lam"]
            y += (g + (p["hx"] / p["hy"]) * diff) / p["lam"]
    return 2 * m * x / grid ** 2, 2 * m * y / grid ** 2


def kernel_flux(q, length, product, beta):
    """B_tau(q) per unit J / beta for a static source, from the kernel of cslayer_reference.py"""
    block = cl.kernel_block(q, length, product, beta, LEVEL / (4 * math.pi))
    source = [1.0 if i % 3 == 2 else 0j for i in range(3 * length)]
    field = [1j * v for v in cl.solve(block, [source])[0]]
    centre = cmath.exp(-1j * (q[0] + q[1]) / 2)
    return [beta * centre * (field[3 * t] * (1 - cmath.exp(1j * q[1])) + field[3 * t + 1] * (cmath.exp(1j * q[0]) - 1))
            for t in range(length)]


def recursion_defect(q, length, chi, beta, flux):
    m = LEVEL / (2 * math.pi * beta)
    hy = 2 * math.sin(q[1] / 2)
    lam = 4 - 2 * math.cos(q[0]) - 2 * math.cos(q[1])
    e0, e1 = cmath.exp(1j * (q[0] + q[1]) / 2), cmath.exp(1j * (q[1] - q[0]) / 2)
    phi = [(1 - chi(t)) * e0 + chi(t) * e1 for t in range(length)]
    worst = 0.0
    for t in range(length):
        up, down = phi[t], phi[(t - 1) % length]
        rise = chi(t) - chi((t - 1) % length)
        left = ((1 - (m * m / 4) * up ** 2) * flux[(t + 1) % length] + (1 - (m * m / 4) * down.conjugate() ** 2) * flux[(t - 1) % length]
                - (lam + 2 - 1j * (m / 2) * hy * hy * rise + (m * m / 4) * (abs(up) ** 2 + abs(down) ** 2)) * flux[t])
        worst = max(worst, abs(left - (m / 2) * (up + down.conjugate())))
    return worst


def coefficient(count=20000):
    """(1 / pi) int cos^2(q/2) / [(1 + sqrt(1 + sin^2 q))^2 + 4 cos^4(q/2)] dq"""
    total = 0.0
    for i in range(count):
        q = (i + 0.5) * 2 * math.pi / count - math.pi
        total += math.cos(q / 2) ** 2 / ((1 + math.sqrt(1 + math.sin(q) ** 2)) ** 2 + 4 * math.cos(q / 2) ** 4)
    return 2 * total / count


def finite_phases(dims, beta, lower, width, bottom, height):
    """(x, y) in units of pi / k and log W on a finite lattice: chi = 1 on the sites with tau >= lower (the
    product of ChernSimonsMaxwellWilsonLoop with InterpolatedCup; csposition_reference.py checks on 4 x 4 x 8
    that the Gaussian integral in position space gives the numbers of cslayer_reference.responses)"""
    rx, ry = cl.rect((1, 3), (1, 1, bottom), width, height), cl.rect((2, 3), (1, 1, bottom), width, height)
    logs = cl.responses(dims, cl.Product(dims[2], [(lower, dims[2], 1)]), beta, LEVEL, [rx, ry])
    return [value.imag * LEVEL / math.pi for value in logs], logs


def main():
    beta = 0.2
    m = LEVEL / (2 * math.pi * beta)

    # 1. the recursion, with the field of the Gaussian integral
    worst = 0.0
    for q in MOMENTA:
        for steps in (1, 5):
            chi = cr.linear(16, steps)
            worst = max(worst, recursion_defect(q, 32, chi, beta, kernel_flux(q, 32, cr.Ramp(32, chi), beta)))
    print("1. the recursion for the flux (a step and a ramp of 5 layers, 3 momenta): largest defect %.1e" % worst)
    assert worst < 1e-13
    for q in MOMENTA:
        p = pieces(q, m)
        for t, root in ((p["t"], p["w"].conjugate()), (p["tp"], p["zp"])):
            assert abs(t * root * root - p["kappa"] * root + t.conjugate()) < 1e-12 and abs(root) < 1
        assert abs(p["delta"] ** 2 - p["kappa"] ** 2 + 4 * abs(p["t"]) ** 2) < 1e-10

    # 2. the flux around the step
    worst = 0.0
    q = MOMENTA[0]
    chi = cr.linear(16, 1)
    for rule, extra in (("F", 0.0), ("F'", 1.0)):
        flux = kernel_flux(q, 32, cr.Ramp(32, chi, extra=extra), beta)
        here = max(abs(flux[16 + tau] - chain_flux(q, m, rule, tau)) for tau in range(-5, 6))
        worst = max(worst, here)
        print("2. rule %-2s, q = (0.7, 1.9): the flux on the slice of the step %+.8f %+.8f i; 11 slices against the chain: %.1e"
              % (rule, flux[16].real, flux[16].imag, here))
    assert worst < 1e-7
    p = pieces(q, m)
    print("   static values %.8f and %.8f; |w| = %.4f, |z'| = %.4f" % (p["b"], p["bp"], abs(p["w"]), abs(p["zp"])))

    # 3. the phases against the Gaussian integral
    table = {}
    for ratio, length, height in ((0.1, 40, 28), (0.05, 48, 32)):
        for rule, extra in (("F", 0.0), ("F'", 1.0)):
            y_direct, x_direct = cr.phases(ratio, 16, length, 1, extra, 6, height)
            x, y = phases(ratio, (16, 16), 6, rule)
            table[(ratio, rule)] = (x, y)
            print("3. beta / k = %.2f, 16 x 16, width 6, rule %-2s: chain x = %.7f, y = %.7f; Gaussian integral %.7f, %.7f"
                  % (ratio, rule, x, y, x_direct, y_direct))
            assert abs(x - x_direct) < 1e-6 and abs(y - y_direct) < 1e-6
    assert abs(sum(table[(0.1, "F")]) - 0.150174) < 2e-6 and abs(sum(table[(0.1, "F'")]) - 0.124348) < 2e-6

    # 4. an infinite lattice
    known = {0.3: (0.02092, 0.02018), 0.1: (0.15010, 0.12434), 0.05: (0.40667, 0.28182)}
    for ratio, grid in ((0.3, 96), (0.1, 96), (0.05, 96)):
        mass = 1 / (2 * math.pi * ratio)
        values = {rule: wide(mass, grid, rule) for rule in ("F", "F'")}
        e_here = cf.quadrant_difference(ratio, 128)
        print("4. beta / k = %.2f (grid %d): x + y = %.5f (F), %.5f (F'); x - y = %.5f, %.5f; e = %.5f"
              % (ratio, grid, sum(values["F"]), sum(values["F'"]), values["F"][0] - values["F"][1], values["F'"][0] - values["F'"][1], e_here))
        assert abs(sum(values["F"]) - known[ratio][0]) < 2e-4 and abs(sum(values["F'"]) - known[ratio][1]) < 2e-4
        assert all(abs(values[rule][0] - values[rule][1] - e_here) < 2e-4 for rule in ("F", "F'"))

    # 5. the limits
    small = 1 / (4 * math.pi)
    values = {rule: sum(wide(small, 192, rule)) / small ** 2 for rule in ("F", "F'")}
    print("5. beta / k = 2 (m = %.4f): (x + y) / m^2 = %.4f (F), %.4f (F'); 1 / (4 pi) = %.4f" % (small, values["F"], values["F'"], small))
    assert abs(values["F"] - 0.0793) < 3e-4 and abs(values["F'"] - 0.0792) < 3e-4
    slope = coefficient()
    print("   the coefficient of m for large m: %.6f (the slow change: %.6f)" % (slope, 1 / (2 * math.sqrt(2))))
    assert abs(slope - 0.136688) < 1e-6
    large = {rule: sum(wide(50.0, 256, rule)) for rule in ("F", "F'")}
    print("   m = 50 (grid 256): x + y = %.4f (F), %.4f (F'); minus the coefficient times m: %+.3f, %+.3f"
          % (large["F"], large["F'"], large["F"] - 50 * slope, large["F'"] - 50 * slope))
    assert abs(large["F"] - 6.8424) < 5e-3 and abs(large["F'"] - 6.1452) < 5e-3

    # 6. the numbers of the tests
    first = phases(0.1, (16, 16), 6, "F")
    second = phases(0.03, (12, 16), 5, "F")
    mirror = phases(-0.1, (16, 16), 6, "F")
    print("6. phases(beta = 0.2, k = 2, 16 x 16, w = 6) = %.12f, %.12f" % first)
    print("   phases(beta = 0.06, k = 2, 12 x 16, w = 5) = %.12f, %.12f" % second)
    print("   with k = -2: %.12f, %.12f" % mirror)
    assert max(abs(a - b) for a, b in zip(first, mirror)) < 1e-12
    small_chain = phases(0.1, (4, 4), 2, "F")
    (px, py), logs = finite_phases((4, 4, 16), 0.2, 8, 2, 4, 8)
    print("   4 x 4, w = 2: chain x = %.12f, y = %.12f" % small_chain)
    print("   4 x 4 x 16, chi = 1 for tau >= 8, rectangles 2 x 8 from tau = 4:")
    print("      log W = %.12f %+.12f i and %.12f %+.12f i; x = %.9f, y = %.9f"
          % (logs[0].real, logs[0].imag, logs[1].real, logs[1].imag, px, py))
    print("      differences from the chain: %.1e, %.1e (the ends of the rectangles are 4 layers from the two steps)"
          % (abs(px - small_chain[0]), abs(py - small_chain[1])))
    assert abs(px - small_chain[0]) < 5e-4 and abs(py - small_chain[1]) < 5e-4
    wider = phases(0.1, (32, 32), 14, "F")
    print("   phases(beta = 0.2, k = 2, 32 x 32, w = 14) = %.12f, %.12f; x - y = %.8f, e = %.8f"
          % (wider[0], wider[1], wider[0] - wider[1], cf.quadrant_difference(0.1, 128)))
    assert abs(wider[0] - wider[1] - cf.quadrant_difference(0.1, 128)) < 1e-6
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
