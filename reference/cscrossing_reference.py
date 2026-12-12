#!/usr/bin/env python3
"""Operadica reference: the flux of a static line across the half planes, by the distance from the line, from
the solution of the chain; its limit for a slow change of the cup product (continuation of
csprofile_reference.py, csflow_reference.py and csconstant_reference.py; Section 7.2 of Xu and Chen,
arXiv:2410.11034).

csflow_reference.py: c_E(d) and c_N(d) are the flux of one static line that crosses the half planes E
(y = Y0, x > X0) and N (x = X0, y > Y0) between the columns d and d + 1, summed over tau, in units of the
total flux and positive in the sense E -> N -> W -> S; the phases of wide rectangles are x = -2 c_E and
y = -2 c_N.  csprofile_reference.py: for every momentum q of the (x, y) plane the chain gives G, the
imaginary part of the sum over the layers of h . E (h = (2 sin(q_x / 2), 2 sin(q_y / 2)),
lambda = h_x^2 + h_y^2), and db = b' - b, the static flux above minus that below.

Statement 1 was written before the computation, with its signs.  Statement 3 was a guess with a reason,
statement 4 a guess from the numbers of csconstant_reference.py; 4 failed.

1. By the distance:
       c_E(d) = -(m / (L_x L_y)) sum over q of sin(q_x (d + 1/2)) (h_x G - h_y db) / lambda,
       c_N(d) = -(m / (L_x L_y)) sum over q of sin(q_y (d + 1/2)) (h_y G + h_x db) / lambda.
   Reason: the phase of a rectangle is a quadratic form in its columns of plaquettes, with a kernel that
   depends on the difference of the columns and is even; the flux through the column d of a line whose
   surface extends to +x is the sum of the kernel over the columns d' >= 0.  Only the part of G that is
   even under q -> -q enters.  Exact on an L_x x L_y lattice: the phases of csprofile_reference.phases
   are x(w) = -2 (c_E(0) + ... + c_E(w - 1)) and the same for y; c_W(d) = c_E(d), c_S(d) = c_N(d).

2. Against the field of the Gaussian integral (csflow_reference.static_line, two lines at the distance
   L / 2, so that the half plane E has c_E(d) + c_E(L / 2 - 1 - d)): beta / k = 1/64, a ramp of 4 layers
   on 24 x 24 x 96, 10^-3; and the numbers of csconstant_reference.py for 1, 4 and 16 layers on 32 x 32,
   all three digits.  The chain is infinite along tau and needs no window in tau.

3. The slow limit.  For every momentum the even part of G tends to
       (h_y^2 / (2 m)) int_0^1 b_chi(q)^2 dchi          (csconstant_reference.closed),
   with a difference of the order 1 / T^2 for a ramp of T layers.  (The rates of both phases have the
   factor (h_y^2 / lambda) b^2 / 2 in csslow_reference.py, and the terms of the ends there are the terms
   with db here.)  So the flux across the half planes in the slow limit is a sum over the momenta in
   closed form.  At beta / k = 1/64 (m = 10.19):

       d                 0        1        2        3        4        5        6        7
       c_N(d)            -0.7129  +0.2117  +0.0333  -0.0388  +0.0408  -0.0322  +0.0242  -0.0175
       c_E(d)            -0.7282  -0.1337  -0.0221  -0.0038  -0.0006  -0.0001
       tube d of NE      +0.8086  -0.5484  +0.3717  -0.2518  +0.1704  -0.1152  +0.0779  -0.0526
       c_N(d) / tube     -0.882   -0.386   +0.090   +0.154   +0.240   +0.280   +0.311   +0.333

   c_N = -0.4842 and c_E = -0.8885 in all (d <= 40); the sum of c_N(d) over d >= 2 is +0.017, that of
   the tubes +0.222.  A ramp of 16 layers has -0.6874 and -0.7171 at d = 0, one of 64 layers -0.7111 and
   -0.7274.

4. The guess: the ratio c_N(d) / (flux of the tube d) tends to a constant near 1/3 for large d in the
   slow limit.  It failed: the ratio grows slowly with d, 0.35, 0.37, 0.40, 0.41 at d = 8, 10, 13, 16 and
   0.43, 0.46, 0.52, 0.64 at d = 20, 24, 32, 40 (found with numpy on a 192 x 192 grid, not run here; at
   beta / k = 1/125 it is 0.21, 0.27, 0.33, 0.38, 0.44 at d = 8, 10, 14, 20, 40, and negative for d <= 4).
   The flux across N falls off more slowly than the flux of the tubes.  For one layer the ratio is
   constant, 0.24, from d = 5 on, and for 4 layers 0.31 to 0.32.  In no case is it 1: the flux does not
   cross the half planes as rigid tubes would, for no speed of the change.

5. The ramp of 32 layers that csconstant_reference.py left out (32 x 32 x 176: c_E and c_W differed by
   0.08).  The chain has c_E(d) = c_W(d) by statement 1 and gives -0.7252 -0.1338 -0.0219 -0.0036 for
   c_E(d) and -0.7059 +0.2051 +0.0366 -0.0397 +0.0412 -0.0323 +0.0242 -0.0174 for c_N(d).  The numbers of
   the lattice agree with these (2 x 10^-3) when the sum over tau stops 8 layers earlier on both sides
   (-0.724 -0.133 -0.021; -0.705 +0.206 +0.037 -0.039 +0.041 -0.032 +0.024 -0.018), and they are off by
   up to 0.008 per column with the longer sum.  The reason was not looked for.

6. The numbers of the test Villain-chern-simons-maxwell-half-plane-flux.

Run:  python3 reference/cscrossing_reference.py      (about 15 seconds)
Only the standard library is used.
"""

import math

import cschain_reference as cc
import csslow_reference as cs
import csprofile_reference as cp
import csconstant_reference as ck


def kernels(q, m, chis):
    """(h_x G - h_y db) / lambda and (h_y G + h_x db) / lambda; chis = None is the slow limit"""
    if chis is None:
        p = cc.pieces(q, m)
        g = p["hy"] ** 2 * ck.closed(q, m) / (2 * m)
    else:
        g, p, _ = cp.solve(q, m, chis)
    diff = p["bp"] - p["b"]
    return (p["hx"] * g - p["hy"] * diff) / p["lam"], (p["hy"] * g + p["hx"] * diff) / p["lam"]


def crossing(ratio, sizes, chis, reach):
    """c_E(d) and c_N(d) for d = 0 .. reach - 1; the lattice is infinite along tau"""
    m = 1 / (2 * math.pi * ratio)
    lx, ly = sizes
    east, north = [0.0] * reach, [0.0] * reach
    for i in range(lx):
        for j in range(ly):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / lx, 2 * math.pi * j / ly)
            ax, ay = kernels(q, m, chis)
            for d in range(reach):
                east[d] -= math.sin(q[0] * (d + 0.5)) * ax
                north[d] -= math.sin(q[1] * (d + 0.5)) * ay
    scale = m / (lx * ly)
    return [scale * v for v in east], [scale * v for v in north]


def even_defect(m, size, steps):
    """the largest difference, over the momenta, of the even part of G and (h_y^2 / (2 m)) int b^2"""
    worst = 0.0
    chis = cp.linear(steps)
    for i in range(size):
        for j in range(size):
            if i == 0 and j == 0:
                continue
            q = (2 * math.pi * i / size, 2 * math.pi * j / size)
            even = (cp.solve(q, m, chis)[0] + cp.solve((-q[0], -q[1]), m, chis)[0]) / 2
            target = (2 - 2 * math.cos(q[1])) * ck.closed(q, m) / (2 * m)
            worst = max(worst, abs(even - target))
    return worst


def show(values):
    return " ".join("%+.4f" % v for v in values)


def main():
    ratio = 1 / 64
    m = 1 / (2 * math.pi * ratio)

    # 1. the exact relations with the phases of rectangles
    worst = 0.0
    for sizes, width, chis in (((16, 16), 6, cp.linear(4)), ((12, 16), 5, [0.5]), ((12, 16), 4, [])):
        east, north = crossing(0.1, sizes, chis, 6)
        x, y = cp.phases(0.1, sizes, width, chis)
        worst = max(worst, abs(x + 2 * sum(east[:width])), abs(y + 2 * sum(north[:width])))
    print("1. x(w) + 2 (c_E(0) + ... + c_E(w - 1)) and the same for y: %.1e" % worst)
    assert worst < 1e-13

    # 2. against the field of the Gaussian integral
    found, _ = ck.ramp_flux(ratio, 24, 96, 4, 6)
    east, north = crossing(ratio, (24, 24), cp.linear(4), 12)
    pair = [east[d] + east[11 - d] for d in range(6)]
    worst = max(max(abs(a - b) for a, b in zip(found["E"], pair)), max(abs(a - b) for a, b in zip(found["N"], north)))
    print("2. beta / k = 1/64, 4 layers, 24 x 24: the chain c_E(d) %s; c_N(d) %s" % (show(pair), show(north[:6])))
    print("   the field on 24 x 24 x 96:                  c_E(d) %s; c_N(d) %s; the largest difference %.1e" % (show(found["E"]), show(found["N"]), worst))
    assert worst < 1e-3 and max(abs(a - b) for a, b in zip(found["W"], pair)) < 1e-3
    lattice = {1: ((-0.414, -0.132, -0.005, -0.003), (-0.143, -0.097, 0.117, -0.057, 0.044, -0.028, 0.020, -0.013)),
               4: ((-0.637, -0.133, -0.012, -0.003), (-0.510, 0.050, 0.119, -0.076, 0.057, -0.037, 0.025, -0.017)),
               16: ((-0.717, -0.134, -0.021, -0.003), (-0.687, 0.188, 0.046, -0.044, 0.043, -0.033, 0.025, -0.017))}
    ramps = {}
    for steps in (1, 4, 16, 32):
        east, north = crossing(ratio, (32, 32), cp.linear(steps), 16)
        ramps[steps] = ([east[d] + east[15 - d] for d in range(8)], north[:8])
    worst = max(abs(a - b) for steps in lattice for k in (0, 1) for a, b in zip(lattice[steps][k], ramps[steps][k]))
    print("   the numbers of csconstant_reference.py for 1, 4, 16 layers on 32 x 32: the largest difference %.1e" % worst)
    assert worst < 6e-4

    # 3. the slow limit
    defects = [(steps, even_defect(m, 12, steps)) for steps in (16, 32, 64)]
    print("3. the even part of G minus (h_y^2 / (2 m)) int b^2, 12 x 12 momenta: "
          + ", ".join("%.2e for %d layers (times T^2: %.1f)" % (v, steps, v * steps * steps) for steps, v in defects))
    assert defects[2][1] < 1e-2 and all(10 < v * steps * steps < 40 for steps, v in defects)
    east, north = crossing(ratio, (96, 96), None, 14)
    tubes = cs.profile(ratio, 96, 0.0, 14)
    print("   the slow limit, 96 x 96 momenta:")
    print("   c_N(d)        " + show(north[:10]))
    print("   c_E(d)        " + show(east[:6]))
    print("   tube d of NE  " + show(tubes[:10]))
    print("   c_N(d) / tube " + " ".join("%+.3f" % (a / b) for a, b in zip(north, tubes)))
    print("   for d < 14: c_N = %.4f, c_E = %.4f, -2 (c_N + c_E) = %.4f; the sum over d >= 2 of c_N(d) %+.4f, of the tubes %+.4f"
          % (sum(north), sum(east), -2 * (sum(north) + sum(east)), sum(north[2:]), sum(tubes[2:])))
    known_n = (-0.712947, 0.211659, 0.033276, -0.038777, 0.040819, -0.032248)
    known_e = (-0.728228, -0.133676, -0.022066)
    assert max(abs(a - b) for a, b in zip(north, known_n)) < 2e-6 and max(abs(a - b) for a, b in zip(east, known_e)) < 2e-6
    assert abs(-2 * (sum(north) + sum(east)) - 2.745409) < 2e-3
    worst = max(abs(a - b) for a, b in zip(crossing(ratio, (32, 32), cp.linear(64), 8)[1], north[:8]))
    print("   a ramp of 64 layers (32 x 32 momenta) against the slow limit, c_N(d): %.1e" % worst)
    assert worst < 3e-3

    # 4. the ratio to the tubes
    rates = {steps: [a / b for a, b in zip(ramps[steps][1], tubes)] for steps in (1, 4)}
    slow = [a / b for a, b in zip(north, tubes)]
    print("4. c_N(d) / tube: one layer %s; 4 layers %s" % (" ".join("%+.2f" % v for v in rates[1]), " ".join("%+.2f" % v for v in rates[4])))
    assert all(abs(v - 0.245) < 0.02 for v in rates[1][5:]) and all(abs(v - 0.315) < 0.01 for v in rates[4][5:])
    assert all(a < b for a, b in zip(slow[2:], slow[3:])) and 0.39 < slow[13] < 0.40 and slow[0] < -0.8 and slow[1] < -0.3

    # 5. the ramp of 32 layers
    print("5. 32 layers, 32 x 32 momenta: c_E(d) %s; c_N(d) %s" % (show(ramps[32][0][:4]), show(ramps[32][1])))
    short = ((-0.724, -0.133, -0.021), (-0.705, 0.206, 0.037, -0.039, 0.041, -0.032, 0.024, -0.018))
    longer = ((-0.717, -0.125, -0.014, 0.004, 0.006, 0.006, 0.005, 0.004), (-0.706, 0.205, 0.036, -0.041, 0.039, -0.035, 0.022, -0.020))
    near = max(abs(a - b) for k in (0, 1) for a, b in zip(short[k], ramps[32][k]))
    far = max(abs(a - b) for k in (0, 1) for a, b in zip(longer[k], ramps[32][k]))
    print("   the lattice of csconstant_reference.py: with the shorter sum over tau %.1e, with the longer one %.1e" % (near, far))
    assert near < 2e-3 and 5e-3 < far < 1e-2

    # 6. the numbers of the test
    a = crossing(0.1, (16, 16), [0.25, 0.5, 0.75], 6)
    print("6. flux(beta = 0.2, k = 2, {1/4, 1/2, 3/4}, 16 x 16, 6): c_E %s" % " ".join("%.12f" % v for v in a[0]))
    print("                                                         c_N %s" % " ".join("%.12f" % v for v in a[1]))
    b = crossing(ratio, (12, 16), [0.5], 4)
    print("   flux(beta = 1/32, k = 2, {1/2}, 12 x 16, 4): c_E %s; c_N %s" % (" ".join("%.12f" % v for v in b[0]), " ".join("%.12f" % v for v in b[1])))
    s = crossing(0.1, (16, 16), None, 6)
    print("   the slow limit (beta = 0.2, k = 2, 16 x 16, 6): c_E %s" % " ".join("%.12f" % v for v in s[0]))
    print("                                                   c_N %s" % " ".join("%.12f" % v for v in s[1]))
    total = -2 * (sum(s[0]) + sum(s[1]))
    print("   -2 (c_E + c_N) of the slow limit %.12f; the sum of csconstant_reference.phases %.12f" % (total, sum(ck.phases(0.1, (16, 16), 6))))
    assert abs(total - sum(ck.phases(0.1, (16, 16), 6))) < 1e-13
    c8, c16 = crossing(0.1, (16, 16), cp.linear(8), 6), crossing(0.1, (16, 16), cp.linear(16), 6)
    worst = max(abs((4 * c16[k][d] - c8[k][d]) / 3 - s[k][d]) for k in (0, 1) for d in range(6))
    print("   ramps of 8 and 16 layers, extrapolated in 1 / T^2, against the slow limit: %.1e" % worst)
    assert worst < 2e-5
    one = crossing(0.1, (16, 16), [], 6)
    print("   one layer: -2 c_E, -2 c_N = %.12f, %.12f" % (-2 * sum(one[0]), -2 * sum(one[1])))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
