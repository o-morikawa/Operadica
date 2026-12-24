"""
Reference for the charge at the saddle point of Zhang and Chen,
arXiv:2411.07195 (version 4), for SU(2) fields whose charge is known
(SU2SaddleCharge of Operadica`NonAbelian`), on top of
su2saddle_reference.py and su2grid_reference.py.

In the path integral of the paper a hypercube h carries q_h = (d alpha)_h /
2 pi + s_h with an integer s_h (Eq. (7)), and the charge is Q = sum_h q_h =
sum_h s_h (Eq. (8)).  At the saddle point, alpha = alpha^(0) on every cube
and s_h is the integer that makes |q_h| smallest (the weight of a hypercube
falls with |q_h|, Eq. (9)), so

    q_h = [(d alpha^(0))_h mod 2 pi, in (-pi, pi]] / 2 pi,

where (d alpha^(0))_h mod 2 pi is the right-hand side of Eq. (49), the sum
W + P of su2saddle_reference.py.  The charge at the saddle point is

    Q_s = sum_h q_h.

By Eq. (53) it is an integer when the integrals are exact.  The paper says
(p. 11) that the geometric construction of Luescher is this saddle point
for fields with plaquettes near 1; that construction is not implemented
here, and su2luescher_reference.py compares the two.

The fields.
  - Constant abelian flux on the torus L^4: links exp(i a sigma_3) with
    a_2 = f x_1, a_1 = -f L x_2 on x_1 = L - 1 (else 0), f = 2 pi n / L^2,
    and the same in the directions 3, 4 with n'.  Every plaquette in the
    planes 12 and 34 has the holonomy exp(-i f sigma_3), exp(-i f' sigma_3),
    the others 1.  The continuum charge is (1 / 4 pi^2) int f ^ f = 2 n n'.
  - The instanton of Belavin, Polyakov, Schwarz and Tyupkin in the singular
    gauge, A_mu = etabar_{a mu nu} y_nu sigma_a rho^2 / (y^2 (y^2 + rho^2)),
    y = x - c, with c the centre of a hypercube of the periodic lattice L^4
    (no images: the field is cut at the boundary).  With F = dA - i A ^ A
    its density (1 / 8 pi^2) tr(F ^ F) is +(6 / pi^2) rho^4 / (y^2 +
    rho^2)^4, of integral 1; with eta in place of etabar it is the opposite.
    The colour direction etabar_{a mu nu} y_nu of A_mu does not change along
    a link in the direction mu, so the link, the line from x + mu to x, is
    exp(-i Theta n . sigma) with Theta = [atan(u / b) - (b / r) atan(u / r)]
    between u = y_mu and y_mu + 1, b^2 = y^2 - y_mu^2, r^2 = b^2 + rho^2.

Checked here (the predictions were written first):
 a. the density of the instanton by finite differences of A: + for etabar,
    - for eta (this fixed the predicted sign before any lattice sum);
 b. the closed form of the link against the ordered exponential;
 c. constant flux: Q_s -> 2 n n' (on 2^4 with n = n' = 1, where the
    plaquette angle is pi / 2: 2.053, 2.013, 2.003 with 4, 8, 16 equal
    intervals; with n' = -1 the opposite; on 4^4 also (2, 1) -> 4);
 d. the instanton on 4^4: Q_s = +1 for etabar and -1 for eta with rho = 1.2;
    0 with rho = 0.3 and with rho = 0.7 (a small instanton falls through
    the lattice: the hypercube around the centre has |q_h| > 1/2 before s_h
    is chosen, and the integer s_h takes the charge away; with the argument
    long: 0 up to rho = 0.90 and 1 from 0.95);
 e. Q_s does not change under a gauge transformation, and stays at 1 when
    every link of the instanton is multiplied by an element with an angle up
    to 0.1;
 f. the field of the tests of su2saddle_reference.py (no charge expected);
 g. the numbers of the tests.

With the argument long: the instanton with rho = 1.5 on 6^4, the sizes
between 0.7 and 1.0 on 4^4 (where Q_s jumps), and the extrapolation of
su2grid_reference.py for rho = 1.2 on 4^4.  About a minute and a half in
all; nothing is asserted there.

Run:  python3 reference/su2charge_reference.py      (about 30 seconds)
"""

import itertools
import math
import random
import sys

import su2grid_reference as grid
import su2interpolation_reference as su2
import su2saddle_reference as sad
from su2interpolation_reference import ONE, qexp, qmul
from su2saddle_reference import Cached, nano, wrap

DIRS = (1, 2, 3, 4)


def thooft(a, mu, nu, sign):
    """eta_{a mu nu} for sign = +1 and etabar for sign = -1 (all indices from 0)"""
    if mu < 3 and nu < 3:
        return float((a - mu) * (mu - nu) * (nu - a)) / 2.0
    if nu == 3 and mu < 3:
        return sign * (1.0 if a == mu else 0.0)
    if mu == 3 and nu < 3:
        return -sign * (1.0 if a == nu else 0.0)
    return 0.0


def instanton_alpha(mu, y, rho, sign):
    """alpha_mu of A_mu = alpha_mu . sigma in the singular gauge (mu from 0)"""
    r2 = sum(t * t for t in y)
    scale = rho * rho / (r2 * (r2 + rho * rho))
    return tuple(scale * sum(thooft(a, mu, nu, sign) * y[nu] for nu in range(4)) for a in range(3))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def instanton_density(y, rho, sign, h=1e-4):
    """(1 / 8 pi^2) tr(F ^ F) / d^4x = (phi_12 . phi_34 - phi_13 . phi_24 + phi_14 . phi_23) / (2 pi^2),
    F_mu,nu = phi . sigma, phi = d_mu alpha_nu - d_nu alpha_mu + 2 alpha_mu x alpha_nu, by central differences"""
    def shifted(nu, s):
        return tuple(t + (s if i == nu else 0.0) for i, t in enumerate(y))

    def d(mu, nu):
        up, down = instanton_alpha(nu, shifted(mu, h), rho, sign), instanton_alpha(nu, shifted(mu, -h), rho, sign)
        return tuple((a - b) / (2 * h) for a, b in zip(up, down))

    def phi(mu, nu):
        twice = cross(instanton_alpha(mu, y, rho, sign), instanton_alpha(nu, y, rho, sign))
        return tuple(p - q + 2 * c for p, q, c in zip(d(mu, nu), d(nu, mu), twice))

    return (dot(phi(0, 1), phi(2, 3)) - dot(phi(0, 2), phi(1, 3)) + dot(phi(0, 3), phi(1, 2))) / (2 * math.pi ** 2)


def bpst(y, rho):
    return 6 / math.pi ** 2 * rho ** 4 / (sum(t * t for t in y) + rho * rho) ** 4


def instanton_link(x, mu, centre, rho, sign):
    """the line from x + mu to x, in closed form"""
    y = [a - c for a, c in zip(x, centre)]
    n = [sum(thooft(a, mu - 1, nu, sign) * y[nu] for nu in range(4)) for a in range(3)]
    b = math.sqrt(dot(n, n))
    if b == 0.0:
        return ONE
    root = math.sqrt(b * b + rho * rho)

    def primitive(u):
        return math.atan(u / b) - b / root * math.atan(u / root)

    return qexp(-(primitive(y[mu - 1] + 1.0) - primitive(y[mu - 1])), tuple(t / b for t in n))


def ordered_link(x, mu, centre, rho, sign, steps=400):
    """the same line as the ordered exponential of i A"""
    out = ONE
    for k in range(steps):
        s = 1 - (k + 0.5) / steps
        y = tuple(a - c + (s if i == mu - 1 else 0.0) for i, (a, c) in enumerate(zip(x, centre)))
        a = instanton_alpha(mu - 1, y, rho, sign)
        norm = math.sqrt(dot(a, a))
        if norm > 0:
            out = qmul(qexp(-norm / steps, tuple(t / norm for t in a)), out)
    return out


def instanton_field(size, rho, sign):
    dims = (size,) * 4
    centre = ((size - 1) / 2.0,) * 4
    return Cached(dims, {(x, mu): instanton_link(x, mu, centre, rho, sign) for x in su2.sites(dims) for mu in DIRS}, {})


def flux_field(size, n12, n34):
    dims = (size,) * 4
    f, g = 2 * math.pi * n12 / size ** 2, 2 * math.pi * n34 / size ** 2
    links = {}
    for x in su2.sites(dims):
        angles = {1: -f * size * x[1] if x[0] == size - 1 else 0.0, 2: f * x[0],
                  3: -g * size * x[3] if x[2] == size - 1 else 0.0, 4: g * x[2]}
        for mu in DIRS:
            links[(x, mu)] = (math.cos(angles[mu]), 0.0, 0.0, math.sin(angles[mu]))
    return Cached(dims, links, {})


def terms(field, size, extrapolate=False):
    """{site: (W, P)} with equal intervals, or extrapolated from the grid that follows the field"""
    out = {}
    for n in su2.sites(field.dims):
        if extrapolate:
            field._loop.clear()
            field._cube.clear()
            out[n] = grid.extrapolated(field, n, DIRS, grid.adapted_grids(field, n, DIRS, size))[2]
        else:
            out[n] = sad.saddle_terms(field, n, DIRS, size)
    return out


def charge(per):
    """Q_s: the sum over the hypercubes of (W + P into (-pi, pi]) / 2 pi"""
    return sum(wrap(w + p) for w, p in per.values()) / (2 * math.pi)


def noisy(field, angle, seed):
    rng = random.Random(seed)
    links = {}
    for key in sorted(field.links):
        v = [rng.gauss(0, 1) for _ in range(3)]
        norm = math.sqrt(dot(v, v))
        links[key] = qmul(qexp(angle * rng.random(), tuple(t / norm for t in v)), field.links[key])
    return Cached(field.dims, links, {})


def main(long_run):
    # a. the sign of the density
    worst = 0.0
    for y, rho in (((0.7, -0.4, 0.9, 0.3), 1.5), ((-0.2, 1.1, 0.5, -0.8), 1.0)):
        for sign in (-1, 1):
            worst = max(worst, abs(instanton_density(y, rho, sign) / bpst(y, rho) + sign))
    print("a. the density of the instanton by finite differences, over (6 / pi^2) rho^4 / (y^2 + rho^2)^4: +1 for "
          "etabar and -1 for eta, to %.1e (two points)" % worst)
    assert worst < 1e-6

    # b. the closed form of the links
    centre, gap = (1.5,) * 4, 0.0
    for x, mu in (((1, 1, 1, 1), 1), ((2, 1, 0, 3), 4), ((0, 2, 2, 1), 3)):
        closed, ordered = instanton_link(x, mu, centre, 1.2, -1), ordered_link(x, mu, centre, 1.2, -1)
        gap = max(gap, max(abs(a - b) for a, b in zip(closed, ordered)))
    print("b. the closed form of a link against the ordered exponential in 400 steps: largest difference %.1e" % gap)
    assert gap < 1e-5

    # c. constant flux
    field = flux_field(2, 1, 1)
    values = [charge(terms(field, size)) for size in (4, 8, 16)]
    best = [charge(terms(field, size, True)) for size in (4, 8)]
    print("c. constant flux (1, 1) on 2^4 (plaquette angle pi / 2): Q_s with 4, 8, 16 equal intervals: %s; "
          "extrapolated from 4 and from 8: %.6f, %.7f" % (", ".join("%.5f" % v for v in values), best[0], best[1]))
    assert abs(values[2] - 2) < 0.004 and abs(best[1] - 2) < 1e-4
    assert 3.5 < (values[0] - 2) / (values[1] - 2) < 4.5
    other = charge(terms(flux_field(2, 1, -1), 4))
    print("   flux (1, -1): %.5f with 4 intervals" % other)
    assert abs(other + values[0]) < 1e-12
    for n12, n34 in ((1, 1), (2, 1)):
        value = charge(terms(flux_field(4, n12, n34), 4))
        print("   flux (%d, %d) on 4^4: %.5f with 4 intervals" % (n12, n34, value))
        assert abs(value - 2 * n12 * n34) < 0.02 * n12 * n34

    # d. the instanton
    results, kept = {}, {}
    for rho, sign in ((1.2, -1), (1.2, 1), (0.3, -1), (0.7, -1)):
        per = terms(instanton_field(4, rho, sign), 8)
        results[(rho, sign)], kept[(rho, sign)] = charge(per), per
        middle = per[(1, 1, 1, 1)]
        print("d. instanton on 4^4, rho = %.1f, %s, 8 intervals: Q_s = %+.5f; the hypercube around the centre has "
              "W + P = %+.4f, the largest of the others %.4f"
              % (rho, "etabar" if sign < 0 else "eta", results[(rho, sign)], sum(middle),
                 max(abs(wrap(w + p)) for n, (w, p) in per.items() if n != (1, 1, 1, 1))))
    assert abs(results[(1.2, -1)] - 1) < 0.02 and abs(results[(1.2, 1)] + 1) < 0.02
    assert abs(results[(0.3, -1)]) < 0.02 and abs(results[(0.7, -1)]) < 0.02
    if long_run:
        print("   (long) rho = 1.5 on 6^4, 8 intervals: Q_s = %+.5f" % charge(terms(instanton_field(6, 1.5, -1), 8)))
        for rho in (0.75, 0.8, 0.85, 0.9, 0.95, 1.0):
            per = terms(instanton_field(4, rho, -1), 8)
            print("   (long) rho = %.2f on 4^4, 8 intervals: Q_s = %+.5f; around the centre W + P = %+.4f"
                  % (rho, charge(per), sum(per[(1, 1, 1, 1)])))
        print("   (long) rho = 1.2 on 4^4, extrapolated from 8 intervals: Q_s = %+.6f"
              % charge(terms(instanton_field(4, 1.2, -1), 8, True)))

    # e. gauge transformation and noise
    field = instanton_field(4, 1.2, -1)
    moved = field.transformed({x: su2.test_gauge(x) for x in su2.sites(field.dims)})
    after = terms(moved, 8)
    shift = max(abs(a - b) for n in after for a, b in zip(after[n], kept[(1.2, -1)][n]))
    print("e. the instanton (rho = 1.2) after a gauge transformation: W and P of a hypercube change by at most %.1e, "
          "Q_s by %.1e" % (shift, abs(charge(after) - results[(1.2, -1)])))
    assert shift < 1e-11 and abs(charge(after) - results[(1.2, -1)]) < 1e-11
    rough = charge(terms(noisy(field, 0.1, 7), 8))
    print("   with every link multiplied by an element of angle up to 0.1: Q_s = %+.5f" % rough)
    assert abs(rough - 1) < 0.03

    # f. the field of the tests
    smooth = sad.first_kind(1.0)
    pair = [terms(smooth, size) for size in (4, 8)]
    print("f. link angles up to 1.0 on 2^4: Q_s with 4 and 8 equal intervals: %+.5f, %+.5f; the largest |W + P| of a "
          "hypercube %.3f" % (charge(pair[0]), charge(pair[1]), max(abs(wrap(w + p)) for w, p in pair[1].values())))
    assert abs(charge(pair[1])) < 0.02

    # g. the numbers of the tests
    print("g. the numbers of the tests (10^9 x Q_s):")
    field = flux_field(2, 1, 1)
    print("   flux (1, 1) on 2^4: 4 intervals %d; extrapolated from 4 intervals %d"
          % (nano(charge(terms(field, 4))), nano(charge(terms(field, 4, True)))))
    print("   flux (1, -1) on 2^4: 4 intervals %d" % nano(charge(terms(flux_field(2, 1, -1), 4))))
    print("   link angles up to 1.0 on 2^4: 4 intervals %d" % nano(charge(pair[0])))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
