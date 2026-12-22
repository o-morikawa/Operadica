"""
Reference for the bulk modes under the twist of the time direction in the
lattice Chern-Simons-Maxwell theory (ChernSimonsMaxwellBulkRoot of
Operadica`ChernSimonsMaxwell`; the bulk part of Eqs. (6.19), (6.24) of
arXiv:2410.11034, Euclidean, the same lattice spacing in the three
directions).

For real momenta (qx, qy) along and into the half space, the G(q) of
csbulk_reference.py is, as a function of z = exp(i q_tau),

    G = c0 - a z - conj(a) / z,
    c0 = 2 + lam(qx) + lam(qy) + m^2 / 2,   a = 1 - (m^2 / 4) exp(i (qx + qy)),

with c0 > 2 |a| for all real momenta.  Its two zeros are

    z1 = 2 conj(a) / (c0 + sqrt(c0^2 - 4 |a|^2)),   z2 = 1 / conj(z1),

with |z1| < 1 < |z2|: no bulk mode has |z| = 1, the theory has a gap.  At
qx = qy = 0, z1 is the rho of ChernSimonsMaxwellDecayFactor.

Consequence for the twist (the phase function of csanomaly_reference.py
with z1 and z2 in the place of z_edge).  With w = exp(-i qx dx),

    (z1^T - 1) / (z1^T - w) * (z2^T - 1) / (z2^T - w)
        = conj(w) |(1 - z1^T) / (1 - conj(w) z1^T)|^2,

because z2 = 1 / conj(z1).  So the two bulk zeros together contribute the
phase qx dx exactly, for every T: the bulk modes give nothing to the
comparison of two temperatures, and the universal term of
csanomaly_reference.py is not changed.  The edge mode is different because
its z is real and has no partner.

Checked here:
 a. the zeros (G = 0, |z1| < 1, z1 = rho at zero momentum) for random
    momenta;
 b. the gap, the minimum of -log |z1| over the momenta, for some beta, k;
 c. the product above has the phase qx dx, for random momenta, T and dx;
 d. the numbers of the tests.

Not done: the half space itself (which real qy occur is fixed by the
boundary condition; here the statement holds for every real qy
separately), and the sign (-1)^(n0 (L - 1) dx) of Eq. (6.24).

Run:  python3 reference/csbulkphase_reference.py      (a few seconds)
"""

import cmath
import math
import random
import sys

from csbulk_reference import decay_factor


def bulk_root(beta, level, qx, qy):
    m2 = (level / (2 * math.pi * beta)) ** 2
    c0 = 2 + (2 - 2 * math.cos(qx)) + (2 - 2 * math.cos(qy)) + m2 / 2
    a = 1 - (m2 / 4) * cmath.exp(1j * (qx + qy))
    return 2 * a.conjugate() / (c0 + math.sqrt(c0 * c0 - 4 * abs(a) ** 2))


def g_of_z(beta, level, z, qx, qy):
    m2 = (level / (2 * math.pi * beta)) ** 2
    c0 = 2 + (2 - 2 * math.cos(qx)) + (2 - 2 * math.cos(qy)) + m2 / 2
    a = 1 - (m2 / 4) * cmath.exp(1j * (qx + qy))
    return c0 - a * z - a.conjugate() / z


def pair_phase(beta, level, time, qx, qy, dx=1):
    """arg of the product of the two factors, minus qx dx, reduced to (-pi, pi]"""
    z1 = bulk_root(beta, level, qx, qy)
    z2 = 1 / z1.conjugate()
    w = cmath.exp(-1j * qx * dx)
    value = (z1 ** time - 1) / (z1 ** time - w) * (z2 ** time - 1) / (z2 ** time - w)
    return cmath.phase(value * w)


def check_roots():
    rng = random.Random(3)
    worst = 0.0
    for _ in range(400):
        beta, level = rng.uniform(0.05, 2), rng.choice([-3, -1, 1, 2, 5])
        qx, qy = rng.uniform(-math.pi, math.pi), rng.uniform(-math.pi, math.pi)
        z1 = bulk_root(beta, level, qx, qy)
        assert abs(z1) < 1
        worst = max(worst, abs(g_of_z(beta, level, z1, qx, qy)), abs(g_of_z(beta, level, 1 / z1.conjugate(), qx, qy)))
        worst = max(worst, abs(bulk_root(beta, level, 0.0, 0.0) - decay_factor(beta, level)))
    return worst


def gap(beta, level, n=240):
    return min(-math.log(abs(bulk_root(beta, level, 2 * math.pi * i / n, 2 * math.pi * j / n)) + 1e-300)
               for i in range(n) for j in range(n))


def check_pair():
    rng = random.Random(5)
    worst = 0.0
    for _ in range(600):
        beta, level = rng.uniform(0.1, 2), rng.choice([-3, -1, 1, 2, 5])
        qx, qy = rng.uniform(-math.pi, math.pi), rng.uniform(-math.pi, math.pi)
        worst = max(worst, abs(pair_phase(beta, level, rng.randint(1, 40), qx, qy, rng.choice([1, 2, 3]))))
    return worst


def main():
    worst = check_roots()
    print("a. the zeros of G in z: largest residual %.2e" % worst)
    assert worst < 1e-12
    for beta, level in ((0.5, 2), (0.2, 3), (0.1, 2), (1.5, 1)):
        print("b. beta = %g, k = %d: gap = %.5f (-log |rho| = %.5f)"
              % (beta, level, gap(beta, level), -math.log(abs(decay_factor(beta, level)))))
        assert gap(beta, level, 60) > 0.05
    worst = check_pair()
    print("c. the phase of the pair of bulk zeros minus qx dx: largest value %.2e" % worst)
    assert worst < 1e-10
    print("d. beta = 0.5, k = 2: z1 at (qx, qy) = (0.3, -1.1), (2, 3)")
    print("   %r" % bulk_root(0.5, 2, 0.3, -1.1))
    print("   %r" % bulk_root(0.5, 2, 2.0, 3.0))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
