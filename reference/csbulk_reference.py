"""
Reference for the bulk of the lattice Chern-Simons-Maxwell theory in
momentum space (ChernSimonsMaxwellInversePropagator and
ChernSimonsMaxwellDecayFactor of Operadica`ChernSimonsMaxwell`; Section 3 and
Eqs. (5.13)-(5.15) of arXiv:2410.11034, in Euclidean signature with the
same lattice spacing in the three directions).

With lam(q) = sum of (2 - 2 cos q_mu) and m = k / (2 pi beta) (the m c^2 =
k e^2 / (2 pi) of the paper), the product of the two eigenvalues of M(q)
outside the gauge direction is

    det' M(q) = beta^2 lam(q) G(q),
    G(q) = lam(q) + m^2 (1 + cos(q1 + q2 + q3)) / 2.

Consequences checked here:

 a. the identity, for random q, beta and k;
 b. the partition function on the three-torus in closed form,

        log Z = log |k| - sum over all q of (log(2 pi beta) + (1/2) log G(q)),

    against the determinants of csmaxwell_reference.py.  Every factor is
    positive, so Z is positive; the factor of q = 0 is k^2, the origin of
    the degeneracy |k|;
 c. along one axis (q2 = q3 = 0) the Fourier transform of 1 / G is exactly
    rho^|r| / (2 |m|) with rho = (2 - |m|) / (2 + |m|) (on a circle of L
    sites, the sum of this over the images r + n L): a decay without a
    change of sign for |m| < 2, with alternating signs for |m| > 2, and
    rho = 0 at |m| = 2, that is beta / |k| = 1 / (4 pi);
 d. the corrections to the phase of two linked loops (cswilson_reference.py)
    at the distances 4 (20^3) and 7 (32^3): their ratio against rho^3.  The
    sizes of the loops differ between the two lattices, so the agreement is
    to about 15 percent.

Run:  python3 reference/csbulk_reference.py      (about 30 seconds)
"""

import cmath
import math
import random
import sys

from csmaxwell_reference import kernel, minors, momenta, log_partition_function, TWO_PI
import cswilson_reference as cw


def mass(beta, level):
    return level / (TWO_PI * beta)


def inverse_propagator(beta, level, q):
    return sum(2 - 2 * math.cos(x) for x in q) + mass(beta, level) ** 2 * (1 + math.cos(sum(q))) / 2


def decay_factor(beta, level):
    m = abs(mass(beta, level))
    return (2 - m) / (2 + m)


def closed_log_z(beta, level, dims):
    return math.log(abs(level)) - sum(math.log(TWO_PI * beta) + math.log(inverse_propagator(beta, level, q)) / 2
                                      for q in momenta(dims))


def check_identity():
    """a"""
    rng = random.Random(1)
    worst = 0.0
    for _ in range(300):
        q = tuple(rng.uniform(-math.pi, math.pi) for _ in range(3))
        beta = rng.uniform(0.05, 3)
        level = rng.choice([-5, -2, -1, 1, 2, 3, 7])
        lam = sum(2 - 2 * math.cos(x) for x in q)
        rhs = beta ** 2 * lam * inverse_propagator(beta, level, q)
        worst = max(worst, abs(minors(kernel(q, beta, level / (4 * math.pi))) - rhs) / abs(rhs))
    return worst


def check_closed():
    """b"""
    worst = 0.0
    values = []
    for beta, level, dims in ((1.0, 2, (3, 4, 5)), (0.3, 3, (4, 4, 3)), (0.7, -4, (3, 3, 6)), (2.0, 1, (2, 3, 4))):
        a, b = closed_log_z(beta, level, dims), log_partition_function(dims, beta, level)
        worst = max(worst, abs(a - b))
        values.append((beta, level, dims, a))
    return worst, values


def check_axis():
    """c"""
    worst = 0.0
    size = 60
    for beta, level in ((1 / math.pi, 1), (1 / (4 * math.pi), 1), (1 / (2 * math.pi), 4), (0.3, -3)):
        m, rho = abs(mass(beta, level)), decay_factor(beta, level)
        for r in range(8):
            tot = sum(math.cos(TWO_PI * j * r / size) / inverse_propagator(beta, level, (TWO_PI * j / size, 0.0, 0.0))
                      for j in range(size)) / size
            exact = (rho ** r + rho ** (size - r)) / (2 * m * (1 - rho ** size))      # with the images
            worst = max(worst, abs(tot - exact))
    return worst


def main():
    worst = check_identity()
    print("a. det' M = beta^2 lam G: largest relative difference %.2e" % worst)
    assert worst < 1e-12
    worst, values = check_closed()
    print("b. log Z in closed form against the determinants: largest difference %.2e" % worst)
    for beta, level, dims, a in values:
        print("   beta = %g, k = %d, %s: log Z = %.12f" % (beta, level, dims, a))
    assert worst < 1e-10
    worst = check_axis()
    print("c. the Fourier transform of 1 / G along an axis against rho^r / (2 |m|): largest difference %.2e" % worst)
    assert worst < 1e-12
    for ratio in (0.03, 0.05, 1 / (4 * math.pi), 0.1, 0.25, 1.0):
        print("   beta / k = %.4f: m = %.4f, rho = %+.5f" % (ratio, 1 / (TWO_PI * ratio), decay_factor(ratio, 1)))
    assert abs(decay_factor(1 / (4 * math.pi), 1)) < 1e-15 and abs(decay_factor(1 / (2 * math.pi), 4) + 1 / 3) < 1e-15

    near = {beta / level: a.imag * level / TWO_PI - 1 for level, beta, a, _ in cw.check_linking() if level == 2}
    far = {ratio: a.imag * 2 / TWO_PI - 1 for ratio, a in cw.check_distance()}
    print("d. the correction to the phase k / (2 pi) at the distances 4 and 7, and their ratio over rho^3")
    for ratio in (0.05, 0.1, 0.25):
        rho = decay_factor(ratio, 1)
        print("   beta / k = %.2f: %+.5f and %+.6f; rho^3 = %+.5f; ratio / rho^3 = %.3f"
              % (ratio, near[ratio], far[ratio], rho ** 3, far[ratio] / near[ratio] / rho ** 3))
    for ratio in (0.05, 0.25):
        assert abs(far[ratio] / near[ratio] / decay_factor(ratio, 1) ** 3 - 1) < 0.2
    assert near[0.05] > 0 > far[0.05]              # rho < 0: the sign changes with the distance
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
