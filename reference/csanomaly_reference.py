"""
Reference for the gravitational anomaly from the chiral edge mode of the
lattice Chern-Simons-Maxwell theory (ChernSimonsMaxwellEdgePhase of
Operadica`ChernSimonsMaxwell`; Section 6.2 of arXiv:2410.11034, Eqs. (6.23)-(6.31), in
Euclidean signature with the same lattice spacing in the three directions).

The lattice is Z_T x Z_L x Z_(>=0): T sites in the time direction, L sites
along the boundary.  The identification of the time direction is twisted by
dx sites along the boundary.  With z_edge(q) the factor per time step of
the edge mode of csedge_reference.py, the contribution of the edge mode to
the phase of Z_twisted^2 / Z_untwisted^2 is the sum over q = 2 pi j / L of

    phi_T(q) = arg( (z_edge(q)^T - 1) / (z_edge(q)^T - exp(-i q dx)) ),

with phi_T(0) = sign arctan(dx / T) (the limit; sign is the sign of the
decaying mode at q = 0, which is -sgn(k)).  For large T it is close to q dx
on the momenta between 0 and q_c where z_edge < 1, and close to 0
elsewhere: a kink at q = 0 and a jump at q_c.

The universal term is the part of the sum that is not proportional to L,
compared between a low temperature T1 >> L and a high temperature
1 << T2 << L (Eq. (6.31) of the paper):

    sum over q of (phi_T1(q) - phi_T2(q))
        = L integral dq / (2 pi) (phi_T1 - phi_T2)
          + (1 / 12) (2 pi / L) dx sgn(k) + corrections,

that is A_IR = 2 pi sgn(k) dx / (24 L) for the phase A of Z itself: the
chiral central charge sgn(k).

Checked here:
 a. phi_T against the closed form (6.23) of the paper, and its limits;
 b. D = (sum - L integral) L / (2 pi dx), which should approach sgn(k) / 12,
    for several L, T1, T2, both signs of k and two values of beta / k
    (12 D = 1.00000 to 0.99995 for T1 >= 10^7; about 1 - 1.9 L / T1 for
    smaller T1);
 c. the numbers of the tests.

Not included: the factor (-1)^(n0 (L - 1) dx) and the contributions of the
bulk modes to the phase (Eq. (6.24) of the paper), which the paper argues
do not contribute to A_IR; this is not checked here.

Run:  python3 reference/csanomaly_reference.py      (a few seconds)
"""

import cmath
import math
import sys

from csedge_reference import candidate, critical


def log_z(beta, level, q):
    """log of z_edge(q) and the sign of the decaying mode"""
    m = level / (2 * math.pi * beta)
    plus, minus = candidate(m, q, 1), candidate(m, q, -1)
    sign = 1 if abs(plus[1]) < abs(minus[1]) else -1
    return -2 * sign * math.asinh(math.sin(q / 2)), sign


def edge_phase(beta, level, time, q, dx=1):
    u, sign = log_z(beta, level, q)
    u *= time
    if q == 0:
        return sign * math.atan(dx / time)
    w = cmath.exp(-1j * q * dx)
    if u <= 0:
        big = math.exp(u)
        return cmath.phase((big - 1) / (big - w))
    small = math.exp(-u)
    return cmath.phase((1 - small) / (1 - w * small))


def gauss_legendre(n):
    """nodes and weights on [-1, 1] by Newton's method"""
    nodes, weights = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < 1e-15:
                break
        nodes.append(x)
        weights.append(2 / ((1 - x * x) * dp * dp))
    return nodes, weights


NODES, WEIGHTS = gauss_legendre(24)


def integrate(f, breaks):
    tot = 0.0
    for a, b in zip(breaks[:-1], breaks[1:]):
        half, mid = (b - a) / 2, (a + b) / 2
        tot += half * sum(w * f(mid + half * x) for x, w in zip(NODES, WEIGHTS))
    return tot


def panels(qc):
    """break points: the ends, q_c, and a geometric sequence towards 0 from both sides"""
    pts = {-math.pi, math.pi, 0.0, qc}
    for n in range(1, 46):
        pts.add(math.pi * 0.6 ** n)
        pts.add(-math.pi * 0.6 ** n)
    for n in range(1, 30):                      # also towards q_c, where the exponentially small parts differ
        for sgn in (1, -1):
            p = qc + sgn * 0.5 * 0.6 ** n
            if -math.pi < p < math.pi:
                pts.add(p)
    return sorted(pts)


def universal(beta, level, size, t1, t2, dx=1):
    """D = (sum - L integral) L / (2 pi dx)"""
    def diff(q):
        return edge_phase(beta, level, t1, q, dx) - edge_phase(beta, level, t2, q, dx)
    total = 0.0
    for j in range(size):
        q = 2 * math.pi * j / size
        if q > math.pi:
            q -= 2 * math.pi
        total += diff(q)
    integral = integrate(diff, panels(critical(beta, level))) / (2 * math.pi)
    return (total - size * integral) * size / (2 * math.pi * dx), total


def check_form():
    """a"""
    worst = 0.0
    for beta, level in ((0.5, 2), (0.5, -2), (0.2, 3)):
        qc = critical(beta, level)
        for time in (5, 12, 40):
            for n in range(-30, 31):
                q = n * 0.1 + 0.013
                u, sign = log_z(beta, level, q)
                # (6.23): arctan(sin(q dx) / (cos(q dx) - z^T)), up to a multiple of pi
                paper = math.atan(math.sin(q) / (math.cos(q) - math.exp(min(u * time, 700))))
                mine = edge_phase(beta, level, time, q)
                k = round((mine - paper) / math.pi)
                worst = max(worst, abs(mine - paper - k * math.pi))
                assert (sign == 1) == (q < qc)
    return worst


def main():
    worst = check_form()
    print("a. phi against Eq. (6.23), up to multiples of pi: largest difference %.2e" % worst)
    assert worst < 1e-12
    for level in (2, -2):
        qc = critical(0.5, level)
        inside = qc / 2
        print("   k = %+d: phi_T(q_c / 2) = %.6f for T = 400 (q_c / 2 = %.6f); phi_T(-q_c / 2) = %.2e; phi_T(0) = %+.6f for T = 50"
              % (level, edge_phase(0.5, level, 400, inside), inside, edge_phase(0.5, level, 400, -inside),
                 edge_phase(0.5, level, 50, 0.0)))
        assert abs(edge_phase(0.5, level, 400, inside) - inside) < 1e-12
        assert abs(edge_phase(0.5, level, 400, -inside)) < 1e-12
        assert abs(edge_phase(0.5, level, 50, 0.0) + math.copysign(math.atan(1 / 50), level)) < 1e-15
    print("b. D = (sum - L integral) L / (2 pi dx); expected sgn(k) / 12 = +-0.083333")
    table = {}
    for beta, level in ((0.5, 2), (0.5, -2), (0.2, 3)):
        for size, t1, t2 in ((64, 4000, 8), (128, 8000, 8), (128, 10 ** 7, 8), (128, 10 ** 7, 16), (256, 10 ** 7, 16),
                             (512, 10 ** 8, 16)):
            d, total = universal(beta, level, size, t1, t2)
            table[(beta, level, size, t1, t2)] = d
            print("   beta = %g, k = %+d, L = %4d, T1 = %6d, T2 = %2d: D = %+.6f,  12 D = %+.5f"
                  % (beta, level, size, t1, t2, d, 12 * d))
    for (beta, level, size, t1, t2), d in table.items():
        if t1 >= 10 ** 7 and t2 >= 16:
            assert abs(12 * d - math.copysign(1, level)) < 1e-4, (beta, level, size, d)
        assert abs(12 * d - math.copysign(1, level)) < 0.04
    assert abs(12 * table[(0.5, 2, 64, 4000, 8)] - (1 - 1.9 * 64 / 4000)) < 2e-3      # the correction of finite T1
    print("c. beta = 0.5, k = 2: phi_T(q) for (T, q) = (12, -1), (12, 0.3), (12, 0), (400, -1), (8, -2.6)")
    for time, q in ((12, -1.0), (12, 0.3), (12, 0.0), (400, -1.0), (8, -2.6)):
        print("   %r" % edge_phase(0.5, 2, time, q))
    total = sum(edge_phase(0.5, 2, 4000, q) - edge_phase(0.5, 2, 8, q)
                for q in [2 * math.pi * (j if j <= 32 else j - 64) / 64 for j in range(64)])
    print("   sum over q = 2 pi j / 64 of phi_4000 - phi_8: %r" % total)
    for time, q in ((12, 1.0), (5, 0.4), (40, -2.9)):
        assert abs(edge_phase(0.5, -2, time, q) + edge_phase(0.5, 2, time, -q)) < 1e-14       # k -> -k is q -> -q
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
