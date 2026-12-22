"""
Reference for the chiral edge mode of the lattice Chern-Simons-Maxwell
theory (ChernSimonsMaxwellEdgeMode of Operadica`ChernSimonsMaxwell`; Section 4 and
Eqs. (6.20)-(6.22) of arXiv:2410.11034, in Euclidean signature with the same
lattice spacing in the three directions).

The lattice is the half space x3 >= 0 with the boundary plane x3 = 0, and
the boundary condition is that the field strength on the plaquettes of the
boundary vanishes (homogeneous Dirichlet).  A mode
A(x) = a z1^x1 exp(i q2 x2) z3^x3 with |z3| < 1 and F_12 = 0 is, up to a
gauge transformation, a = (0, 0, 1), and the equations of motion are the
third column of the kernel M(q), continued to complex momenta
(d(q)^dagger -> d(-q)^T, W^dagger -> exp(-i (q1 + q2 + q3)) W):

    M(q) (0, 0, 1)^T = 0.

Its third component is beta (4 sin^2(q1 / 2) + 4 sin^2(q2 / 2)) = 0, so

    sin(q1 / 2) = sign i sin(q2 / 2),   sign = +1 or -1,
    z1 = exp(i q1) = exp(-2 sign asinh(sin(q2 / 2))),

and the first component gives, with a = (q1 + q2) / 2 and m = k / (2 pi beta),

    z3 = exp(i q3) = (1 + sign (m / 2) exp(-i a)) / (1 - sign (m / 2) exp(i a)).

For each real q2 one of the two signs has |z3| < 1, the other |z3| > 1; they
change at q_c = -2 arccot(m / 2).  This is the propagating edge mode: after
the rotation to real time, sin(omega / 2) = +-sin(q2 / 2), a linear
dispersion in one direction only.

Checked here:
 a. the continued kernel against the kernel of csmaxwell_reference.py for
    real momenta;
 b. for many q2 and both signs: M(q) (0, 0, 1)^T = 0, G(q) = 0 for the G of
    csbulk_reference.py, and tan(q3 / 2) against Eq. (6.20) of the paper,
    cos(a) / (sign i (2 / m) + sin(a));
 c. the sign with |z3| < 1 is +1 for q2 < q_c and -1 for q2 > q_c
    (Eqs. (6.21), (6.22)), for both signs of k: q_c < 0 for k > 0 and
    q_c > 0 for k < 0, so that around q2 = 0 the mode has
    z1 = exp(2 sgn(k) asinh(sin(q2 / 2))), one direction for each sign of
    k.  The product of the two |z3| is 1;
 d. at q2 = 0 the decaying z3 is the rho of ChernSimonsMaxwellDecayFactor;
 e. the numbers of the tests.

Not checked: the equations in position space on the half space (that a sum
of such modes is the general solution is Appendix C of the paper).

Run:  python3 reference/csedge_reference.py      (a few seconds)
"""

import cmath
import math
import sys

from csmaxwell_reference import kernel
from csbulk_reference import decay_factor


def continued_kernel(q, beta, cc):
    s = [cmath.exp(1j * x) - 1 for x in q]
    sb = [cmath.exp(-1j * x) - 1 for x in q]
    e = [cmath.exp(1j * x) for x in q]
    d = [[-s[1], s[0], 0], [-s[2], 0, s[0]], [0, -s[2], s[1]]]
    dm = [[-sb[1], sb[0], 0], [-sb[2], 0, sb[0]], [0, -sb[2], sb[1]]]            # d(-q)
    u = [[0, 0, e[0]], [0, -e[1], 0], [e[2], 0, 0]]
    w = [[sum(u[i][p] * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    dd = [[sum(dm[p][i] * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    f = 1 + cmath.exp(-1j * sum(q))
    return [[beta * dd[i][j] - 1j * cc * f * w[i][j] for j in range(3)] for i in range(3)]


def candidate(m, q2, sign):
    """(z1, z3) for sin(q1 / 2) = sign i sin(q2 / 2)"""
    q1 = sign * 2j * math.asinh(math.sin(q2 / 2))
    a = (q1 + q2) / 2
    return cmath.exp(1j * q1), (1 + sign * (m / 2) * cmath.exp(-1j * a)) / (1 - sign * (m / 2) * cmath.exp(1j * a))


def edge_mode(beta, level, q2):
    m = level / (2 * math.pi * beta)
    plus, minus = candidate(m, q2, 1), candidate(m, q2, -1)
    return plus if abs(plus[1]) < abs(minus[1]) else minus


def critical(beta, level):
    m = level / (2 * math.pi * beta)
    return -2 * math.atan(2 / m)                       # -2 arccot(m / 2)


def check_real():
    """a"""
    worst = 0.0
    for q in ((0.3, -1.1, 2.0), (2.9, 0.4, -0.7), (-1.3, -2.2, 0.9)):
        m1, m2 = continued_kernel(q, 0.7, 0.3), kernel(q, 0.7, 0.3)
        worst = max(worst, max(abs(m1[i][j] - m2[i][j]) for i in range(3) for j in range(3)))
    return worst


def check_modes():
    """b, c"""
    worst = {"equation": 0.0, "G": 0.0, "paper": 0.0, "product": 0.0}
    for beta, level in ((0.5, 2), (0.2, 3), (0.5, -2), (1.5, 1)):
        m = level / (2 * math.pi * beta)
        qc = critical(beta, level)
        for n in range(-31, 32):
            q2 = n * 0.1
            sizes = {}
            for sign in (1, -1):
                z1, z3 = candidate(m, q2, sign)
                q1, q3 = -1j * cmath.log(z1), -1j * cmath.log(z3)
                q = (q1, q2, q3)
                col = [row[2] for row in continued_kernel(q, beta, level / (4 * math.pi))]
                worst["equation"] = max(worst["equation"], max(abs(v) for v in col))
                g = sum(2 - 2 * cmath.cos(x) for x in q) + m * m * (1 + cmath.cos(sum(q))) / 2
                worst["G"] = max(worst["G"], abs(g))
                a = (q1 + q2) / 2
                paper = cmath.cos(a) / (sign * 1j * 2 / m + cmath.sin(a))
                worst["paper"] = max(worst["paper"], abs(cmath.tan(q3 / 2) - paper) / (1 + abs(paper)))
                sizes[sign] = abs(z3)
            worst["product"] = max(worst["product"], abs(sizes[1] * sizes[-1] - 1))
            if abs(q2 - qc) > 0.02:
                decaying = 1 if sizes[1] < 1 else -1
                expected = 1 if q2 < qc else -1
                assert decaying == expected, (beta, level, q2, sizes)
    return worst


def main():
    worst = check_real()
    print("a. the continued kernel at real momenta: largest difference %.2e" % worst)
    assert worst < 1e-13
    worst = check_modes()
    print("b. M(q) (0, 0, 1)^T = 0: largest entry %.2e;  G(q): %.2e;  tan(q3 / 2) against Eq. (6.20): %.2e"
          % (worst["equation"], worst["G"], worst["paper"]))
    print("c. the decaying sign changes at q_c = -2 arccot(m / 2) (checked for 4 pairs of beta and k);")
    print("   the product of the two |z3| minus 1: %.2e" % worst["product"])
    assert worst["equation"] < 1e-12 and worst["G"] < 1e-12 and worst["paper"] < 1e-12 and worst["product"] < 1e-12
    for beta, level in ((0.5, 2), (0.2, 3), (0.5, -2)):
        z1, z3 = edge_mode(beta, level, 0.0)
        print("d. beta = %g, k = %d: q_c = %+.6f; at q2 = 0: z1 = %.6f, z3 = %+.6f, rho = %+.6f"
              % (beta, level, critical(beta, level), z1.real, z3.real, decay_factor(beta, level)))
        assert abs(z1 - 1) < 1e-14 and abs(z3 - decay_factor(beta, level)) < 1e-14
    print("e. beta = 0.5, k = 2: (z1, z3) at q2 = -3, -1, 0.3, 2")
    for q2 in (-3.0, -1.0, 0.3, 2.0):
        z1, z3 = edge_mode(0.5, 2, q2)
        print("   %r, %r" % (z1.real, z3))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
