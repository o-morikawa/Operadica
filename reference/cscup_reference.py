"""
Reference for the lattice Chern-Simons-Maxwell theory with the cup product
displaced along another diagonal (the five-argument form of
ChernSimonsMaxwellWilsonLoop of Operadica`ChernSimonsMaxwell`; the uniform part of
Section 7.2 of arXiv:2410.11034).

The cup product of a 1-cochain A and a 2-cochain F used so far is

    sum over x and mu of eps(mu, nu, rho) A_mu(x) F_(nu rho)(x + e_mu),

the link displaced by (1, 1, 1) / 2 against the plaquette.  For sigma in
{+1, -1}^3 the cup product displaced along sigma is

    sum of eps(mu, nu, rho) A_mu(x) F_(nu rho)(x + (sigma - 1) / 2 + e_mu).

It is the image of the first under the reflections of the axes with
sigma_mu = -1, with the sign that keeps the orientation, so that it obeys
the Leibniz rule and the level k is the same.  In momentum space the term
W = U d of the kernel gets the phase exp(i q . (sigma - 1) / 2):

    M_sigma(q) = beta d^dagger d - i (k / (4 pi)) (phase W + (phase W)^dagger).

Statements checked here:

 a. W^dagger = exp(-i (q1 + q2 + q3)) W (the sum of A cup dB equals the sum
    of dA cup B), hence M_sigma = M_(-sigma), and W + W^dagger vanishes for
    q1 + q2 + q3 = pi;
 b. for the reflection R of one axis and sigma' = R (1, 1, 1): the Wilson
    loop of a curve with the cup product sigma' is the complex conjugate of
    the Wilson loop of the reflected curve with the cup product (1, 1, 1)
    (the reflection changes the sign of the level);
 c. on 28^3, the curve of csspin_reference.py whose self-linking numbers
    are 0, 0, -1, -1 for the pairs of (1,1,1), (1,1,-1), (1,-1,1), (-1,1,1):
    its phase times k / pi for the four cup products.  For small beta / k it
    approaches the self-linking number for the displacement of the cup
    product that is used: the phase of the same loop differs by pi / k,
    2 pi times the spin 1 / (2 k), between two cup products.  The curve
    whose numbers are all -1 has the same phase for the four;
 d. the numbers of the tests.

Not done: the cup product that changes from place to place (Fig. 21 of the
paper), which rotates the framing along the line.

Run:  python3 reference/cscup_reference.py      (about 25 seconds)
"""

import cmath
import math
import sys

from csmaxwell_reference import momenta
from cswilson_reference import currents, solve
from csspin_reference import SIGMAS, add, curl, linking

CONVENTIONS = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]


def parts(q):
    s = [cmath.exp(1j * x) - 1 for x in q]
    e = [cmath.exp(1j * x) for x in q]
    d = [[-s[1], s[0], 0], [-s[2], 0, s[0]], [0, -s[2], s[1]]]
    u = [[0, 0, e[0]], [0, -e[1], 0], [e[2], 0, 0]]
    w = [[sum(u[i][p] * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    dd = [[sum(d[p][i].conjugate() * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    return w, dd


def kernel(q, beta, cc, sigma):
    w, dd = parts(q)
    ph = cmath.exp(1j * sum(x * (g - 1) / 2 for x, g in zip(q, sigma)))
    return [[beta * dd[i][j] - 1j * cc * (ph * w[i][j] + (ph * w[j][i]).conjugate()) for j in range(3)]
            for i in range(3)]


def log_wilson(beta, level, cur, sigma=(1, 1, 1)):
    tot = 0j
    for q, j in cur.items():
        g = [cmath.exp(1j * x) - 1 for x in q]
        m = kernel(q, beta, level / (4 * math.pi), sigma)
        x = solve([[m[a][b] + g[a] * g[b].conjugate() for b in range(3)] for a in range(3)], j)
        tot += sum(j[a].conjugate() * x[a] for a in range(3))
    return -tot / 2


def mirror(dims, s, axis):
    """the image under the reflection of the axis (1, 2 or 3)"""
    out = {}
    for (x, plane), v in s.items():
        y = list(x)
        if axis in plane:
            y[axis - 1] = (-x[axis - 1] - 1) % dims[axis - 1]
            add(out, (tuple(y), plane), -v)
        else:
            y[axis - 1] = (-x[axis - 1]) % dims[axis - 1]
            add(out, (tuple(y), plane), v)
    return out


def check_kernel():
    """a"""
    dims = (4, 5, 6)
    worst = 0.0
    for q in momenta(dims):
        w, _ = parts(q)
        ph = cmath.exp(-1j * sum(q))
        worst = max(worst, max(abs(w[j][i].conjugate() - ph * w[i][j]) for i in range(3) for j in range(3)))
        for sigma in SIGMAS:
            m1 = kernel(q, 0.7, 0.3, sigma)
            m2 = kernel(q, 0.7, 0.3, tuple(-g for g in sigma))
            worst = max(worst, max(abs(m1[i][j] - m2[i][j]) for i in range(3) for j in range(3)))
    return worst


def check_reflection():
    """b"""
    dims = (12, 12, 12)
    small = curl(dims, 5, 3, 2, 1)
    other = {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (1, 2)): 2, ((1, 1, 0), (2, 3)): -1, ((3, 2, 1), (1, 3)): 1,
             ((3, 2, 2), (1, 3)): 1, ((5, 5, 5), (2, 3)): 1}
    worst = 0.0
    values = []
    for s in (small, other):
        for axis in (1, 2, 3):
            sigma = tuple(-1 if m == axis else 1 for m in (1, 2, 3))
            a = log_wilson(0.3, 2, currents(dims, s), sigma)
            b = log_wilson(0.3, 2, currents(dims, mirror(dims, s, axis)))
            worst = max(worst, abs(a - b.conjugate()))
            values.append(a)
    return worst, values


def main():
    worst = check_kernel()
    print("a. W^dagger = exp(-i (q1 + q2 + q3)) W and M_sigma = M_(-sigma): largest difference %.2e" % worst)
    assert worst < 1e-12
    worst, values = check_reflection()
    print("b. the cup product sigma' against the reflected curve: largest difference %.2e" % worst)
    assert worst < 1e-10
    assert abs(values[0] - values[2]) > 1e-3          # (-1, 1, 1) and (1, 1, -1) do give different values

    dims = (28, 28, 28)
    whole = curl(dims, 11, 8, 4, 8)
    part = curl(dims, 11, 8, 4, 4)
    cw, cp = currents(dims, whole), currents(dims, part)
    print("c. 28^3, phase k / pi for the cup products", CONVENTIONS)
    table = {}
    for label, s, cur in (("w = 8", whole, cw), ("w = 4", part, cp)):
        print("   %s: self-linking numbers %s" % (label, [linking(dims, s, s, g) for g in CONVENTIONS]))
        for ratio in (0.03, 0.1):
            row = [log_wilson(2 * ratio, 2, cur, g).imag * 2 / math.pi for g in CONVENTIONS]
            table[(label, ratio)] = row
            print("      beta / k = %.2f: %s" % (ratio, "  ".join("%.5f" % v for v in row)))
    row = table[("w = 8", 0.03)]
    assert max(row[0], row[1]) < 0.25 and min(row[2], row[3]) > 0.75
    row = table[("w = 8", 0.1)]
    assert abs(row[0] + row[3] - 1) < 2e-4 and abs(row[1] + row[2] - 1) < 2e-3
    assert max(abs(v - 1) for v in table[("w = 4", 0.1)]) < 2e-3

    print("d. 28^3, beta = 0.2, k = 2, w = 8: log W for the cup products (-1, 1, 1) and (1, 1, -1)")
    print("   %r" % log_wilson(0.2, 2, cw, (-1, 1, 1)))
    print("   %r" % log_wilson(0.2, 2, cw, (1, 1, -1)))
    dims = (12, 12, 12)
    small = curl(dims, 5, 3, 2, 1)
    cur = currents(dims, small)
    print("d. 12^3, beta = 0.3, k = 2, a = 3, h = 2, w = 1: W for the cup products", CONVENTIONS)
    for g in CONVENTIONS:
        print("   %r" % cmath.exp(log_wilson(0.3, 2, cur, g)))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
