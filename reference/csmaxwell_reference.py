"""
Reference for the partition function of the lattice Chern-Simons-Maxwell
theory on the three-torus, Section 5 of Xu and Chen, arXiv:2410.11034
(ChernSimonsMaxwellLogPartitionFunction, ChernSimonsMaxwellDegeneracy of
Operadica`ChernSimonsMaxwell`).

The theory (their Eq. (2.11), even level k, beta = 1 / e^2): a real 1-cochain
a with the measure da / (2 pi) on every link, integers n on the plaquettes
with dn = 0, weight

    exp(-(beta / 2) |da - 2 pi n|^2 + i (k / (4 pi)) sum of (a cup da - a cup 2 pi n - 2 pi n cup a)).

1. The flux classes.  For a flat a with the holonomies theta and n in the
   class z, the Chern-Simons term is -k sum of theta_rho z_(planes without rho)
   up to signs, so the integral over the holonomies leaves the class z = 0 only.

2. The Gauss integral.  With the determinants of the lattices of integer
   coboundaries (monopole_reference.py), and M = beta d^T d - (i k / (4 pi)) C,
   <a, C b> = sum of (a cup db + b cup da):

       Z = sqrt(det'(d_0^T d_0)) / sqrt(det'(2 pi M)),

   their Eq. (5.10).  In momentum space M(q) is a 3 x 3 matrix with one zero
   eigenvalue for q != 0, det' is the sum of its principal 2 x 2 minors, and
   det'(d_0^T d_0) is the product of lambda(q) = sum of (2 - 2 cos q_mu):

       log Z = -(1/2) sum over q != 0 of log f(q),   f(q) = det'(2 pi M(q)) / lambda(q).

   f(q) -> k^2 for q -> 0, which is their Eq. (5.15), Z = |k| exp(-sum over all q of h(q)).

3. The degeneracy.  Z(L1, L2, L3) = Tr exp(-L3 H) = g exp(-E0 L3) (1 + ...),
   so Z(L)^(L + 1) / Z(L + 1)^L -> g for long L = L3: g = |k|.

Odd levels.  There the weight has the factor z[n]^k, z the fermionic sign
(GuWenGrassmannSign, equal to the z_chi of arXiv:1902.06756; see
chentata_reference.py), which makes the weight invariant under
a -> a + 2 pi m, n -> n + dm.  The flux classes z != 0 are still removed by
the holonomies, and in the class 0 the weight of n = dm is the weight of
n = 0 at a - 2 pi m, where z = 1.  So the same formula holds, for every spin
structure, and the degeneracy is |k| (1, 3, 5 below).

Checked here:
 a. 1 exactly, with an integer T in the place of 2 pi;
 b. the product over q of det' M(q) against the determinant in position
    space, det(M + K K^T) / det(K^T K) with K a basis of the closed
    1-cochains, with exact complex rationals (2x2x2, 2x2x3, 3x3x3);
 c. at k = 0 (where all flux classes contribute) the same bookkeeping gives
    the partition function of the modified Villain theory (fourier_reference.py);
 d. f(q) -> k^2, and the degeneracy for k = 2, 4, 6;
 e. the numbers of the tests.

Run:  python3 reference/csmaxwell_reference.py      (about 20 seconds)
"""

import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns
from expectation_reference import dot
from monopole_reference import volume, area, subsets, spanning_trees
import fourier_reference as fou
from thooft_reference import cup_integral, class_cocycle

TWO_PI = 2 * math.pi


# --------------------------------------------------------------------------
# momentum space
# --------------------------------------------------------------------------

def momenta(dims):
    return itertools.product(*[[TWO_PI * j / L for j in range(L)] for L in dims])


def kernel(q, beta, cc):
    """M(q) = beta d^dagger d - i cc (W + W^dagger), W = U d  (cc = k / (4 pi))"""
    s = [cmath.exp(1j * x) - 1 for x in q]
    e = [cmath.exp(1j * x) for x in q]
    d = [[-s[1], s[0], 0], [-s[2], 0, s[0]], [0, -s[2], s[1]]]          # rows: planes 12, 13, 23
    u = [[0, 0, e[0]], [0, -e[1], 0], [e[2], 0, 0]]                     # rows: links 1, 2, 3
    w = [[sum(u[i][p] * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    dd = [[sum(d[p][i].conjugate() * d[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    return [[beta * dd[i][j] - 1j * cc * (w[i][j] + w[j][i].conjugate()) for j in range(3)] for i in range(3)]


def minors(m):
    """the sum of the principal 2 x 2 minors: the product of the two nonzero eigenvalues"""
    return sum(m[i][i] * m[j][j] - m[i][j] * m[j][i] for i, j in ((0, 1), (0, 2), (1, 2)))


def laplace(q):
    return sum(2 - 2 * math.cos(x) for x in q)


def log_pseudo_det(dims, beta, cc):
    """log of the product over q != 0 of det' M(q), as a complex number"""
    tot = 0j
    for q in momenta(dims):
        if any(abs(x) > 1e-12 for x in q):
            tot += cmath.log(minors(kernel(q, beta, cc)))
    return tot


def log_partition_function(dims, beta, level):
    """ChernSimonsMaxwellLogPartitionFunction: log Z with the measure da / (2 pi), level != 0"""
    tot = 0.0
    phase = 0.0
    for q in momenta(dims):
        if any(abs(x) > 1e-12 for x in q):
            f = TWO_PI ** 2 * minors(kernel(q, beta, level / (4 * math.pi))) / laplace(q)
            tot += math.log(abs(f))
            phase += cmath.phase(f)
    assert abs(math.remainder(phase, TWO_PI)) < 1e-8, phase
    return -tot / 2


def degeneracy(beta, level, space, length):
    """ChernSimonsMaxwellDegeneracy: Z(L)^(L + 1) / Z(L + 1)^L"""
    a = log_partition_function(tuple(space) + (length,), beta, level)
    b = log_partition_function(tuple(space) + (length + 1,), beta, level)
    return math.exp((length + 1) * a - length * b)


# --------------------------------------------------------------------------
# position space, exact
# --------------------------------------------------------------------------

def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_div(a, b):
    n = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n)


def c_det(mat):
    """the determinant of a matrix of pairs of fractions (complex rationals)"""
    m = [row[:] for row in mat]
    size = len(m)
    det = (Fr(1), Fr(0))
    for c in range(size):
        piv = next((r for r in range(c, size) if m[r][c] != (0, 0)), None)
        if piv is None:
            return (Fr(0), Fr(0))
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            det = (-det[0], -det[1])
        det = c_mul(det, m[c][c])
        for r in range(c + 1, size):
            if m[r][c] != (0, 0):
                f = c_div(m[r][c], m[c][c])
                m[r] = [(x[0] - c_mul(f, y)[0], x[1] - c_mul(f, y)[1]) for x, y in zip(m[r], m[c])]
    return det


def position_pseudo_det(lat, beta, cc):
    """det'(beta d^T d - i cc C) = det(M + K K^T) / det(K^T K), exact for rational beta, cc"""
    cols = coboundary_columns(lat, 1)
    size = len(cols)
    units = [[int(i == j) for j in range(size)] for i in range(size)]
    b = [[cup_integral(lat, units[i], cols[j], 1) for j in range(size)] for i in range(size)]
    closed = coboundary_columns(lat, 0)[1:]
    closed += [[int(c[1] == S) for c in cells(lat, 1)] for S in subsets(lat, 1)]
    full = [[(beta * dot(cols[i], cols[j]) + sum(v[i] * v[j] for v in closed), -cc * (b[i][j] + b[j][i]))
             for j in range(size)] for i in range(size)]
    gram = [[(Fr(dot(u, v)), Fr(0)) for v in closed] for u in closed]
    return c_div(c_det(full), c_det(gram))


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_classes():
    """a"""
    count = 0
    for dims in ((2, 2, 2), (2, 3, 4), (3, 3, 3)):
        lat = Torus(dims)
        for S in subsets(lat, 2):
            omega = class_cocycle(lat, S)
            for rho in (1, 2, 3):
                theta = Fr(3, 7)
                flat = [theta * int(c[1] == (rho,) and c[0][rho - 1] == 0) for c in cells(lat, 1)]
                value = cup_integral(lat, flat, omega, 1) + cup_integral(lat, omega, flat, 2)
                expected = 2 * theta if rho not in S else 0
                assert abs(value) == expected, (dims, S, rho, value)
                count += 1
    return count


def check_determinant():
    """b"""
    worst = 0.0
    for dims in ((2, 2, 2), (2, 2, 3), (3, 3, 3)):
        lat = Torus(dims)
        for beta, cc in ((Fr(1), Fr(1, 3)), (Fr(2, 5), Fr(3, 4)), (Fr(3), Fr(0))):
            exact = position_pseudo_det(lat, beta, cc)
            value = complex(float(exact[0]), float(exact[1]))
            other = cmath.exp(log_pseudo_det(dims, float(beta), float(cc)))
            worst = max(worst, abs(value - other) / abs(value))
    return worst


def check_maxwell():
    """c: at level 0, with all flux classes"""
    worst = 0.0
    for dims in ((2, 2, 2), (2, 3, 4), (3, 3, 3), (4, 4, 4)):
        lat = Torus(dims)
        vol = volume(lat)
        links, rank = 3 * vol, 2 * vol - 2
        for beta in (0.3, 1.0):
            log_z = ((links - rank / 2) * math.log(TWO_PI) + 0.5 * math.log(vol * spanning_trees(lat))
                     - 0.5 * log_pseudo_det(dims, beta, 0.0).real)
            for S in subsets(lat, 2):
                t = TWO_PI * beta * vol / area(lat, S) ** 2
                log_z += math.log(sum(math.exp(-math.pi * t * z * z) for z in range(-60, 61)))
            other = fou.log_partition_function(dims, beta, 1)
            worst = max(worst, abs(log_z - other) / abs(other))
    return worst


def check_limit():
    """d: f(q) -> k^2"""
    out = []
    for level in (2, 4, 6):
        q = (1e-4, 2e-4, -1.5e-4)
        f = TWO_PI ** 2 * minors(kernel(q, 0.7, level / (4 * math.pi))) / laplace(q)
        assert abs(f - level ** 2) < 1e-3 * level ** 2, f
        out.append(f.real)
    return out


def test_numbers():
    out = []
    for dims, beta, level in (((2, 2, 2), 1.0, 2), ((2, 3, 4), 0.5, 2), ((4, 4, 4), 1.0, 2), ((4, 4, 4), 1.0, 4),
                              ((3, 3, 12), 1.0, 2)):
        out.append(("log Z %s beta = %g k = %d" % (dims, beta, level), log_partition_function(dims, beta, level)))
    for level in (2, 4, 6):
        out.append(("degeneracy, beta = 1, k = %d, space 3x3, lengths 4, 8, 16, 32" % level,
                    [degeneracy(1.0, level, (3, 3), L) for L in (4, 8, 16, 32)]))
    for beta, level in ((1.0, 3), (1.0, 5), (1.0, -3), (0.3, 1)):
        out.append(("degeneracy, beta = %g, k = %d (odd), space 3x3, lengths 8, 16, 32" % (beta, level),
                    [degeneracy(beta, level, (3, 3), L) for L in (8, 16, 32)]))
    out.append(("log Z (4, 4, 4) beta = 1, k = 1, 3", [log_partition_function((4, 4, 4), 1.0, k) for k in (1, 3)]))
    out.append(("degeneracy, beta = 1, k = 2, space 4x4 and 3x5, lengths 8, 16, 32",
                [[degeneracy(1.0, 2, sp, L) for L in (8, 16, 32)] for sp in ((4, 4), (3, 5))]))
    out.append(("degeneracy, beta = 0.3 and 3, k = 2, space 3x3, lengths 8, 16, 32",
                [[degeneracy(b, 2, (3, 3), L) for L in (8, 16, 32)] for b in (0.3, 3.0)]))
    return out


def main():
    print("a. the Chern-Simons term of flat fields in the flux classes: %d cases" % check_classes())
    print("b. det' in momentum space against position space: largest relative difference %.2e" % check_determinant())
    print("c. level 0 against the modified Villain theory: largest relative difference %.2e" % check_maxwell())
    print("d. f(q) at small q for k = 2, 4, 6:", ["%.6f" % v for v in check_limit()])
    for label, value in test_numbers():
        print(label)
        print("   ", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
