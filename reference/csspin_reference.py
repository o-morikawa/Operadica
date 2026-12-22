"""
Reference for the phase of a single Wilson loop in the lattice
Chern-Simons-Maxwell theory: the self-statistics (spin) of the line and its
framing (DisplacedLinkingNumber and ChernSimonsMaxwellWilsonLoop of
Operadica`ChernSimonsMaxwell`; Section 7.1 of arXiv:2410.11034).

A surface is an integer 2-cochain s; its boundary is the closed curve
J = d^T s on the links.  For sigma in {+1, -1}^3,

    Lk_sigma(s, t) = the linking number of the boundary of s, displaced by
                     sigma / 2, with the boundary of t
                   = the number of times the displaced curve passes through
                     the surface t, with signs.

For sigma = (1, 1, 1) it is the sum of J_s cup t, and for (-1, -1, -1) the
sum of t cup J_s: the two displacements of the cup product.

For the curve itself, n_sigma = Lk_sigma(s, s) is the self-linking number
with the framing sigma.  The tangents of a lattice curve are along the
axes, so the linking number with a slightly displaced copy depends only on
the octant of the displacement, and n_sigma = n_(-sigma): there are four
numbers.

The statements checked here, with phase = Im log < exp(i <s, F>) >:

 1. two loops far from each other: the phase of the ratio is
    -(2 pi / k) Lk_sigma(s1, s2), for every sigma;
 2. one loop with the same n_sigma = n for all sigma, and with all its
    parts several lattice units long: phase = -(pi / k) n.  This is the
    spin 1 / (2 k) of the line: half of the mutual phase per unit of the
    linking number;
 3. one loop for which n_sigma depends on sigma:
    phase = -(pi / k) (sum over the four pairs {sigma, -sigma} of w n),
    with weights w that depend on beta / k only and add up to 1.  For
    beta / k -> 0 the weight goes to the pair of (1, 1, 1), the displacement
    of the cup product (the point splitting of Witten); when beta / k grows
    the weights approach 1 / 4 each (the geometric framing of Polyakov, the
    writhe).  This is the interpolation described in Section 7.1 of the
    paper.

The curves: a figure eight in the plane z = 0, two squares of side a that
touch at the point (c, c), with the strand along x lifted by h over the
length 2 w around the crossing.  For w < a all n_sigma are -1; for w = a
(the whole side lifted) they are 0, 0, -1, -1.

Checked here:
 a. Lk for (1, 1, 1) and (-1, -1, -1) against the cup products, on 4 x 5 x 6;
 b. the numbers n_sigma of the curves, and Lk_sigma of the two loops of
    cswilson_reference.py;
 c. statement 2 on 24^3 and 28^3 for several beta / k;
 d. statement 3 on 28^3: the curve with w = a and its mirror image
    (x -> -x), for which the numbers are 1, 1, 0, 0 for the same pairs;
    the two phases times k / pi differ by 1 (to 2 10^-4 at beta / k = 0.1),
    and for beta / k <= 0.1 they do not change when h = 4 is replaced by 6;
 e. the numbers of the tests.

Run:  python3 reference/csspin_reference.py      (about 50 seconds)
"""

import cmath
import itertools
import math
import sys

from oddlevel_reference import Torus
from duality_reference import cells
from thooft_reference import cup_integral
from csmaxwell_reference import momenta
from cswilson_reference import currents, loops, pairing

SIGN = {1: 1, 2: -1, 3: 1}
REST = {1: (2, 3), 2: (1, 3), 3: (1, 2)}
SIGMAS = list(itertools.product((1, -1), repeat=3))


def add(d, key, v):
    d[key] = d.get(key, 0) + v
    if d[key] == 0:
        del d[key]


def shift(x, dirs, dims, n=1):
    y = list(x)
    for m in dirs:
        y[m - 1] = (y[m - 1] + n) % dims[m - 1]
    return tuple(y)


def boundary(dims, s):
    """J = d^T s: {(x, mu): value}"""
    out = {}
    for (x, (m, n)), v in s.items():
        add(out, (x, m), v)
        add(out, (shift(x, (m,), dims), n), v)
        add(out, (shift(x, (n,), dims), m), -v)
        add(out, (x, n), -v)
    return out


def linking(dims, s, t, sigma=(1, 1, 1)):
    """Lk_sigma(s, t)"""
    tot = 0
    for (x, m), v in boundary(dims, s).items():
        y = [c + (g - 1) // 2 for c, g in zip(x, sigma)]
        y[m - 1] += 1
        tot += SIGN[m] * v * t.get((tuple(c % L for c, L in zip(y, dims)), REST[m]), 0)
    return tot


def curl(dims, c, a, h, w):
    s = {}
    for i in range(c - a, c):
        for j in range(c - a, c):
            add(s, ((i, j, 0), (1, 2)), 1)
    for i in range(c, c + a):
        for j in range(c, c + a):
            add(s, ((i, j, 0), (1, 2)), -1)
    for z in range(h):
        for i in range(c - w, c + w):
            add(s, ((i, c, z), (1, 3)), 1)
    return s


def mirror(dims, s):
    """the image under x -> -x"""
    out = {}
    for (x, plane), v in s.items():
        if 1 in plane:
            out[(((-x[0] - 1) % dims[0], x[1], x[2]), plane)] = -v
        else:
            out[(((-x[0]) % dims[0], x[1], x[2]), plane)] = v
    return out


def log_wilson(dims, ratio, level, cur):
    return -pairing(ratio * level, level, cur, cur) / 2


def check_cup():
    """a"""
    dims = (4, 5, 6)
    lat = Torus(dims)
    one, two = cells(lat, 1), cells(lat, 2)
    worst = 0
    surfaces = [
        {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (1, 2)): 1, ((1, 1, 0), (2, 3)): -2},
        {((1, 0, 5), (1, 3)): 1, ((1, 0, 0), (1, 3)): 1, ((0, 0, 0), (2, 3)): 3, ((1, 1, 1), (1, 2)): -1},
        {((3, 4, 5), (1, 2)): 2, ((0, 4, 5), (1, 3)): 1, ((0, 0, 0), (2, 3)): 1},
    ]
    for s in surfaces:
        for t in surfaces:
            cur = boundary(dims, s)
            jvec = [cur.get((x, dirs[0]), 0) for x, dirs in one]
            tvec = [t.get(c, 0) for c in two]
            worst = max(worst,
                        abs(linking(dims, s, t) - cup_integral(lat, jvec, tvec, 1)),
                        abs(linking(dims, s, t, (-1, -1, -1)) - cup_integral(lat, tvec, jvec, 2)))
    return worst


def numbers(dims, s):
    return [linking(dims, s, s, g) for g in SIGMAS]


def main():
    worst = check_cup()
    print("a. Lk against the cup products: largest difference %d" % worst)
    assert worst == 0 and linking((4, 5, 6), {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (1, 2)): 1, ((1, 1, 0), (2, 3)): -2},
                                 {((1, 0, 5), (1, 3)): 1, ((1, 0, 0), (1, 3)): 1, ((0, 0, 0), (2, 3)): 3, ((1, 1, 1), (1, 2)): -1}) == -2

    dims = (20, 20, 20)
    first, linked, beside = loops(dims)
    mutual = [linking(dims, first, linked, g) for g in SIGMAS]
    print("b. the two loops of cswilson_reference.py: Lk_sigma =", mutual,
          "; the loop beside:", sorted(set(linking(dims, first, beside, g) for g in SIGMAS)))
    assert set(mutual) == {-1} and all(linking(dims, linked, first, g) == -1 for g in SIGMAS)
    assert all(linking(dims, first, beside, g) == 0 for g in SIGMAS)
    assert numbers(dims, first) == [0] * 8
    dims = (24, 24, 24)
    print("b. n_sigma for sigma =", SIGMAS)
    for a, h, w in ((6, 3, 1), (6, 3, 3), (6, 3, 6)):
        print("   a = %d, h = %d, w = %d: %s" % (a, h, w, numbers(dims, curl(dims, 9, a, h, w))))
    assert numbers(dims, curl(dims, 9, 6, 3, 3)) == [-1] * 8
    assert numbers(dims, curl(dims, 9, 6, 3, 6)) == [0, 0, -1, -1, -1, -1, 0, 0]
    assert numbers(dims, mirror(dims, curl(dims, 9, 6, 3, 6))) == [1, 1, 0, 0, 0, 0, 1, 1]

    ratios = (0.05, 0.08, 0.1, 0.13, 0.16, 0.25)
    table = {}
    for dims, c, a, h, w in (((24, 24, 24), 9, 6, 2, 2), ((24, 24, 24), 9, 6, 3, 3), ((28, 28, 28), 11, 8, 4, 4)):
        cur = currents(dims, curl(dims, c, a, h, w))
        row = [log_wilson(dims, r, 2, cur).imag * 2 / math.pi for r in ratios]
        table[(dims[0], w)] = row
        print("c. %d^3, a = %d, h = %d, w = %d: phase k / pi for beta / k = %s:" % (dims[0], a, h, w, ratios))
        print("   " + "  ".join("%.5f" % v for v in row))
    assert abs(table[(28, 4)][2] - 1) < 1e-4 and abs(table[(28, 4)][1] - 1) < 1e-4
    assert abs(table[(24, 3)][2] - 1) < 5e-3 and abs(table[(24, 2)][2] - 1) > 1e-2

    dims = (28, 28, 28)
    whole = curl(dims, 11, 8, 4, 8)
    assert numbers(dims, whole) == [0, 0, -1, -1, -1, -1, 0, 0]
    cur, mir = currents(dims, whole), currents(dims, mirror(dims, whole))
    print("d. 28^3, a = 8, h = 4, w = 8 (n_sigma = 0, 0, -1, -1) and its mirror image (1, 1, 0, 0):")
    sums = {}
    for r in (0.03, 0.05, 0.1, 0.16, 0.25):
        p, q = (log_wilson(dims, r, 2, x).imag * 2 / math.pi for x in (cur, mir))
        sums[r] = p - q
        print("   beta / k = %.2f: %.5f and %.5f; difference %.5f" % (r, p, q, p - q))
    assert abs(sums[0.1] - 1) < 2e-4 and abs(sums[0.05] - 1) < 3e-3
    higher = currents(dims, curl(dims, 11, 8, 6, 8))
    print("d. the same with h = 6:")
    for r in (0.03, 0.05, 0.1, 0.16, 0.25):
        p, q = (log_wilson(dims, r, 2, x).imag * 2 / math.pi for x in (cur, higher))
        print("   beta / k = %.2f: %.5f (h = 4: %.5f)" % (r, q, p))
        assert r > 0.1 or abs(p - q) < 5e-4

    print("e. 28^3, beta = 0.2, k = 2: log W")
    for label, s in (("a = 8, h = 4, w = 4", curl(dims, 11, 8, 4, 4)), ("a = 8, h = 4, w = 8", whole),
                     ("the mirror image of the last", mirror(dims, whole))):
        print("   %s: %r" % (label, log_wilson(dims, 0.1, 2, currents(dims, s))))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
