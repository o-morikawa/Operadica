"""
Reference for Wilson loops in the lattice Chern-Simons-Maxwell theory on the
three-torus (ChernSimonsMaxwellWilsonLoop of Operadica`ChernSimonsMaxwell`).

The theory of csmaxwell_reference.py (arXiv:2410.11034, level k != 0,
beta = 1 / e^2).  For an integer 2-cochain s the operator exp(i <s, F>) is
the Wilson loop along the boundary of s.  Only the flux class 0 contributes,
and the Gauss integral gives

    < exp(i <s, F>) > = exp(-(1/2) J^T M^+ J),      J = d^T s,

with M = beta d^T d - (i k / (4 pi)) C and M^+ its inverse on the complement
of the closed 1-cochains.  In momentum space, with J(q) = d(q)^dagger s(q)
and the gauge direction g(q) = (exp(i q_mu) - 1):

    J^T M^+ J = sum over q != 0 of J(q)^dagger (M(q) + g g^dagger)^(-1) J(q).

For two loops, < W1 W2 > / (< W1 > < W2 >) = exp(-J1^T M^+ J2).  Since
M = k ((beta / k) d^T d - (i / (4 pi)) C), k times this exponent depends on
beta / k only.  When the loops are far from each other, it is the phase
2 pi i Lk / k of the linking number Lk: the mutual statistics of the lines.
"Far" is with respect to two lengths:
 - the correlation length 2 pi beta / k of the continuum theory; the
   correction decreases like exp(-distance k / (2 pi beta));
 - a length of the lattice that grows when beta / k decreases.  The
   Chern-Simons kernel alone vanishes for the momenta with
   q1 + q2 + q3 = pi (not only in the gauge direction), and only the
   Maxwell term gives these modes a gap.
The corrections are smallest near beta / k = 0.1.

Checked here:
 a. the sum over the momenta against position space, where
    (M + K K^T) x = J is solved with K a basis of the closed 1-cochains
    (2x3x4 and 3x3x3);
 b. on 20^3, an 8 x 8 loop and a 10 x 8 loop through it (distance 4) or
    beside it: the phase times k / (2 pi) for k = 2, 3 and several beta;
    it depends on beta / k only;
 c. the zeros of the Chern-Simons kernel: on 20^3 the 400 momenta with
    q1 + q2 + q3 = pi, on 21^3 none;
 d. on 32^3, a 14 x 14 loop and a 16 x 14 loop through it (distance 7);
 e. the numbers of the tests.

Run:  python3 reference/cswilson_reference.py      (about 25 seconds)
"""

import cmath
import math
import sys

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns
from expectation_reference import dot
from monopole_reference import subsets
from thooft_reference import cup_integral
from csmaxwell_reference import kernel, minors, momenta, TWO_PI

PLANES = {(1, 2): 0, (1, 3): 1, (2, 3): 2}


def coboundary(q):
    s = [cmath.exp(1j * x) - 1 for x in q]
    return [[-s[1], s[0], 0], [-s[2], 0, s[0]], [0, -s[2], s[1]]]


def solve(mat, rhs):
    """Gauss elimination with complex numbers"""
    size = len(rhs)
    a = [list(row) + [rhs[i]] for i, row in enumerate(mat)]
    for c in range(size):
        p = max(range(c, size), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        for r in range(size):
            if r != c and a[r][c] != 0:
                f = a[r][c] / a[c][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[i][size] / a[i][i] for i in range(size)]


def currents(dims, surface):
    """J(q) = d(q)^dagger s(q) for q != 0; surface: {(x, plane): value}"""
    vol = dims[0] * dims[1] * dims[2]
    out = {}
    for q in momenta(dims):
        if all(abs(x) < 1e-12 for x in q):
            continue
        s = [0j, 0j, 0j]
        for (x, plane), v in surface.items():
            s[PLANES[plane]] += v * cmath.exp(-1j * sum(a * b for a, b in zip(q, x)))
        d = coboundary(q)
        out[q] = [sum(d[p][i].conjugate() * s[p] for p in range(3)) / math.sqrt(vol) for i in range(3)]
    return out


def pairing(beta, level, ja, jb):
    """J_a^T M^+ J_b"""
    tot = 0j
    for q in ja:
        g = [cmath.exp(1j * x) - 1 for x in q]
        m = kernel(q, beta, level / (4 * math.pi))
        x = solve([[m[i][j] + g[i] * g[j].conjugate() for j in range(3)] for i in range(3)], jb[q])
        tot += sum(ja[q][i].conjugate() * x[i] for i in range(3))
    return tot


def wilson(dims, beta, level, surface):
    """ChernSimonsMaxwellWilsonLoop"""
    j = currents(dims, surface)
    return cmath.exp(-pairing(beta, level, j, j) / 2)


def rect(dims, plane, origin, r, t):
    out = {}
    for i in range(r):
        for j in range(t):
            x = list(origin)
            x[plane[0] - 1] += i
            x[plane[1] - 1] += j
            out[(tuple(c % L for c, L in zip(x, dims)), plane)] = 1
    return out


def position_pairing(dims, beta, level, sa, sb):
    """the same in position space"""
    lat = Torus(dims)
    cc = level / (4 * math.pi)
    cols = coboundary_columns(lat, 1)
    size = len(cols)
    units = [[int(i == j) for j in range(size)] for i in range(size)]
    b = [[cup_integral(lat, units[i], cols[j], 1) for j in range(size)] for i in range(size)]
    closed = coboundary_columns(lat, 0)[1:]
    closed += [[int(c[1] == S) for c in cells(lat, 1)] for S in subsets(lat, 1)]
    full = [[complex(beta * dot(cols[i], cols[j]) + sum(v[i] * v[j] for v in closed), -cc * (b[i][j] + b[j][i]))
             for j in range(size)] for i in range(size)]
    index = {c: i for i, c in enumerate(cells(lat, 2))}

    def current(surface):
        vec = [0] * len(index)
        for cell, v in surface.items():
            vec[index[cell]] += v
        return [dot(col, vec) for col in cols]

    ja, jb = current(sa), current(sb)
    x = solve(full, [complex(v) for v in jb])
    return sum(u * v for u, v in zip(ja, x))


def check_position():
    """a"""
    worst = 0.0
    for dims in ((2, 3, 4), (3, 3, 3)):
        sa = rect(dims, (1, 2), (0, 0, 0), 1, 2)
        sb = rect(dims, (1, 3), (1, 1, 0), 2, 1)
        sb[((0, 2, 1), (2, 3))] = -2
        for beta, level in ((0.7, 2), (0.3, 3)):
            ja, jb = currents(dims, sa), currents(dims, sb)
            for u, v, su, sv in ((ja, ja, sa, sa), (ja, jb, sa, sb), (jb, jb, sb, sb)):
                lhs = pairing(beta, level, u, v)
                rhs = position_pairing(dims, beta, level, su, sv)
                worst = max(worst, abs(lhs - rhs) / abs(rhs))
    return worst


def loops(dims):
    first = rect(dims, (1, 2), (0, 0, 0), 8, 8)
    linked = rect(dims, (1, 3), (4, 4, -4), 10, 8)       # one side passes through (4, 4, 0)
    beside = rect(dims, (1, 3), (12, 4, -4), 6, 8)       # both sides outside
    return first, linked, beside


def check_linking():
    """b"""
    dims = (20, 20, 20)
    first, linked, beside = loops(dims)
    j1, j2, j3 = currents(dims, first), currents(dims, linked), currents(dims, beside)
    out = []
    for level, betas in ((2, (0.1, 0.2, 0.5, 1.5)), (3, (0.2, 0.3, 0.8))):
        for beta in betas:
            a, b = -pairing(beta, level, j1, j2), -pairing(beta, level, j1, j3)
            out.append((level, beta, a, b))
    return out


def check_zeros():
    """c: the momenta q != 0 where the second elementary symmetric function
    of the eigenvalues of the Chern-Simons kernel (beta = 0) vanishes"""
    out = []
    for side in (20, 21):
        dims = (side, side, side)
        found = []
        for q in momenta(dims):
            if all(abs(x) < 1e-12 for x in q):
                continue
            if abs(minors(kernel(q, 0.0, 1.0))) < 1e-9:
                found.append(tuple(int(round(x * side / TWO_PI)) for x in q))
        out.append((side, found))
    return out


def check_distance():
    """d"""
    dims = (32, 32, 32)
    j1 = currents(dims, rect(dims, (1, 2), (0, 0, 0), 14, 14))
    j2 = currents(dims, rect(dims, (1, 3), (7, 7, -7), 16, 14))     # one side passes through (7, 7, 0)
    return [(ratio, -pairing(2 * ratio, 2, j1, j2)) for ratio in (0.05, 0.1, 0.25)]


def test_numbers():
    out = []
    dims = (4, 4, 4)
    s = rect(dims, (1, 2), (0, 0, 0), 2, 2)
    t = rect(dims, (1, 3), (1, 1, -1), 2, 2)
    both = dict(s)
    for cell, v in t.items():
        both[cell] = both.get(cell, 0) + v
    for beta, level in ((1.0, 2), (0.3, 3)):
        out.append(("4x4x4 beta = %g k = %d: W(s), W(t), W(s + t)" % (beta, level),
                    [wilson(dims, beta, level, x) for x in (s, t, both)]))
    dims = (20, 20, 20)
    first, linked, beside = loops(dims)
    j1, j2, j3 = currents(dims, first), currents(dims, linked), currents(dims, beside)
    for beta, level in ((0.2, 2), (0.3, 3)):
        out.append(("20^3 beta = %g k = %d: log W of the 8x8 loop; -J1 M^+ J2 linked; beside" % (beta, level),
                    [-pairing(beta, level, j1, j1) / 2, -pairing(beta, level, j1, j2), -pairing(beta, level, j1, j3)]))
    return out


def main():
    worst = check_position()
    print("a. momentum space against position space: largest relative difference %.2e" % worst)
    assert worst < 1e-9
    table = {}
    for level, beta, a, b in check_linking():
        table[(level, beta)] = a.imag * level / TWO_PI
        print("b. k = %d, beta = %.1f: linked %.5f%+.5fi, times k/(2 pi): %.5f;  beside %.5f%+.5fi"
              % (level, beta, a.real, a.imag, a.imag * level / TWO_PI, b.real, b.imag))
    assert abs(table[(2, 0.2)] - 1) < 2e-3 and abs(table[(3, 0.3)] - 1) < 2e-3
    assert abs(table[(2, 0.2)] - table[(3, 0.3)]) < 1e-9          # beta / k = 0.1 for both
    assert abs(table[(2, 0.5)] - 1) > 0.1 and abs(table[(2, 0.1)] - 1) > 0.01
    for side, found in check_zeros():
        print("c. %d^3: %d momenta where the Chern-Simons kernel alone is degenerate" % (side, len(found)))
        assert all(sum(j) % side == side // 2 for j in found)
        assert len(found) == (400 if side == 20 else 0)
    far = {}
    for ratio, a in check_distance():
        far[ratio] = a.imag * 2 / TWO_PI
        print("d. 32^3, distance 7, beta / k = %.2f: %.5f%+.5fi, times k/(2 pi): %.5f"
              % (ratio, a.real, a.imag, far[ratio]))
    assert abs(far[0.1] - 1) < 1e-5 and abs(far[0.05] - 1) < 1e-3 and abs(far[0.25] - 1) < 0.05
    assert abs(far[0.25] - 1) < abs(table[(2, 0.5)] - 1) / 5 and abs(far[0.05] - 1) < abs(table[(2, 0.1)] - 1) / 5
    for label, values in test_numbers():
        print(label)
        print("   ", values)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
