#!/usr/bin/env python3
"""Operadica reference: comparison with the lattice Chern number of Fukui, Hatsugai and Suzuki.

FHS1: T. Fukui, Y. Hatsugai and H. Suzuki, J. Phys. Soc. Jpn. 74 (2005) 1674 (arXiv:cond-mat/0503172).
FHS2: Y. Hatsugai, T. Fukui and H. Suzuki, arXiv:cond-mat/0507466.

FHS1, Eqs. (7)-(9): U(1) links U_mu(k) = <n(k)|n(k + mu)> / |.|, the field strength F of a
plaquette in (-pi, pi] and the number c~ = (sum of F) / 2 pi.  This is the number C_L of
meshcondition_reference.py.  Shiozaki and Chen (arXiv:2412.18796, Sec. IV, Fig. 2) say that
the normalized overlap describes the geodesic interpolation on the Bloch sphere and reduces to
the method of FHS1.

Predictions, written before the computation:

1. FHS1, Eqs. (10)-(12), on the two-band model d = (sin kx, sin ky, m - cos kx - cos ky): with
   A the phases of the links in (-pi, pi] in some gauge, F = dA + 2 pi n12 with integers n12,
   |n12| <= 2, and c~ is the sum of n12.  n12 depends on the gauge and its sum does not.  With
   A reduced to [-pi, pi) (VillainFromLinks of Operadica) the flux n of the Villain field is
   -n12, so that c~ is minus the sum of n.  (After the computation: this holds where no link
   has the phase pi exactly; in general n = -n12 - de with e = 1 on those links.  Real states
   have such links.  The sum is not affected.)
2. The numbers of the two papers, for the middle band of the 3 x 3 Hamiltonian with flux 1/3:
   c~ = -2 on the meshes N_B = 3 and 9 (FHS1, Fig. 1) and 4, 5, 11 (FHS2, Fig. 1); with the
   next nearest neighbor hopping t', N_B = 15, c~ = -2 at t' = 0.267 and +1 at t' = 0.268
   (FHS2, Fig. 3).  FHS1 says that N_B = 9 is safely admissible and N_B = 3 is close to the
   critical mesh: the largest |F| / pi is given.
   Measured, not predicted: where the gap above the middle band closes, where c~ changes on
   the meshes of the papers and on meshes shifted by a fraction of a plaquette.
3. The model of 1. on a mesh with L odd, which does not contain k = (pi, pi), (pi, 0),
   (0, pi), at the values m = -2 and m = 0 where the gap closes in the continuum: the links
   exist, every |F| is below pi (FHS1, Eq. (14), holds for the lattice field strength), and
   C_L = 0 and -1.  For -2 < m < -2 cos(pi / L) every |F| is below pi and C_L is not C: the
   condition (14) makes c~ unique, and it does not make it equal to the number of the
   continuum.  The smallest odd L with C_L = C at a given -2 < m < 0 is the smallest with
   2 cos(pi / L) > |m|: 5, 11, 19 for m = -1.5, -1.9, -1.97.
4. Shifted meshes k = 2 pi (x + shift) / L (FHS1 avoids links that are not defined by a small
   shift of the lattice).  With the shift (1/2, 1/2):
   L odd: C_L(m) of the shifted mesh is -C_L(-m) of the mesh without shift (the map
   k -> k + (pi, pi), m -> -m takes d to -d).  So it changes at -2, -(1 - c), 2 c.
   L even, L >= 4: no point where the gap can close is on the mesh; C_L changes at -2 c, 0,
   2 c only and is 0, -1, +1, 0 on the four intervals: C_L is not C for 2 c < |m| < 2.
   The sufficient condition of meshcondition_reference.py (n of every plaquette in an open
   hemisphere) implies C_L = C on these meshes as well.
5. FHS1, Eq. (16), for real frames: the link is det(w) = (-1)^s, the field strength is 0 on
   every plaquette where s is closed, and the number is 0; the products of the links along
   the cycles are (-1)^(sum of s).
6. The numbers of the tests in Tests/Villain.wlt and Tests/NonAbelian.wlt.

The numbers are floating point; what is compared are integers.  Only the standard library is
used.
"""

import cmath
import itertools
import math

import band_reference as bd
import meshcondition_reference as mc

PI = math.pi
CRITICAL = 2 - math.sqrt(3)


# ---------------------------------------------------------------------------------------------
# the two-band model on a mesh that may be shifted
# ---------------------------------------------------------------------------------------------

def two_band(size, m, shift=(0.0, 0.0), phase=None):
    """the states (with phases exp(i phase(x)) if given), the phases A of the links and F of the plaquettes, both
    in (-pi, pi], and C_L; or a string saying what is missing"""
    points = list(itertools.product(range(size), repeat=2))
    n = {x: mc.direction(m, 1, (2 * PI * (x[0] + shift[0]) / size, 2 * PI * (x[1] + shift[1]) / size)) for x in points}
    if any(v is None for v in n.values()):
        return "no frame"
    psi = {}
    for x in points:
        u = mc.state(n[x])
        w = cmath.exp(1j * phase(x)) if phase is not None else 1.0
        psi[x] = (u[0] * w, u[1] * w)
    a = {}
    for x in points:
        for mu in (0, 1):
            y = list(x)
            y[mu] = (y[mu] + 1) % size
            o = psi[x][0].conjugate() * psi[tuple(y)][0] + psi[x][1].conjugate() * psi[tuple(y)][1]
            if abs(o) < 1e-10:
                return "no links"
            a[(x, mu)] = math.atan2(o.imag, o.real)
    f, curl = {}, {}
    for x in points:
        right, up = ((x[0] + 1) % size, x[1]), (x[0], (x[1] + 1) % size)
        curl[x] = a[(x, 0)] + a[(right, 1)] - a[(up, 0)] - a[(x, 1)]
        f[x] = bd.principal(curl[x])
    total = sum(f.values()) / (2 * PI)
    assert abs(total - round(total)) < 1e-9
    return n, a, f, curl, round(total)


def shifted_chern(size, m, shift):
    out = two_band(size, m, shift)
    return out if isinstance(out, str) else out[4]


def shifted_condition(size, m, shift, fine=8):
    """the hemisphere condition of meshcondition_reference.py on a shifted mesh"""
    steps = size * fine
    grid = {}
    for p in itertools.product(range(steps), repeat=2):
        grid[p] = mc.direction(m, 1, (2 * PI * (p[0] + shift[0] * fine) / steps, 2 * PI * (p[1] + shift[1] * fine) / steps))
        if grid[p] is None:
            return False
    for x in itertools.product(range(size), repeat=2):
        vectors = [grid[((x[0] * fine + i) % steps, (x[1] * fine + j) % steps)] for i in range(fine + 1) for j in range(fine + 1)]
        if not mc.in_hemisphere(vectors):
            return False
    return True


def change_points(values, masses):
    return [(masses[j], masses[j + 1], values[j], values[j + 1]) for j in range(len(masses) - 1) if values[j] != values[j + 1]]


# ---------------------------------------------------------------------------------------------
# the Hamiltonian of FHS1 and FHS2
# ---------------------------------------------------------------------------------------------

def hofstadter(kx, ky, t2):
    """H_ij(k) of FHS2 with t = 1, the flux 1/3 and the next nearest neighbor hopping t2 (FHS1: t2 = 0)"""
    q = 3
    b = [1 + 2 * t2 * math.cos(ky - 2 * PI * (j + 0.5) / q) for j in range(1, q + 1)]
    h = [[0j] * q for _ in range(q)]
    for j in range(1, q + 1):
        h[j - 1][j - 1] = -2 * math.cos(ky - 2 * PI * j / q) + 0j
    for i in range(1, q):
        h[i - 1][i] += -b[i - 1]
        h[i][i - 1] += -b[i - 1]
    h[0][q - 1] += -b[q - 1] * cmath.exp(-1j * q * kx)
    h[q - 1][0] += -b[q - 1] * cmath.exp(1j * q * kx)
    return h


def eigenvalues3(a):
    """the eigenvalues of a 3 x 3 Hermitian matrix in ascending order (trigonometric formula)"""
    p1 = abs(a[0][1]) ** 2 + abs(a[0][2]) ** 2 + abs(a[1][2]) ** 2
    q = (a[0][0] + a[1][1] + a[2][2]).real / 3
    p = math.sqrt((sum((a[i][i].real - q) ** 2 for i in range(3)) + 2 * p1) / 6)
    b = [[(a[i][j] - (q if i == j else 0)) / p for j in range(3)] for i in range(3)]
    det = (b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1]) - b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0])
           + b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0])).real
    angle = math.acos(max(-1.0, min(1.0, det / 2))) / 3
    high = q + 2 * p * math.cos(angle)
    low = q + 2 * p * math.cos(angle + 2 * PI / 3)
    return low, 3 * q - high - low, high


def eigenvector3(a, value):
    """the eigenvector: the largest cross product of two rows of a - value; None if it is too small"""
    m = [[a[i][j] - (value if i == j else 0) for j in range(3)] for i in range(3)]
    best, size = None, -1.0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        u, v = m[i], m[j]
        c = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
        norm2 = sum(abs(t) ** 2 for t in c)
        if norm2 > size:
            best, size = c, norm2
    if size < 1e-16:
        return None
    return tuple(t / math.sqrt(size) for t in best)


def hofstadter_chern(nb, t2, band=1, shift=(0.0, 0.0)):
    """c~ of a band on the N_B x 3 N_B mesh of the zone [0, 2 pi / 3) x [0, 2 pi), and the largest |F| / pi;
    None if a state or a link is missing"""
    n1, n2 = nb, 3 * nb
    states = {}
    for x in itertools.product(range(n1), range(n2)):
        h = hofstadter(2 * PI * (x[0] + shift[0]) / (3 * n1), 2 * PI * (x[1] + shift[1]) / n2, t2)
        states[x] = eigenvector3(h, eigenvalues3(h)[band])
        if states[x] is None:
            return None
    total, largest = 0.0, 0.0
    for x in states:
        p = (x, ((x[0] + 1) % n1, x[1]), ((x[0] + 1) % n1, (x[1] + 1) % n2), (x[0], (x[1] + 1) % n2))
        loop = 1.0
        for u, v in ((p[0], p[1]), (p[1], p[2]), (p[2], p[3]), (p[3], p[0])):
            o = sum(s.conjugate() * t for s, t in zip(states[u], states[v]))
            if abs(o) < 1e-10:
                return None
            loop *= o / abs(o)
        f = math.atan2(loop.imag, loop.real)
        total += f
        largest = max(largest, abs(f))
    assert abs(total / (2 * PI) - round(total / (2 * PI))) < 1e-8
    return round(total / (2 * PI)), largest / PI


def hofstadter_changes(nb, shift, low=0.20, high=0.34, step=0.004):
    """the values of t2 between low and high where c~ of the middle band changes, with the numbers on both sides"""
    found, before, t = [], None, low
    while t <= high + 1e-12:
        out = hofstadter_chern(nb, t, 1, shift)
        value = None if out is None else out[0]
        if before is not None and value is not None and value != before[1]:
            a, b = before[0], t
            for _ in range(26):
                mid = (a + b) / 2
                trial = hofstadter_chern(nb, mid, 1, shift)
                if trial is not None and trial[0] == before[1]:
                    a = mid
                else:
                    b = mid
            found.append(((a + b) / 2, before[1], value))
        if value is not None:
            before = (t, value)
        t += step
    return found


def main():
    # 1. FHS1, Eqs. (10)-(12)
    worst, cases, different, at_pi, exact, cells = 0, 0, 0, 0, 0, 0
    for size in (4, 5, 6):
        for m in (-2.6, -1.83, -1.4, -0.71, 0.13, 0.58, 1.31, 1.77, 2.4):
            plain = two_band(size, m)
            turned = two_band(size, m, phase=lambda x: 1.3 * x[0] + 2.9 * x[1] * x[1] + 0.7 * x[0] * x[1])
            assert plain[4] == turned[4] == mc.chern(size, m)
            for out in (plain, turned):
                n, a, f, curl, total = out
                n12 = {x: (f[x] - curl[x]) / (2 * PI) for x in f}
                assert all(abs(v - round(v)) < 1e-9 for v in n12.values())
                assert sum(round(v) for v in n12.values()) == total
                worst = max(worst, max(abs(round(v)) for v in n12.values()))
                # the reduction to [-pi, pi) of VillainFromLinks: the flux is -n12
                reduced = {key: t - 2 * PI * math.floor(t / (2 * PI) + 0.5) for key, t in a.items()}
                turn = {key: round((a[key] - reduced[key]) / (2 * PI)) for key in a}
                at_pi += sum(turn.values())
                flux = {}
                for x in f:
                    right, up = ((x[0] + 1) % size, x[1]), (x[0], (x[1] + 1) % size)
                    plaquette = reduced[(x, 0)] + reduced[(right, 1)] - reduced[(up, 0)] - reduced[(x, 1)]
                    flux[x] = math.floor(plaquette / (2 * PI) + 0.5)
                    de = turn[(x, 0)] + turn[(right, 1)] - turn[(up, 0)] - turn[(x, 1)]
                    assert flux[x] == -round(n12[x]) - de
                    exact += de == 0
                    cells += 1
                assert sum(flux.values()) == -total
            cases += 1
            different += any(abs(plain[2][x] - turned[2][x]) > 1e-9 for x in plain[2])
            assert all(abs(plain[2][x] - turned[2][x]) < 1e-9 for x in plain[2])
            different += [round((plain[2][x] - plain[3][x]) / (2 * PI)) for x in sorted(plain[2])] != \
                [round((turned[2][x] - turned[3][x]) / (2 * PI)) for x in sorted(turned[2])]
    print("1. FHS1 (10)-(12) on %d meshes of the two-band model, in two gauges: n12 is an integer, |n12| <= %d, its sum is c~;" % (cases, worst))
    print("   F is the same in both gauges, and n12 is not on %d of the meshes; the flux of the reduction to [-pi, pi) is" % different)
    print("   -n12 - de, with e = 1 on the %d links whose phase is pi exactly (real states); it is -n12 on %d of %d plaquettes" % (at_pi, exact, cells))
    assert worst <= 2 and different > 0

    # 2. the numbers of the two papers
    print("2. the 3 x 3 Hamiltonian of FHS1 and FHS2 (flux 1/3):")
    h = hofstadter(0.3, 1.1, 0.2)
    residual = 0.0
    for value in eigenvalues3(h):
        v = eigenvector3(h, value)
        residual = max(residual, max(abs(sum(h[i][j] * v[j] for j in range(3)) - value * v[i]) for i in range(3)))
    assert residual < 1e-12
    for nb in (3, 4, 5, 9, 11):
        bands = [hofstadter_chern(nb, 0.0, band) for band in (0, 1, 2)]
        print("   N_B = %2d, t' = 0: c~ of the three bands %s; middle band: largest |F| / pi = %.3f"
              % (nb, [b[0] for b in bands], bands[1][1]))
        assert [b[0] for b in bands] == [1, -2, 1]
    below, above = hofstadter_chern(15, 0.267), hofstadter_chern(15, 0.268)
    print("   N_B = 15: c~ = %+d at t' = 0.267 and %+d at t' = 0.268 (largest |F| / pi %.3f, %.3f)" % (below[0], above[0], below[1], above[1]))
    assert (below[0], above[0]) == (-2, 1)
    gaps = []
    for t2 in (0.2675, CRITICAL, 0.2685):
        grid = [(eigenvalues3(hofstadter(2 * PI * i / 180, 2 * PI * j / 180, t2)), i, j) for i in range(60) for j in range(180)]
        e, i, j = min(grid, key=lambda g: g[0][2] - g[0][1])
        gaps.append((t2, e[2] - e[1], i, j))
    print("   the smallest gap above the middle band on a 60 x 180 grid: %s"
          % ", ".join("%.2e at t' = %.6f (kx, ky) = 2 pi (%d, %d) / 180" % (g[1], g[0], g[2], g[3]) for g in gaps))
    closing = [eigenvalues3(hofstadter(0.0, 2 * PI * j / 3, CRITICAL)) for j in range(3)]
    print("   at t' = 2 - sqrt(3) = %.7f the gap at k = (0, 2 pi j / 3) is %s" % (CRITICAL, ["%.1e" % (e[2] - e[1]) for e in closing]))
    assert all(e[2] - e[1] < 1e-6 for e in closing) and gaps[1][1] < 1e-6 and gaps[0][1] > 1e-4 and gaps[2][1] > 1e-4
    print("   where c~ of the middle band changes for 0.20 < t' < 0.34 (t': from, to):")
    widths = {}
    for nb in (3, 4, 5, 6, 9):
        plain = hofstadter_changes(nb, (0.0, 0.0))
        half = hofstadter_changes(nb, (0.5, 0.5))
        other = hofstadter_changes(nb, (0.3, 0.2))
        show = lambda found: "; ".join("%.6f: %+d, %+d" % c for c in found) if found else "no change"
        print("   N_B = %d: mesh of the papers: %s | shift (1/2, 1/2): %s | shift (0.3, 0.2): %s"
              % (nb, show(plain), show(half), show(other)))
        assert len(plain) == 1 and abs(plain[0][0] - CRITICAL) < 1e-6 and plain[0][1:] == (-2, 1)
        if nb >= 4:
            assert [c[1:] for c in half] == [(-2, -1), (-1, 1)] and half[0][0] < CRITICAL < half[1][0]
            widths[nb] = half[1][0] - half[0][0]
        else:
            constant = {hofstadter_chern(nb, t2, 1, (0.5, 0.5))[0] for t2 in (0.20, 0.25, 0.30, 0.34)}
            print("      (N_B = 3, shift (1/2, 1/2): c~ = %s for all these t')" % sorted(constant))
    print("   shift (1/2, 1/2): the width of the interval with c~ = -1 times N_B^2: %s"
          % ", ".join("%.2f" % (widths[nb] * nb * nb) for nb in sorted(widths)))
    assert all(widths[a] > widths[b] for a, b in ((4, 5), (5, 6), (6, 9)))

    # 3. the condition (14) at the values of m where the gap closes in the continuum
    print("3. the two-band model on meshes with L odd:")
    for size in (3, 5, 7, 9):
        row = []
        for m, expected in ((-2.0, 0), (0.0, -1)):
            n, a, f, curl, total = two_band(size, m)
            row.append("m = %+.0f: C_L = %+d, largest |F| / pi = %.3f" % (m, total, max(abs(v) for v in f.values()) / PI))
            assert total == expected and max(abs(v) for v in f.values()) < PI - 1e-3
        c = math.cos(PI / size)
        inside = [-2 + (2 - 2 * c) * t for t in (0.1, 0.5, 0.9)]
        largest = 0.0
        for m in inside:
            n, a, f, curl, total = two_band(size, m)
            assert total == 0 and mc.true_chern(m) == -1
            largest = max(largest, max(abs(v) for v in f.values()) / PI)
        print("   L = %d: %s; for -2 < m < -2 c: C_L = 0, largest |F| / pi = %.3f" % (size, "; ".join(row), largest))
        assert largest < 1
    for m, expected in ((-1.5, 5), (-1.9, 11), (-1.97, 19)):
        first = next(size for size in range(3, 41, 2) if mc.chern(size, m) == mc.true_chern(m))
        assert first == expected and all(mc.chern(size, m) == mc.true_chern(m) for size in range(first, 41, 2))
        assert first == next(size for size in range(3, 41, 2) if 2 * math.cos(PI / size) > abs(m))
    print("   the smallest odd L with C_L = C: 5, 11, 19 for m = -1.5, -1.9, -1.97 (2 cos(pi / L) > |m|); all larger odd L up to 39 as well")

    # 4. shifted meshes
    print("4. the two-band model on meshes shifted by (1/2, 1/2) of a plaquette, m = -2.9963, -2.9863, ..., 2.9937:")
    masses = [-3 + 0.0037 + 0.01 * j for j in range(600)]
    half = (0.5, 0.5)
    for size in (3, 4, 5, 6, 7, 8):
        values = [shifted_chern(size, m, half) for m in masses]
        assert all(isinstance(v, int) for v in values)
        c = math.cos(PI / size)
        changes = change_points(values, masses)
        if size % 2:
            mirrored = [mc.chern(size, -m) for m in masses]
            assert values == [-v for v in mirrored]
            expected, pairs = [-2.0, -(1 - c), 2 * c], ((0, -1), (-1, 1), (1, 0))
        else:
            expected, pairs = [-2 * c, 0.0, 2 * c], ((0, -1), (-1, 1), (1, 0))
        assert len(changes) == 3, (size, changes)
        for (low, high, before, after), point, pair in zip(changes, expected, pairs):
            assert low < point < high and (before, after) == pair, (size, low, high, before, after)
        wrong = [values[j] != mc.true_chern(m) for j, m in enumerate(masses)]
        if size % 2:
            assert all(wrong[j] == (-(1 - c) < m < 0 or 2 * c < m < 2) for j, m in enumerate(masses))
        else:
            assert all(wrong[j] == (2 * c < abs(m) < 2) for j, m in enumerate(masses))
        print("   L = %d: changes next to %.4f, %.4f, %.4f; C_L != C for %s" % (size, expected[0], expected[1], expected[2], mc.intervals(masses, wrong)))
    values = [shifted_chern(6, m, (0.3, 0.2)) for m in masses]
    changes = change_points(values, masses)
    print("   L = 6, shift (0.3, 0.2) (not predicted): changes at %s; C_L != C for %s"
          % (", ".join("%.2f (%+d, %+d)" % (c[0], c[2], c[3]) for c in changes),
             mc.intervals(masses, [v != mc.true_chern(m) for v, m in zip(values, masses)])))
    coarse = [-3 + 0.0237 + 0.05 * j for j in range(120)]
    extra = 0
    for size, shift in ((5, half), (6, half), (6, (0.3, 0.2))):
        for m in coarse:
            holds = shifted_condition(size, m, shift)
            right = shifted_chern(size, m, shift) == mc.true_chern(m)
            assert right or not holds, (size, shift, m)
            extra += (not holds) and right
    print("   the hemisphere condition on the meshes (5, half), (6, half), (6, (0.3, 0.2)), 120 values of m: where it holds C_L = C;")
    print("   it fails with C_L = C in %d of the 360 cases" % extra)

    # 5. FHS1, Eq. (16), for real frames
    print("5. FHS1 (16) for real frames, L = 6: the link is det(w)")
    for name, model, r, cycles in (("Eq. (27), m = 1", bd.model27(1.0), 2, [1, 1]), ("Eq. (31), (0.5, 0.5)", bd.model31(0.5, 0.5), 2, [-1, -1]),
                                   ("Eq. (31), (0.5, 1.5)", bd.model31(0.5, 1.5), 2, [-1, 1])):
        links = bd.band_links(model, r, (6, 6))[0]
        det = {key: w[0][0] * w[1][1] - w[0][1] * w[1][0] for key, w in links.items()}
        assert all(abs(abs(v) - 1) < 1e-9 for v in det.values())
        sign = {key: 1 if v > 0 else -1 for key, v in det.items()}
        loops = [sign[(x, 1)] * sign[(((x[0] + 1) % 6, x[1]), 2)] * sign[((x[0], (x[1] + 1) % 6), 1)] * sign[(x, 2)]
                 for x in itertools.product(range(6), repeat=2)]
        lines = [math.prod(sign[((step, 0), 1)] for step in range(6)), math.prod(sign[((0, step), 2)] for step in range(6))]
        out = bd.numbers((6, 6), links)
        print("   %-22s all loops +1: %s; the lines along the two cycles %s; nu = %d" % (name, all(v == 1 for v in loops), lines, out[0]))
        assert all(v == 1 for v in loops) and lines == cycles and lines == [(-1) ** t[0] for t in out[1]]

    # 6. the numbers of the tests
    print("6. the tests:")
    table = {}
    for size in (5, 6):
        row = []
        for m in (-1.94, -1.5, 0.1, 1.0):
            n, a, f, curl, total = two_band(size, m)
            overlap = min(abs(sum(x.conjugate() * y for x, y in zip(mc.state(n[p]), mc.state(n[q]))))
                          for p in n for q in (((p[0] + 1) % size, p[1]), (p[0], (p[1] + 1) % size)))
            assert max(abs(v) for v in f.values()) < 0.93 * PI and overlap > 0.1
            row.append(total)
        table[size] = row
    print("   C_L of the two-band model for m = -1.94, -1.5, 0.1, 1: L = 5: %s, L = 6: %s (C = [-1, -1, 1, 1])" % (table[5], table[6]))
    assert table == {5: [0, -1, -1, 1], 6: [-1, -1, 1, 1]}
    first = hofstadter_chern(3, 0.0)
    print("   the Hamiltonian of FHS: 3 x 9 mesh, t' = 0: %+d; 15 x 45 mesh: %+d at 0.267, %+d at 0.268" % (first[0], below[0], above[0]))
    assert first[0] == -2
    shifted = lambda m, size: (lambda k: bd.model27(m)([k[0] + PI / size, k[1] + PI / size]))
    rows = {}
    for size, values in ((6, (1.77, 1.17, -1.69, -1.76)), (5, (1.67, 1.26, -1.95))):
        row = []
        for m in values:
            links, gap, fixing, overlap = bd.band_links(shifted(m, size), 2, (size, size))
            out = bd.numbers((size, size), links)
            margin = min(out[2], out[3], fixing, overlap)
            row.append((out[0], margin))
            assert out[0] == shifted_chern(size, m, half) % 2 and margin > 0.02
        rows[size] = row
        print("   model (27) on the mesh L = %d shifted by (1/2, 1/2), m = %s: nu = %s (smallest margin %.3f)"
              % (size, list(values), [t[0] for t in row], min(t[1] for t in row)))
    assert [t[0] for t in rows[6]] == [0, 1, 1, 0] and [t[0] for t in rows[5]] == [0, 1, 1]
    links, gap, fixing, overlap = bd.band_links(bd.model27(-2.0), 2, (5, 5))
    out = bd.numbers((5, 5), links)
    print("   model (27), L = 5, m = -2 (the gap closes at (pi, pi), not on the mesh): nu = %d, largest Theta / pi = %.6f (margin %.3f)"
          % (out[0], out[4], min(out[2], out[3], fixing, overlap)))
    assert out[0] == 0 and bd.band_links(bd.model27(-2.0), 2, (6, 6))[0] is None
    assert round(1000 * out[4]) == 496 and abs(1000 * out[4] - 496) < 0.45 and min(out[2], out[3], fixing, overlap) > 0.02
    # the gauge of the test in Tests/Villain.wlt: the projector on the fixed vector (1, 0.4 + 0.3 i)
    fixed, smallest = (1.0, 0.4 + 0.3j), 1.0
    for size in (5, 6):
        for m in (-1.94, -1.5, 0.1, 1.0):
            for x in itertools.product(range(size), repeat=2):
                n = mc.direction(m, 1, (2 * PI * x[0] / size, 2 * PI * x[1] / size))
                v = ((1 + n[2]) / 2 * fixed[0] + complex(n[0], -n[1]) / 2 * fixed[1],
                     complex(n[0], n[1]) / 2 * fixed[0] + (1 - n[2]) / 2 * fixed[1])
                smallest = min(smallest, math.sqrt((abs(v[0]) ** 2 + abs(v[1]) ** 2) / (abs(fixed[0]) ** 2 + abs(fixed[1]) ** 2)))
    print("   the projection of (1, 0.4 + 0.3 i) on the lower band on these meshes: at least %.3f of its length" % smallest)
    assert smallest > 0.03

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
