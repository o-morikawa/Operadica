#!/usr/bin/env python3
"""Operadica reference: when the mesh of a band model is fine enough.

Shiozaki and Chen (arXiv:2412.18796, Sec. III) compute nu of band models on a mesh of the
Brillouin zone and do not say how fine the mesh has to be.  band_reference.py found other
values on the 3 x 3 mesh for the model of Eq. (27).  Here the reason is worked out for the
models of Eqs. (27) and (29)-(31).

On the eigenspaces of 1.sy the model of Eq. (27) is the two-band model d.sigma with
d = (sin kx, +-sin ky, m - cos kx - cos ky).  The state of its lower band is the spin-1/2
state in the direction n = -d / |d|, a point of the Bloch sphere, and C is the Chern number
of the lower band (the degree of n).  C_L is the number from U(1) links on the L x L mesh:
the sum over the plaquettes of the phase F in (-pi, pi] of the loop of four links, over 2 pi.

Predictions, written before the computation:

1. With the corners 1 = k, 2 = k + x, 3 = k + x + y, 4 = k + y of a plaquette and A(p, q, r)
   the signed solid angle of the geodesic triangle, in (-2 pi, 2 pi): the phase of the loop
   is Q = (A(n1, n2, n3) + A(n1, n3, n4)) / 2 mod 2 pi, and the same with the other diagonal
   (geodesic_reference.py: the links are parallel transports along arcs of great circles).
   The sum of Q / 2 pi is an integer D, the degree of the map made of geodesic triangles, and
   C_L = D - (the sum of the integers N = (Q - F) / 2 pi of the plaquettes).
2. So C_L can change only where (a) the gap closes at a point of the mesh, (b) two
   neighboring n are opposite (no link), or (c) the loop of a plaquette is -1.  For the model
   above, with c = cos(pi / L):
   L odd: C_L changes at m = -2 c (c: the plaquette around (pi, pi), whose four n are then on
   the equator), at m = 1 - c (b: the two links through (pi, 0) and (0, pi)) and at m = 2
   (a: the point k = 0), and nowhere else.  With the first sign of sin ky, C_L = 0, -1, +1, 0
   on the four intervals.  So C_L differs from C exactly for -2 < m < -2 c (0 in place of -1;
   nu is wrong) and for 0 < m < 1 - c (-1 in place of +1; nu is right).
   L even, L >= 4: the mesh contains the four points where the gap can close, and C_L = C
   for every m with a gap.
3. A sufficient condition: if for every plaquette the image n(plaquette) of the whole
   plaquette lies in an open hemisphere, then C_L = C.  (In a hemisphere there is a gauge;
   the loop of the links is then the integral of the connection along the geodesic polygon
   with no multiple of 2 pi left over, and the differences between the edges and the arcs
   cancel between neighboring plaquettes.)  Not predicted: how often the condition fails
   when C_L = C.
4. The model of Eq. (27) itself (real frames, O(2) links, the cochain z): nu on the mesh is
   C_L mod 2.  This explains the 3 x 3 mesh of band_reference.py: other values for
   -2 < m < -1, a plaquette with Theta = pi at m = -1, no links at m = 0.5.
5. Eqs. (29)-(31), H = sin k sx + (m - cos k) sz in one direction: for L odd the sum of s
   along the cycle is 1 exactly for -c < m < 1 (true: |m| < 1); the two neighbors of k = pi
   have opposite d at m = -c.  For L even, L >= 4, it is 1 exactly for |m| < 1.
6. The numbers of the tests in Tests/NonAbelian.wlt.

The numbers are floating point; what is compared are integers.  Only the standard library is
used.
"""

import itertools
import math

import band_reference as bd

PI = math.pi


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def signed_area(p, q, r):
    """the signed solid angle of the geodesic triangle, in (-2 pi, 2 pi)"""
    return 2 * math.atan2(dot(p, cross(q, r)), 1 + dot(p, q) + dot(q, r) + dot(r, p))


def direction(m, sign, k):
    """n = -d / |d|; None where d = 0"""
    d = (math.sin(k[0]), sign * math.sin(k[1]), m - math.cos(k[0]) - math.cos(k[1]))
    e = math.sqrt(dot(d, d))
    return None if e < 1e-12 else tuple(-t / e for t in d)


def state(n):
    """the spin-1/2 state in the direction n: the projector (1 + n.sigma) / 2 on (1, 0) or (0, 1)"""
    first = ((1 + n[2]) / 2, complex(n[0], n[1]) / 2)
    second = (complex(n[0], -n[1]) / 2, (1 - n[2]) / 2)
    best = max((first, second), key=lambda u: abs(u[0]) ** 2 + abs(u[1]) ** 2)
    norm = math.sqrt(abs(best[0]) ** 2 + abs(best[1]) ** 2)
    return (best[0] / norm, best[1] / norm)


def corners(x, size):
    a, b = x
    return (x, ((a + 1) % size, b), ((a + 1) % size, (b + 1) % size), (a, (b + 1) % size))


def lattice(size, m, sign=1):
    """the directions n, the phases F of the plaquettes and C_L; or a string saying what is missing"""
    points = list(itertools.product(range(size), repeat=2))
    n = {x: direction(m, sign, (2 * PI * x[0] / size, 2 * PI * x[1] / size)) for x in points}
    if any(v is None for v in n.values()):
        return "no frame"
    psi = {x: state(n[x]) for x in points}

    def link(x, y):
        o = psi[x][0].conjugate() * psi[y][0] + psi[x][1].conjugate() * psi[y][1]
        return None if abs(o) < 1e-10 else o / abs(o)

    phases = {}
    for x in points:
        p = corners(x, size)
        loop = 1.0
        for a, b in ((p[0], p[1]), (p[1], p[2]), (p[2], p[3]), (p[3], p[0])):
            u = link(a, b)
            if u is None:
                return "no links"
            loop *= u
        phases[x] = math.atan2(loop.imag, loop.real)
    total = sum(phases.values()) / (2 * PI)
    assert abs(total - round(total)) < 1e-9
    return n, phases, round(total)


def chern(size, m, sign=1):
    out = lattice(size, m, sign)
    return out if isinstance(out, str) else out[2]


def true_chern(m, sign=1):
    if 0 < m < 2:
        return sign
    if -2 < m < 0:
        return -sign
    assert abs(m) > 2
    return 0


def in_hemisphere(vectors):
    """whether an open hemisphere contains all the vectors (perceptron; False if not found in 300 steps)"""
    c = [sum(v[i] for v in vectors) for i in range(3)]
    if dot(c, c) < 1e-12:
        c = list(vectors[0])
    for _ in range(300):
        worst = min(vectors, key=lambda v: dot(c, v))
        if dot(c, worst) > 1e-9 * math.sqrt(dot(c, c)):
            return True
        c = [a + b for a, b in zip(c, worst)]
    return False


def hemisphere_condition(size, m, sign=1, fine=8):
    """whether n of every plaquette, sampled at (fine + 1)^2 points, lies in an open hemisphere"""
    steps = size * fine
    grid = {}
    for a in range(steps):
        for b in range(steps):
            grid[(a, b)] = direction(m, sign, (2 * PI * a / steps, 2 * PI * b / steps))
            if grid[(a, b)] is None:
                return False
    for x in itertools.product(range(size), repeat=2):
        vectors = [grid[((x[0] * fine + a) % steps, (x[1] * fine + b) % steps)]
                   for a in range(fine + 1) for b in range(fine + 1)]
        if not in_hemisphere(vectors):
            return False
    return True


def intervals(values, flags):
    """the runs of True as a string of intervals of the values"""
    runs, start = [], None
    for v, f in zip(values, flags):
        if f and start is None:
            start = v
        if not f and start is not None:
            runs.append((start, last))
            start = None
        last = v
    if start is not None:
        runs.append((start, last))
    return ", ".join("%.2f..%.2f" % r for r in runs) if runs else "none"


def bisect(size, low, high, sign=1):
    """the m between low and high where C_L changes, for a change of C_L between the two ends"""
    start = chern(size, low, sign)
    assert chern(size, high, sign) != start
    for _ in range(50):
        mid = (low + high) / 2
        if chern(size, mid, sign) == start:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def real_nu(size, m):
    """nu and the largest Theta / pi of the model of Eq. (27) on the mesh, through O(2) links; None if no links"""
    links, gap, fixing, overlap = bd.band_links(bd.model27(m), 2, (size, size))
    if links is None:
        return None
    out = bd.numbers((size, size), links)
    if out is None:
        return None
    assert out[1] == [[0], [0]]
    return out[0], out[4], min(out[2], out[3], fixing, overlap)


def cycle_sum(size, m):
    """the sum of s along the cycle for H = sin k sx + (m - cos k) sz on the mesh of one direction; None if no links"""
    links, gap, fixing, overlap = bd.band_links(bd.model29(m, 0), 1, (size,))
    if links is None:
        return None
    return sum(1 for w in links.values() if w[0][0] < 0) % 2


def cycle_sum_square(size, m):
    """the same on the L x L mesh, as in the test: the links in the kx direction with ky = 0, and the smallest margin"""
    links, gap, fixing, overlap = bd.band_links(bd.model29(m, 0), 1, (size, size))
    return sum(1 for (x, mu), w in links.items() if mu == 1 and x[1] == 0 and w[0][0] < 0) % 2, min(fixing, overlap)


def main():
    # 1. the phase of a plaquette and the solid angle
    worst, cases, with_n, degrees = 0.0, 0, 0, set()
    for size in (3, 4, 5, 6, 9):
        for m in (-2.6, -1.83, -1.4, -0.71, -0.2, 0.13, 0.58, 1.31, 1.77, 2.4):
            out = lattice(size, m)
            assert not isinstance(out, str)
            n, phases, c_lattice = out
            totals = [0.0, 0.0]
            shift = 0
            for x, f in phases.items():
                p = [n[y] for y in corners(x, size)]
                if min(1 + dot(p[0], p[2]), 1 + dot(p[1], p[3])) < 1e-6:
                    totals = None
                    break
                first = (signed_area(p[0], p[1], p[2]) + signed_area(p[0], p[2], p[3])) / 2
                second = (signed_area(p[0], p[1], p[3]) + signed_area(p[1], p[2], p[3])) / 2
                worst = max(worst, abs(bd.principal(first - f)), abs(bd.principal(second - f)))
                totals[0] += first
                totals[1] += second
                number = round((first - f) / (2 * PI))
                assert abs(first - f - 2 * PI * number) < 1e-9 and abs(number) <= 1
                shift += number
                with_n += number != 0
            if totals is None:
                continue
            cases += 1
            degree = [t / (2 * PI) for t in totals]
            assert all(abs(t - round(t)) < 1e-9 for t in degree)
            assert c_lattice == round(degree[0]) - shift
            degrees.add((size, m, round(degree[0]), round(degree[1]), c_lattice, true_chern(m)))
    print("1. the phase of a plaquette is half the solid angle of the two geodesic triangles, mod 2 pi: %d meshes," % cases)
    print("   largest difference %.1e (both diagonals); %d plaquettes with N != 0" % (worst, with_n))
    other = sorted(t for t in degrees if len({t[2], t[3], t[4]}) > 1)
    print("   meshes where the degrees D of the two diagonals and C_L are not all the same (L, m, D, D', C_L, C): %s" % other)
    assert worst < 1e-9 and cases >= 45

    # 2. where C_L changes
    print("2. C_L of d = (sin kx, sin ky, m - cos kx - cos ky) for m = -2.9963, -2.9863, ..., 2.9937:")
    masses = [-3 + 0.0037 + 0.01 * j for j in range(600)]
    wrong_ranges = {}
    for size in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12):
        values = [chern(size, m) for m in masses]
        assert all(isinstance(v, int) for v in values)
        changes = [(masses[j], masses[j + 1], values[j], values[j + 1]) for j in range(599) if values[j] != values[j + 1]]
        c = math.cos(PI / size)
        expected = [-2 * c, 1 - c, 2.0] if size % 2 else [-2.0, 0.0, 2.0]
        assert len(changes) == 3, (size, changes)
        for (low, high, before, after), point, pair in zip(changes, expected, ((0, -1), (-1, 1), (1, 0))):
            assert low < point < high and (before, after) == pair, (size, low, high, before, after)
        wrong = [values[j] != true_chern(m) for j, m in enumerate(masses)]
        wrong_ranges[size] = wrong
        for j, m in enumerate(masses):
            if size % 2:
                assert wrong[j] == (-2 < m < -2 * c or 0 < m < 1 - c)
            else:
                assert not wrong[j]
        if size % 2:
            found = [bisect(size, low, high) for low, high, before, after in changes]
            assert all(abs(a - b) < 1e-9 for a, b in zip(found, expected))
            print("   L = %2d: changes at %.6f, %.6f, %.6f = -2 c, 1 - c, 2 (to 1e-9); C_L != C for %d of the 600 m: %s"
                  % (size, found[0], found[1], found[2], sum(wrong), intervals(masses, wrong)))
        else:
            print("   L = %2d: changes between the m next to -2, 0, 2 only; C_L = C for all 600 m" % size)
    # at the three values themselves, L = 5
    c = math.cos(PI / 5)
    n, phases, total = lattice(5, -2 * c - 1e-13)
    print("   L = 5 at m = -2 c: the four n of the plaquette around (pi, pi) have n_z = %.1e, and its phase is %.6f pi;"
          % (max(abs(n[y][2]) for y in corners((2, 2), 5)), abs(phases[(2, 2)]) / PI))
    print("      at m = 1 - c: %s; at m = 2: %s" % (lattice(5, 1 - c), lattice(5, 2.0)))
    assert max(abs(n[y][2]) for y in corners((2, 2), 5)) < 1e-9 and abs(abs(phases[(2, 2)]) - PI) < 1e-6
    assert lattice(5, 1 - c) == "no links" and lattice(5, 2.0) == "no frame"
    # the other sign of sin ky
    for size in (3, 4, 5, 6):
        for m in masses[::7]:
            assert chern(size, m, -1) == -chern(size, m, 1)
    print("   the other sign of sin ky: C_L changes its sign (L = 3, 4, 5, 6)")

    # 3. the hemisphere condition
    print("3. the condition 'n of every plaquette lies in an open hemisphere' (sampled at 9 x 9 points of a plaquette),")
    print("   for m = -2.9763, -2.9263, ..., 2.9737 (L: m where it fails; m where C_L != C; m where it fails and C_L = C):")
    coarse = [-3 + 0.0237 + 0.05 * j for j in range(120)]
    for size in (3, 4, 5, 6, 7, 8):
        holds = [hemisphere_condition(size, m) for m in coarse]
        wrong = [chern(size, m) != true_chern(m) for m in coarse]
        for h, w, m in zip(holds, wrong, coarse):
            assert not (h and w), (size, m)
        extra = [(not h) and (not w) for h, w in zip(holds, wrong)]
        print("   L = %d: %s; %s; %s" % (size, intervals(coarse, [not h for h in holds]), intervals(coarse, wrong),
                                        intervals(coarse, extra)))

    # 4. the model of Eq. (27) itself
    print("4. the model (27) with O(2) links: nu = C_L mod 2 (L: number of m compared; m with nu != C mod 2)")
    for size in (3, 4, 5, 6, 7, 8):
        compared, differ = 0, []
        for m in [-2.6, -2.2, -1.95, -1.85, -1.7, -1.55, -1.3, -1.1, -0.8, -0.4, -0.15, 0.05, 0.15, 0.3, 0.7, 1.2, 1.6, 1.9, 2.3]:
            out = real_nu(size, m)
            c_lattice = chern(size, m)
            assert out is not None and isinstance(c_lattice, int)
            assert out[0] == c_lattice % 2, (size, m)
            compared += 1
            if out[0] != true_chern(m) % 2:
                differ.append(m)
        cosine = math.cos(PI / size)
        assert differ == ([m for m in [-1.95, -1.85, -1.7, -1.55, -1.3, -1.1] if m < -2 * cosine] if size % 2 else [])
        print("   L = %d: %d; %s" % (size, compared, differ))
    out = real_nu(3, -1.0)
    print("   L = 3 of band_reference.py: m = -1 is -2 c (largest Theta / pi = %.6f), m = 0.5 is 1 - c (%s),"
          % (out[1], "no links" if real_nu(3, 0.5) is None else "links"))
    print("      and m = -1.9, -1.5 are between -2 and -2 c")
    assert out[1] > 1 - 1e-6 and real_nu(3, 0.5) is None

    # 5. Eqs. (29)-(31)
    print("5. H = sin k sx + (m - cos k) sz on the mesh of one direction: the sum of s along the cycle is 1 for")
    fine = [-1.5 + 0.0037 + 0.01 * j for j in range(300)]
    for size in (3, 4, 5, 6, 7, 8):
        sums = [cycle_sum(size, m) for m in fine]
        assert all(v is not None for v in sums)
        c = math.cos(PI / size)
        lower = -c if size % 2 else -1.0
        for m, v in zip(fine, sums):
            assert v == (1 if lower < m < 1 else 0), (size, m)
        print("   L = %d: %s (predicted %.4f < m < 1)" % (size, intervals(fine, [v == 1 for v in sums]), lower))
    assert cycle_sum(5, -math.cos(PI / 5)) is None
    print("   L = 5 at m = -c: no links")
    for size, mx, my in ((5, -0.9, 0.3), (5, -0.7, 0.3), (6, -0.9, 0.3)):
        links = bd.band_links(bd.model31(mx, my), 2, (size, size))[0]
        out = bd.numbers((size, size), links)
        expected = 1 if (-math.cos(PI / size) if size % 2 else -1.0) < mx < 1 else 0
        print("   Eq. (31), L = %d, (mx, my) = (%.1f, %.1f): nu = %d, sums of s %s (true nu = 1)" % (size, mx, my, out[0], out[1]))
        assert out[0] == expected and out[1] == [[expected], [1]]

    # 6. the numbers of the tests
    print("6. the tests (model (27), the trial vectors of BandLinks): nu on the meshes L = 5, 6, 7 (smallest margin);")
    print("   -2 cos(pi / 5) = %.4f, -2 cos(pi / 7) = %.4f" % (-2 * math.cos(PI / 5), -2 * math.cos(PI / 7)))
    table = {}
    for m in (-1.94, -1.66, -1.58, 1.9):
        out = [real_nu(size, m) for size in (5, 6, 7)]
        table[m] = [t[0] for t in out]
        print("   m = %5.2f: %s (%.3f); C_L = %s, C = %+d"
              % (m, table[m], min(t[2] for t in out), [chern(size, m) for size in (5, 6, 7)], true_chern(m)))
        assert min(t[2] for t in out) > 0.02
        assert table[m] == [chern(size, m) % 2 for size in (5, 6, 7)]
    assert table == {-1.94: [0, 1, 0], -1.66: [0, 1, 1], -1.58: [1, 1, 1], 1.9: [1, 1, 1]}
    c = math.cos(PI / 5)
    assert real_nu(5, 1 - c) is None
    links = bd.band_links(bd.model27(-2 * c), 2, (5, 5))[0]
    central = bd.sw.theta(bd.plaquette_matrix((5, 5), links, (2, 2)))
    others = max(bd.sw.theta(bd.plaquette_matrix((5, 5), links, x)) for x in itertools.product(range(5), repeat=2) if x != (2, 2))
    print("   L = 5, m = 1 - c = %.6f: no links; m = -2 c = %.6f: Theta of the plaquette (2, 2) is pi - %.1e, of the others at most %.3f pi"
          % (1 - c, -2 * c, PI - central, others / PI))
    assert abs(central - PI) < 1e-6 and others < PI / 2
    sums = [cycle_sum_square(size, m) for size, m in ((5, -0.9), (5, -0.7), (6, -0.9))]
    print("   H = sin kx sx + (m - cos kx) sz, (L, m) = (5, -0.9), (5, -0.7), (6, -0.9): sums of s %s (smallest margin %.3f)"
          % ([t[0] for t in sums], min(t[1] for t in sums)))
    assert [t[0] for t in sums] == [0, 1, 1] and min(t[1] for t in sums) > 0.02
    assert [cycle_sum(5, -0.9), cycle_sum(5, -0.7), cycle_sum(6, -0.9)] == [0, 1, 1]

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
