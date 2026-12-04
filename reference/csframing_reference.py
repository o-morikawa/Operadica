#!/usr/bin/env python3
"""Operadica reference: the weights of the displaced copies in the phase of one Wilson loop of
the lattice Chern-Simons-Maxwell theory (Section 7.1 of Xu and Chen, arXiv:2410.11034).

The paper writes the real part of the flux attached to a Wilson loop as a sum of flux tubes
on the dual lattice with weights lambda_a that add up to 1, and the phase of the loop as
-(pi Q^2 / k) times the sum of lambda_a link(tube a, loop) (its Eqs. (7.6), (7.7)); it
describes the weights (their decay and their alternating sign) and does not give them.
Here they are given in closed form in momentum space, and the statement is checked as an
identity on finite lattices.

Notation: m = k / (2 pi beta); G(q) = lam(q) + m^2 (1 + cos(q . sigma)) / 2 with lam(q) the
sum of 2 - 2 cos(q_mu), for the cup product displaced along sigma
(ChernSimonsMaxwellInversePropagator for sigma = (1, 1, 1));
    w(x)  = m^2 (1 / V) sum_q cos(q . x) / G(q),
    wt(u) = (w(u + (1 - sigma) / 2) + w(u + (1 + sigma) / 2)) / 2
(ChernSimonsMaxwellFramingWeights).  L(u) is the linking number of the boundary of the
surface s displaced by u + (1/2, 1/2, 1/2) with the boundary itself: the function linking of
csspin_reference.py for s and for s translated by -u.

1. (identity)  Im log <W(s)> = -(pi / k) sum_u wt(u) L(u) for every surface s, every beta,
   k and sigma, on every periodic lattice; the weights add up to 1.
   Why: the transpose of the matrix K of the cup product along sigma is the one along
   -sigma.  On the plane orthogonal to the gauge direction K + K^T is
   2 sqrt(lam) cos(q . sigma / 2) R with R^2 = 1, so that the part of the inverse of
   M = beta d^T d - i (k / 4 pi) (K + K^T) that is odd in k is i m (K + K^T) / (2 beta lam G).
   The sum over q of J^T K J' / lam is the linking number of the two curves, one of them
   displaced by sigma / 2, and 1 / G is the Fourier transform of w / m^2.
2. (octants)  For a curve whose parts are long compared with the range of the weights, L(u)
   depends only on the octant of u + (1/2, 1/2, 1/2): it is the number n of
   csspin_reference.py for that octant, the same for an octant and the opposite one.  So
   the weight of a pair of octants in "the mean of the numbers n" (statement 3 of
   csspin_reference.py, where it was read from the phases) is the sum of wt over the two
   octants.  Predictions from csquadrant_reference.py at beta / k = 0.1, with
   e = 0.264839: (1 + 3 e) / 4 = 0.44863 for the pair of the cup product and
   (1 - e) / 4 = 0.18379 for each of the three others; the sum over tau gives the flux of
   a static line by quadrants, 0.316209 and 0.183790.  With sigma = (-1, 1, 1) the large
   weight is on that pair.
3. The weight of the two pairs off the diagonal of the (x, y) plane, as a function of
   beta / k, against the phases of the curve with the numbers 0, 0, -1, -1 of
   csspin_reference.py (0.173, 0.255, 0.368, 0.415, 0.414 at 0.03, 0.05, 0.1, 0.16, 0.25,
   on 28^3 with side 8 and height 4): equal for beta / k up to 0.1; for larger beta / k the
   curve is too small.
4. (small mass)  e = (weight of the two pairs of the diagonal) - (weight of the two others)
   behaves like m^2 (log(1 / m) + (5/2) log 2 - 1) / (2 pi) for small m.
   Why: for a function that is even in each coordinate the sum with the signs of the
   quadrants telescopes to its value at the origin, here m^2 times the lattice Green
   function, (log(1 / m) + (5/2) log 2) / (2 pi) for small m; the part of 1 / G that is odd
   in q_x and in q_y gives -m^2 / (2 pi) in the leading order.  Written before the check; the
   leading order is a sketch, not a proof.
5. The numbers of the tests in Tests/Villain.wlt.

Run:  python3 reference/csframing_reference.py      (about 5 seconds)
Only the standard library is used.
"""

import cmath
import itertools
import math

import cscup_reference as cc
import csspin_reference as sp
from cswilson_reference import currents

SIGMAS = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]


def inverse_propagator(q, m2, sigma):
    return sum(2 - 2 * math.cos(x) for x in q) + m2 * (1 + math.cos(sum(a * b for a, b in zip(q, sigma)))) / 2


def momenta(dims):
    return [tuple(2 * math.pi * j / n for j, n in zip(js, dims)) for js in itertools.product(*[range(n) for n in dims])]


def green(beta, level, sigma, dims):
    """w(x) = m^2 (1 / V) sum_q cos(q . x) / G(q), for all x (small lattices only)"""
    m2 = (level / (2 * math.pi * beta)) ** 2
    qs = [(q, 1 / inverse_propagator(q, m2, sigma)) for q in momenta(dims)]
    volume = len(qs)
    return {x: m2 * sum(g * math.cos(sum(a * b for a, b in zip(q, x))) for q, g in qs) / volume
            for x in itertools.product(*[range(n) for n in dims])}


def weights(beta, level, sigma, dims):
    """wt(u), the weight of the copy displaced by u + (1/2, 1/2, 1/2)"""
    w = green(beta, level, sigma, dims)
    low = tuple((1 - s) // 2 for s in sigma)
    high = tuple((1 + s) // 2 for s in sigma)
    shift = lambda u, v: tuple((a + b) % n for a, b, n in zip(u, v, dims))
    return {u: (w[shift(u, low)] + w[shift(u, high)]) / 2 for u in w}


def translate(surface, u, dims):
    """the surface translated by -u"""
    return {(tuple((a - b) % n for a, b, n in zip(x, u, dims)), plane): v for (x, plane), v in surface.items()}


def check_identity(dims, beta, level, sigma, surface):
    phase = cc.log_wilson(beta, level, currents(dims, surface), sigma).imag
    wt = weights(beta, level, sigma, dims)
    numbers = {u: sp.linking(dims, surface, translate(surface, u, dims), (1, 1, 1)) for u in wt}
    predicted = -(math.pi / level) * sum(wt[u] * numbers[u] for u in wt)
    return phase, predicted, numbers, sum(wt.values())


# -- sums over octants on larger lattices: only the momenta with every component 0 or odd contribute

def half_sums(n):
    """for q = 2 pi j / n: the sum of exp(i q u) over u = 0 .. n/2 - 1 and over u = n/2 .. n - 1"""
    out = []
    for j in range(n):
        if j == 0:
            out.append((n / 2, n / 2))
        elif j % 2 == 0:
            out.append((0.0, 0.0))
        else:
            v = 2 / (1 - cmath.exp(2j * math.pi * j / n))
            out.append((v, -v))
    return out


def octant_weights(beta, level, sigma, dims):
    """the sum of wt(u) over the octant of u + 1/2, for the eight octants (dims even)"""
    assert all(n % 2 == 0 for n in dims)
    m2 = (level / (2 * math.pi * beta)) ** 2
    halves = [half_sums(n) for n in dims]
    low = tuple((1 - s) // 2 for s in sigma)
    high = tuple((1 + s) // 2 for s in sigma)
    used = [[j for j in range(n) if j == 0 or j % 2 == 1] for n in dims]
    total = {oct: 0j for oct in itertools.product((1, -1), repeat=3)}
    for js in itertools.product(*used):
        q = tuple(2 * math.pi * j / n for j, n in zip(js, dims))
        factor = (m2 / inverse_propagator(q, m2, sigma)) * (
            cmath.exp(1j * sum(a * b for a, b in zip(q, low))) + cmath.exp(1j * sum(a * b for a, b in zip(q, high)))) / 2
        parts = [halves[i][js[i]] for i in range(3)]
        for oct in total:
            term = factor
            for i in range(3):
                term *= parts[i][0] if oct[i] > 0 else parts[i][1]
            total[oct] += term
    volume = dims[0] * dims[1] * dims[2]
    assert all(abs(v.imag) < 1e-9 * volume for v in total.values())
    return {oct: v.real / volume for oct, v in total.items()}


def pair(octs, sigma):
    return octs[sigma] + octs[tuple(-s for s in sigma)]


def quadrant_difference(ratio, size):
    """e for a static line: two dimensions (q_tau = 0), sigma = (1, 1, 1)"""
    m2 = (1 / (2 * math.pi * ratio)) ** 2
    total = 0j
    for j1 in range(1, size, 2):
        q1 = 2 * math.pi * j1 / size
        s1 = 4 / (1 - cmath.exp(1j * q1))
        for j2 in range(1, size, 2):
            q2 = 2 * math.pi * j2 / size
            g = 4 - 2 * math.cos(q1) - 2 * math.cos(q2) + m2 * (1 + math.cos(q1 + q2)) / 2
            total += (m2 / g) * (1 + cmath.exp(1j * (q1 + q2))) / 2 * s1 * 4 / (1 - cmath.exp(1j * q2))
    return total.real / size ** 2


TWIST = {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (2, 3)): 1, ((1, 0, 1), (1, 2)): -1, ((1, 1, 1), (1, 3)): 1}
STAIR = {((0, 0, 0), (1, 2)): 1, ((0, 1, 0), (1, 3)): 1, ((0, 1, 1), (1, 2)): 1, ((0, 2, 1), (1, 3)): -1}
FLAT = {((i, j, 0), (1, 2)): 1 for i in range(2) for j in range(2)}


def main():
    level = 2

    # 1. the identity
    print("1. Im log <W> and -(pi / k) sum_u wt(u) L(u):")
    cases = [("twist", (4, 4, 6), 0.2, 2, (1, 1, 1), TWIST), ("twist", (4, 4, 6), 0.2, 2, (-1, 1, 1), TWIST),
             ("stair", (4, 5, 4), 0.37, 3, (1, 1, 1), STAIR), ("stair", (4, 5, 4), 0.05, 1, (1, -1, -1), STAIR),
             ("flat", (4, 4, 4), 0.2, 2, (1, 1, 1), FLAT)]
    saved = {}
    for name, dims, beta, lev, sigma, surface in cases:
        phase, predicted, numbers, total = check_identity(dims, beta, lev, sigma, surface)
        values = sorted(set(numbers.values()))
        print("   %-5s %s beta %.2f k %d sigma %s: %+.12f %+.12f (difference %.1e); sum of the weights - 1 = %.1e; L(u): %s, %d not zero"
              % (name, dims, beta, lev, sigma, phase, predicted, phase - predicted, total - 1, values,
                 sum(1 for v in numbers.values() if v != 0)))
        assert abs(phase - predicted) < 1e-12 and abs(total - 1) < 1e-12
        saved[(name, sigma)] = (phase, values, sum(1 for v in numbers.values() if v != 0))
    assert saved[("flat", (1, 1, 1))][1] == [0]

    # 2. octants
    dims = (24, 24, 24)
    octs = octant_weights(0.1 * level, level, (1, 1, 1), dims)
    e = 0.264839
    print("2. 24^3, beta / k = 0.1: the pairs of octants %s" % ", ".join("%s %.6f" % (s, pair(octs, s)) for s in SIGMAS))
    print("   predicted (1 + 3 e) / 4 = %.6f and (1 - e) / 4 = %.6f; octants (+,+,+) %.6f and (-,-,-) %.6f; sum %.12f"
          % ((1 + 3 * e) / 4, (1 - e) / 4, octs[(1, 1, 1)], octs[(-1, -1, -1)], sum(octs.values())))
    assert abs(pair(octs, (1, 1, 1)) - (1 + 3 * e) / 4) < 2e-6
    assert all(abs(pair(octs, s) - (1 - e) / 4) < 2e-6 for s in SIGMAS[1:])
    assert abs(octs[(1, 1, 1)] - octs[(-1, -1, -1)]) < 1e-12 and abs(sum(octs.values()) - 1) < 1e-12
    plus, cross = octs[(1, 1, 1)] + octs[(1, 1, -1)], octs[(1, -1, 1)] + octs[(1, -1, -1)]
    print("   summed over tau: quadrants %.6f and %.6f (the flux of a static line: 0.316209 and 0.183790)" % (plus, cross))
    assert abs(plus - 0.316209) < 3e-6 and abs(cross - 0.183790) < 3e-6
    other = octant_weights(0.1 * level, level, (-1, 1, 1), dims)
    print("   sigma = (-1, 1, 1): %s" % ", ".join("%s %.6f" % (s, pair(other, s)) for s in SIGMAS))
    assert abs(pair(other, (-1, 1, 1)) - pair(octs, (1, 1, 1))) < 1e-12

    # 3. against the curve of csspin_reference.py
    curve = {0.03: 0.173, 0.05: 0.255, 0.1: 0.368, 0.16: 0.415, 0.25: 0.414}
    print("3. the two pairs off the diagonal of the (x, y) plane, and the phase k / pi of the curve (28^3, side 8, height 4):")
    for ratio in (0.03, 0.05, 0.1, 0.16, 0.25, 0.5, 1.0):
        size = 40 if ratio < 0.2 else (64 if ratio < 0.4 else 96)
        o = octant_weights(ratio * level, level, (1, 1, 1), (size, size, size))
        off = pair(o, (1, -1, 1)) + pair(o, (-1, 1, 1))
        print("   beta / k = %.2f (%d^3): %.5f (pair of the cup product %.5f)%s"
              % (ratio, size, off, pair(o, (1, 1, 1)), "   curve %.3f" % curve[ratio] if ratio in curve else ""))
        if ratio <= 0.1:
            assert abs(off - curve[ratio]) < 6e-4
    cube = (28, 28, 28)
    whole = sp.curl(cube, 11, 8, 4, 8)
    phase = cc.log_wilson(0.1 * level, level, currents(cube, whole)).imag * level / math.pi
    o = octant_weights(0.1 * level, level, (1, 1, 1), cube)
    off = pair(o, (1, -1, 1)) + pair(o, (-1, 1, 1))
    print("   beta / k = 0.1 on 28^3: the curve %.6f, the weights %.6f (difference %.1e)" % (phase, off, phase - off))
    assert abs(phase - off) < 1e-3

    # 4. small mass
    constant = 2.5 * math.log(2) - 1
    print("4. e and m^2 (log(1 / m) + (5/2) log 2 - 1) / (2 pi), with (5/2) log 2 - 1 = %.6f:" % constant)
    previous = None
    for ratio, size in ((1.0, 512), (2.0, 1024), (4.0, 2048)):
        m = 1 / (2 * math.pi * ratio)
        e_small = quadrant_difference(ratio, size)
        found = 2 * math.pi * e_small / m ** 2 - math.log(1 / m)
        print("   beta / k = %.0f (m = %.4f, %d^2): e = %.8f, 2 pi e / m^2 - log(1 / m) = %.5f (difference %.5f)"
              % (ratio, m, size, e_small, found, found - constant))
        assert 0 < found - constant < (previous if previous is not None else 0.03)
        previous = found - constant
    assert previous < 3e-3
    print("   beta / k = 0.1 (64^2): e = %.6f (csquadrant_reference.py: 0.264839)" % quadrant_difference(0.1, 64))
    assert abs(quadrant_difference(0.1, 64) - 0.264839) < 2e-6

    # 5. the numbers of the tests
    print("5. Villain-chern-simons-maxwell-framing-identity (4 x 4 x 6, beta = 0.2, k = 2):")
    for sigma in ((1, 1, 1), (-1, 1, 1)):
        phase, values, count = saved[("twist", sigma)]
        print("   sigma %s: phase %.15g; L(u) takes the values %s, %d of 96 are not zero" % (sigma, phase, values, count))
    print("   Villain-chern-simons-maxwell-framing-weights (24^3, beta = 0.2, k = 2):")
    print("   pair (1, 1, 1) %.15g, pair (1, 1, -1) %.15g," % (pair(octs, (1, 1, 1)), pair(octs, (1, 1, -1))))
    print("   quadrant ++ %.15g (flux by 6 x 6 plaquettes 0.316208865563353: difference %.1e),"
          % (plus, plus - 0.316208865563353))
    print("   two pairs off the diagonal - 0.5781141475488848 * 2 / pi = %.1e"
          % (pair(octs, (1, -1, 1)) + pair(octs, (-1, 1, 1)) - 0.5781141475488848 * 2 / math.pi))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
