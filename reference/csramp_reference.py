#!/usr/bin/env python3
"""Operadica reference: a slow change of the cup product (continuation of cslayer_reference.py,
cstwist_reference.py and csflow_reference.py; Section 7.2 of Xu and Chen, arXiv:2410.11034).

InterpolatedCup[chi, eps, mu] of Operadica`Lattice` satisfies the Leibniz rule for every
0-cochain chi, not only for chi = 0 or 1.  Here chi depends on tau only and rises linearly
from 0 to 1 over T layers of cubes; T = 1 is the single layer of cslayer_reference.py.

  rule F : InterpolatedCup[chi, (1, 1, 1), 1].  The action is that of DisplacedCup[(1, 1, 1)]
           plus -(i k / 4 pi) sum of chi H(dA, dA) (Lattice-cup-homotopy-field-strength).
  rule F': F plus (d chi) times the term of Fig. 21b, (dA)_xt(o) (dA)_xy(o + t), on every
           layer where chi rises; for T = 1 the rule F' of cslayer_reference.py.

Notation of cslayer_reference.py: a rectangle with two sides along tau that cross the layers
where chi changes has the phase (pi / k) y in the (y, tau) plane and (pi / k) x in the
(x, tau) plane.

Statements 1-3 were written before the computation (3 without the rate).  Statement 4 was
found with this program.

1. The Chern-Simons kernel vanishes on d(lambda) for every T and both rules, and T = 1 gives
   the numbers of cslayer_reference.py.
2. x - y = e for every T and both rules (conservation of flux).
3. When T grows, x + y of the two rules approaches a common value; the difference falls
   about like 1 / T^2.  (The term that makes F' from F is of first order in d chi, and so is
   the real part of (dA)_xt, the flux in transit: this gives 1 / T at least, which was the
   guess before the computation.)
4. The common value is neither 1 nor e nor the value of one layer; it is larger than both
   values of one layer and grows when beta / k decreases.  Found on 32 x 32 x 64 (0.02:
   32 x 32 x 96), rectangles 14 x 44 (0.02: 14 x 72); only 0.1 and 0.05 are reproduced here,
   on smaller lattices:
       beta / k            0.3      0.1      0.05     0.03     0.02
       e                   0.066    0.265    0.490    0.655    0.759
       one layer, F        0.0209   0.150    0.407    0.731    1.108
       one layer, F'       0.0201   0.124    0.282    0.466    0.719
       T = 16, F           0.0209   0.160    0.520    1.132    1.972
       T = 16, F'          0.0209   0.160    0.518    1.125    1.950
   For beta / k = 0.02 the values at T = 32 are 1.990 and 1.984.  With the rate 1 / T^2 the
   last two values of T give 0.160, 0.521, 1.14 and 2.00 for T -> infinity at
   beta / k = 0.1, 0.05, 0.03 and 0.02 (the two rules differ by less than 2 x 10^-3 there).
   In the terms of Eq. (7.7) of the paper a quarter turn of every flux tube would give 1 or
   -1 (cstwist_reference.py); 2.00 at 0.02 is a value on the way, not a limit.

Run:  python3 reference/csramp_reference.py      (about one minute)
Only the standard library is used.
"""

import math

import cslayer_reference as cl
import csframing_reference as cf

LEVEL = 2


class Ramp(cl.Product):
    """one change of the sign of the direction c, with a function chi of tau; extra: the coefficient of
    (d chi) times the term of Fig. 21b, on the layers where chi rises"""

    def __init__(self, lt, chi, c=1, extra=0.0, start=(1, 1, 1)):
        self.lt, self.chi, self.c, self.extra, self.start = lt, chi, c, extra, start

    def cube_terms(self, tau):
        eps = self.start
        new = cl.flip(eps, self.c)
        terms = list(cl.uniform_terms(eps))
        chi = self.chi(tau % self.lt)
        dchi = self.chi((tau + 1) % self.lt) - chi
        if chi:
            terms += [(chi * t[0],) + t[1:] for t in cl.uniform_terms(new)]
            terms += [(-chi * t[0],) + t[1:] for t in cl.uniform_terms(eps)]
        if dchi:
            nu = 3 - self.c
            off_a = [0, 0, 1]
            if eps[nu - 1] == -1:
                off_a[nu - 1] = 1
            terms.append((dchi * eps[self.c - 1], self.c, tuple(off_a), (1, 2), (0, 0, 1)))
            if self.extra and dchi > 0:
                terms += [(self.extra * dchi * t[0],) + t[1:] for t in cl.figure_21b(tau)[tau]]
        return terms


def linear(lower, steps):
    """chi = 0 up to tau = first, 1 from tau = first + steps on; for steps = 1 the step at tau = lower"""
    first = lower - (steps + 1) // 2
    return lambda tau: min(1.0, max(0.0, (tau - first) / steps))


def phases(ratio, size, length, steps, extra, width, height):
    lower = length // 2
    start = lower - height // 2
    ry, rx = cl.rect((2, 3), (3, 3, start), width, height), cl.rect((1, 3), (3, 3, start), width, height)
    product = Ramp(length, linear(lower, steps), extra=extra)
    return [t.imag * LEVEL / math.pi for t in cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [ry, rx])]


def main():
    # 1. gauge invariance, and T = 1
    defects = [cl.gauge_defect(24, Ramp(24, linear(12, steps), extra=extra)) for steps in (1, 3, 8) for extra in (0.0, 1.0)]
    print("1. (K + K^T) d(lambda) for T = 1, 3, 8 and both rules: the largest entry %.1e" % max(defects))
    assert max(defects) < 1e-12
    size, length, width, height = 16, 40, 6, 28
    lower = length // 2
    ry, rx = cl.rect((2, 3), (3, 3, lower - height // 2), width, height), cl.rect((1, 3), (3, 3, lower - height // 2), width, height)
    old = {"F": cl.Product(length, [(lower, length, 1)]), "F'": cl.Product(length, [(lower, length, 1)], cl.figure_21b(lower - 1))}
    table = {}
    worst = 0.0
    for name, extra in (("F", 0.0), ("F'", 1.0)):
        table[(0.1, 1, name)] = phases(0.1, size, length, 1, extra, width, height)
        before = [t.imag * LEVEL / math.pi for t in cl.responses((size, size, length), old[name], 0.1 * LEVEL, LEVEL, [ry, rx])]
        worst = max(worst, max(abs(a - b) for a, b in zip(before, table[(0.1, 1, name)])))
    print("   T = 1 against cslayer_reference.Product (16 x 16 x 40, beta / k = 0.1): the largest difference %.1e" % worst)
    assert worst < 1e-10

    # 2.-4.
    for ratio, size, length, width, height, all_steps in ((0.1, 16, 40, 6, 28, (1, 2, 4, 8)), (0.05, 20, 48, 8, 36, (1, 4, 8, 16))):
        e_here = cf.quadrant_difference(ratio, 128)
        print("2.-4. beta / k = %.2f, %d x %d x %d, rectangles %d x %d; e = %.4f" % (ratio, size, size, length, width, height, e_here))
        for steps in all_steps:
            for name, extra in (("F", 0.0), ("F'", 1.0)):
                if (ratio, steps, name) not in table:
                    table[(ratio, steps, name)] = phases(ratio, size, length, steps, extra, width, height)
                y, x = table[(ratio, steps, name)]
                assert abs(x - y - e_here) < 3e-3
            (y1, x1), (y2, x2) = table[(ratio, steps, "F")], table[(ratio, steps, "F'")]
            print("   T = %2d: x + y = %.4f (F), %.4f (F'); the difference %.4f; x - y = %.4f, %.4f"
                  % (steps, x1 + y1, x2 + y2, x1 + y1 - x2 - y2, x1 - y1, x2 - y2))
        gaps = [sum(table[(ratio, steps, "F")]) - sum(table[(ratio, steps, "F'")]) for steps in all_steps]
        assert all(a > b > 0 for a, b in zip(gaps, gaps[1:])) and gaps[-1] < gaps[0] / 25
        assert gaps[-1] / gaps[-2] < 0.36
        slow, one = sum(table[(ratio, all_steps[-1], "F")]), sum(table[(ratio, 1, "F")])
        assert slow > one + 5e-3 and abs(slow - 1) > 0.4 and abs(slow - e_here) > 0.02
        table[ratio] = slow
    assert abs(table[0.1] - 0.160) < 3e-3 and abs(table[0.05] - 0.520) < 6e-3
    print("   the value of a slow change: %.3f at beta / k = 0.1 and %.3f at 0.05" % (table[0.1], table[0.05]))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
