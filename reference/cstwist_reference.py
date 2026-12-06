#!/usr/bin/env python3
"""Operadica reference: the phases across a layer where the cup product changes, in the terms
of Eq. (7.7) of Xu and Chen, arXiv:2410.11034 (continuation of cslayer_reference.py and
csquadrant_reference.py).

Eq. (7.7) writes the phase of a Wilson loop as -(pi / k) times the sum over the flux tubes
attached to it of (weight of the tube) x (linking number of the tube with the loop); the
weights add up to 1 (csframing_reference.py).  Section 7.2 changes the cup product in four
steps and states that the flux tubes turn once around the line, so that their linking
number with the line changes by 1.

Notation of cslayer_reference.py: a rectangle with two sides along tau that cross one layer
has the phase (pi / k) y in the (y, tau) plane and (pi / k) x in the (x, tau) plane;
x - y = e, the flux of a static line in the two quadrants of the diagonal minus the flux in
the two others.

1. What the statement of Section 7.2 means for these numbers.  If every flux tube makes a
   quarter turn around each of the two sides, all in the same sense, then the flux of a
   whole quadrant crosses each half plane through the line, and
       x + y = 1 or -1     (y = -(1 + e) / 2, x = -(1 - e) / 2, or y = (1 - e) / 2, x = (1 + e) / 2),
   and four changes give 2 (x + y) = 2 or -2: the linking number 1 for each of the two sides.
   If only the excess e moves, by the shortest way, x + y = e or -e, and four changes give
   2 e or -2 e.  (cslayer_reference.py called 2 e "a full twist of the framing" until
   v0.69.0; in the terms of the paper a full twist is 2.)
2. x + y for the rule F (from the homotopy) and the rule F' (read from Fig. 21b), from
   beta / k = 0.1 down to 1 / 64, the value of Fig. 18(b) of the paper (e^2 = 64, k = -1):
   it grows when beta / k decreases, it is different for the two rules, and it does not stop
   at 1.  Found before this file was written, with the numpy version (not in the repository):
       beta / k    0.1     0.05    0.03    0.02    1/64
       F           0.150   0.407   0.731   1.107   1.415
       F'          0.124   0.282   0.466   0.719   0.959
   At 1 / 64 the rule F' is within 5 percent of a quarter turn of every tube; the rule F is
   above it.  Below 1 / 64 (v0.71.0, with the functions of this file on 64 x 64 x 128,
   rectangles 30 x 64; on 48 x 48 x 96 the values differ by less than 4 x 10^-3):
       beta / k    1/80    1/100   1/125
       F           1.762   2.196   2.738
       F'          1.251   1.638   2.141
   so that the rule F' passes 1 as well: the value at 1 / 64 is a value on the way.  Both
   rules grow about like k / beta (F is 0.138 to 0.139 times m = k / (2 pi beta) from 1 / 64
   to 1 / 125; F' is 0.094 to 0.108 times m).  This file reproduces 1 / 80 on 32 x 32 x 64,
   where the values are 1.766 and 1.255.
3. The elimination of this file (cswilson_reference.solve) is accurate on lattices that are
   long in tau: flat rectangles with one convention have the phase 0, to rounding.  (The
   numpy version solved the same matrices with numpy.linalg.solve; on lattices longer than
   64 in tau it lost accuracy, although the matrices are well conditioned.  A QR
   factorisation does not.)

Run:  python3 reference/cstwist_reference.py      (about one minute)
Only the standard library is used.
"""

import math

import cslayer_reference as cl
import csframing_reference as cf

LEVEL = 2


def layer(ratio, size, length, width, height):
    """y and x for the two rules, one layer in the middle of the rectangles"""
    lower = length // 2
    start = lower - height // 2
    ry, rx = cl.rect((2, 3), (3, 3, start), width, height), cl.rect((1, 3), (3, 3, start), width, height)
    rules = {"F": cl.Product(length, [(lower, length, 1)]),
             "F'": cl.Product(length, [(lower, length, 1)], cl.figure_21b(lower - 1))}
    return {name: [t.imag * LEVEL / math.pi
                   for t in cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [ry, rx])]
            for name, product in rules.items()}


def main():
    # 3. the elimination on a long lattice
    worst = 0.0
    for ratio in (0.1, 1 / 64):
        ry, rx = cl.rect((2, 3), (3, 3, 16), 3, 32), cl.rect((1, 3), (3, 3, 16), 3, 32)
        flat = cl.responses((8, 8, 64), cl.Product(64, []), ratio * LEVEL, LEVEL, [ry, rx])
        worst = max(worst, max(abs(t.imag) for t in flat))
    print("3. 8 x 8 x 64, one convention, flat rectangles 3 x 32: the largest phase %.1e" % worst)
    assert worst < 1e-12

    # 1. the two values to compare with
    e_small = cf.quadrant_difference(0.1, 64)
    quarter = (-(1 + e_small) / 2, -(1 - e_small) / 2)
    other = ((1 - e_small) / 2, (1 + e_small) / 2)
    assert abs(quarter[1] - quarter[0] - e_small) < 1e-12 and abs(other[1] - other[0] - e_small) < 1e-12
    assert abs(sum(quarter) + 1) < 1e-12 and abs(sum(other) - 1) < 1e-12
    print("1. a quarter turn of every flux tube: (y, x) = (%.4f, %.4f) or (%.4f, %.4f) at beta / k = 0.1 (e = %.4f): x + y = -1 or 1"
          % (quarter[0], quarter[1], other[0], other[1], e_small))

    # 2. the two rules
    print("2. one layer, x + y (and x - y against e of csframing_reference.py):")
    table = {}
    for ratio, size, length, width, height in ((0.1, 24, 32, 10, 16), (0.05, 24, 48, 10, 24), (0.03, 24, 48, 10, 24),
                                               (0.02, 32, 64, 14, 32), (1 / 64, 32, 64, 14, 32),
                                               (1 / 80, 32, 64, 14, 32)):
        values = layer(ratio, size, length, width, height)
        e_here = cf.quadrant_difference(ratio, 128)
        row = []
        for name in ("F", "F'"):
            y, x = values[name]
            table[(ratio, name)] = x + y
            row.append("%s %+.4f (x - y %.4f)" % (name, x + y, x - y))
            assert abs(x - y - e_here) < 8e-3
        print("   beta / k = %.5f (%d x %d x %d, rectangles %d x %d): %s; e = %.4f"
              % (ratio, size, size, length, width, height, ", ".join(row), e_here))
    ratios = (0.1, 0.05, 0.03, 0.02, 1 / 64, 1 / 80)
    for name in ("F", "F'"):
        sums = [table[(ratio, name)] for ratio in ratios]
        assert all(a < b for a, b in zip(sums, sums[1:])) and sums[0] > 0
    assert all(table[(ratio, "F")] > table[(ratio, "F'")] for ratio in ratios)
    assert table[(0.03, "F")] < 1 < table[(0.02, "F")] and table[(1 / 64, "F")] > 1.3
    assert 0.94 < table[(1 / 64, "F'")] < 1 and table[(0.02, "F'")] < 0.75 and table[(1 / 80, "F'")] > 1.2
    expected = {(0.1, "F"): 0.150, (0.05, "F"): 0.407, (0.03, "F"): 0.731, (0.02, "F"): 1.107, (1 / 64, "F"): 1.415,
                (0.1, "F'"): 0.124, (0.05, "F'"): 0.282, (0.03, "F'"): 0.466, (0.02, "F'"): 0.719, (1 / 64, "F'"): 0.959,
                (1 / 80, "F"): 1.766, (1 / 80, "F'"): 1.255}
    assert all(abs(table[key] - value) < 6e-3 for key, value in expected.items())
    print("   at beta / k = 1 / 64: F %.3f, F' %.3f; a quarter turn of every tube would give 1"
          % (table[(1 / 64, "F")], table[(1 / 64, "F'")]))
    print("   at beta / k = 1 / 80: F %.3f, F' %.3f" % (table[(1 / 80, "F")], table[(1 / 80, "F'")]))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
