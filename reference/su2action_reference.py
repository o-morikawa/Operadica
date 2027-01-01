"""
Reference for the Wilson action of the lattice instanton of
su2instanton_reference.py at the sizes at which its charge at the saddle
point of Zhang and Chen, arXiv:2411.07195 (version 4), jumps.  No function
of Operadica computes this; the links are those of SU2InstantonLinks.

The action.  S / 8 pi^2 = (1 / (2 pi^2)) sum over the plaquettes of
(1 - tr u_p / 2): the Wilson action beta sum (1 - tr u_p / 2), beta = 4 /
g^2, over the action 8 pi^2 / g^2 of the instanton in the continuum.

The field.  That of su2instanton_reference.py: singular gauge, no images,
cut at the boundary of the periodic lattice L^4.  Here the centre is kept at
the middle of the lattice (the centre for 4^4, moved by (L - 4) / 2 in every
direction).  The plaquettes that go round the lattice (the seam) see the
cut; their part of the action is given separately, and it falls with L.
The sizes at which Q_s jumps do not depend on L (su2instanton_reference.py);
the action does.

The number to compare with.  With the one-loop lattice spacing of SU(2),
a ~ exp(-3 pi^2 beta / 11) (from b0 = 11 / (24 pi^2)), a configuration of
the size of the lattice spacing with the action s 8 pi^2 / g^2 has a density
per physical volume ~ a^-4 exp(-s 8 pi^2 / g^2) = exp((6/11 - s) 8 pi^2 /
g^2), which grows in the continuum limit if s < 6/11.  DeGrand, Hasenfratz
and Zhu, Nucl. Phys. B 475 (1996) 321 (arXiv:hep-lat/9603015), state the
condition in this form for configurations with a charge ("dislocations"),
and cite for it Pugh and Teper, Phys. Lett. B 224 (1989) 159, and Goeckeler,
Kronfeld, Laursen, Schierholz and Wiese, Phys. Lett. B 233 (1989) 192; the
last two were not opened for this file.  That condition is about the
smallest action at a given charge; here only one family of fields is looked
at, so the numbers below are an upper bound on that smallest action, and
only for the charge at the saddle point with all plaquettes interpolated in
the first way.

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md).  At the size at which Q_s jumps from 1 to 0:

  centre on the centre of   rho      S / 8 pi^2 on 4^4   on 16^4
  a hypercube               0.9078   0.7741              0.6841
  a cube                    0.7551   0.6470              0.5969
  a plaquette               0.5580   0.5034              0.4856

Against 6/11 = 0.5455: above for the hypercube and the cube, below for the
plaquette.  On 4^4, 0.148, 0.088 and 0.034 of the three numbers are on the
seam; from 12^4 to 16^4 the three fall by 0.0023 at most.  With the centre
on the centre of a link, Q_s is 1 for every size that was tried
(su2instanton_reference.py) and S / 8 pi^2 grows with the size from 6 / pi^2
= 0.6079, the action of one link equal to -1 (6 plaquettes equal to -1).
With the centre on a site Q_s is 0 for every size that was tried.  With the
centre 7/8 of the way from the centre of the hypercube to the centre of a
cube, a plaquette, a link and to a site, the action at the jump is 0.632,
0.588, 0.648 and 0.904 (12^4; 0.686 at the centre of the hypercube).  Of the
positions looked at, the action at the jump is below 6/11 only at the centre
of the plaquette: there, for the sizes just above 0.5580, Q_s is 1 and the
Wilson action is below 6/11 of the action of the instanton.

The action grows with the size at the sizes up to 1.2 that were looked at
(part c: 0.3, 0.6, 0.9, 1.2 on 12^4; with long, steps of 0.05 on 8^4).  At
the sizes 2, 5, 10 it is larger still, but what grows there is the part on
the seam: for the centre of a hypercube on 12^4 it is 1.031, 2.649, 7.956,
of which 0.096, 1.894, 7.660 on the seam, and without the seam it falls
(part f; v1.0.11).

Checked here:
 a. a large instanton: the size 2 on 16^4 has S / 8 pi^2 within 6 % of 1,
    with and without the seam;
 b. the sizes of the three jumps (su2instanton_reference.py) and the action
    there on 4^4, 8^4, 12^4 and 16^4, with the part on the seam and the
    slope in the size;
 c. the action against the size for the five positions of the centre, on
    12^4: it grows with the size (the sizes 0.3, 0.6, 0.9, 1.2);
 d. the centre of a link: the action goes to 6 / pi^2 as the size goes to 0,
    and grows with the size;
 e. the centre 7/8 of the way to the centre of a cube, a plaquette, a link
    and to a site: the size of the jump and the action there;
 f. the centre of a hypercube at the sizes 2, 5, 10 on 12^4: the action
    grows, and without the seam it falls (v1.0.11).

With the argument long: the three jumps on 24^4, the other points of the
four lines (1/4, 1/2, 3/4 of the way), and the size at which the action is
(6/11) 8 pi^2 for the centre on the centre of a hypercube, a cube, a
plaquette and on a site (12^4); the smallest step of the action on 8^4 when
the size goes from 0.1 to 1.2 in steps of 0.05, for the five positions
(v1.0.11).  About 3 minutes in all; nothing is asserted there.

Run:  python3 reference/su2action_reference.py      (about 50 seconds)
      python3 reference/su2action_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2instanton_reference as inst
import su2interpolation_reference as su2

DIRS = (1, 2, 3, 4)
UNIT = 2 * math.pi ** 2
THRESHOLD = 6 / 11
CENTRES = (("hypercube", inst.HYPERCUBE), ("cube", inst.CUBE), ("plaquette", inst.PLAQUETTE), ("link", inst.LINK),
           ("site", inst.SITE))
JUMPS = (("hypercube", inst.HYPERCUBE, 0.9078), ("cube", inst.CUBE, 0.7551), ("plaquette", inst.PLAQUETTE, 0.5580))
LINES = (("cube", inst.CUBE, 0.7), ("plaquette", inst.PLAQUETTE, 0.5), ("link", inst.LINK, 0.3), ("site", inst.SITE, 0.3))
SIZES = (0.3, 0.6, 0.9, 1.2)


def action(size, centre, rho):
    """S / 8 pi^2 on L^4 with the centre moved to the middle, its part on the seam, and the largest 1 - tr u_p / 2"""
    shift = (size - 4) / 2
    f = inst.field(size, tuple(c + shift for c in centre), rho)
    total = seam = largest = 0.0
    for m in su2.sites(f.dims):
        for a in DIRS:
            for b in DIRS:
                if a < b:
                    defect = 1.0 - f.plaquette(m, a, b)[0]
                    total += defect
                    largest = max(largest, defect)
                    if m[a - 1] == size - 1 or m[b - 1] == size - 1:
                        seam += defect
    return total / UNIT, seam / UNIT, largest


def same(values, wanted, tol):
    return len(values) == len(wanted) and all(abs(v - w) <= tol for v, w in zip(values, wanted))


def between(centre, end, share):
    return tuple(a + share * (b - a) for a, b in zip(centre, end))


def jump_on_line(end, share, start):
    """the size at which the phase of the hypercube (1, 1, 1, 1) passes pi, for the centre on the line to end"""
    low, high, below, above = inst.bracket(between(inst.HYPERCUBE, end, share), (1, 1, 1, 1), start, 0.95, 16, 1e-4, True)
    return (low + high) / 2


def crossing(centre, size, low, high, tol=1e-4):
    """the size at which S / 8 pi^2 is 6/11 (it grows with the size between low and high)"""
    while high - low > tol:
        mid = (low + high) / 2
        if action(size, centre, mid)[0] < THRESHOLD:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def main(long_run):
    # a ---------------------------------------------------------------
    s, seam, largest = action(16, inst.HYPERCUBE, 2.0)
    assert same((s, seam), (0.985574, 0.041237), 2e-6) and 0.94 < s - seam < s < 1.0
    print("a. the instanton of the size 2 on 16^4 (the centre of a hypercube): S / 8 pi^2 = %.6f, of which %.6f on the "
          "seam; without the seam %.6f" % (s, seam, s - seam))

    # b ---------------------------------------------------------------
    low, high, below, above = inst.bracket(inst.HYPERCUBE, (1, 1, 1, 1), 0.90, 0.95, 16, 1e-4, True)
    found = ((low + high) / 2, inst.smallest(inst.cube_trace, 0.7, 0.8), inst.plaquette_size())
    assert all(abs(x - rho) < 1e-4 for x, (_, _, rho) in zip(found, JUMPS))
    print("b. the sizes at which Q_s jumps: %.5f (hypercube), %.5f (cube), %.5f (plaquette); 6/11 = %.6f"
          % (found + (THRESHOLD,)))
    rows = []
    for name, centre, rho in JUMPS:
        got = [action(size, centre, rho) for size in (4, 8, 12, 16)]
        slope = (action(8, centre, rho + 0.005)[0] - action(8, centre, rho - 0.005)[0]) / 0.01
        rows.append([x for s, seam, largest in got for x in (s, seam)] + [got[-1][2], slope])
        print("   %-9s rho = %.4f: S / 8 pi^2 = %s on 4^4, 8^4, 12^4, 16^4 (on the seam %s); the largest 1 - tr / 2 "
              "is %.4f; the slope in rho is %.2f (8^4)"
              % (name, rho, ", ".join("%.6f" % s for s, seam, largest in got),
                 ", ".join("%.6f" % seam for s, seam, largest in got), got[-1][2], slope))
    assert all(same(row[:8], wanted[:8], 2e-6) and abs(row[8] - wanted[8]) < 2e-4 and abs(row[9] - wanted[9]) < 0.02
               for row, wanted in zip(rows, (
        (0.774058, 0.147906, 0.695688, 0.016978, 0.686410, 0.004667, 0.684127, 0.001885, 0.2222, 0.83),
        (0.646984, 0.087801, 0.602719, 0.008521, 0.598066, 0.002278, 0.596949, 0.000912, 0.5000, 1.00),
        (0.503429, 0.033936, 0.487358, 0.002670, 0.485902, 0.000693, 0.485561, 0.000275, 2.0000, 1.24))))
    assert rows[0][6] > rows[1][6] > THRESHOLD > rows[2][6] and rows[2][0] < THRESHOLD < rows[1][0]
    assert all(0 < row[4] - row[6] < 0.003 for row in rows)

    # c ---------------------------------------------------------------
    print("c. S / 8 pi^2 on 12^4 (the seam included) at the sizes %s:" % ", ".join("%.1f" % rho for rho in SIZES))
    curves = []
    for name, centre in CENTRES:
        curves.append([action(12, centre, rho)[0] for rho in SIZES])
        print("   %-9s %s" % (name, ", ".join("%.4f" % s for s in curves[-1])))
    assert all(same(row, wanted, 6e-5) for row, wanted in zip(curves, (
        (0.0494, 0.3577, 0.6802, 0.8487),
        (0.0687, 0.4214, 0.7179, 0.8604),
        (0.1268, 0.5352, 0.7654, 0.8732),
        (0.6353, 0.7361, 0.8212, 0.8866),
        (0.0211, 0.2147, 0.5958, 0.9970))))
    assert all(a < b for row in curves for a, b in zip(row, row[1:]))

    # d ---------------------------------------------------------------
    small = [action(12, inst.LINK, rho) for rho in (0.02, 0.05)]
    assert same([s for s, seam, largest in small], (0.607928, 0.607966), 2e-6)
    assert all(0 < s - 6 / math.pi ** 2 < 1e-4 and largest > 1.999 for s, seam, largest in small) and curves[3][0] > small[1][0]
    print("d. the centre of a link, the sizes 0.02 and 0.05 on 12^4: S / 8 pi^2 = %.6f, %.6f; 6 / pi^2 = %.6f; the "
          "largest 1 - tr / 2 is %.6f, %.6f" % (small[0][0], small[1][0], 6 / math.pi ** 2, small[0][2], small[1][2]))

    # e ---------------------------------------------------------------
    print("e. the centre 7/8 of the way from the centre of the hypercube: the size at which the phase of the hypercube "
          "passes pi, and S / 8 pi^2 there on 12^4")
    ends = []
    for name, end, start in LINES:
        rho = jump_on_line(end, 0.875, start)
        s, seam, largest = action(12, between(inst.HYPERCUBE, end, 0.875), rho)
        ends.append((rho, s))
        print("   to the %-9s rho = %.5f, S / 8 pi^2 = %.6f (on the seam %.6f; the largest 1 - tr / 2 is %.4f)"
              % (name, rho, s, seam, largest))
    assert all(same(row, wanted, 1.5e-4) for row, wanted in zip(ends, (
        (0.79360, 0.632171), (0.65977, 0.588487), (0.48809, 0.648063), (0.30988, 0.903794))))
    assert ends[3][1] > rows[0][4] > ends[2][1] > ends[0][1] > ends[1][1] > THRESHOLD

    # f ---------------------------------------------------------------
    large = [action(12, inst.HYPERCUBE, rho)[:2] for rho in (2.0, 5.0, 10.0)]
    assert all(same(row, wanted, 6e-4) for row, wanted in zip(large, ((1.031, 0.096), (2.649, 1.894), (7.956, 7.660))))
    assert large[0][0] < large[1][0] < large[2][0] and large[0][0] - large[0][1] > large[1][0] - large[1][1] > large[2][0] - large[2][1]
    print("f. the centre of a hypercube, the sizes 2, 5, 10 on 12^4: S / 8 pi^2 = %s, of which on the seam %s; without the seam %s"
          % (", ".join("%.3f" % s for s, seam in large), ", ".join("%.3f" % seam for s, seam in large),
             ", ".join("%.3f" % (s - seam) for s, seam in large)))

    if long_run:
        print("(long) the three jumps on 24^4: %s"
              % ", ".join("%.6f (on the seam %.6f)" % action(24, centre, rho)[:2] for name, centre, rho in JUMPS))
        sys.stdout.flush()
        for name, end, start in LINES:
            row = []
            for share in (0.25, 0.5, 0.75):
                rho = jump_on_line(end, share, start)
                row.append("%.5f, %.6f" % (rho, action(12, between(inst.HYPERCUBE, end, share), rho)[0]))
            print("(long) the centre 1/4, 1/2, 3/4 of the way to the %s: the size of the jump and S / 8 pi^2 there "
                  "(12^4): %s" % (name, "; ".join(row)))
            sys.stdout.flush()
        print("(long) the size at which S / 8 pi^2 = 6/11 on 12^4: %s"
              % ", ".join("%.4f (%s)" % (crossing(centre, 12, 0.3, 1.2), name) for name, centre in CENTRES if name != "link"))
        steps = []
        for name, centre in CENTRES:
            values = [action(8, centre, 0.1 + 0.05 * i)[0] for i in range(23)]
            steps.append("%+.4f (%s)" % (min(b - a for a, b in zip(values, values[1:])), name))
        print("(long) the smallest step of S / 8 pi^2 on 8^4 when the size goes from 0.1 to 1.2 in steps of 0.05: %s"
              % ", ".join(steps))

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long")
