"""
Reference for the instanton of Belavin, Polyakov, Schwarz and Tyupkin on
the lattice with its centre anywhere (SU2InstantonLinks of
Operadica`NonAbelian`), and for the size at which the charge at the saddle
point of Zhang and Chen, arXiv:2411.07195 (version 4), jumps, as a function
of where the centre is.  On top of su2charge_reference.py.

The field.  Singular gauge, A_mu = etabar_{a mu nu} y_nu sigma_a rho^2 /
(y^2 (y^2 + rho^2)), y = x - c, on the periodic lattice L^4 (no images: the
field is cut at the boundary).  The link, the line from x + mu to x, is
exp(-i Theta n . sigma) with n_a = etabar_{a mu nu} y_nu, b = |n|, Theta =
[atan(u / b) - (b / r) atan(u / r)] between u = y_mu and y_mu + 1, r^2 = b^2
+ rho^2 (su2charge_reference.py).  On the axis through the centre (b = 0)
A_mu is 0, and the limit of the closed form is taken: the link is -1 when it
holds the centre in its inside (Theta -> pi from every side) and 1
otherwise.  So the centre can be anywhere; when it is on a site the 8 links
at that site are 1, and the field is not continuous in c there.

The charge Q_s is that of su2charge_reference.py: the sum over the
hypercubes of the phase W + P of Eq. (49), taken into (-pi, pi], over 2 pi.
All plaquettes are interpolated in the first way (xi = +).

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md).  The centre c is at the centre of a cell of the
lattice, and rho goes down from large values, where Q_s = 1:

  cell        shared by      Q_s jumps to 0 at        what happens there
  hypercube   1 hypercube    rho = 0.9078             the phase of that hypercube passes pi (the
                                                      integer s_h of the hypercube changes)
  cube        2 hypercubes   rho = 0.7551             the loop u_c(1/2) of the cube passes -1, where
                                                      the interpolation into the cube is not
                                                      defined; the phase of each of the 2
                                                      hypercubes jumps by pi
  plaquette   4 hypercubes   rho = 0.5580             the plaquette passes -1, where g_+ is not
                                                      defined; the phase of each of the 4
                                                      hypercubes jumps by pi / 2
  link        8 hypercubes   never (down to 0.05)     the link is -1 for every rho; for small rho
                                                      each of the 8 hypercubes has a phase near
                                                      2 pi / 8
  site        16 hypercubes  Q_s = 0 for every rho    (0.2 to 1.4 on 4^4, 1.0 to 2.0 on 6^4); 0.1
                                                      from the site it is 1 again (rho = 1.0)

For the plaquette the size is in closed form: the four links of the
plaquette around the centre are exp(-i Theta sigma_3)-like with the same
axis, Theta = pi / 2 - atan(1 / (2 r)) / r, r^2 = rho^2 + 1 / 4, the
plaquette is the rotation by 4 Theta, and 4 Theta = pi gives rho = 0.55802.
Between these positions the jump is the passage of one hypercube through pi,
at a size that falls from 0.908 as the centre leaves the centre of the
hypercube (with the argument long): 0.87, 0.84, 0.80, 0.76 halfway to the
centre of a cube, a plaquette, a link and to a site, and 0.79, 0.66, 0.49,
0.31 at 7/8 of the way.  These sizes are from phases extrapolated from 16
intervals and are good to about 0.0002.

The size of the lattice does not enter: the phase of a hypercube depends on
its 32 links only, and those do not depend on L (checked for 4^4 and 6^4).

Checked here:
 a. the closed form of the link for a centre in a general position, against
    the ordered exponential; the limit on the axis;
 b. the plaquette around the centre: its links have one axis, tr / 2 =
    cos(4 Theta), and the size at which it is -1;
 c. Q_s on 4^4 with 8 intervals, below and above the jump, for the centre on
    the centre of a hypercube, a cube, a plaquette, a link, and on a site;
    the hypercubes that share the centre have the same phase, up to the
    error of the integration;
 d. where the jump is: by bisection on the phase of one hypercube; for the
    cube, the size at which tr u_c(1/2) / 2 is smallest, and its value -1;
    the jump of the phase at the cube (pi) and at the plaquette (pi / 2);
 e. the phase of the hypercube around the centre is the same on 4^4 and on
    6^4;
 f. the numbers of the tests.

With the argument long: the cube with the other normal direction, the lines
from the centre of the hypercube to the centres of a cube, a plaquette, a
link and to a site, small sizes on the link, the site on 6^4, and centres
0.1 from a site.  About 3 minutes in all; nothing is asserted there.

Run:  python3 reference/su2instanton_reference.py      (about 30 seconds)
      python3 reference/su2instanton_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2charge_reference as charge_reference
import su2grid_reference as grid
import su2interpolation_reference as su2
import su2saddle_reference as sad
from su2interpolation_reference import ONE, qexp, qinv, qprod
from su2saddle_reference import Cached, nano, wrap

DIRS = (1, 2, 3, 4)
MINUS = (-1.0, 0.0, 0.0, 0.0)
HYPERCUBE = (1.5, 1.5, 1.5, 1.5)
CUBE = (2.0, 1.5, 1.5, 1.5)
PLAQUETTE = (2.0, 2.0, 1.5, 1.5)
LINK = (2.0, 2.0, 2.0, 1.5)
SITE = (2.0, 2.0, 2.0, 2.0)


def link(x, mu, centre, rho, sign=-1):
    """the line from x + mu to x; on the axis through the centre: -1 if the link holds the centre inside, else 1"""
    y = [a - c for a, c in zip(x, centre)]
    n = [sum(charge_reference.thooft(a, mu - 1, nu, sign) * y[nu] for nu in range(4)) for a in range(3)]
    b = math.sqrt(sum(t * t for t in n))
    u = y[mu - 1]
    if b <= 1e-12:
        return MINUS if u < -1e-12 and u + 1.0 > 1e-12 else ONE
    root = math.sqrt(b * b + rho * rho)
    angle = math.atan((u + 1.0) / b) - math.atan(u / b) - b / root * (math.atan((u + 1.0) / root) - math.atan(u / root))
    return qexp(-angle, tuple(t / b for t in n))


def field(size, centre, rho, sign=-1):
    dims = (size,) * 4
    return Cached(dims, {(x, mu): link(x, mu, centre, rho, sign) for x in su2.sites(dims) for mu in DIRS}, {})


def phase(f, site, n):
    """W + P of the hypercube at the site, into (-pi, pi], with n equal intervals"""
    w, p = sad.saddle_terms(f, site, DIRS, n)
    return wrap(w + p)


def best_phase(f, site, n):
    """the same, extrapolated from the grid with n intervals that follows the field"""
    f._loop.clear()
    f._cube.clear()
    w, p = grid.extrapolated(f, site, DIRS, grid.adapted_grids(f, site, DIRS, n))[2]
    return wrap(w + p)


def phases(f, n):
    return {site: phase(f, site, n) for site in su2.sites(f.dims)}


def total(per):
    return sum(per.values()) / (2 * math.pi)


def bracket(centre, site, low, high, n, tol, best):
    """the two sizes, tol apart, between which the phase of the hypercube changes its sign, and the phases there"""
    def value(rho):
        f = field(4, centre, rho)
        return best_phase(f, site, n) if best else phase(f, site, n)

    below, above = value(low), value(high)
    assert below < 0 < above, (below, above)
    while high - low > tol:
        mid = (low + high) / 2
        at = value(mid)
        if at < 0:
            low, below = mid, at
        else:
            high, above = mid, at
    return low, high, below, above


def plaquette_angle(rho):
    """Theta of the four links of the plaquette around the centre"""
    root = math.sqrt(rho * rho + 0.25)
    return math.pi / 2 - math.atan(1 / (2 * root)) / root


def plaquette_size():
    """the size at which the plaquette around the centre is -1: 4 Theta = pi"""
    low, high = 0.3, 0.9
    while high - low > 1e-14:
        mid = (low + high) / 2
        if 4 * plaquette_angle(mid) < math.pi:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def cube_trace(rho, centre=CUBE, cube=((2, 1, 1, 1), (2, 3, 4))):
    """tr u_c(1/2) / 2 of the cube around the centre"""
    return field(4, centre, rho).cube_loop(cube[0], cube[1], 0.5)[0]


def smallest(function, low, high, tol=1e-9):
    """the point of the smallest value of a function with one minimum, by the golden section"""
    ratio = (math.sqrt(5) - 1) / 2
    a, b = high - ratio * (high - low), low + ratio * (high - low)
    fa, fb = function(a), function(b)
    while high - low > tol:
        if fa < fb:
            high, b, fb = b, a, fa
            a = high - ratio * (high - low)
            fa = function(a)
        else:
            low, a, fa = a, b, fb
            b = low + ratio * (high - low)
            fb = function(b)
    return (low + high) / 2


def plaquette_defect(f):
    """the largest 1 - tr(u_p) / 2 over the plaquettes"""
    return max(1.0 - f.plaquette(m, a, b)[0] for m in su2.sites(f.dims) for a in DIRS for b in DIRS if a < b)


def sharing(centre):
    """the hypercubes of 4^4 that hold the centre"""
    choices = [(int(c) - 1, int(c)) if c == int(c) else (int(math.floor(c)),) for c in centre]
    return [(a, b, c, d) for a in choices[0] for b in choices[1] for c in choices[2] for d in choices[3]]


def main(long_run):
    # a. the link
    centre, gap = (1.7, 1.4, 1.55, 1.9), 0.0
    for x, mu in (((1, 1, 1, 1), 1), ((2, 1, 0, 3), 4), ((1, 1, 2, 2), 2), ((0, 2, 2, 1), 3)):
        closed = link(x, mu, centre, 0.8)
        ordered = charge_reference.ordered_link(x, mu, centre, 0.8, -1, 2000)
        gap = max(gap, max(abs(a - b) for a, b in zip(closed, ordered)))
        assert max(abs(a - b) for a, b in zip(closed, charge_reference.instanton_link(x, mu, centre, 0.8, -1))) < 1e-14
    print("a. the closed form of a link for the centre (1.7, 1.4, 1.55, 1.9), rho = 0.8, against the ordered "
          "exponential in 2000 steps: largest difference %.1e" % gap)
    assert gap < 1e-5
    near = link((2, 2, 2, 1), 4, (2.0, 2.0, 2.0 + 1e-7, 1.5), 0.8)
    print("   the link along the axis, 1e-7 beside the centre: its distance from -1 is %.1e; on the axis: %s, and the "
          "next link on the axis: %s" % (max(abs(a - b) for a, b in zip(near, MINUS)),
                                         link((2, 2, 2, 1), 4, LINK, 0.8), link((2, 2, 2, 2), 4, LINK, 0.8)))
    assert max(abs(a - b) for a, b in zip(near, MINUS)) < 1e-6
    assert link((2, 2, 2, 1), 4, LINK, 0.8) == MINUS and link((2, 2, 2, 2), 4, LINK, 0.8) == ONE
    assert all(link(SITE, mu, SITE, 0.8) == ONE and link((2, 2, 2, 1), 4, SITE, 0.8) == ONE for mu in DIRS)

    # b. the plaquette around the centre
    size = plaquette_size()
    worst = 0.0
    for rho in (0.3, size, 1.1):
        f = field(4, PLAQUETTE, rho)
        corners = [f.link((2, 2, 1, 1), 3), f.link((2, 2, 1, 1), 4), f.link((2, 2, 2, 1), 4), f.link((2, 2, 1, 2), 3)]
        assert all(abs(q[1]) < 1e-15 and abs(q[2]) < 1e-15 for q in corners)
        assert all(abs(abs(math.atan2(q[3], q[0])) - plaquette_angle(rho)) < 1e-14 for q in corners)
        worst = max(worst, abs(f.plaquette((2, 2, 1, 1), 3, 4)[0] - math.cos(4 * plaquette_angle(rho))))
    print("b. the centre on the centre of a plaquette: the four links of the plaquette have the axis sigma_3 and the "
          "angle Theta = pi / 2 - atan(1 / (2 r)) / r; tr / 2 of the plaquette is cos(4 Theta) to %.1e" % worst)
    print("   the plaquette is -1 at rho = %.5f (tr / 2 there: %+.12f)"
          % (size, field(4, PLAQUETTE, size).plaquette((2, 2, 1, 1), 3, 4)[0]))
    assert worst < 1e-13 and abs(size - 0.55802) < 1e-5

    # c. the charge below and above the jump
    print("c. Q_s on 4^4 with 8 intervals; the phases of the hypercubes that hold the centre:")
    expected = {("hypercube", 0.85): 0, ("hypercube", 0.95): 1, ("cube", 0.7): 0, ("cube", 0.8): 1,
                ("plaquette", 0.5): 0, ("plaquette", 0.6): 1, ("link", 0.2): 1, ("link", 1.0): 1,
                ("site", 0.5): 0, ("site", 1.4): 0}
    places = {"hypercube": HYPERCUBE, "cube": CUBE, "plaquette": PLAQUETTE, "link": LINK, "site": SITE}
    if not long_run:
        for key in (("hypercube", 0.85), ("link", 1.0), ("site", 0.5)):
            del expected[key]
    for (name, rho), integer in expected.items():
        f = field(4, places[name], rho)
        per = phases(f, 8)
        mine = [per[site] for site in sharing(places[name])]
        print("   %-9s rho = %.2f: Q_s = %+.4f; %2d phases between %+.4f and %+.4f; the largest 1 - tr(u_p) / 2 is "
              "%.3f" % (name, rho, total(per), len(mine), min(mine), max(mine), plaquette_defect(f)))
        assert abs(total(per) - integer) < 0.03 and max(mine) - min(mine) < 0.06

    # d. where the jump is
    low, high, below, above = bracket(HYPERCUBE, (1, 1, 1, 1), 0.90, 0.95, 16, 1e-4, True)
    print("d. the centre of a hypercube: the phase of the hypercube (extrapolated from 16 intervals) is %+.4f at rho "
          "= %.5f and %+.4f at %.5f: it passes pi" % (below, low, above, high))
    assert 0.9076 < low and high < 0.9080 and below < -3.13 and above > 3.13
    low, high, below, above = bracket(CUBE, (1, 1, 1, 1), 0.7, 0.8, 16, 1e-4, False)
    turn = smallest(cube_trace, 0.7, 0.8)
    print("   the centre of a cube: the phase of a hypercube (16 intervals) is %+.4f at rho = %.5f and %+.4f at %.5f; "
          "tr u_c(1/2) / 2 of the cube is smallest at rho = %.5f, where it is %+.10f"
          % (below, low, above, high, turn, cube_trace(turn)))
    assert low < turn < high and abs(turn - 0.7551) < 2e-4 and cube_trace(turn) < -1 + 1e-9
    steps = []
    for rho in (turn - 0.002, turn + 0.002):
        f = field(4, CUBE, rho)
        steps.append(best_phase(f, (1, 1, 1, 1), 32))
    print("   the phase extrapolated from 32 intervals, 0.002 below and above that size: %+.4f and %+.4f; the "
          "difference over pi: %.4f" % (steps[0], steps[1], (steps[1] - steps[0]) / math.pi))
    assert abs((steps[1] - steps[0]) / math.pi - 1) < 0.02
    low, high, below, above = bracket(PLAQUETTE, (1, 1, 1, 1), 0.5, 0.6, 16, 1e-4, False)
    print("   the centre of a plaquette: the phase of a hypercube (16 intervals) is %+.4f at rho = %.5f and %+.4f at "
          "%.5f; the plaquette is -1 at %.5f" % (below, low, above, high, size))
    assert low < size < high
    steps = []
    for rho in (size - 0.002, size + 0.002):
        f = field(4, PLAQUETTE, rho)
        steps.append(best_phase(f, (1, 1, 1, 1), 32))
    print("   the phase extrapolated from 32 intervals, 0.002 below and above that size: %+.4f and %+.4f; the "
          "difference over pi / 2: %.4f" % (steps[0], steps[1], (steps[1] - steps[0]) / (math.pi / 2)))
    assert abs((steps[1] - steps[0]) / (math.pi / 2) - 1) < 0.02

    # e. the size of the lattice
    small, large = field(4, HYPERCUBE, 0.95), field(6, (2.5,) * 4, 0.95)
    gap = abs(phase(small, (1, 1, 1, 1), 8) - phase(large, (2, 2, 2, 2), 8))
    print("e. the phase of the hypercube around the centre on 4^4 and on 6^4 (rho = 0.95, 8 intervals) differ by "
          "%.1e" % gap)
    assert gap < 1e-12

    # f. the numbers of the tests
    print("f. the numbers of the tests:")
    f = field(4, HYPERCUBE, 1.2)
    for x, mu in (((1, 1, 1, 1), 1), ((2, 1, 0, 3), 4)):
        print("   link %s, %d of the centre (3/2, 3/2, 3/2, 3/2), rho = 6/5 (10^9 x the four numbers): %s"
              % (x, mu, [nano(t) for t in f.link(x, mu)]))
    anti = field(4, HYPERCUBE, 1.2, 1)
    print("   the same link (2, 1, 0, 3), 4 of the anti-instanton: %s" % [nano(t) for t in anti.link((2, 1, 0, 3), 4)])
    print("   phases with 8 intervals (10^9 x):")
    rows = (("hypercube", HYPERCUBE, 1.2, (1, 1, 1, 1)), ("hypercube", HYPERCUBE, 0.9, (1, 1, 1, 1)),
            ("hypercube", HYPERCUBE, 0.95, (1, 1, 1, 1)), ("cube", CUBE, 0.7, (1, 1, 1, 1)),
            ("cube", CUBE, 0.7, (2, 1, 1, 1)), ("cube", CUBE, 0.8, (1, 1, 1, 1)),
            ("plaquette", PLAQUETTE, 0.5, (1, 1, 1, 1)), ("plaquette", PLAQUETTE, 0.6, (1, 1, 1, 1)),
            ("link", LINK, 0.3, (1, 2, 2, 1)), ("site", SITE, 1.0, (1, 2, 2, 1)))
    for name, centre, rho, site in rows:
        print("     %-9s rho = %.2f, hypercube %s: %d" % (name, rho, site, nano(phase(field(4, centre, rho), site, 8))))
    print("     anti-instanton, hypercube, rho = 1.20, hypercube (1, 1, 1, 1): %d" % nano(phase(anti, (1, 1, 1, 1), 8)))
    print("   Q_s on 4^4 with 4 intervals, the centre of a hypercube, rho = 1.2 (10^9 x): %d" % nano(total(phases(f, 4))))

    if long_run:
        low, high, below, above = bracket((1.5, 1.5, 1.5, 2.0), (1, 1, 1, 1), 0.7, 0.8, 16, 1e-4, False)
        print("(long) the centre of the cube with the normal direction 4: the jump is between rho = %.5f and %.5f"
              % (low, high))
        ends = {"cube": CUBE, "plaquette": PLAQUETTE, "link": LINK, "site": SITE}
        starts = {"cube": 0.7, "plaquette": 0.5, "link": 0.3, "site": 0.3}
        for name, end in ends.items():
            for share in (0.25, 0.5, 0.75, 0.875):
                centre = tuple(a + share * (b - a) for a, b in zip(HYPERCUBE, end))
                low, high, below, above = bracket(centre, (1, 1, 1, 1), starts[name], 0.95, 16, 1e-4, True)
                print("(long) the centre %.3f of the way from the centre of the hypercube to the %s: the phase of the "
                      "hypercube passes pi between rho = %.5f and %.5f (%+.4f, %+.4f)"
                      % (share, name, low, high, below, above))
        for rho, n in ((0.1, 8), (0.05, 8), (0.1, 16)):
            f = field(4, LINK, rho)
            print("(long) the centre of a link, rho = %.2f, %d intervals: Q_s = %+.4f; the largest 1 - tr(u_p) / 2 is "
                  "%.4f" % (rho, n, total(phases(f, n)), plaquette_defect(f)))
        for rho in (1.0, 1.5, 2.0):
            print("(long) the centre on a site of 6^4, rho = %.1f, 8 intervals: Q_s = %+.4f"
                  % (rho, total(phases(field(6, (3.0,) * 4, rho), 8))))
        for name, centre in (("on a link", (2.0, 2.0, 2.0, 1.9)), ("in a hypercube", (1.9,) * 4),
                             ("on a plaquette", (2.0, 2.0, 1.9, 1.9)), ("on a cube", (2.0, 1.9, 1.9, 1.9))):
            print("(long) the centre 0.1 from a site in every direction that is not along the cell, %s, rho = 1.0, 8 "
                  "intervals: Q_s = %+.4f" % (name, total(phases(field(4, centre, 1.0), 8))))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
