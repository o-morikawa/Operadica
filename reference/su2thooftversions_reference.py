"""SU(2): the hypercubes of a 't Hooft loop when the links do not commute.  The mean of Eq. (49) of Zhang and Chen
(arXiv:2411.07195) over its versions, a covariant term on the hypercubes of the loop, and the sum S of the two.
A reference by exploration: no function of the package computes these numbers.

Setting, as in su2thooft_reference.py and su2thooftloops_reference.py (chosen here; not in the paper).  B is a
cochain with integer values on the plaquettes; a closed line of cubes with dB odd is a 't Hooft loop.  A hypercube
is flat when dB is even on its eight cubes; there the links are multiplied by signs whose coboundary is B mod 2 and
the phase of Eq. (49) is computed.  The sum of these phases over the flat hypercubes depends on how the loop lies
with respect to the axes (v1.0.5), because Eq. (49) depends on its version: the order of the axes and their
orientations (su2axes_reference.py: 384 versions in 96 sets).  For commuting links the formula Phi_h of
su2abelian_reference.py can be used on the hypercubes of the loop too, and the sum over all hypercubes is then
W = pi Pf / L^4 + Wilson lines on translates of the loop.  For links that do not commute nothing was defined there.

What is tried here (both choices are made here; neither is in the paper):
  the mean  for a flat hypercube, the mean over 96 versions (the 24 lists of the axes, with the roles 2 and 3
            reflected or not; the reflections of the roles 1 and 4 change nothing) of det x Eq. (49).  Its sum over
            the flat hypercubes is covariant under the rotations and reflections of the lattice by construction;
            that is not a result and is not tested.
  K_h       on a hypercube of the loop: (1 / 16 pi) times the sum, over the three pairs of complementary planes with
            the signs + - + and over the 16 pairs of plaquettes (p, p') of the two planes, of v_p . v_p' at the
            corner that p and p' share; v_p is the logarithm there of the holonomy of p times (-1)^B.  Two
            plaquettes of complementary planes of a hypercube share exactly one corner, and a holonomy carried
            around its own plaquette does not change, so no path is chosen.
  S         = (the sum of the mean over the flat hypercubes) + (the sum of K over the hypercubes of the loop).
  S1        = pi Pf / L^4 + the mean over the 16 conventions of half the holonomies, along the loop moved by
            -eps / 2 and by +eps / 2, of the component along sigma_3 of the exponent of the noise: what S should
            be to first order in the noise, from the formula for commuting links (v1.0.5).
  D, KA     (v1.0.8) two other formulas that are S1 to first order, for comparison.  D is S1 with the phase of the
            diagonal element of the noise factor of each link, in the basis of sigma_3, in place of the sigma_3
            component of its exponent.  KA is the sum of K_h over all hypercubes, flat or not.
The fields: links exp(i a sigma_3) with a the minimum of the sum of (da + pi B)^2 ("the field of the loop itself"),
every link multiplied from the left by exp(i s r n.sigma), r uniform in [-1, 1], n a random direction ("noise s").
The loops A, B, C, the octagon and the rectangle are those of su2thooftloops_reference.py, on 4^4.

What is checked (floating point but for c (i); the numbers are those of an exploration whose predictions were
written first):
 a. Which cubes Eq. (49) uses.  In a hypercube where the loop turns, its two cubes share a plaquette p*, and signs
    exist whose coboundary is B off p*.  With these signs, for commuting links W = 0, and for the noise 0.1 W is not
    0; when p* is interpolated in the second way, P does not change and W does.  The same on a flat hypercube for
    the plaquette (n; 1 3).  So P is made of lines in five cubes, and W uses all eight: Eq. (49) with such signs is
    a number that depends on how p* is interpolated.
 b. Where the loop turns in a hypercube the six other cubes are a ball, and the signs of a exist off p* and off no
    other single plaquette; where it goes straight through, the six other cubes are a ring, no single plaquette will
    do, and six pairs of plaquettes will.  The counts for five loops.
 c. Commuting links.  (i) As quadratic forms in the 32 links, with fractions: the mean over the 24 lists of
    sign x [the limit of Eq. (49) for the list] is the multilinear form (1 / pi)(F12 F34 - F13 F24 + F14 F23), which
    is 1 / (2 pi) times the mean of the cup product over its 16 conventions; the terms dM cancel, and no reflection
    is needed.  (ii) Phi_h is affine in each plaquette angle, so Phi_h(f) is the mean of Phi_h(f + pi e_p) and
    Phi_h(f - pi e_p) (1e-12).  (iii) The sum of the mean over the flat hypercubes is W - Cnf, the same for loop C
    and for its copy rotated by (1 2 3) (1e-9), while the sums F of the list 1 2 3 4 differ; the same for loop B.
 d. K_h.  For commuting links it is the mean cup product over 2 pi on every hypercube (1e-12); its sum over the
    hypercubes of loop C is Cnf and over all hypercubes pi / 256 (1e-9).  With the noise it does not change under a
    random SU(2) gauge transformation and under the rotation (1 2 3), and it changes sign under the exchange of the
    directions 1 and 2 (1e-12).
 e. The versions with the noise 0.1.  On one flat hypercube the 96 versions differ; the reflection of the role 1
    changes nothing (1e-12) and that of the role 4 next to nothing (1e-6), that of the role 2 does.  The sum over
    the 248 flat hypercubes of the list 1 2 3 4 and of the list 3 1 2 4, which is the copy rotated by (1 2 3).
 f. S1.  For a noise along sigma_3 it is W of the formula (1e-11).  Its values for five configurations, and
    D - S1 and KA - S1 for the same five (below 4e-5, and 0.0003 to 0.005 in size).  Then (v1.0.9) the noise is
    halved four times, from 0.1 to 0.00625, for four of them: D - S1 falls by 8.0 each time (third order).
    KA - S1 falls by 3.78, 4.13, 5.80 and 4.05 at the last halving (second order; the third of these is still on
    its way), but by 1.36, 4.84, 8.10 and 4.34 at the first, so that two noises do not show an order.  Over the
    square of the noise, KA - S1 is +0.0344, -0.2163, +0.0942 and -0.5424 at the noise 0.1 and
    +0.1623, -0.1452, +0.0107 and -0.4596 at 0.00625 (v1.0.10): at the noise 0.1 it is 0.21, 1.49, 8.8 and 1.18
    times as much.  (v1.0.9 said of all four that KA - S1 is not yet dominated by its second order at the noise 0.1;
    these numbers bear that out for the first and the third only, and for loop B the two values differ by less
    than a fifth.)  What S does is in the parts j and o of the argument long.  (v1.0.8 said here that S - S1 and
    S - KA both fall by 4 to 5 when the noise is halved; for the one pair of noises that it had they fall by 3.80
    and 4.96.)
 g. Turning the holonomy.  Two straight lines (su2thooft_reference.py); the links in the direction 4 on the eight
    columns of the corners of the cubes of line 1 are multiplied by exp(i (phi / 4) n.sigma), n at the angle gamma
    from sigma_3.  Before the turn every phase is 0.  The change of the sum of the list 1 2 3 4 for gamma = pi / 3,
    phi = 0.4, at 4, 8 and 16 intervals: it goes to the link-by-link formula -4 atan(tan(phi / 4) cos gamma), from
    which the three are 3.5e-4, 1.6e-4 and 2.1e-5.  The formula is minus the sum, over the four turned links of a
    column, of the phase of the diagonal element of the link in the basis in which sigma_3 is diagonal; its first
    order is -phi cos gamma.  (Until v1.0.6 only the 8 intervals were computed, and what was left after
    -phi cos gamma was read as neither closed formula; that was the error of the integration.)  Under the same
    turn KA changes by -phi cos gamma (to 1e-9): the third order of the link-by-link formula is not in the cup
    product of the flux vectors; it comes from Eq. (49) on the flat hypercubes.  D changes by the link-by-link
    formula, by its construction.

With the argument long (nothing is asserted there; a number of processes can be given as a second argument,
python3 reference/su2thooftversions_reference.py long 4: with 4 processes the parts h to n took 91 minutes where
they were run, for v1.0.7, and the jobs of the part o 56 minutes, for v1.0.9; the whole was not run again
for v1.0.9, and the lines of the part o are those of a script that calls the same functions; one process was not
timed):
at 8 intervals, all 96 versions on all flat hypercubes, and so S, for loop C with the noise 0.1 and 0.05 and two
more seeds, for loop B, for loop C with every link that is not a link of a hypercube of the loop set to 1, and for
four turns of the holonomy (there only the hypercubes that hold a turned link); then (v1.0.7) loop C with the
noise 0.1 at 4 and at 16 intervals, the list 1 2 3 4 for nine turns at 8 and 16 intervals (four of them at 32 too),
and S for two turns at 16 intervals; then (v1.0.9, the part o) loop C with the noise 0.025 and 0.0125 at 8 and
at 16 intervals.  The numbers of the documents are from these runs:
  loop C, noise 0.1 (seed 20261230), 8 intervals: the 96 sums run from -0.092116 to +0.038526; their mean is
  -0.026818374, the sum of K +0.056190716, S = +0.029372342; S1 = +0.026382430.  With the noise 0.05:
  S - S1 = +0.000786, against +0.002990: the ratio is 3.80, and second order would give 4.  Seeds 1 and 2:
  S - S1 = -0.000765 and -0.000526; loop B: -0.004257.  With the links off the hypercubes of the loop set to 1
  every one of the 96 sums changes by less than 1e-4: the mean minus the list 1 2 3 4 is a function of the links
  of the hypercubes of the loop.
  More intervals: the four means over the 24 lists (the roles 2 and 3 reflected or not) differ by 1.1e-4, 4.0e-5
  and 4.9e-5 at 4, 8 and 16 intervals, and from 8 to 16 intervals each of them moves by less than 5e-6.  The
  difference is not an error of the integration: the 24 lists alone do not do, and the reflections are needed in
  the mean.  S moves by 4e-7 from 8 to 16 intervals.
  The turn at 8 intervals: S changes by -0.399999993 (gamma = 0, phi = 0.4), -0.200313953 and -0.403832808
  (gamma = pi / 3, phi = 0.4 and 0.8), +0.000000022 (gamma = pi / 2).  The two in the middle carry an error of the
  integration of 2e-4: at 16 intervals S changes by -0.200479241 and -0.404017358, against -0.200501252 and
  -0.404040294 of the link-by-link formula, and the list 1 2 3 4 is 2e-6 from the formula at 32 intervals.  After
  the turn the versions differ from one another only by such errors (the standard deviation of the 96 sums is
  1.5e-4 at 8 and 1.7e-5 at 16 intervals); with the noise they differ really.
  Smaller noises (the part o; loop C, seed 20261230): over the square of the noise, S - S1 is 0.2990, 0.3145,
  0.3194, 0.3133 at the noises 0.1, 0.05, 0.025, 0.0125 and S - KA is 0.2646, 0.2132, 0.1835, 0.1599 (8 intervals);
  at 16 intervals S - S1 is 0.2990, 0.3212, 0.3237 and S - KA 0.2646, 0.1853, 0.1703 at 0.1, 0.025, 0.0125.  KA - S1
  over the square of the noise is 0.0344, 0.1013, 0.1359, 0.1534, with steps that halve: it goes to about 0.17.  So
  S - S1 is of second order and KA has about half of it (0.47 at the noise 0.0125), for this loop and seed.  At the
  noise 0.0125 S moves by 1.6e-6 from 8 to 16 intervals and at 0.025 by 1.15e-6; the first is 0.010 in these ratios.

Limits.  One lattice, 4^4; 8 intervals where nothing else is said (a: 16 uniform intervals); three seeds, two loops
with noise; no proof.  That every version is a sum of terms of the cubes is a numerical statement
(su2axes_reference.py, check 4).  K is one covariant choice, and others agree with it for commuting links.  That
the 24 lists alone do not do was seen at 16 intervals for one configuration.  At 8 intervals the numbers of the
turn are 2e-4 off, although there the mean over the versions and the list 1 2 3 4 agree to 3e-5 and the four means
over the 24 lists to 2e-5: such agreement does not measure the error (the 96 sums scatter by 1.5e-4 around a mean
that is itself off; v1.0.7 said here that the versions agree with one another to 4e-5, which they do not).
The link-by-link formula was met for one kind of turn (the same on eight columns, the flux of the line
along one direction everywhere); for turns of 0.8 and 1.2 for each link the list 1 2 3 4 is 1.8e-5 and 6.0e-5 from
it at 32 intervals, and still approaching.  For rough fields a phase near pi makes the mean over the versions
ambiguous (here the phases are below 0.07 with the noise).  The cost is 96 times that of one version.  No closed
formula for S beyond first order in the noise is known: D has none of the second order of S - S1 and KA
about half of it (the part o: one loop, one seed), and formulas that project the links on
a direction of the flux taken site by site from the plaquettes were worse in an exploration (not in this file):
at corners of the hypercubes of the loop where the flux of the loop is weaker than the noise, that direction came
out 1.3 to 1.6 rad from sigma_3.

Run:  python3 reference/su2thooftversions_reference.py      (about 70 seconds)
      python3 reference/su2thooftversions_reference.py long [processes]

Standard library only; floating point, and fractions for c (i).  Prints ALL CHECKS PASSED.
"""
import itertools
import math
import random
import sys
import time

import cubical_reference as cr
import su2abelian_reference as ab
import su2axes_reference as ax
import su2saddle_reference as sad
import su2thooftloops_reference as tl
from su2interpolation_reference import ONE, qexp, qinv, qmul, unit

PI = math.pi
DIRS = (1, 2, 3, 4)
PLANES = list(itertools.combinations(DIRS, 2))
PAIRS = (((1, 2), (3, 4), 1), ((1, 3), (2, 4), -1), ((1, 4), (2, 3), 1))
CORNERS = list(itertools.product((0, 1), repeat=4))
BITS = list(itertools.product((0, 1), repeat=2))
LOOPS = (("octagon", tl.OCTAGON), ("loop A", tl.LOOP_A), ("loop B", tl.LOOP_B), ("loop C", tl.LOOP_C),
         ("rectangle", tl.RECTANGLE))
ROT = {1: 2, 2: 3, 3: 1, 4: 4}            # the rotation (1 2 3): the new direction of each old one
SWAP = {1: 2, 2: 1, 3: 3, 4: 4}
ROT_LIST = (3, 1, 2, 4)                   # the list whose version is the standard one on the copy moved by ROT
BLOCKS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
VERSIONS = [(d, (1, s2, s3, 1)) for s2, s3 in BLOCKS for d in ax.LISTS]
SEED = 20261230
SIZE = 8
COLUMNS = [(e[0], 1 + e[1], 1 + e[2]) for e in itertools.product((0, 1), repeat=3)]
COLUMN_LINKS = [((c[0], c[1], c[2], t), 4) for c in COLUMNS for t in range(4)]
_JOB = {}


def close(x, y, tol=1e-8):
    return abs(x - y) <= tol


# ------------------------------------------------------------ configurations

def setup_of(word, L=4):
    return tl.Setup(L, tl.sheet_of(L, word))


def clean_links(a):
    return {k: qexp(v, (0.0, 0.0, 1.0)) for k, v in a.items()}


def noisy(clean, s, seed):
    """every link multiplied from the left by exp(i s r n.sigma)"""
    rng = random.Random(seed)
    links = {}
    for key in sorted(clean):
        axis = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        links[key] = qmul(qexp(s * rng.uniform(-1, 1), axis), clean[key])
    return links


def noise_z(clean, s, seed):
    """the component along sigma_3 of the exponent of the noise, link by link"""
    rng = random.Random(seed)
    out = {}
    for key in sorted(clean):
        axis = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        out[key] = s * rng.uniform(-1, 1) * axis[2]
    return out


def moved_site(x, perm):
    y = [0] * 4
    for mu in DIRS:
        y[perm[mu] - 1] = x[mu - 1]
    return tuple(y)


def moved_config(setup, links, perm):
    """the configuration in the coordinates y_perm[mu] = x_mu"""
    B = {}
    for (x, (mu, nu)), b in setup.B.items():
        p, q = perm[mu], perm[nu]
        B[(moved_site(x, perm), (min(p, q), max(p, q)))] = b if p < q else -b
    return tl.Setup(setup.L, B), {(moved_site(x, perm), perm[mu]): u for (x, mu), u in links.items()}


def gauged(setup, links, rng):
    g = {x: qexp(rng.uniform(0, PI), unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))) for x in setup.sites}
    return {(x, mu): qmul(qmul(g[x], u), qinv(g[setup.lat.shift(x, [mu])])) for (x, mu), u in links.items()}


def straight():
    """the two straight lines of su2thooft_reference.py"""
    B = {(x, (2, 3)): 1 for x in itertools.product(range(4), repeat=4) if x[0] in (1, 2) and x[1] == 1 and x[2] == 1}
    setup = tl.Setup(4, B)
    return setup, setup.minimum()


def turned(clean, phi, gamma):
    axis = (math.sin(gamma), 0.0, math.cos(gamma))
    links = dict(clean)
    for key in COLUMN_LINKS:
        links[key] = qmul(qexp(phi / 4, axis), clean[key])
    return links


# ------------------------------------------------------- hypercubes and signs

def at(setup, n, y):
    return tuple((p + q) % setup.L for p, q in zip(n, y))


def hypercube_links(setup, n):
    return [(at(setup, n, y), mu) for y in CORNERS for mu in DIRS if not y[mu - 1]]


def cube_plaquettes(setup, x, rest):
    out = []
    for k, mu in enumerate(rest):
        face = rest[:k] + rest[k + 1:]
        out += [(x, face), (setup.lat.shift(x, [mu]), face)]
    return out


def hypercube_plaquettes(setup, n):
    return [(at(setup, n, y), s) for s in PLANES for y in CORNERS if not y[s[0] - 1] and not y[s[1] - 1]]


def loop_cubes(setup, n):
    return [c for c in setup.cubes_of(n) if setup.DB(*c) % 2]


def shared(setup, n):
    """the plaquette that the two cubes of the loop in the hypercube share; None where the loop goes straight through"""
    one, two = loop_cubes(setup, n)
    both = set(cube_plaquettes(setup, *one)) & set(cube_plaquettes(setup, *two))
    return both.pop() if both else None


def signs_with(setup, n, odd):
    """signs on the 32 links of the hypercube at n whose coboundary is B + (1 on the plaquettes of odd), mod 2, by
    the axial rule of Setup.signs; None if the rule leaves a plaquette wrong (then there are none)"""
    def b2(p):
        return (setup.B.get(p, 0) + (p in odd)) % 2

    lam = {}

    def value(y, mu):
        if (y, mu) not in lam:
            later = [nu for nu in DIRS if nu > mu and y[nu - 1]]
            if not later:
                lam[(y, mu)] = 0
            else:
                nu = later[-1]
                y0 = tuple(c - (i == nu - 1) for i, c in enumerate(y))
                y1 = tuple(c + (i == mu - 1) for i, c in enumerate(y0))
                lam[(y, mu)] = (value(y0, mu) + value(y0, nu) + value(y1, nu) + b2((at(setup, n, y0), (mu, nu)))) % 2
        return lam[(y, mu)]

    out = {(at(setup, n, y), mu): value(y, mu) for y in CORNERS for mu in DIRS if not y[mu - 1]}
    for p in hypercube_plaquettes(setup, n):
        if (sum(out[link] for link, _ in setup.boundary(*p)) - b2(p)) % 2:
            return None
    return out


def signed(links, lam):
    return {k: tuple(-t for t in links[k]) if s else links[k] for k, s in lam.items()}


def string_terms(setup, links, n, size, label=None):
    """(W, P) of Eq. (49), uniform grid, on a hypercube where the loop turns: signs with the coboundary B off the
    shared plaquette p*; label = a direction for the second interpolation of p*"""
    p = shared(setup, n)
    local = signed(links, signs_with(setup, n, {p}))
    return sad.saddle_terms(sad.Cached((setup.L,) * 4, local, {} if label is None else {p: label}), n, DIRS, size)


# ----------------------------------------------------------------- the term K

def qlog(q):
    """v with q = exp(i v.sigma), |v| <= pi"""
    norm = math.sqrt(q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
    if norm < 1e-300:
        return (0.0, 0.0, 0.0)
    angle = math.atan2(norm, q[0])
    return tuple(angle * c / norm for c in q[1:])


def twisted_at(setup, links, m, s, corner):
    """the holonomy of the plaquette (m; s) times (-1)^B, based at its corner m + corner"""
    a, b = s
    sh = setup.lat.shift
    h = qmul(qmul(links[(m, a)], links[(sh(m, [a]), b)]), qmul(qinv(links[(sh(m, [b]), a)]), qinv(links[(m, b)])))
    if setup.B.get((m, s), 0) % 2:
        h = tuple(-c for c in h)
    if corner[0]:
        u = links[(m, a)]
        h = qmul(qmul(qinv(u), h), u)
        if corner[1]:
            u = links[(sh(m, [a]), b)]
            h = qmul(qmul(qinv(u), h), u)
    elif corner[1]:
        u = links[(m, b)]
        h = qmul(qmul(qinv(u), h), u)
    return h


def cup_term(setup, links, n):
    """K_h"""
    total = 0.0
    for s, t, sign in PAIRS:
        for inner in BITS:           # where p' sits, in the directions of s: the corner of p
            for outer in BITS:       # where p sits, in the directions of t: the corner of p'
                mp = setup.lat.shift(n, [d for d, bit in zip(t, outer) if bit])
                mq = setup.lat.shift(n, [d for d, bit in zip(s, inner) if bit])
                v = qlog(twisted_at(setup, links, mp, s, inner))
                w = qlog(twisted_at(setup, links, mq, t, outer))
                total += sign * sum(x * y for x, y in zip(v, w))
    return total / (16 * PI)


def cup_sum(setup, links, sites=None):
    return sum(cup_term(setup, links, n) for n in (setup.others if sites is None else sites))


# --------------------------------------------------------------- the versions

def mini_field(setup, links, n):
    """the 32 links of the flat hypercube at n, with the signs of Setup.signs, as the hypercube at the origin of 2^4"""
    lam = setup.signs(n)
    out = {}
    for y in CORNERS:
        for mu in DIRS:
            if y[mu - 1]:
                out[(y, mu)] = ONE
            else:
                key = (at(setup, n, y), mu)
                out[(y, mu)] = tuple(-t for t in links[key]) if lam[key] else links[key]
    return sad.Cached(ax.DIMS, out, {})


def versions_at(setup, links, n, size, versions=VERSIONS):
    """det x Eq. (49) on the flat hypercube at n for each version"""
    field, phase = mini_field(setup, links, n), ax.best(size)
    return [ax.version(field, ax.ORIGIN, g, phase) for g in versions]


def list_sum(setup, links, d, size, sites=None):
    return sum(versions_at(setup, links, n, size, [(d, ax.PLAIN)])[0] for n in (setup.flat if sites is None else sites))


def _work(i):
    return i, versions_at(_JOB["setup"], _JOB["links"], _JOB["sites"][i], _JOB["size"], _JOB["versions"])


def all_versions(setup, links, size, processes=1, only=None, versions=VERSIONS):
    """for every flat hypercube the 96 versions (or those given); only = the indices of the flat hypercubes to
    compute (the others get zeros)"""
    _JOB.update(setup=setup, links=links, size=size, sites=list(setup.flat), versions=versions)
    todo = list(range(len(setup.flat))) if only is None else list(only)
    pool = None
    if processes > 1:
        try:
            import multiprocessing
            pool = multiprocessing.get_context("fork").Pool(processes)
        except (ImportError, ValueError, OSError):
            pool = None
    if pool is None:
        table = dict(_work(i) for i in todo)
    else:
        with pool:
            table = dict(pool.imap_unordered(_work, todo, chunksize=2))
    return [table.get(i, [0.0] * len(versions)) for i in range(len(setup.flat))]


def summary(table):
    """the 96 sums over the flat hypercubes, and the four means over the 24 lists"""
    sums = [sum(row[j] for row in table) for j in range(len(VERSIONS))]
    return sums, [sum(sums[24 * k:24 * k + 24]) / 24 for k in range(4)]


def candidate(setup, links, size, processes, only=None, base=None):
    table = all_versions(setup, links, size, processes, only)
    if base is not None:
        done = set(only)
        table = [row if i in done else base[i] for i, row in enumerate(table)]
    sums, blocks = summary(table)
    mean = sum(sums) / len(sums)
    k = cup_sum(setup, links)
    return {"table": table, "sums": sums, "blocks": blocks, "plain": sums[0], "mean": mean, "K": k, "S": mean + k,
            "largest": max(abs(v) for row in table for v in row),
            "deviation": math.sqrt(sum((v - mean) ** 2 for v in sums) / len(sums))}


def link_by_link(phi, gamma):
    """minus the sum over the four turned links of a column of the phase of cos(phi / 4) + i sin(phi / 4) cos(gamma),
    the diagonal element of the link"""
    return -4 * math.atan2(math.sin(phi / 4) * math.cos(gamma), math.cos(phi / 4))


def first_order(setup, alpha):
    """S1"""
    return setup.constant()[2] + sum(setup.pushed(alpha, eps) for eps in tl.EPS) / 16


def diagonal(links, a):
    """link by link, the phase of the diagonal element u0 + i u3 of the link (the basis of sigma_3) minus a"""
    return {k: math.atan2(u[3] * math.cos(a[k]) - u[0] * math.sin(a[k]), u[0] * math.cos(a[k]) + u[3] * math.sin(a[k]))
            for k, u in links.items()}


def tube_links(setup):
    return {link for n in setup.others for link in hypercube_links(setup, n)}


def holding(setup, keep):
    """the indices of the flat hypercubes that hold one of the links of keep"""
    return [i for i, n in enumerate(setup.flat) if any(link in keep for link in hypercube_links(setup, n))]


def phi_of(setup, table, n):
    f = cr.Cochain(setup.lat, 2, lambda x, s: table[(x, s)])
    return (ab.mean_cup(f)(n, DIRS) - cr.delta(ab.middle(f))(n, DIRS)) / (2 * PI)


def moved_angles(a, perm):
    return {(moved_site(x, perm), perm[mu]): v for (x, mu), v in a.items()}


# --------------------------------------------- long: more intervals (v1.0.7)

TURNS = (("pi / 6", PI / 6, 0.4), ("pi / 4", PI / 4, 0.4), ("5 pi / 12", 5 * PI / 12, 0.4), ("pi / 3", PI / 3, 0.1),
         ("pi / 3", PI / 3, 0.4), ("pi / 3", PI / 3, 0.8), ("pi / 3", PI / 3, 1.6), ("pi / 3", PI / 3, 3.2),
         ("pi / 3", PI / 3, 4.8))
FINEST = (0.4, 0.8, 3.2, 4.8)             # the turns about pi / 3 that are computed at 32 intervals too


SMALL = (0.025, 0.0125)                   # the smaller noises of the part o
SMALL_JOBS = ((0.025, SIZE), (0.0125, SIZE), (0.0125, 4), (0.0125, 16), (0.025, 16))


def small_lines(setup, clean, got, times):
    """o: the lines; got[(noise, intervals)] is the result of candidate, times[(noise, intervals)] the clock when it
    was done"""
    noises = (0.1, 0.05) + SMALL
    s1 = {s: first_order(setup, noise_z(clean, s, SEED)) for s in noises}
    ka = {s: cup_sum(setup, noisy(clean, s, SEED), setup.sites) for s in noises}

    def over(s, size):
        return (got[(s, size)]["S"] - s1[s]) / s ** 2, (got[(s, size)]["S"] - ka[s]) / s ** 2

    def falls(values):
        return ", ".join("%.2f" % (x / y) for x, y in zip(values, values[1:]))

    print("o. smaller noises: loop C, seed %d.  S1 and KA are formulas; S - S1, S - KA and KA - S1 are given over the "
          "square of the noise too" % SEED)
    for s in noises:
        big = got[(s, SIZE)]["S"]
        print("   noise %.4f, %d intervals: S = %+.9f, S1 = %+.9f, KA = %+.9f; S - S1 = %+.3e, S - KA = %+.3e, KA - S1 = "
              "%+.3e; over the square of the noise %+.4f, %+.4f, %+.4f%s"
              % ((s, SIZE, big, s1[s], ka[s], big - s1[s], big - ka[s], ka[s] - s1[s]) + over(s, SIZE)
                 + ((ka[s] - s1[s]) / s ** 2, times.get((s, SIZE), ""))))
    print("   halving the noise, from %s, divides S - S1 by %s, S - KA by %s and KA - S1 by %s (%d intervals)"
          % (" to ".join("%g" % s for s in noises), falls([got[(s, SIZE)]["S"] - s1[s] for s in noises]),
             falls([got[(s, SIZE)]["S"] - ka[s] for s in noises]), falls([ka[s] - s1[s] for s in noises]), SIZE))
    for s, size in ((0.1, 16), (0.025, 16), (0.0125, 16), (0.0125, 4)):
        if (s, size) in got:
            print("   noise %.4f, %2d intervals: S = %+.9f, %+.2e from %d intervals; S - S1 and S - KA over the square of "
                  "the noise %+.4f, %+.4f%s"
                  % ((s, size, got[(s, size)]["S"], got[(s, size)]["S"] - got[(s, SIZE)]["S"], SIZE) + over(s, size)
                     + (times.get((s, size), ""),)))
    if all((s, 16) in got for s in SMALL):
        print("   at 16 intervals, halving the noise from %g to %g divides S - S1 by %.2f and S - KA by %.2f; the four "
              "means over the 24 lists differ by %s at %d intervals and by %s at 16; the largest phase is %s"
              % (SMALL[0], SMALL[1],
                 (got[(SMALL[0], 16)]["S"] - s1[SMALL[0]]) / (got[(SMALL[1], 16)]["S"] - s1[SMALL[1]]),
                 (got[(SMALL[0], 16)]["S"] - ka[SMALL[0]]) / (got[(SMALL[1], 16)]["S"] - ka[SMALL[1]]),
                 ", ".join("%.1e" % (max(got[(s, SIZE)]["blocks"]) - min(got[(s, SIZE)]["blocks"])) for s in SMALL), SIZE,
                 ", ".join("%.1e" % (max(got[(s, 16)]["blocks"]) - min(got[(s, 16)]["blocks"])) for s in SMALL),
                 ", ".join("%.4f" % got[(s, SIZE)]["largest"] for s in SMALL)))
    sys.stdout.flush()


def long_small(setup, clean, got, processes, clock):
    """o: loop C at smaller noises; got holds the results at the noises 0.1 and 0.05 (and 0.1 at 16 intervals)"""
    times = {}
    for s, size in SMALL_JOBS:
        got[(s, size)] = candidate(setup, noisy(clean, s, SEED), size, processes)
        times[(s, size)] = "   [%s]" % clock()
    small_lines(setup, clean, got, times)


def long_intervals(setup, links, coarse, first, processes, clock, sizes=(4, 16)):
    """l: loop C with the noise at other numbers of intervals; coarse is the result at SIZE intervals"""
    def line(size, res):
        b = res["blocks"]
        print("   %2d intervals: the four means %s; they differ by %.2e; the mean over the 96 %+.9f; S = %+.9f; "
              "S - S1 = %+.6f; the list 1 2 3 4 %+.9f   [%s]"
              % (size, ", ".join("%+.9f" % v for v in b), max(b) - min(b), res["mean"], res["S"], res["S"] - first,
                 res["plain"], clock()))
        sys.stdout.flush()

    print("l. more intervals: loop C, the noise 0.1 (seed %d); the four means over the 24 lists (the roles 2 and 3: "
          "++, +-, -+, --)" % SEED)
    line(SIZE, coarse)
    fine = coarse
    for size in sizes:
        fine = candidate(setup, links, size, processes)
        line(size, fine)
    b = fine["blocks"]
    steps = [x - y for x, y in zip(fine["sums"], coarse["sums"])]
    print("   from %d to %d intervals the four means move by %s, the mean over the 96 by %+.2e, the 96 sums by %+.2e "
          "to %+.2e; at %d intervals the reflection of the role 2 moves the mean over the 24 lists by %+.2e, that of "
          "the role 3 by %+.2e, both by %+.2e"
          % (SIZE, sizes[-1], ", ".join("%+.2e" % (x - y) for x, y in zip(b, coarse["blocks"])),
             fine["mean"] - coarse["mean"], min(steps), max(steps), sizes[-1], b[2] - b[0], b[1] - b[0], b[3] - b[0]))
    sys.stdout.flush()
    return fine


def long_turns(setup_s, clean_s, todo, processes, clock, turns=TURNS, sizes=(SIZE, 16), finest=32):
    """m: the change of the sum of the list 1 2 3 4 under a turn, minus the link-by-link formula"""
    print("m. the turn, the list 1 2 3 4 alone: its change minus the link-by-link formula "
          "-4 atan2(sin(phi / 4) cos gamma, cos(phi / 4))")
    for label, gamma, phi in turns:
        after = turned(clean_s, phi, gamma)
        formula = link_by_link(phi, gamma)
        parts = []
        for size in tuple(sizes) + ((finest,) if label == "pi / 3" and phi in FINEST else ()):
            table = all_versions(setup_s, after, size, processes, only=todo, versions=[(DIRS, ax.PLAIN)])
            parts.append("%d intervals %+.2e" % (size, sum(row[0] for row in table) - formula))
        print("   gamma = %s, phi = %.1f (%.3f for each link): the formula %+.9f; the change minus it: %s   [%s]"
              % (label, phi, phi / 4, formula, ", ".join(parts), clock()))
        sys.stdout.flush()


def long_turned(setup_s, clean_s, todo, kept, before, processes, clock, pairs=(("pi / 3", PI / 3, 0.4), ("pi / 3", PI / 3, 0.8)),
                size=16):
    """n: S after a turn at more intervals; kept holds the results at SIZE intervals"""
    print("n. the turn, all 96 versions, at %d intervals against %d:" % (size, SIZE))
    for label, gamma, phi in pairs:
        res = candidate(setup_s, turned(clean_s, phi, gamma), size, processes, only=todo)
        old = kept[(label, phi)]
        formula = link_by_link(phi, gamma)
        print("   gamma = %s, phi = %.1f: the change of S %+.9f (%d intervals: %+.9f); link by link %+.9f; S minus it "
              "%+.2e (%+.2e); the list 1 2 3 4 minus S %+.2e (%+.2e); the four means differ by %.1e (%.1e); the "
              "standard deviation of the 96 sums %.2e (%.2e)   [%s]"
              % (label, phi, res["S"] - before["S"], SIZE, old["S"] - before["S"], formula,
                 res["S"] - before["S"] - formula, old["S"] - before["S"] - formula, res["plain"] - res["S"],
                 old["plain"] - old["S"], max(res["blocks"]) - min(res["blocks"]),
                 max(old["blocks"]) - min(old["blocks"]), res["deviation"], old["deviation"], clock()))
        sys.stdout.flush()


# ------------------------------------------------------------------ checks

def main(long_run, processes):
    t_start = time.time()
    setup = setup_of(tl.LOOP_C)
    a = setup.minimum()
    clean = clean_links(a)
    links = noisy(clean, 0.1, SEED)
    kdir = unit((0.3, -0.5, 0.8))

    # a. which cubes Eq. (49) uses
    n = (1, 2, 2, 2)
    star = shared(setup, n)
    assert sorted(loop_cubes(setup, n)) == [((1, 2, 2, 2), (1, 2, 3)), ((1, 2, 2, 2), (1, 3, 4))] and star == (n, (1, 3))
    w0, p0 = string_terms(setup, clean, n, 16)
    w1, p1 = string_terms(setup, links, n, 16)
    w2, p2 = string_terms(setup, links, n, 16, kdir)
    assert abs(w0) < 1e-9 and close(p0, -0.005661567) and close(w1, 0.000203357) and close(p1, -0.007508040)
    assert abs(p2 - p1) < 1e-12 and close(sad.wrap(w2 - w1), -0.197159, 1e-6)
    print("a. loop C on 4^4, the hypercube %s: its two cubes of the loop share the plaquette (n; 1 3) = p*; signs with "
          "the coboundary B off p*, 16 intervals" % (n,))
    print("   commuting links: |W| < 1e-9, P = %+.9f; the noise 0.1 (seed %d): W = %+.9f, P = %+.9f"
          % (p0, SEED, w1, p1))
    print("   the same with p* interpolated in the second way: the change of P is below 1e-12, that of W is %+.6f"
          % sad.wrap(w2 - w1))
    flat = (1, 2, 2, 0)
    assert flat in setup.flat
    local = signed(links, setup.signs(flat))
    w3, p3 = sad.saddle_terms(sad.Cached((4,) * 4, local, {}), flat, DIRS, 16)
    w4, p4 = sad.saddle_terms(sad.Cached((4,) * 4, local, {(flat, (1, 3)): kdir}), flat, DIRS, 16)
    assert abs(p4 - p3) < 1e-12 and close(sad.wrap(w4 - w3), -0.062627, 1e-6) and close(w3, -0.000013921)
    print("   the flat hypercube %s with the noise: W = %+.9f, P = %+.9f; with (n; 1 3) in the second way the change "
          "of P is below 1e-12, that of W is %+.6f" % (flat, w3, p3, sad.wrap(w4 - w3)))

    # b. where the loop turns, and where it goes straight through
    print("b. hypercubes of the loop (turning, straight); signs off one plaquette, and off a pair of plaquettes")
    want = {"octagon": (8, 0), "loop A": (8, 0), "loop B": (10, 2), "loop C": (8, 0), "rectangle": (4, 4)}
    for name, word in LOOPS:
        st = setup_of(word)
        turning = straight_count = found = single = pairs = 0
        for m in st.others:
            assert len(loop_cubes(st, m)) == 2
            p = shared(st, m)
            plaqs = hypercube_plaquettes(st, m)
            good = [q for q in plaqs if signs_with(st, m, {q}) is not None]
            if p is None:
                straight_count += 1
                single += len(good)
                pairs += sum(signs_with(st, m, {q, r}) is not None for q, r in itertools.combinations(plaqs, 2))
            else:
                turning += 1
                found += good == [p]
        assert (turning, straight_count) == want[name] and found == turning and single == 0 and pairs == 6 * straight_count
        print("   %-9s (%2d, %d): off the shared plaquette alone in %2d; where straight, off no single plaquette, "
              "and off %2d pairs" % (name, turning, straight_count, found, pairs))

    # c. commuting links
    def mean_roles(ang):
        return sum(cr.perm_sign(tuple(d)) * ab.role_formula(ang, ax.ORIGIN, d) for d in ax.LISTS) / 24

    def mean_closed(ang):
        return sum(ax.signature(d) * ax.closed_form(ang, ax.ORIGIN, d) for d in ax.LISTS) / 24

    def multilinear(ang):
        return ax.multilinear(ang, ax.ORIGIN)

    def plain(ang):
        return ax.closed_form(ang, ax.ORIGIN, DIRS)

    forms = (ab.identity(mean_roles, multilinear), ab.identity(mean_closed, multilinear), ab.identity(plain, multilinear))
    assert forms == (True, True, False)
    print("c. commuting links, as quadratic forms in the 32 links (fractions): the mean over the 24 lists of sign x "
          "Eq. (49) is the multilinear form: %s (from the formula with dM) and %s (from the closed form); the list "
          "1 2 3 4 alone: %s" % forms)
    values = {}
    for name, word in (("loop C", tl.LOOP_C), ("loop B", tl.LOOP_B)):
        st = setup if name == "loop C" else setup_of(word)
        b = a if name == "loop C" else st.minimum()
        f = st.flux(b)
        table = {p: f(*p) for p in st.plaqs}
        worst = 0.0
        for m in st.others[:2] + st.flat[:2]:
            base = phi_of(st, table, m)
            for p in hypercube_plaquettes(st, m):
                up, down = dict(table), dict(table)
                up[p] += PI
                down[p] -= PI
                worst = max(worst, abs(phi_of(st, up, m) + phi_of(st, down, m) - 2 * base))
        assert worst < 1e-12
        res = st.parts(b)
        turned_setup, _ = moved_config(st, clean_links(b), ROT)
        res_turned = turned_setup.parts(moved_angles(b, ROT))
        assert close(res["W"] - res["Cnf"], res_turned["W"] - res_turned["Cnf"], 1e-9) and close(res["W"], PI / 256, 1e-9)
        values[name] = (res, res_turned)
        print("   %s: Phi_h(f + pi e_p) + Phi_h(f - pi e_p) = 2 Phi_h(f) on 4 hypercubes x 24 plaquettes (1e-12); "
              "W - Cnf = %+.9f, and for the copy rotated by (1 2 3) the same (1e-9); F = %+.9f and %+.9f"
              % (name, res["W"] - res["Cnf"], res["F"], res_turned["F"]))
    res_c = values["loop C"][0]
    assert close(res_c["W"] - res_c["Cnf"], -0.038936267) and close(res_c["F"], -0.045238737)
    assert close(values["loop C"][1]["F"], -0.064447737) and close(values["loop B"][0]["W"] - values["loop B"][0]["Cnf"], 0.002611389)

    # d. the term K
    mean = ab.mean_cup(setup.flux(a))
    worst = max(abs(cup_term(setup, clean, m) - mean(m, DIRS) / (2 * PI)) for m in setup.sites)
    k_loop, k_all = cup_sum(setup, clean), cup_sum(setup, clean, setup.sites)
    assert worst < 1e-12 and close(k_loop, res_c["Cnf"], 1e-9) and close(k_all, PI / 256, 1e-9)
    print("d. K_h for commuting links: the mean cup product over 2 pi on all 256 hypercubes (1e-12); the sum over the 8 "
          "of the loop %+.9f (Cnf), over all 256 %+.9f (pi / 256)" % (k_loop, k_all))
    k_noise = {}
    for s in (0.05, 0.1, 0.2):
        field = links if s == 0.1 else noisy(clean, s, SEED)
        k = cup_sum(setup, field)
        rot_setup, rot_links = moved_config(setup, field, ROT)
        swap_setup, swap_links = moved_config(setup, field, SWAP)
        assert abs(cup_sum(setup, gauged(setup, field, random.Random(7))) - k) < 1e-12
        assert abs(cup_sum(rot_setup, rot_links) - k) < 1e-12 and abs(cup_sum(swap_setup, swap_links) + k) < 1e-12
        k_noise[s] = k
    assert close(k_noise[0.05], 0.052643488) and close(k_noise[0.1], 0.056190716) and close(k_noise[0.2], 0.068720249)
    print("   with the noise 0.05, 0.1, 0.2 the sum of K over the loop is %+.9f, %+.9f, %+.9f; unchanged by a random "
          "SU(2) gauge transformation and by the rotation (1 2 3), and with the other sign after the exchange of 1 and "
          "2 (1e-12)" % (k_noise[0.05], k_noise[0.1], k_noise[0.2]))

    # e. the versions, with the noise 0.1
    vals = versions_at(setup, links, flat, SIZE)
    phase = ax.best(SIZE)
    field = mini_field(setup, links, flat)
    rows = []
    for d in ((1, 2, 3, 4), (3, 1, 2, 4), (2, 4, 1, 3)):
        base = ax.version(field, ax.ORIGIN, (d, (1, 1, 1, 1)), phase)
        r1 = ax.version(field, ax.ORIGIN, (d, (-1, 1, 1, 1)), phase)
        r4 = ax.version(field, ax.ORIGIN, (d, (1, 1, 1, -1)), phase)
        r2 = ax.version(field, ax.ORIGIN, (d, (1, -1, 1, 1)), phase)
        assert abs(r1 - base) < 1e-12 and abs(r4 - base) < 1e-6 and abs(r2 - base) > 1e-4
        rows.append((base, r2 - base))
    assert close(vals[0], rows[0][0], 1e-12) and close(vals[0], setup.phase(links, flat, SIZE), 1e-12)
    assert close(vals[0], -0.002553809) and close(sum(vals) / 96, -0.000639292) and close(min(vals), -0.005990, 1e-6)
    print("e. the noise 0.1, %d intervals.  The flat hypercube %s: the list 1 2 3 4 gives %+.9f; the 96 versions run "
          "from %+.6f to %+.6f, mean %+.9f" % (SIZE, flat, vals[0], min(vals), max(vals), sum(vals) / 96))
    print("   the lists 1 2 3 4, 3 1 2 4, 2 4 1 3: the reflection of the role 1 changes less than 1e-12, of the role 4 "
          "less than 1e-6, of the role 2 by %+.6f, %+.6f, %+.6f" % tuple(r[1] for r in rows))
    f_plain, f_rot = list_sum(setup, links, DIRS, SIZE), list_sum(setup, links, ROT_LIST, SIZE)
    rot_setup, rot_links = moved_config(setup, links, ROT)
    image = moved_site(flat, ROT)
    assert close(versions_at(setup, links, flat, SIZE, [(ROT_LIST, ax.PLAIN)])[0], rot_setup.phase(rot_links, image, SIZE), 1e-12)
    assert close(f_plain, 0.000181985) and close(f_rot, -0.054945989)
    print("   the sum over the 248 flat hypercubes: the list 1 2 3 4 %+.9f; the list 3 1 2 4 (the copy rotated by "
          "(1 2 3)) %+.9f" % (f_plain, f_rot))

    # f. the first order S1
    alpha = noise_z(clean, 0.1, SEED)
    w_formula = setup.parts({k: a[k] + alpha[k] for k in a})["W"]
    s1 = {("loop C", 0.1, SEED): first_order(setup, alpha)}
    assert abs(w_formula - s1[("loop C", 0.1, SEED)]) < 1e-11
    for s, seed in ((0.05, SEED), (0.1, 1), (0.1, 2)):
        s1[("loop C", s, seed)] = first_order(setup, noise_z(clean, s, seed))
    setup_b = setup_of(tl.LOOP_B)
    a_b = setup_b.minimum()
    clean_b = clean_links(a_b)
    s1[("loop B", 0.1, SEED)] = first_order(setup_b, noise_z(clean_b, 0.1, SEED))
    wanted = {("loop C", 0.1, SEED): 0.026382430, ("loop C", 0.05, SEED): 0.019327138, ("loop C", 0.1, 1): 0.056215830,
              ("loop C", 0.1, 2): 0.007004814, ("loop B", 0.1, SEED): -0.037278072}
    assert all(close(s1[key], wanted[key]) for key in wanted)
    print("f. S1: for the noise along sigma_3 alone it is W of the formula (1e-11).  Loop C: %+.9f (noise 0.1), %+.9f "
          "(0.05), %+.9f and %+.9f (0.1, seeds 1 and 2); loop B: %+.9f (0.1)"
          % (s1[("loop C", 0.1, SEED)], s1[("loop C", 0.05, SEED)], s1[("loop C", 0.1, 1)], s1[("loop C", 0.1, 2)],
             s1[("loop B", 0.1, SEED)]))
    five = (("loop C", 0.1, SEED), ("loop C", 0.05, SEED), ("loop C", 0.1, 1), ("loop C", 0.1, 2), ("loop B", 0.1, SEED))
    other = []
    for name, s, seed in five:
        st, cl, ang = (setup, clean, a) if name == "loop C" else (setup_b, clean_b, a_b)
        field = noisy(cl, s, seed)
        other.append((first_order(st, diagonal(field, ang)) - s1[(name, s, seed)], cup_sum(st, field, st.sites) - s1[(name, s, seed)]))
    wanted_d = (1.85e-05, 2.31e-06, 3.57e-05, 3.69e-06, -2.10e-05)
    wanted_k = (0.000344, 0.000253, -0.002163, 0.000942, -0.005424)
    assert all(abs(d - w) < 1e-7 for (d, _), w in zip(other, wanted_d)) and all(close(k, w, 1e-6) for (_, k), w in zip(other, wanted_k))
    print("   two other formulas, minus S1, for the same five: D, with the phase of the diagonal element of the noise "
          "factor in place of the component of its exponent, %s; KA, the sum of K over all 256 hypercubes, %s"
          % (", ".join("%+.2e" % d for d, _ in other), ", ".join("%+.9f" % k for _, k in other)))
    falls, over = [], []
    for name, seed in (("loop C", SEED), ("loop C", 1), ("loop C", 2), ("loop B", SEED)):
        st, cl, ang = (setup, clean, a) if name == "loop C" else (setup_b, clean_b, a_b)
        d_s, k_s = [], []
        for s in (0.1, 0.05, 0.025, 0.0125, 0.00625):
            base, field = first_order(st, noise_z(cl, s, seed)), noisy(cl, s, seed)
            d_s.append(first_order(st, diagonal(field, ang)) - base)
            k_s.append(cup_sum(st, field, st.sites) - base)
        falls.append(([x / y for x, y in zip(d_s, d_s[1:])], [x / y for x, y in zip(k_s, k_s[1:])]))
        over.append((k_s[0] / 0.1 ** 2, k_s[-1] / 0.00625 ** 2))
    wanted_falls = ((1.36, 2.98, 3.54, 3.78), (4.84, 4.48, 4.26, 4.13), (8.10, 7.33, 6.57, 5.80), (4.34, 4.19, 4.10, 4.05))
    assert all(abs(x - 8) < 0.03 for d_f, _ in falls for x in d_f)
    assert all(abs(x - w) < 0.006 for (_, k_f), ws in zip(falls, wanted_falls) for x, w in zip(k_f, ws))
    print("   the noise halved four times, from 0.1 to 0.00625 (loop C with the seeds %d, 1, 2; loop B): each time "
          "D - S1 falls by %.2f to %.2f, and KA - S1 by %s"
          % (SEED, min(x for d_f, _ in falls for x in d_f), max(x for d_f, _ in falls for x in d_f),
             "; ".join(", ".join("%.2f" % x for x in k_f) for _, k_f in falls)))
    wanted_over = ((0.0344, 0.1623), (-0.2163, -0.1452), (0.0942, 0.0107), (-0.5424, -0.4596))
    assert all(abs(x - w) < 6e-5 for pair, ws in zip(over, wanted_over) for x, w in zip(pair, ws))
    print("   KA - S1 over the square of the noise, at the noise 0.1 and at 0.00625, for the same four: %s"
          % "; ".join("%+.4f and %+.4f" % pair for pair in over))

    # g. turning the holonomy
    setup_s, a_s = straight()
    clean_s = clean_links(a_s)
    parts_s = setup_s.parts(a_s)
    todo = holding(setup_s, set(COLUMN_LINKS))
    sites = [setup_s.flat[i] for i in todo]
    assert len(setup_s.flat) == 248 and len(todo) == 104 and max(abs(v) for v in parts_s["phi"].values()) < 1e-12
    assert abs(parts_s["W"]) < 1e-12 and abs(cup_sum(setup_s, clean_s)) < 1e-12
    gamma, phi = PI / 3, 0.4
    after = turned(clean_s, phi, gamma)
    change = {size: list_sum(setup_s, after, DIRS, size, sites) for size in (4, SIZE, 16)}
    formula = link_by_link(phi, gamma)
    whole = -math.atan2(math.sin(phi) * math.cos(gamma), math.cos(phi))
    assert close(formula, -4 * math.atan(math.tan(phi / 4) * math.cos(gamma)), 1e-15)
    assert close(change[4], -0.200155177) and close(change[SIZE], -0.200342929) and close(change[16], -0.200480649)
    assert 0 < change[16] - formula < 3e-5 < change[SIZE] - formula < change[4] - formula
    assert abs(cup_sum(setup_s, after)) < 1e-12
    print("g. two straight lines: before the turn every phase of the formula, W and K are 0 (1e-12); 104 of the 248 "
          "flat hypercubes hold a turned link")
    print("   gamma = pi / 3, phi = 0.4: the sum of the list 1 2 3 4 changes by %+.9f, %+.9f, %+.9f at 4, 8, 16 "
          "intervals; link by link, -4 atan(tan(phi / 4) cos gamma) = %+.9f, and the three are %+.6f, %+.6f, %+.6f "
          "from it; -phi cos gamma = %+.9f; the whole holonomy, -atan2(sin phi cos gamma, cos phi) = %+.9f; K stays 0 "
          "(1e-12)" % (change[4], change[SIZE], change[16], formula, change[4] - formula, change[SIZE] - formula,
                       change[16] - formula, -phi * math.cos(gamma), whole))
    k_turn = cup_sum(setup_s, after, setup_s.sites) - cup_sum(setup_s, clean_s, setup_s.sites)
    d_turn = first_order(setup_s, diagonal(after, a_s)) - first_order(setup_s, diagonal(clean_s, a_s))
    assert abs(k_turn + phi * math.cos(gamma)) < 1e-9 and abs(d_turn - formula) < 1e-12
    print("   the same turn in the two other formulas: KA changes by %+.6f, which is -phi cos gamma (1e-9) and not the "
          "link-by-link formula; D changes by the link-by-link formula (1e-12)" % k_turn)
    print("ALL CHECKS PASSED")
    if not long_run:
        return

    # ---------------------------------------------------------------- long
    def clock():
        return "%.0f s" % (time.time() - t_start)

    print("long: all 96 versions on all flat hypercubes, %d intervals (l, m, n, o: other numbers of intervals too), %d "
          "process%s; nothing is asserted below"
          % (SIZE, processes, "" if processes == 1 else "es"))
    sys.stdout.flush()
    whole_c = candidate(setup, links, SIZE, processes)
    sums, blocks = whole_c["sums"], whole_c["blocks"]
    spread = math.sqrt(sum((v - whole_c["mean"]) ** 2 for v in sums) / len(sums))
    first = s1[("loop C", 0.1, SEED)]
    print("h. loop C, the noise 0.1 (seed %d): the 96 sums run from %+.6f to %+.6f (standard deviation %.6f); the "
          "list 1 2 3 4 %+.9f, the list 3 1 2 4 %+.9f, the list 2 1 3 4 %+.9f"
          % (SEED, min(sums), max(sums), spread, sums[0], sums[ax.LISTS.index(ROT_LIST)], sums[ax.LISTS.index((2, 1, 3, 4))]))
    print("   the four means over the 24 lists (the roles 2 and 3: ++, +-, -+, --): %s; they differ by %.1e at most"
          % (", ".join("%+.9f" % b for b in blocks), max(blocks) - min(blocks)))
    print("   the mean over the 96 %+.9f; the sum of K %+.9f; S = %+.9f; S1 = %+.9f; S - S1 = %+.6f; (the mean minus "
          "the list 1 2 3 4) + K = %+.9f; the largest phase %.4f   [%s]"
          % (whole_c["mean"], whole_c["K"], whole_c["S"], first, whole_c["S"] - first,
             whole_c["mean"] - whole_c["plain"] + whole_c["K"], whole_c["largest"], clock()))
    sys.stdout.flush()
    keep = tube_links(setup)
    cut = {k: (u if k in keep else ONE) for k, u in links.items()}
    touch = holding(setup, keep)
    cut_c = candidate(setup, cut, SIZE, processes, only=touch)
    changes = [x - y for x, y in zip(cut_c["sums"], sums)]
    print("i. %d of the %d links are links of the 8 hypercubes of the loop; %d of the 248 flat hypercubes hold one.  "
          "With every other link set to 1: the 96 sums change by %+.2e to %+.2e, their mean by %+.2e, the list "
          "1 2 3 4 by %+.2e; K is the same   [%s]"
          % (len(keep), len(links), len(touch), min(changes), max(changes), cut_c["mean"] - whole_c["mean"],
             cut_c["plain"] - whole_c["plain"], clock()))
    sys.stdout.flush()
    got = {(0.1, SIZE): whole_c}
    print("j. S against S1:")
    print("   loop C, 0.10, seed %d: S = %+.9f, S1 = %+.9f, S - S1 = %+.6f" % (SEED, whole_c["S"], first, whole_c["S"] - first))
    for name, st, cl, s, seed in (("loop C", setup, clean, 0.05, SEED), ("loop C", setup, clean, 0.1, 1),
                                  ("loop C", setup, clean, 0.1, 2), ("loop B", setup_b, clean_b, 0.1, SEED)):
        res = candidate(st, noisy(cl, s, seed), SIZE, processes)
        print("   %s, %.2f, seed %d: S = %+.9f (the mean %+.9f, K %+.9f), S1 = %+.9f, S - S1 = %+.6f; the four means "
              "differ by %.1e; the largest phase %.4f   [%s]"
              % (name, s, seed, res["S"], res["mean"], res["K"], s1[(name, s, seed)], res["S"] - s1[(name, s, seed)],
                 max(res["blocks"]) - min(res["blocks"]), res["largest"], clock()))
        sys.stdout.flush()
        if name == "loop C" and seed == SEED:
            got[(s, SIZE)] = res
    before = candidate(setup_s, clean_s, SIZE, processes, only=todo)
    print("k. the turn of the holonomy (the %d hypercubes that hold a turned link; the others do not change): before "
          "the turn the largest phase is %.1e and S = %+.9f   [%s]" % (len(todo), before["largest"], before["S"], clock()))
    kept = {}
    for label, gamma, phi in (("0", 0.0, 0.4), ("pi / 3", PI / 3, 0.4), ("pi / 3", PI / 3, 0.8), ("pi / 2", PI / 2, 0.4)):
        res = candidate(setup_s, turned(clean_s, phi, gamma), SIZE, processes, only=todo)
        kept[(label, phi)] = res
        c = math.cos(gamma)
        print("   gamma = %s, phi = %.1f: the change of S %+.9f (of the list 1 2 3 4 %+.9f, of K %+.1e); "
              "-phi cos gamma %+.9f; link by link %+.9f; the whole holonomy %+.9f; the four means differ by %.1e   [%s]"
              % (label, phi, res["S"] - before["S"], res["plain"] - before["plain"], res["K"] - before["K"], -phi * c,
                 -4 * math.atan(math.tan(phi / 4) * c), -math.atan2(math.sin(phi) * c, math.cos(phi)),
                 max(res["blocks"]) - min(res["blocks"]), clock()))
        sys.stdout.flush()
    got[(0.1, 16)] = long_intervals(setup, links, whole_c, first, processes, clock)
    long_turns(setup_s, clean_s, todo, processes, clock)
    long_turned(setup_s, clean_s, todo, kept, before, processes, clock)
    long_small(setup, clean, got, processes, clock)
    print("long: done")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long", int(sys.argv[2]) if len(sys.argv) > 2 else 1)
