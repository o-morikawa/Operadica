"""
Reference for what the conditions of Zhang and Chen, arXiv:2411.07195
(version 4), on the weights W2, W3 and on |nu_c| do to the weight of a link
field once the variables beyond the links are summed: the two ways xi of a
plaquette and its direction k, the angle of every cube, the integer of every
hypercube (Eqs. (4), (7)-(16)).  On top of su2instanton_reference.py and
su2secondway_reference.py; no new function of Operadica`NonAbelian`.

The paper gives no form of the weights.  The forms used here are a choice:

    W4(q)    = exp(-kappa q^2),               q_h = ((d beta)_h + phase_h) / 2 pi + s_h
    W3       = exp(lambda 2 |nu_c| cos beta_c),   |nu_c| = (m-)^(2p),
               m- = sqrt((2 + min tr u_c(y)) / 4)   (su2nuc_reference.py)
    W2(xi)   = (Wilson weight) x f_xi,  f+ = (2 + tr u_p) / 4,  f- = (2 - tr u_p) / 4

with phase_h the phase of Eq. (49), beta_c the angle of the cube measured
from the saddle point, and kappa = lambda = 20.  f+ + f- = 1, f+ is 0 where
the first way is not defined (u_p = -1) and f- where the second way is not
(u_p = 1).  The link field is fixed (an instanton on 4^4), and what is
computed is the probability P(Q = 1) of the total charge Q = sum of q_h.

How the sums are done.  The integers: around a minimum (integers s, angles
near 0) W3 is replaced by a Gaussian, and the integral over the angles of
the 1024 cubes gives the weight exp(-kappa a^T M a) with a = phase / 2 pi +
s, M = (1 + (kappa / 4 pi^2) D Lambda^-1 D^T)^-1, Lambda = diag(lambda
|nu_c|) and D the divergence from cubes to hypercubes; the saddle point and
the changes of one integer are summed.  A cube with |nu_c| near 0 is not
Gaussian: its angle is integrated on a grid over the real line (the period
of W3 turns the sum over the two integers next to it into that).  The
plaquette: its direction on a grid of the sphere, with the angles of the
cubes at the saddle point.

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md), for three positions of the centre, at each of
which the charge at the saddle point jumps from 1 to 0 at one size:

  centre of a hypercube (the phase of that hypercube passes pi at rho =
  0.9078).  P(Q = 1) passes through that size without a jump: 0.41 just
  below, 0.50 just above, 0.1 to 0.9 between rho = 0.855 and 0.973.  The
  form of |nu_c| hardly enters (every m- is above 0.86).

  centre of a cube (its loop is -1 at rho* = 0.7551; |nu_c| has to be 0
  there, and the phases of the two hypercubes jump by pi).  With |nu_c| = 1
  P(Q = 1) jumps from 0.00003 to 0.986.  With |nu_c| = (m-)^(2p) it does
  not, and the power shows: for p = 1/2 the logarithm of P(1) / P(0) is a
  straight line through rho* (slope 186 on both sides), for p = 1/4 its
  slope grows without bound at rho*, for p = 1 it is smallest there.

  centre of a plaquette (it is -1 at rho0 = 0.5580; f+ = 0 there).  With the
  first way alone P(Q = 1) jumps from 0 to 1.  With the two ways and the
  directions summed it does not (0.0024 and 0.0027 on a grid of 104
  directions).  How large it is depends on choices that the paper leaves
  open: with a second way c times weaker it is 0.035 (c = 1) to 0.95 (c =
  0.001) at rho = 0.70.  The factors m- of the 4 cubes that hold the
  plaquette are not continuous at rho0 in the first way (their sum falls
  from 3.68 to 1.60), so with W3 the cubes take part in deciding which way
  has the larger weight.

Next to a zero of the loop of a cube, the weight of the two hypercubes that
share the cube, with the angle of the cube integrated, has no limit at the
zero when |nu_c| stays 1 (it depends on the direction of approach), and has
one when |nu_c| goes to 0.

Checked here:
 a. the weight of two hypercubes with the angle of their cube integrated, on
    ellipses around the zero of the loop: its spread for |nu_c| = 1 and for
    p = 1/4, 1/2;
 b. centre of a hypercube: P(Q = 1) just below and just above 0.9078;
 c. centre of a cube: P(Q = 1) just below and just above 0.7551, for
    |nu_c| = 1 and for p = 1/2;
 d. centre of a plaquette: P(Q = 1) just below and just above 0.5580, for
    the first way alone and with the two ways, on a grid of 20 directions.

Not in this file: the check of the Gaussian against the exact W3 (by
sampling the angles of the cubes; it changed the logarithm of the ratio of
the two main weights by 0.01 or less for lambda = 20), which needs more than
the standard library.

With the argument long: the three families at all sizes of the tables of
docs/DESIGN.ja.md (three pairs (kappa, lambda), the powers p, the grid of
104 directions, the weaker second way).  15 to 30 minutes in all; nothing
is asserted there.

Run:  python3 reference/su2weights_reference.py      (about 1 minute)
      python3 reference/su2weights_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2instanton_reference as inst
import su2interpolation_reference as su2
import su2secondway_reference as sw

DIRS = inst.DIRS
SITES = list(su2.sites((4, 4, 4, 4)))
INDEX = {site: i for i, site in enumerate(SITES)}
KAPPA, LAMBDA = 20.0, 20.0
CUBE = ((2, 1, 1, 1), (2, 3, 4))
PAIR = ((1, 1, 1, 1), (2, 1, 1, 1))
P0 = sw.P0
HOLDERS = sw.holders(P0)
P0_CUBES = (((2, 2, 1, 1), 2), ((1, 2, 1, 1), 2), ((2, 2, 1, 1), 1), ((2, 1, 1, 1), 1))


def golden(fun, a, b, tol):
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = fun(c), fun(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fun(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fun(d)
    x = (a + b) / 2
    return x, fun(x)


def cube_factor(f, site, mu, grid=20):
    """m- of the cube c(site, mu): the three other directions, the loop at the height along the largest of them"""
    dirs = tuple(d for d in DIRS if d != mu)

    def g(y):
        return f.cube_loop(site, dirs, y)[0]

    k = min(range(grid + 1), key=lambda i: g(i / grid))
    y, val = golden(g, max(0.0, (k - 1) / grid), min(1.0, (k + 1) / grid), 1e-7)
    return math.sqrt(max(0.0, (1 + val) / 2))


def wrapped_sum(x, kappa):
    """V(x) = sum over the integer s of W4(x / 2 pi + s)"""
    q = x / (2 * math.pi)
    q -= round(q)
    return sum(math.exp(-kappa * (q + s) ** 2) for s in range(-6, 7))


def logit(p_one, p_zero):
    return math.log(max(p_one, 1e-300) / max(p_zero, 1e-300))


# a. two hypercubes that share a cube

def local_weight(nu, first, second, kappa=KAPPA, lam=LAMBDA, count=128):
    """the integral over the angle of the cube of W3(2 nu cos beta) V(first + beta) V(second - beta)"""
    return sum(math.exp(2 * lam * nu * math.cos(b)) * wrapped_sum(first + b, kappa) * wrapped_sum(second - b, kappa)
               for b in (2 * math.pi * (j + 0.5) / count for j in range(count))) / count


def spread(values):
    return (max(values) - min(values)) / (sum(values) / len(values))


def zero_of_the_loop():
    def worst(rho):
        return cube_factor(sw.field((2.0, 1.5, 1.5, 1.5), rho, {}), CUBE[0], 1, 80)

    return golden(worst, 0.72, 0.78, 1e-9)


def around_the_zero(rho_star, r, count, n=16):
    """m- of the cube and the phases of the two hypercubes on the ellipse (2 r, r) of the plane (rho, c1)"""
    rows = []
    for j in range(count):
        angle = 2 * math.pi * j / count
        f = sw.field((2.0 + r * math.sin(angle), 1.5, 1.5, 1.5), rho_star + 2 * r * math.cos(angle), {})
        rows.append((cube_factor(f, CUBE[0], 1, 80), sw.best(f, PAIR[0], n), sw.best(f, PAIR[1], n)))
    return rows


# the lattice: hypercube h(n) has the cubes c(n, mu) (sign -1) and c(n + mu, mu) (sign +1) in its boundary

def moved(site, mu, by):
    s = list(site)
    s[mu - 1] = (s[mu - 1] + by) % 4
    return tuple(s)


MINUS = [INDEX[site] for site in SITES for mu in DIRS]
PLUS = [INDEX[moved(site, mu, -1)] for site in SITES for mu in DIRS]


def cube_index(site, mu):
    return 4 * INDEX[site] + mu - 1


def apply_k(y, weights):
    """(1 + (kappa / 4 pi^2) D Lambda^-1 D^T) y; weights[c] = (kappa / 4 pi^2) / (lambda nu_c), or 0 for a cube left out"""
    out = list(y)
    for c, w in enumerate(weights):
        if w:
            z = w * (y[PLUS[c]] - y[MINUS[c]])
            out[PLUS[c]] += z
            out[MINUS[c]] -= z
    return out


def solve(rhs, weights):
    """conjugate gradients for K x = rhs"""
    x = [0.0] * len(rhs)
    r = list(rhs)
    p = list(rhs)
    rr = sum(v * v for v in r)
    target = 1e-26 * rr
    for _ in range(200):
        if rr <= target:
            break
        kp = apply_k(p, weights)
        step = rr / sum(a * b for a, b in zip(p, kp))
        x = [a + step * b for a, b in zip(x, p)]
        r = [a - step * b for a, b in zip(r, kp)]
        new = sum(v * v for v in r)
        p = [a + (new / rr) * b for a, b in zip(r, p)]
        rr = new
    return x


def unit_vector(i):
    e = [0.0] * len(SITES)
    e[i] = 1.0
    return e


def all_gaussian(phases, nus, kappa=KAPPA, lam=LAMBDA):
    """P(Q) with every cube Gaussian: the saddle point and the changes of one integer by +1 or -1"""
    a = [p / (2 * math.pi) for p in phases]
    weights = [kappa / (4 * math.pi ** 2) / (lam * nu) for nu in nus]
    ma = solve(a, weights)
    base = int(round(sum(a)))
    z = {base: 1.0, base + 1: 0.0, base - 1: 0.0}
    for i in range(len(a)):
        m_ii = solve(unit_vector(i), weights)[i]
        z[base + 1] += math.exp(-kappa * (m_ii + 2 * ma[i]))
        z[base - 1] += math.exp(-kappa * (m_ii - 2 * ma[i]))
    total = sum(z.values())
    return {q: v / total for q, v in z.items()}, base


def exact_cube(phases, nus, special, label, kappa=KAPPA, lam=LAMBDA, count=4001):
    """P(Q) with the angle of the cube `special` integrated over the real line and the other cubes Gaussian; the total
    charge is labelled by the integer k of the hypercube `label`, one of the two that share the cube (the integers
    of the other hypercubes stay at the saddle point)"""
    a = [p / (2 * math.pi) for p in phases]
    weights = [0.0 if c == special else kappa / (4 * math.pi ** 2) / (lam * nu) for c, nu in enumerate(nus)]
    b = [0.0] * len(SITES)
    b[PLUS[special]] += 1 / (2 * math.pi)
    b[MINUS[special]] -= 1 / (2 * math.pi)
    e1 = unit_vector(label)
    xa, x1, xb = solve(a, weights), solve(e1, weights), solve(b, weights)
    dot = lambda u, v: sum(p * q for p, q in zip(u, v))
    a2 = dot(b, xb)
    base = int(round(sum(a)))
    logs = {}
    for k in (-2, -1, 0, 1, 2):
        v = [p + k * q for p, q in zip(a, e1)]
        a0 = dot(v, xa) + k * dot(v, x1)
        a1 = dot(v, xb)
        expo = [2 * lam * nus[special] * math.cos(t) - kappa * (a0 + 2 * a1 * t + a2 * t * t)
                for t in (12 * math.pi * (j / (count - 1) - 0.5) for j in range(count))]
        top = max(expo)
        logs[base + k] = top + math.log(sum(math.exp(e - top) for e in expo))
    top = max(logs.values())
    total = sum(math.exp(v - top) for v in logs.values())
    return {q: math.exp(v - top) / total for q, v in logs.items()}, base


def lattice_inputs(centre, rho, finest=()):
    """the phases of the 256 hypercubes (8 equal intervals; extrapolated from 16 intervals where the phase is above 0.1;
    from 32 for the hypercubes of `finest`) and m- of the 1024 cubes"""
    f = inst.field(4, centre, rho)
    phases = []
    for site in SITES:
        p = inst.phase(f, site, 8)
        if site in finest:
            p = inst.best_phase(f, site, 32)
        elif abs(p) > 0.1:
            p = inst.best_phase(f, site, 16)
        phases.append(p)
    f._loop.clear()
    f._cube.clear()
    return phases, [cube_factor(f, site, mu) for site in SITES for mu in DIRS]


# d. the plaquette: the two ways and the direction

def direction(theta, azimuth):
    t, a = math.radians(theta), math.radians(azimuth)
    return (math.sin(t) * math.cos(a), math.sin(t) * math.sin(a), math.cos(t))


def sphere_grid(cells):
    """(polar angle, azimuth, weight, intervals); the azimuths cover a quarter turn, which is the period (the 4
    hypercubes are permuted)"""
    out = []
    for lo, hi, azimuths, n in cells:
        for az in azimuths:
            out.append(((lo + hi) / 2, az, (math.cos(math.radians(lo)) - math.cos(math.radians(hi))) / 2 / len(azimuths), n))
    return out


SMALL_GRID = sphere_grid([(30.0 * i, 30.0 * (i + 1), (22.5, 67.5), 8) for i in range(4)]
                         + [(120.0 + 10.0 * i, 130.0 + 10.0 * i, (22.5, 67.5), 16) for i in range(6)])
FINE_GRID = sphere_grid([(15.0 * i, 15.0 * (i + 1), (11.25, 33.75, 56.25, 78.75), 8) for i in range(8)]
                        + [(120.0 + 2.5 * i, 122.5 + 2.5 * i, (15.0, 45.0, 75.0), 16) for i in range(24)])


def holder_phases(rho, k, n):
    """the phases of the 4 hypercubes that hold p0 and m- of the 4 cubes that hold it; k = None is the first way"""
    f = sw.field(inst.PLAQUETTE, rho, {} if k is None else {P0: k})
    phases = [sw.best(f, site, n) for site in HOLDERS]
    f._loop.clear()
    f._cube.clear()
    return phases, [cube_factor(f, site, mu) for site, mu in P0_CUBES]


def sector(phases, rest, kappa=KAPPA):
    """for the 4 hypercubes with independent integers: the distribution of the total charge, and the weight Z"""
    dist, z = [1.0], 1.0
    a = [p / (2 * math.pi) for p in phases]
    for x in a:
        w = [math.exp(-kappa * (x + s) ** 2) for s in range(-3, 4)]
        z *= sum(w)
        new = [0.0] * (len(dist) + 6)
        for i, u in enumerate(dist):
            for j, v in enumerate(w):
                new[i + j] += u * v / sum(w)
        dist = new
    base = int(round(rest / (2 * math.pi) + sum(a)))
    return {base + i - 12: v for i, v in enumerate(dist)}, z


def plaquette_inputs(rho, grid):
    f = sw.field(inst.PLAQUETTE, rho, {P0: (0.0, 0.0, 1.0)})
    rest = sum(inst.phase(f, site, 8) for site in SITES if site not in HOLDERS)
    first = holder_phases(rho, None, 16)
    second = [(w,) + holder_phases(rho, direction(theta, az), n) for theta, az, w, n in grid]
    return 4 * inst.plaquette_angle(rho), rest, first, second


def plaquette_p1(data, c=1.0, lam=0.0):
    """P(Q = 1) for f+ = cos^2(2 Theta), f- = c sin^2(2 Theta), with the factor exp(2 lambda sum m-) of the 4 cubes;
    also the first way alone, the second way alone, and the share of the first way"""
    angle, rest, first, second = data
    f_plus = (1 + math.cos(angle)) / 2
    dist, z = sector(first[0], rest)
    w_first = f_plus * z
    num, den = w_first * dist.get(1, 0.0), w_first
    num2 = den2 = 0.0
    for w, phases, ms in second:
        d2, z2 = sector(phases, rest)
        weight = c * (1 - f_plus) * w * z2 * math.exp(2 * lam * (sum(ms) - sum(first[1])))
        num2 += weight * d2.get(1, 0.0)
        den2 += weight
    return (num + num2) / (den + den2), dist.get(1, 0.0), num2 / den2, w_first / (den + den2)


def main(long_run):
    # a. two hypercubes and their cube, around the zero of the loop
    rho_star, smallest = zero_of_the_loop()
    print("a. the instanton with its centre at (c1, 3/2, 3/2, 3/2): the loop of the cube %s is -1 at c1 = 2, rho* = %.7f (m- = %.1e)"
          % (CUBE, rho_star, smallest))
    assert abs(rho_star - 0.7551001) < 3e-7 and smallest < 1e-6
    print("   the weight of the two hypercubes that share the cube, with the angle of the cube integrated (kappa = 20, lambda = 1), on "
          "ellipses (2 r, r) around the zero, 16 points: (largest - smallest) / mean")
    spreads = {}
    for r in (0.02, 0.01):
        rows = around_the_zero(rho_star, r, 16)
        spreads[r] = [spread([local_weight(1.0 if p is None else m ** (2 * p), first, second, KAPPA, 1.0) for m, first, second in rows])
                      for p in (None, 0.25, 0.5)]
        print("   r = %.2f: |nu_c| = 1: %.4f;  |nu_c| = (m-)^(1/2): %.4f;  |nu_c| = m-: %.4f" % ((r,) + tuple(spreads[r])))
    ratios = [x / y for x, y in zip(spreads[0.02], spreads[0.01])]
    assert spreads[0.01][0] > 1.0 and 0.8 < ratios[0] < 1.25, "|nu_c| = 1: the spread stays"
    assert 1.2 < ratios[1] < 1.7 and 1.7 < ratios[2] < 2.3, "p = 1/4: like the square root of the size; p = 1/2: like the size"

    # b. the centre of a hypercube
    print("b. centre of the hypercube (1, 1, 1, 1), all plaquettes in the first way; |nu_c| = m-, kappa = lambda = 20:")
    table = {}
    for rho in (0.9025, 0.9125):
        phases, ms = lattice_inputs(inst.HYPERCUBE, rho)
        dist, base = all_gaussian(phases, ms)
        table[rho] = (dist, base)
        print("   rho = %.4f: charge at the saddle point %d (phase of the hypercube / 2 pi = %+.5f; sum of all / 2 pi = %+.5f; smallest m- "
              "%.4f); P(Q = 1) = %.4f, P(Q = 0) = %.4f, other charges %.1e"
              % (rho, base, phases[INDEX[(1, 1, 1, 1)]] / (2 * math.pi), sum(phases) / (2 * math.pi), min(ms), dist.get(1, 0.0),
                 dist.get(0, 0.0), sum(v for q, v in dist.items() if q not in (0, 1))))
    assert table[0.9025][1] == 0 and table[0.9125][1] == 1
    assert abs(table[0.9025][0][1] - 0.411) < 0.01 and abs(table[0.9125][0][1] - 0.503) < 0.01

    # c. the centre of a cube
    special = cube_index(CUBE[0], 1)
    assert PLUS[special] == INDEX[PAIR[0]] and MINUS[special] == INDEX[PAIR[1]]
    print("c. centre of the cube %s (its loop is -1 at rho* = %.4f); the angle of that cube integrated on a grid:" % (CUBE, rho_star))
    table = {}
    for rho in (0.753, 0.757):
        phases, ms = lattice_inputs(inst.CUBE, rho, PAIR)
        constant, base = all_gaussian(phases, [1.0] * len(ms))
        half, base2 = exact_cube(phases, ms, special, INDEX[PAIR[0]])
        table[rho] = (base, constant.get(1, 0.0), half.get(1, 0.0), logit(half.get(1, 0.0), half.get(0, 0.0)))
        print("   rho = %.3f: charge at the saddle point %d (phases of the two hypercubes / 2 pi = %+.5f, %+.5f; m- of the cube %.5f); "
              "P(Q = 1) = %.5f for |nu_c| = 1, %.4f for |nu_c| = m-"
              % (rho, base, phases[INDEX[PAIR[0]]] / (2 * math.pi), phases[INDEX[PAIR[1]]] / (2 * math.pi), ms[special], table[rho][1], table[rho][2]))
        assert base == base2
    assert table[0.753][0] == 0 and table[0.757][0] == 1
    assert table[0.753][1] < 0.001 and table[0.757][1] > 0.95, "|nu_c| = 1: a jump"
    assert abs(table[0.753][2] - 0.0253) < 0.004 and abs(table[0.757][2] - 0.0517) < 0.006, "|nu_c| = m-: no jump"
    slope = (table[0.757][3] - table[0.753][3]) / 0.004
    print("   |nu_c| = m-: the logarithm of P(1) / P(0) grows by %.0f per unit of rho across rho*" % slope)
    assert 160 < slope < 215

    # d. the centre of a plaquette
    print("d. centre of the plaquette %s (it is -1 at rho0 = %.5f); its two ways and the direction of the second way summed on a grid of "
          "%d directions, the angles of the cubes at the saddle point:" % (P0, inst.plaquette_size(), len(SMALL_GRID)))
    assert abs(sum(g[2] for g in SMALL_GRID) - 1) < 1e-12
    table = {}
    for rho in (0.554, 0.562):
        data = plaquette_inputs(rho, SMALL_GRID)
        table[rho] = plaquette_p1(data) + (sum(data[2][1]),)
        print("   rho = %.3f: f+ = %.5f; P(Q = 1): first way alone %.5f, second way alone %.4f, the two ways %.4f (share of the first "
              "way %.4f); sum of m- of the 4 cubes in the first way %.3f"
              % (rho, (1 + math.cos(data[0])) / 2, table[rho][1], table[rho][2], table[rho][0], table[rho][3], table[rho][4]))
    assert table[0.554][1] < 0.001 and table[0.562][1] > 0.999, "the first way alone: a jump"
    assert table[0.554][0] < 0.02 and table[0.562][0] < 0.02 and abs(table[0.554][0] - table[0.562][0]) < 0.003, "the two ways: no jump"
    assert table[0.554][4] > 3.5 and table[0.562][4] < 1.8, "m- of the cubes is not continuous in the first way"

    if long_run:
        print("(long) centre of a hypercube: P(Q = 1) for (kappa, lambda) = (20, 20), (80, 20), (20, 5)")
        for rho in (0.74, 0.78, 0.82, 0.85, 0.875, 0.89, 0.9025, 0.9125, 0.925, 0.94, 0.96, 0.99, 1.03, 1.08):
            phases, ms = lattice_inputs(inst.HYPERCUBE, rho)
            row = [all_gaussian(phases, ms, kappa, lam) for kappa, lam in ((20.0, 20.0), (80.0, 20.0), (20.0, 5.0))]
            print("(long)   rho = %.4f: saddle point %d;  %s" % (rho, row[0][1], "  ".join("%.5f" % d.get(1, 0.0) for d, base in row)))
        print("(long) centre of a cube: P(Q = 1) for |nu_c| = 1 and for p = 1/4, 1/2, 1; the logarithm of P(1) / P(0) for the three p")
        for rho in (0.70, 0.72, 0.735, 0.745, 0.750, 0.753, 0.757, 0.760, 0.765, 0.775, 0.79, 0.81):
            phases, ms = lattice_inputs(inst.CUBE, rho, PAIR)
            row = [all_gaussian(phases, [1.0] * len(ms))[0]] + [exact_cube(phases, [m ** (2 * p) for m in ms], special, INDEX[PAIR[0]])[0]
                                                               for p in (0.25, 0.5, 1.0)]
            print("(long)   rho = %.4f: %s;  %s" % (rho, "  ".join("%.5f" % d.get(1, 0.0) for d in row),
                                                   "  ".join("%+.3f" % logit(d.get(1, 0.0), d.get(0, 0.0)) for d in row[1:])))
        print("(long) centre of a plaquette, %d directions: P(Q = 1) for c = 1, 0.1, 0.01, 0.001 (lambda = 0), and for lambda = 1, 5 (c = 1)" % len(FINE_GRID))
        for rho in (0.42, 0.50, 0.54, 0.554, 0.562, 0.58, 0.62, 0.70):
            data = plaquette_inputs(rho, FINE_GRID)
            row = [plaquette_p1(data, c, lam) for c, lam in ((1.0, 0.0), (0.1, 0.0), (0.01, 0.0), (0.001, 0.0), (1.0, 1.0), (1.0, 5.0))]
            print("(long)   rho = %.3f: first way alone %.5f, second way alone %.4f; %s; sum of m-: first way %.3f, second way %.3f to %.3f"
                  % (rho, row[0][1], row[0][2], "  ".join("%.4f" % x[0] for x in row), sum(data[2][1]),
                     min(sum(ms) for w, ph, ms in data[3]), max(sum(ms) for w, ph, ms in data[3])))
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv) > 1 and sys.argv[1] == "long"))
