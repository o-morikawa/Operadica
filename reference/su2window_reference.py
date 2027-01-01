"""
Reference for what the weights chosen in su2weights_reference.py do to the
charge of the fields of su2action_reference.py that have the charge 1 at the
saddle point of Zhang and Chen, arXiv:2411.07195 (version 4), and a Wilson
action below 6/11 of that of the instanton.  No function of Operadica
computes this.

The fields.  The instanton of su2instanton_reference.py with its centre on
the centre of the plaquette p0 and a size between 0.5580 and 0.6093
(su2action_reference.py; here "the window").  There the charge Q_s, with all
plaquettes interpolated in the first way, the angles of the cubes at the
saddle point and the integers of the hypercubes 0, is 1, and the Wilson
action over that of the instanton in the continuum is below 6/11 on 12^4.
The upper end depends on the lattice: the action is 6/11 at the sizes
0.5901, 0.6075 and 0.6093 on 4^4, 8^4 and 12^4 (part d; v1.0.12).

The weights.  Those of su2weights_reference.py, which are a choice made
there (the paper gives no form): W4(q) = exp(-kappa q^2) with kappa = 20;
the first way of p0 with the factor f+ = (2 + tr u_p) / 4 and the second
way with c (2 - tr u_p) / 4 (c = 1 there); where lambda is given, the
factor exp(2 lambda m-) of the 4 cubes that hold p0, which is W3 at the
saddle point of their angles.  kappa, lambda and c are fixed numbers: they
do not depend on the coupling.

What is computed.
 1. P(Q = 1) of the total charge of these link fields, with the two ways of
    p0, the direction of the second way (104 directions) and the integers
    of the 4 hypercubes that hold p0 summed, as in part d of
    su2weights_reference.py.
 2. The exponent of W4 over kappa for the charge 1, in the first way with
    the integers 0: with a = phase / 2 pi of the 256 hypercubes, the sum of
    a^2 (the angles of the cubes at the saddle point) and a M a (the angles
    integrated, in the Gaussian form of su2weights_reference.py with
    |nu_c| = m-), for kappa / lambda = 0.25, 1, 4.  For comparison, the
    same for one integer 1 on the trivial field: M_ii.

What was found (the predictions were written first; where they failed is
said in docs/DESIGN.ja.md).  P(Q = 1), on 4^4, with S / 8 pi^2 on 12^4 and
on 4^4:

  size   12^4    4^4     c = 1    c = 0.1  c = 0.01 c = 0.001 c = 1, lambda = 5
  0.554  0.4810  0.4980  0.00236  0.00235  0.00231  0.00193   3.6e-08
  0.562  0.4908  0.5088  0.00269  0.00273  0.00317  0.00755   8.7e-08
  0.570  0.5005  0.5194  0.00296  0.00338  0.00757  0.04759   9.8e-08
  0.580  0.5123  0.5325  0.00347  0.00498  0.01992  0.14785   1.2e-07
  0.590  0.5239  0.5454  0.00417  0.00762  0.04091  0.28179   1.5e-07
  0.600  0.5352  0.5580  0.00498  0.01139  0.07123  0.42140   2.0e-07
  0.609  0.5451  0.5692  0.00593  0.01603  0.10683  0.53546   2.7e-07
  0.620  0.5569  0.5827  0.00737  0.02358  0.16063  0.65078   4.3e-07
  (the size 0.590 in the usual run, the others with the argument long; Q_s
   is 0 at the size 0.554; on 4^4 the action is above 6/11 at the sizes 0.600
   and above, on 12^4 at the size 0.620)

With the first way alone it is 0.99995 to 0.99996 at the sizes above 0.5580;
below, at the size 0.554, it is 2.6e-08 (through the integers; long;
v1.0.13).  With the second way alone it is 0.00236 to 0.00553.  For c = 1
the column is not particular to the window: the part of the second way is
100 %, 91 % and 81 % at the sizes 0.554, 0.59 and 0.609 (long; v1.0.13), and
the column is 0.00236 at the size 0.554, below the jump, where Q_s is 0
(v1.0.12).  With 416 directions of the second way in place of 104, the
column c = 1 changes from 0.00417 to 0.00404 at the size 0.59, and the
columns c = 0.1, 0.01, 0.001 by 1.3 %, 0.1 % and 0.3 % (long; v1.0.12).

What the columns are (v1.0.13).  In all of them the angles of the cubes are
at the saddle point, and the integers of the four hypercubes that hold p0
are summed; the other integers are 0.  In the columns for c the two ways of
p0 are weighted with the factors of the plaquette alone; in the last column
also with the factor exp(2 lambda m-) of the four cubes that hold p0, with
lambda = 5.  No column is the probability with the other variables (the
other integers, the angles of the cubes) summed; v1.0.11 and v1.0.12 took
the last one for its lower end when they said that the choices c and lambda
move the probability between about 1e-7 and about 0.5.  What the other
integers add is in part e: with the angles of the cubes integrated
(all_gaussian of su2weights_reference.py) and one more integer on any of the
256 hypercubes, the weight over that of no change is 3.2e-03 for lambda = 5
and 1.6e-05 for lambda = 20 (the second way in one direction, whose charge
is 0 with the integers 0 and 1 with one more, at the size 0.59), and 3.0e-03
and 1.4e-05 on the trivial field (part a).  For lambda = 5 that is more than
ten thousand times the last column and of the size of the column c = 1; for
lambda = 20 it is less than a hundredth of the column c = 1.  It is a sum
over the hypercubes, 256 here; larger lattices were not computed, the
Gaussian form was not compared with the exact W3 on these fields, and only
changes of one integer are in it.

What this says, and what it does not (rewritten in v1.0.12).  With these
weights the probability does not depend on the coupling; for the fields of
the window it is a factor in front in the count of su2action_reference.py.
It does not follow that the comparison with 6/11 made there stays as it is,
as the documents of v1.0.11 said.  With the other variables summed, fields
of a smaller action have a probability of the charge 1 that is not 0 and
does not depend on the coupling either: the size 0.554 above, through the
second way of p0, and the trivial field, whose action is 0, where one
integer 1 on one hypercube has the weight exp(-kappa M_ii) = 5.6e-08 for
kappa = lambda = 20 and 1.2e-05 for lambda = 5 (part a).  So for these
weights, whose parameters are fixed numbers, the smallest action of a field
that can have the charge 1 is 0, and the count with 6/11 does not apply to
the summed charge as it stands: what it says depends on how the weights
depend on the coupling.  The paper gives no form of the weights, and the
authors were not asked.

The exponent of W4 over kappa (kappa = lambda) is 0.1667, 0.1614 and 0.1563
for the sizes 0.57, 0.59, 0.609 of the window, 0.2022 and 0.0584 for the
centre of a hypercube at the sizes 0.92 and 1.2, and 0.83448 for one integer
on the trivial field.

Checked here:
 a. the trivial field: M_ii for kappa / lambda = 0.25, 1, 4, and the weight
    exp(-kappa M_ii) of one integer for kappa = 20 with lambda = 20
    (v1.0.12) and with lambda = 5 (v1.0.13);
 b. the size 0.59: P(Q = 1) for c = 1, 0.1, 0.01, 0.001 and for c = 1 with
    lambda = 5, the share of the first way, that the mean of Q^2 is
    P(Q = 1), and the parts of P(Q = 1) for c = 1 that come from the two
    ways (v1.0.12);
 c. the exponent of W4 for the size 0.59 of the window and for the centre
    of a hypercube at the size 0.92;
 d. the sizes at which the action is 6/11 on 4^4, 8^4 and 12^4, and the
    action on 4^4 at the sizes of the table (v1.0.12);
 e. the size 0.59, every cube Gaussian: the weight of one integer changed
    on any of the 256 hypercubes over that of no change, for lambda = 5 and
    20, for the second way in one direction and for the first way (v1.0.13).

With the argument long: P(Q = 1) at the sizes 0.554, 0.562 (v1.0.12), 0.57,
0.58, 0.60, 0.609 and 0.62, the exponent of W4 for 7 more fields (the window
at 0.57 and 0.609, the centre of a hypercube at 0.95 and 1.2, of a cube at
0.76 and 0.78, of a link at 0.3), P(Q = 1) at the size 0.59 with 416
directions (v1.0.12), the part of the second way for c = 1 at the sizes of
the table, and the first way alone at the size 0.554 (v1.0.13).  About 15
minutes in all; nothing is asserted there.

Not in this file: the sum over the ways of other plaquettes, the angles of
the cubes beyond the saddle point together with the two ways, the exponent
of W4 for the second way, other forms of the weights, P(Q = 1) on other
lattices, weights that depend on the coupling.

Run:  python3 reference/su2window_reference.py      (about 100 seconds)
      python3 reference/su2window_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""

import math
import sys

import su2action_reference as act
import su2instanton_reference as inst
import su2weights_reference as wt

TWO_PI = 2 * math.pi
CHOICES = ((1.0, 0.0), (0.1, 0.0), (0.01, 0.0), (0.001, 0.0), (1.0, 5.0))      # (c, lambda)
RATIOS = (0.25, 1.0, 4.0)                                                      # kappa / lambda
MORE = (("plaquette", inst.PLAQUETTE, 0.57, ()), ("plaquette", inst.PLAQUETTE, 0.609, ()),
        ("hypercube", inst.HYPERCUBE, 0.95, ((1, 1, 1, 1),)), ("hypercube", inst.HYPERCUBE, 1.2, ()),
        ("cube", inst.CUBE, 0.76, wt.PAIR), ("cube", inst.CUBE, 0.78, wt.PAIR), ("link", inst.LINK, 0.3, ()))
TABLE = (0.554, 0.562, 0.57, 0.58, 0.59, 0.60, 0.609, 0.62)                    # the sizes of the table
DIRECTION = (52.5, 33.75)                                                      # a direction of wt.FINE_GRID (polar angle, azimuth)
# wt.FINE_GRID with every cell of the polar angle halved and twice the azimuths: 416 directions
FINER_GRID = wt.sphere_grid([(7.5 * i, 7.5 * (i + 1), tuple(5.625 + 11.25 * j for j in range(8)), 8) for i in range(16)]
                            + [(120.0 + 1.25 * i, 121.25 + 1.25 * i, tuple(7.5 + 15.0 * j for j in range(6)), 16) for i in range(48)])


def window(rho, grid=None):
    """P(Q = 1) for the choices, and what goes with it, for the centre on the centre of p0"""
    angle, rest, first, second = wt.plaquette_inputs(rho, wt.FINE_GRID if grid is None else grid)
    f_plus = (1 + math.cos(angle)) / 2
    d1, z1 = wt.sector(first[0], rest)
    sectors = [(w, wt.sector(phases, rest), sum(ms) - sum(first[1])) for w, phases, ms in second]
    out = {"f": f_plus, "first": d1.get(1, 0.0), "p": [], "share": [], "excess": 0.0}
    for c, lam in CHOICES:
        weights = [w * z2 * math.exp(2 * lam * dm) for w, (d2, z2), dm in sectors]
        den2 = sum(weights)
        dist2 = {}
        for weight, (w, (d2, z2), dm) in zip(weights, sectors):
            for q, p in d2.items():
                dist2[q] = dist2.get(q, 0.0) + weight * p / den2
        w_first, w_second = f_plus * z1, c * (1 - f_plus) * den2
        share = w_first / (w_first + w_second)
        dist = {q: share * d1.get(q, 0.0) + (1 - share) * dist2.get(q, 0.0) for q in set(d1) | set(dist2)}
        assert abs(sum(dist.values()) - 1) < 1e-9
        out["p"].append(dist.get(1, 0.0))
        out["share"].append(share)
        out["excess"] = max(out["excess"], abs(sum(q * q * p for q, p in dist.items()) - dist.get(1, 0.0)))
        if (c, lam) == (1.0, 0.0):
            out["second"] = dist2.get(1, 0.0)
    return out


def window_line(rho, r):
    return ("rho = %.3f: S / 8 pi^2 = %.4f; f+ = %.5f; the first way alone %.5f, the second way alone %.5f; c = 1: %.5f, "
            "c = 0.1: %.5f, c = 0.01: %.5f, c = 0.001: %.5f; c = 1 with lambda = 5: %.1e; the share of the first way for c = 1: %.5f"
            % ((rho, act.action(12, inst.PLAQUETTE, rho)[0], r["f"], r["first"], r["second"]) + tuple(r["p"]) + (r["share"][0],)))


def solved(rhs, weights):
    x = wt.solve(rhs, weights)
    assert max(abs(a - b) for a, b in zip(wt.apply_k(x, weights), rhs)) < 1e-10
    return x


def bare():
    """M_ii: the exponent of W4 over kappa for one integer 1 on the trivial field (every m- is 1)"""
    return [solved(wt.unit_vector(0), [ratio / (4 * math.pi ** 2)] * (4 * len(wt.SITES)))[0] for ratio in RATIOS]


def cost(centre, rho, finest):
    """Q, the sum of a^2, and a M a for the three ratios, in the first way with the integers 0"""
    phases, ms = wt.lattice_inputs(centre, rho, finest)
    a = [p / TWO_PI for p in phases]
    out = [sum(a), sum(x * x for x in a)]
    for ratio in RATIOS:
        ma = solved(a, [ratio / (4 * math.pi ** 2) / max(nu, 1e-6) for nu in ms])
        out.append(sum(x * y for x, y in zip(a, ma)))
    return out


def cost_line(name, centre, rho, r):
    return "%-9s rho = %.3f: Q = %.4f, S / 8 pi^2 = %.4f; sum of a^2 = %.4f; a M a = %.4f, %.4f, %.4f" % (
        (name, rho, r[0], act.action(12, centre, rho)[0]) + tuple(r[1:]))


def same(values, wanted, tol):
    return len(values) == len(wanted) and all(abs(v - w) <= tol for v, w in zip(values, wanted))


def main(long_run):
    # a ---------------------------------------------------------------
    m_ii = bare()
    assert same(m_ii, (0.95206, 0.83448, 0.56722), 2e-5) and m_ii[0] > m_ii[1] > 1 / (1 + 8 / (4 * math.pi ** 2)) > m_ii[2]
    print("a. one integer 1 on the trivial field, the angles of the cubes integrated: M_ii = %.5f, %.5f, %.5f "
          "for kappa / lambda = 0.25, 1, 4" % tuple(m_ii))
    weight, count = math.exp(-wt.KAPPA * m_ii[1]), len(wt.SITES)
    assert abs(weight / 5.6e-08 - 1) < 0.05 and count == 256 and wt.KAPPA == wt.LAMBDA == 20
    print("   for kappa = lambda = %g the weight of that integer is exp(-kappa M_ii) = %.1e; there are %d hypercubes, and %d times the "
          "weight is %.1e" % (wt.KAPPA, weight, count, count, count * weight))
    weaker = math.exp(-wt.KAPPA * m_ii[2])
    assert abs(weaker / 1.2e-05 - 1) < 0.05 and RATIOS[2] == 4.0 and weaker > 100 * weight
    print("   for kappa = %g and lambda = %g it is %.1e, and %d times the weight is %.1e"
          % (wt.KAPPA, wt.KAPPA / RATIOS[2], weaker, count, count * weaker))

    # b ---------------------------------------------------------------
    print("b. centre of the plaquette %s, its two ways, %d directions of the second way and the integers of its 4 hypercubes summed, "
          "kappa = %g; S / 8 pi^2 on 12^4 and P(Q = 1) on 4^4:" % (wt.P0, len(wt.FINE_GRID), wt.KAPPA))
    assert abs(sum(g[2] for g in wt.FINE_GRID) - 1) < 1e-12
    r = window(0.59)
    print("   " + window_line(0.59, r))
    wanted = (0.00748, 0.99996, 0.00378, 0.00417, 0.00762, 0.04091, 0.28179, 0.00039)
    assert same([r["f"], r["first"], r["second"]] + r["p"][:4] + [r["share"][0]], wanted, 2e-5)
    assert abs(r["p"][4] / 1.5e-07 - 1) < 0.05 and r["excess"] < 1e-7
    assert r["p"][0] < r["p"][1] < r["p"][2] < r["p"][3] and r["p"][4] < 1e-6 and r["share"][0] < r["f"] / 10
    print("   the mean of Q^2 differs from P(Q = 1) by less than 1e-7")
    from_second, from_first = (1 - r["share"][0]) * r["second"], r["share"][0] * r["first"]
    assert abs(from_second + from_first - r["p"][0]) < 1e-9 and same([from_second, from_first], (0.00378, 0.00039), 2e-5)
    assert from_second > 9 * from_first
    print("   for c = 1, %.5f of it is from the second way and %.5f from the first way" % (from_second, from_first))
    p_one, column = r["p"][0], r["p"][4]

    # c ---------------------------------------------------------------
    print("c. the exponent of W4 over kappa for the charge 1 (the first way, the integers 0): Q, S / 8 pi^2 on 12^4, the sum of a^2, "
          "and a M a for kappa / lambda = 0.25, 1, 4")
    rows = []
    for name, centre, rho, finest in (("plaquette", inst.PLAQUETTE, 0.59, ()), ("hypercube", inst.HYPERCUBE, 0.92, ((1, 1, 1, 1),))):
        rows.append(cost(centre, rho, finest))
        print("   " + cost_line(name, centre, rho, rows[-1]))
    wanted = ((1.0011, 0.1848, 0.1782, 0.1614, 0.1192),
              (1.0012, 0.2426, 0.2308, 0.2022, 0.1388))
    assert all(same(row, w, 6e-5) for row, w in zip(rows, wanted))
    assert all(abs(row[0] - 1) < 0.002 and row[1] > row[2] > row[3] > row[4] > 0 for row in rows) and rows[0][3] < m_ii[1] / 4

    # d ---------------------------------------------------------------
    edges = [act.crossing(inst.PLAQUETTE, size, 0.3, 1.2) for size in (4, 8, 12)]
    small = [act.action(4, inst.PLAQUETTE, rho)[0] for rho in TABLE]
    assert same(edges, (0.5901, 0.6075, 0.6093), 2e-4) and edges[0] < edges[1] < edges[2] < 0.61
    wanted = (0.4980, 0.5088, 0.5194, 0.5325, 0.5454, 0.5580, 0.5692, 0.5827)
    assert same(small, wanted, 6e-5) and small[4] < act.THRESHOLD < small[5] and TABLE[4:6] == (0.59, 0.60)
    print("d. the size at which S / 8 pi^2 is 6/11: %.4f (4^4), %.4f (8^4), %.4f (12^4); S / 8 pi^2 on 4^4 at the sizes %s: %s "
          "(6/11 = %.4f)"
          % (tuple(edges) + (", ".join("%.3f" % rho for rho in TABLE), ", ".join("%.4f" % s for s in small), act.THRESHOLD)))

    # e ---------------------------------------------------------------
    assert any(g[:2] == DIRECTION and g[3] == 8 for g in wt.FINE_GRID)
    phases, nus = wt.lattice_inputs(inst.PLAQUETTE, 0.59)
    held, ms = wt.holder_phases(0.59, wt.direction(*DIRECTION), 8)
    second_phases, second_nus = list(phases), list(nus)
    for site, value in zip(wt.HOLDERS, held):
        second_phases[wt.INDEX[site]] = value
    for (site, mu), value in zip(wt.P0_CUBES, ms):
        second_nus[wt.cube_index(site, mu)] = value
    more, less = [], []
    for lam in (5.0, 20.0):
        dist, base = wt.all_gaussian(second_phases, second_nus, wt.KAPPA, lam)
        assert base == 0
        more.append(dist[1] / dist[0])
        dist, base = wt.all_gaussian(phases, nus, wt.KAPPA, lam)
        assert base == 1
        less.append(dist[0] / dist[1])
    assert all(abs(x / w - 1) < 0.05 for x, w in zip(more + less, (3.2e-03, 1.6e-05, 4.6e-02, 9.5e-04)))
    assert more[0] > 1e4 * column and p_one / 2 < more[0] < 2 * p_one and more[1] < p_one / 100
    assert abs(more[0] / (count * weaker) - 1) < 0.2 and abs(more[1] / (count * weight) - 1) < 0.2
    print("e. rho = 0.590, every cube Gaussian, one integer changed on any of the %d hypercubes, weight over that of no change, for "
          "lambda = 5 and 20 (kappa = %g): the second way in the direction (%g, %g), charge 0 to 1: %.1e, %.1e; the first way, "
          "charge 1 to 0: %.1e, %.1e" % ((count, wt.KAPPA) + DIRECTION + tuple(more) + tuple(less)))

    if long_run:
        part, below = {0.59: from_second / p_one}, None
        for rho in TABLE:
            if rho != 0.59:
                row = window(rho)
                print("(long) " + window_line(rho, row))
                part[rho] = (1 - row["share"][0]) * row["second"] / row["p"][0]
                if rho == TABLE[0]:
                    below = row["first"]
                sys.stdout.flush()
        for name, centre, rho, finest in MORE:
            print("(long) " + cost_line(name, centre, rho, cost(centre, rho, finest)))
            sys.stdout.flush()
        assert len(FINER_GRID) == 416 and abs(sum(g[2] for g in FINER_GRID) - 1) < 1e-12
        r = window(0.59, FINER_GRID)
        print("(long) %d directions, rho = 0.590: the second way alone %.5f; c = 1: %.5f, c = 0.1: %.5f, c = 0.01: %.5f, "
              "c = 0.001: %.5f; c = 1 with lambda = 5: %.2e" % ((len(FINER_GRID), r["second"]) + tuple(r["p"])))
        print("(long) for c = 1, the part of P(Q = 1) that is from the second way, at the sizes %s: %s"
              % (", ".join("%.3f" % rho for rho in TABLE), ", ".join("%.0f %%" % (100 * part[rho]) for rho in TABLE)))
        print("(long) the first way alone at the size %.3f: P(Q = 1) = %.1e" % (TABLE[0], below))

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long")
