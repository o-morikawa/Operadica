"""
Reference for the observables of compact U(1) link variables
(LinkPathAngle, WilsonLoopAngles, WilsonLoopAverage, PolyakovLoopAngles of
Operadica`Villain`).

Angles are in turns (theta / 2 pi) and exact (fractions).  A path starts at a
site and makes steps +mu or -mu; a step +mu from y adds the angle of the link
(y; mu), a step -mu from y subtracts the angle of the link (y - e_mu; mu).

Checked here:

 1. on arrays, the angles of the r x t rectangular loops (r links in the
    direction mu, then t in the direction nu, and back) agree with the sums
    along the paths, for every base point, also when a side is as long as the
    lattice or longer; the 1 x 1 loop is the coboundary;
 2. closed paths do not change under gauge transformations of the links;
 3. Stokes: for the Villain field of the links, the angle of a rectangular
    loop minus the sum of the reduced plaquette angles F over the rectangle is
    an integer (so the Wilson loop is exp(i sum of F));
 4. the Polyakov loops (the sums around a direction of the torus): the
    difference between neighbouring loops is the sum of the plaquette angles
    between them; adding w / k for a closed integer 1-cochain w that winds
    once (the Z_k 1-form symmetry) multiplies them by exp(2 pi i / k) and
    leaves the rectangular loops alone;
 5. for the configuration of constant curvature with the Chern numbers z the
    r x t Wilson loop in the (mu, nu) plane is exp(2 pi i r t z / (L_mu L_nu)).

The numbers printed at the end are the expected values of the tests
Villain-link-path, Villain-Wilson-loops and Villain-Polyakov-loops.

Run:  python3 reference/observables_reference.py      (about 1 second)
"""

import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import cubical_reference as cr
import links_reference as lk
import array_reference as ar
from oddlevel_reference import Torus


# --------------------------------------------------------------------------
# paths
# --------------------------------------------------------------------------

def step_back(lat, y, mu):
    z = list(y)
    z[mu - 1] = (z[mu - 1] - 1) % lat.dims[mu - 1]
    return tuple(z)


def path_angle(lat, t, x, steps):
    """LinkPathAngle: the sum of the 1-cochain t along the path from x"""
    y, tot = tuple(x), 0
    for st in steps:
        mu = abs(st)
        if st > 0:
            tot += t(y, (mu,))
            y = lat.shift(y, [mu])
        else:
            y = step_back(lat, y, mu)
            tot -= t(y, (mu,))
    return tot


def rectangle(mu, r, nu, t):
    return [mu] * r + [nu] * t + [-mu] * r + [-nu] * t


# --------------------------------------------------------------------------
# arrays
# --------------------------------------------------------------------------

def rotate(arr, mu, j):
    for _ in range(j):
        arr = arr.rotate(mu)
    return arr


def line(arr, mu, r):
    """the sums over r consecutive links in the direction mu"""
    return ar.total([rotate(arr, mu, j) for j in range(r)], arr.dims)


def wilson_angles(lat, links, mu, r, nu, t):
    """WilsonLoopAngles: the array of the angles of the r x t loops"""
    lm, ln = line(links[(mu,)], mu, r), line(links[(nu,)], nu, t)
    return lm + rotate(ln, mu, r) - rotate(lm, nu, t) - ln


def polyakov_angles(lat, links, mu):
    """PolyakovLoopAngles: the sums around the direction mu, as a dict from the
    transverse coordinates (the point without its coordinate mu)"""
    out = {}
    for x in lat.points():
        key = x[:mu - 1] + x[mu:]
        out[key] = out.get(key, 0) + links[(mu,)][x]
    return out


def rectangle_sum(arr, mu, r, nu, t):
    """the sums of a plaquette array over the r x t rectangles"""
    return ar.total([rotate(rotate(arr, mu, i), nu, j) for i in range(r) for j in range(t)], arr.dims)


def cosine(turns):
    """cos(2 pi turns) for turns a multiple of 1/4, exactly; a float otherwise"""
    q = turns % 1
    exact = {Fr(0): 1, Fr(1, 4): 0, Fr(1, 2): -1, Fr(3, 4): 0}
    return exact[q] if q in exact else math.cos(2 * math.pi * float(q))


def wilson_average(lat, links, r, t):
    """WilsonLoopAverage: the mean of cos over all base points, all planes and
    both shapes"""
    vals = []
    for mu in range(1, lat.d):
        for nu in range(mu + 1, lat.d + 1):
            for (a, b) in ((r, t), (t, r)):
                vals.extend(cosine(v) for v in wilson_angles(lat, links, mu, a, nu, b).flat)
    return sum(vals) / len(vals) if any(isinstance(v, float) for v in vals) else Fr(sum(vals), len(vals))


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def random_links(lat, rng, den=12, big=3):
    return lat.table(1, {c: Fr(rng.randint(-big * den, big * den), den) for c in lat.cells(1)})


def check_loops(dims, rng):
    lat = Torus(dims)
    d = lat.d
    t = random_links(lat, rng)
    links = ar.tabulate(lat, t)
    dt = ar.a_delta(lat, links, 1)
    lam = lk.random_gauge(lat, rng)
    tg = lk.add(lat, 1, t, cr.delta(lam))
    links_g = ar.tabulate(lat, tg)
    alpha, n, f = ar.a_from_links(lat, links)
    count = 0
    for mu, nu in itertools.permutations(range(1, d + 1), 2):
        for r in (1, 2, dims[mu - 1], dims[mu - 1] + 1):
            for s in (1, 3):
                w = wilson_angles(lat, links, mu, r, nu, s)
                # 1. the sums along the paths
                assert all(w[x] == path_angle(lat, t, x, rectangle(mu, r, nu, s)) for x in lat.points())
                # 2. gauge invariance, exactly
                assert w.flat == wilson_angles(lat, links_g, mu, r, nu, s).flat
                # 3. Stokes
                key, sign = ((mu, nu), 1) if mu < nu else ((nu, mu), -1)
                surf = rectangle_sum(f[key], mu, r, nu, s)
                assert all((u - sign * v).denominator == 1 for u, v in zip(w.flat, surf.flat))
                count += 1
        # the 1 x 1 loop is the coboundary
        key, sign = ((mu, nu), 1) if mu < nu else ((nu, mu), -1)
        assert wilson_angles(lat, links, mu, 1, nu, 1).flat == (sign * dt[key]).flat
    # closed paths in general: a random walk and its way back along another route
    for trial in range(20):
        x = tuple(rng.randrange(L) for L in dims)
        there = [rng.choice([1, -1]) * rng.randint(1, d) for _ in range(rng.randint(1, 9))]
        closed = there + [-st for st in sorted(there, key=lambda st: rng.random())]
        assert path_angle(lat, t, x, closed) == path_angle(lat, tg, x, closed)
        assert path_angle(lat, t, x, there + [-st for st in reversed(there)]) == 0
    return count


def check_polyakov(dims, rng):
    lat = Torus(dims)
    d = lat.d
    t = random_links(lat, rng)
    links = ar.tabulate(lat, t)
    dt = ar.a_delta(lat, links, 1)
    tg = lk.add(lat, 1, t, cr.delta(lk.random_gauge(lat, rng)))
    for nu in range(1, d + 1):
        pol = polyakov_angles(lat, links, nu)
        # the path around the torus, from every starting point
        for x in lat.points():
            assert pol[x[:nu - 1] + x[nu:]] == path_angle(lat, t, x, [nu] * dims[nu - 1])
        assert pol == polyakov_angles(lat, ar.tabulate(lat, tg), nu)
        # neighbouring loops differ by the plaquettes between them
        for mu in range(1, d + 1):
            if mu == nu:
                continue
            key, sign = ((mu, nu), 1) if mu < nu else ((nu, mu), -1)
            strip = line(dt[key], nu, dims[nu - 1])
            for x in lat.points():
                y = lat.shift(x, [mu])
                assert pol[y[:nu - 1] + y[nu:]] - pol[x[:nu - 1] + x[nu:]] == sign * strip[x]
        # the Z_k 1-form symmetry: a wall that winds once around the direction nu
        k = 3
        wall = lat.formula(1, lambda x, S, nu=nu: 1 if S == (nu,) and x[nu - 1] == 0 else 0)
        tk = lk.add(lat, 1, t, cr.comb(lat, 1, [(Fr(1, k), wall)]))
        links_k = ar.tabulate(lat, tk)
        polk = polyakov_angles(lat, links_k, nu)
        assert all(polk[key] - pol[key] == Fr(1, k) for key in pol)
        for mu in range(1, d + 1):
            if mu != nu:
                assert polyakov_angles(lat, links_k, mu) == polyakov_angles(lat, links, mu)
                assert (wilson_angles(lat, links_k, mu, 2, nu, 2).flat ==
                        wilson_angles(lat, links, mu, 2, nu, 2).flat)
    return True


def check_uniform(dims, z, rng):
    """5. constant curvature: the r x t loop is exp(2 pi i r t z / (L L))"""
    lat = Torus(dims)
    t = lk.add(lat, 1, lk.uniform_flux(lat, z), cr.delta(lk.random_gauge(lat, rng)))
    links = ar.tabulate(lat, t)
    for (mu, nu), zz in z.items():
        for r in (1, 2, 3):
            for s in (1, 2):
                w = wilson_angles(lat, links, mu, r, nu, s)
                want = Fr(r * s * zz, dims[mu - 1] * dims[nu - 1])
                assert all((v - want).denominator == 1 for v in w.flat)
    return True


# --------------------------------------------------------------------------
# the numbers of the tests of the package
# --------------------------------------------------------------------------

def test_numbers():
    out = {}
    # ---- Villain-Wilson-loops, dims {3, 4, 5}: all checks are True there; the
    #      values at one base point pin the conventions
    lat = Torus((3, 4, 5))
    z = {(1, 2): 1, (1, 3): -1, (2, 3): 0}
    t = lk.add(lat, 1, lk.uniform_flux(lat, z), lk.test_noise(lat, 252), cr.delta(lk.test_gauge(lat)))
    links = ar.tabulate(lat, t)
    w = wilson_angles(lat, links, 1, 2, 3, 3)
    out["3x4x5: the 2 x 3 loop in the (1, 3) plane at {1, 2, 3} and at {0, 0, 0}, in units of 2 pi"] = (
        str(w[(1, 2, 3)]), str(w[(0, 0, 0)]))
    w = wilson_angles(lat, links, 2, 4, 3, 1)
    out["3x4x5: the 4 x 1 loop in the (2, 3) plane at {1, 2, 3}"] = str(w[(1, 2, 3)])
    alpha, n, f = ar.a_from_links(lat, links)
    out["3x4x5 admissible"] = ar.a_admissible(f)
    w = wilson_angles(lat, links, 1, 2, 2, 2)
    surf = rectangle_sum(f[(1, 2)], 1, 2, 2, 2)
    out["3x4x5: (2 x 2 loop - sum of F) / 2 pi in the (1, 2) plane: the values that occur"] = sorted(
        set(int(u - v) for u, v in zip(w.flat, surf.flat)))
    # ---- Villain-Polyakov-loops
    pol = polyakov_angles(lat, links, 2)
    out["3x4x5: Polyakov loops around the direction 2, in units of 2 pi, rows x1, columns x3"] = [
        [str(pol[(x1, x3)]) for x3 in range(5)] for x1 in range(3)]
    lat4 = Torus((4, 4, 4))
    u = ar.tabulate(lat4, lk.uniform_flux(lat4, z))
    pol = polyakov_angles(lat4, u, 2)
    out["4^3 constant curvature: Polyakov loops around 2, modulo 1, rows x1, columns x3"] = [
        [str(pol[(x1, x3)] % 1) for x3 in range(4)] for x1 in range(4)]
    pol = polyakov_angles(lat4, u, 1)
    out["4^3 constant curvature: Polyakov loops around 1, modulo 1, rows x2, columns x3"] = [
        [str(pol[(x2, x3)] % 1) for x3 in range(4)] for x2 in range(4)]
    # ---- the averages on 4^3 with constant curvature
    out["4^3 averages (2,2), (2,4), (4,4)"] = [str(wilson_average(lat4, u, r, s)) for r, s in ((2, 2), (2, 4), (4, 4))]
    out["4^3 average (1,1) and (1 + 2 cos(pi/8)) / 3"] = (wilson_average(lat4, u, 1, 1),
                                                         (1 + 2 * math.cos(math.pi / 8)) / 3)
    out["4^3 average (1,2) and (1 + 2 cos(pi/4)) / 3"] = (wilson_average(lat4, u, 1, 2),
                                                         (1 + 2 * math.cos(math.pi / 4)) / 3)
    return out


def main():
    rng = random.Random(20261203)
    counts = [check_loops(dims, rng) for dims in ((3, 4), (3, 4, 5), (2, 3, 2, 3))]
    print("rectangular loops: paths, gauge invariance, Stokes  True", counts)
    assert all(check_polyakov(dims, rng) for dims in ((3, 4), (3, 4, 5), (2, 3, 2, 3)))
    print("Polyakov loops: paths, gauge invariance, differences, the 1-form symmetry  True")
    assert check_uniform((4, 4, 4), {(1, 2): 1, (1, 3): -1, (2, 3): 0}, rng)
    assert check_uniform((3, 4, 5), {(1, 2): 2, (1, 3): -1, (2, 3): 1}, rng)
    assert check_uniform((3, 3, 3, 3), {(1, 2): 1, (3, 4): -1, (1, 3): 1, (2, 4): 1}, rng)
    print("constant curvature: the r x t loop is exp(2 pi i r t z / (L L))  True")
    for key, val in test_numbers().items():
        print(" ", key, val)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
