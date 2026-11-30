"""
Reference for expectation values in the original Villain model as a sum over
monopole sectors (VillainMonopoleFlux, VillainSectorExpectation,
VillainMonopoleGasExpectation, VillainMonopolePairs, VillainMonopoleField of
Operadica`Villain`).

The model: angles a on the p-cells and integers n on the (p+1)-cells of a
periodic lattice, n summed freely, with the weight exp(-(beta / 2) |F|^2),
F = da - 2 pi n.  For a real (p+1)-cochain s:

1. The integer dual model (character expansion):

       < exp(i <s, F>) >  =  sum_m exp(-|m - s|^2 / (2 beta)) / sum_m exp(-|m|^2 / (2 beta)),

   the sums over the integer (p+1)-cycles m.

2. The monopole gas.  In the sector of n (all integer fields with the same
   dn), F = da' - 2 pi (coexact part of n) - 2 pi (harmonic part), and

       < exp(i <s, F>) >_n  =  exp(-G(s) / (2 beta)) * exp(-2 pi i <s, P_coexact n>)
                                 * prod_S vartheta_S(sigma_S(n), -shat_S(s)) / vartheta_S(sigma_S(n), 0),

       vartheta_S(sigma, x) = sum_z exp(-pi t_S (z + sigma)^2 + 2 pi i (z + sigma) x),
       t_S = 2 pi beta V / L_S^2,   sigma_S(n) = (sum of n over the cells S) L_S / V,
       shat_S(s) = (sum of s over the cells S) / L_S,

   G(s) = |P_exact s|^2 (VillainSelfEnergy) and <s, P_coexact n> = <ds, Laplacian^+ dn>
   (VillainMonopoleFlux: the flux through s of the Coulomb field of the monopoles
   dn, in units of -2 pi).  The expectation value is the average over the
   sectors with the weights W(n) of monopole_reference.py; n and -n give
   complex conjugate terms.

Checked here:

 a. <s, P_coexact n> by the Green function against <s, n> - <s, P_exact n> - <s, P_harmonic n>;
 b. the ratio of theta functions as it is summed in the package against the plain sums;
 c. 1 against 2, with all monopole configurations enumerated (terms below
    exp(-30) are dropped): the XY model in two dimensions (2 x 3, 3 x 3: one
    link, two links), the gauge theory in three dimensions (2 x 2 x 2,
    2 x 2 x 3: plaquettes, two plaquettes, half a plaquette), and lattices
    with a side of length 1.  In the sector without monopoles this is the
    formula of expectation_reference.py, which is thereby checked in three
    dimensions as one term of the sum;
 d. on the lattice 3 x 1, for s = 1/2 on a loop link, the result is
    theta_2(0, exp(-1 / (2 beta))) / theta_3(0, exp(-1 / (2 beta)));
 e. the sum restricted to the smallest monopole configurations
    (VillainMonopolePairs): the error against 1 at several couplings.  On the
    lattice 2 x 2 x 2 the pairs give about two thirds of the correction; the
    rest comes mostly from layers of two pairs, whose flux through the torus
    is an integer;
 f. the strings of VillainMonopoleField: dn is the given charge.

Run:  python3 reference/gas_reference.py      (about one minute)
"""

import cmath
import math
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns
from expectation_reference import solve, dot, self_energy, expectation
import monopole_reference as mono
from monopole_reference import (volume, binom, area, subsets, gram, cycle_basis, green_matrix, coulomb, coboundary,
                                monopole_energy, sums, theta, flux_t, sector_basis, sector_weight, cholesky, unit)

CUT = 30.0
TWO_PI = 2 * math.pi


# --------------------------------------------------------------------------
# the flux of the monopole field
# --------------------------------------------------------------------------

def flux(lat, green, svec, nvec, k):
    """VillainMonopoleFlux: <s, P_coexact n> = <ds, Laplacian^+ dn>"""
    if k >= lat.d or volume(lat) == 1:
        return Fr(0)
    return coulomb(lat, green, coboundary(lat, svec, k), coboundary(lat, nvec, k), k + 1)


def flux_projection(lat, svec, nvec, k):
    """<s, n> - <s, P_exact n> - <s, P_harmonic n>"""
    both = [a + b for a, b in zip(svec, nvec)]
    exact = (self_energy(lat, both, k - 1) - self_energy(lat, svec, k - 1) - self_energy(lat, nvec, k - 1)) / 2
    harmonic = sum(Fr(a * b, volume(lat)) for a, b in zip(sums(lat, svec, k), sums(lat, nvec, k)))
    return dot(svec, nvec) - exact - harmonic


# --------------------------------------------------------------------------
# theta functions with a phase
# --------------------------------------------------------------------------

def theta_phase(t, sigma, x):
    """sum over the integers z of exp(-pi t (z + sigma)^2 + 2 pi i (z + sigma) x), by the plain sum"""
    cut = int(math.sqrt(700.0 / (math.pi * t))) + 2
    return sum(cmath.exp(-math.pi * t * (z + sigma) ** 2 + 2j * math.pi * (z + sigma) * x)
               for z in range(-cut, cut + 1) if math.pi * t * (z + sigma) ** 2 < 700)


def term(re, im):
    """exp(re + i im), with 0 below exp(-600) (as in the package: a part of a
    complex exponential can be much smaller than its modulus)"""
    return 0.0 if re < -600 else cmath.exp(complex(re, im))


def phase_ratio(t, sigma, x):
    """vartheta(sigma, x) / vartheta(sigma, 0) for sigma in [-1/2, 1/2], as in
    the package: for t >= 1 with the factor exp(-pi t sigma^2) taken out, for
    t < 1 after Poisson resummation"""
    if t >= 1:
        bound = math.ceil(math.sqrt(700.0 / (math.pi * t))) + 1
        num = sum(term(-math.pi * t * z * (z + 2 * sigma), TWO_PI * (z + sigma) * x) for z in range(-bound, bound + 1))
        den = sum(term(-math.pi * t * z * (z + 2 * sigma), 0.0) for z in range(-bound, bound + 1))
        return num / den
    bound = math.ceil(math.sqrt(700.0 * t / math.pi)) + 1
    num = sum(term(-math.pi * (w - x) ** 2 / t, TWO_PI * w * sigma)
              for w in range(math.floor(x) - bound, math.ceil(x) + bound + 1))
    den = sum(term(-math.pi * w * w / t, 0.0) * math.cos(TWO_PI * w * sigma) for w in range(-bound, bound + 1))
    return num / den


# --------------------------------------------------------------------------
# the sectors
# --------------------------------------------------------------------------

def reduced(sigma):
    return sigma - round(sigma)


def sector_factor(lat, green, beta, svec, nvec, p):
    """the expectation value in the sector of n, divided by exp(-G(s) / (2 beta))"""
    vol = volume(lat)
    out = cmath.exp(-2j * math.pi * float(flux(lat, green, svec, nvec, p + 1)))
    for S, ss, ns in zip(subsets(lat, p + 1), sums(lat, svec, p + 1), sums(lat, nvec, p + 1)):
        sigma = float(reduced(Fr(ns * area(lat, S), vol)))
        out *= phase_ratio(flux_t(lat, beta, S), sigma, -float(Fr(ss) / area(lat, S)))
    return out


def sector_expectation(lat, green, beta, svec, nvec, p):
    """VillainSectorExpectation"""
    gauss = math.exp(-float(self_energy(lat, svec, p)) / (2 * beta))
    return gauss * sector_factor(lat, green, beta, svec, nvec, p)


def gas_expectation(lat, green, beta, svec, sectors, p):
    """VillainMonopoleGasExpectation: the sector without monopoles, the listed
    sectors and their negatives"""
    num = expectation(lat, beta, svec, p)
    den = 1.0
    for nvec in sectors:
        w = sector_weight(lat, green, beta, nvec, p)
        num += 2 * w * sector_expectation(lat, green, beta, svec, nvec, p).real
        den += 2 * w
    return num / den


def monopole_pairs(lat, p):
    """VillainMonopolePairs: the basis (p+1)-cochains, one for each monopole
    configuration d(basis cochain) up to the sign; closed ones are dropped"""
    cs = cells(lat, p + 1)
    seen, out = set(), []
    for c, col in zip(cs, coboundary_columns(lat, p + 1)):
        first = next((v for v in col if v != 0), 0)
        key = tuple(-v for v in col) if first < 0 else tuple(col)
        if any(key) and key not in seen:
            seen.add(key)
            out.append(unit(lat, p + 1, c))
    return out


def monopole_field(lat, charges):
    """VillainMonopoleField: an integer (d-1)-cochain n with dn = charges (a
    dictionary: site of the d-cell -> charge, with the total charge 0).  For
    every charge a string from the origin: first in the direction 1, then 2,
    ...; a step in the direction mu to the d-cell z puts -(-1)^(mu-1) times
    the charge on the cell (z, all directions but mu)"""
    assert sum(charges.values()) == 0
    d = lat.d
    data = {}
    for y, q in charges.items():
        for mu in range(1, d + 1):
            rest = tuple(nu for nu in range(1, d + 1) if nu != mu)
            for step in range(1, y[mu - 1] + 1):
                z = tuple(y[:mu - 1]) + (step,) + (0,) * (d - mu)
                data[(z, rest)] = data.get((z, rest), 0) - (-1) ** (mu - 1) * q
    return [data.get(c, 0) for c in cells(lat, d - 1)]


# --------------------------------------------------------------------------
# enumeration
# --------------------------------------------------------------------------

def short_vectors_center(a, center, bound, visit):
    """calls visit(x, value) for all integer x with (x - center)^T a (x - center) <= bound"""
    n = len(a)
    if n == 0:
        visit((), 0.0)
        return
    r = cholesky(a)
    x = [0] * n

    def rec(i, acc):
        if i < 0:
            visit(x, acc)
            return
        part = sum(r[i][j] * (x[j] - center[j]) for j in range(i + 1, n))
        rad = math.sqrt(max(bound - acc, 0.0))
        lo = math.ceil(center[i] + (-rad - part) / r[i][i] - 1e-9)
        hi = math.floor(center[i] + (rad - part) / r[i][i] + 1e-9)
        for v in range(lo, hi + 1):
            x[i] = v
            value = r[i][i] * (v - center[i]) + part
            if acc + value * value <= bound + 1e-9:
                rec(i - 1, acc + value * value)
        x[i] = 0

    rec(n - 1, 0.0)


def dual_expectation(lat, beta, svec, p):
    """1: the sums over the integer (p+1)-cycles"""
    basis = cycle_basis(lat, p + 1)
    g = gram(basis)
    rhs = [dot(row, svec) for row in basis]
    center = solve(g, rhs)
    dist = dot(svec, svec) - dot(center, rhs)           # the squared distance from s to the span of the cycles
    a = [[v / (2.0 * beta) for v in row] for row in g]
    total = [0.0, 0.0]

    def visit_num(x, value):
        total[0] += math.exp(-value)

    def visit_den(x, value):
        total[1] += math.exp(-value)

    short_vectors_center(a, [float(c) for c in center], CUT, visit_num)
    short_vectors_center(a, [0.0] * len(basis), CUT, visit_den)
    return math.exp(-float(dist) / (2 * beta)) * total[0] / total[1]


def gas_enumerated(lat, green, beta, svec, p):
    """2, with all monopole configurations (terms below exp(-CUT) are dropped)"""
    vol = volume(lat)
    basis = sector_basis(lat, p)
    S_list = subsets(lat, p + 1)
    energy = [[float(coulomb(lat, green, mi, mj, p + 2)) for mj, _ in basis] for mi, _ in basis]
    a = [[2 * math.pi ** 2 * beta * v for v in row] for row in energy]
    ds = coboundary(lat, svec, p + 1)
    fluxes = [float(coulomb(lat, green, ds, mi, p + 2)) for mi, _ in basis]
    shifts = [[s * area(lat, S) for S, s in zip(S_list, sums(lat, n_i, p + 1))] for _, n_i in basis]
    ts = [flux_t(lat, beta, S) for S in S_list]
    xs = [-float(Fr(ss) / area(lat, S)) for S, ss in zip(S_list, sums(lat, svec, p + 1))]
    weight = [[theta(t, float(reduced(Fr(num, vol)))) / theta(t) for num in range(vol)] for t in ts]
    phase = [[phase_ratio(t, float(reduced(Fr(num, vol))), x) for num in range(vol)] for t, x in zip(ts, xs)]
    total = [0.0, 0.0]

    def visit(x, value):
        w = math.exp(-value)
        f = cmath.exp(-2j * math.pi * sum(xi * fl for xi, fl in zip(x, fluxes)))
        for j in range(len(ts)):
            num = sum(xi * sh[j] for xi, sh in zip(x, shifts)) % vol
            w *= weight[j][num]
            f *= phase[j][num]
        total[0] += w * f.real
        total[1] += w

    mono.short_vectors(a, CUT, visit)
    return math.exp(-float(self_energy(lat, svec, p)) / (2 * beta)) * total[0] / total[1]


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def combo(lat, k, data):
    return [data.get(c, 0) for c in cells(lat, k)]


def check_flux(rng):
    """a"""
    count = 0
    for dims in ((3, 4), (2, 3, 4), (3, 3, 3), (2, 2, 2, 2), (1, 2, 3)):
        lat = Torus(dims)
        green = green_matrix(lat)
        for k in range(1, lat.d + 1):
            svec = [rng.randint(-3, 3) for _ in cells(lat, k)]
            nvec = [rng.randint(-3, 3) for _ in cells(lat, k)]
            assert flux(lat, green, svec, nvec, k) == flux_projection(lat, svec, nvec, k)
            assert flux(lat, green, nvec, nvec, k) == monopole_energy(lat, green, nvec, k)
            count += 1
    return count


def check_theta(rng):
    """b"""
    worst = 0.0
    for _ in range(400):
        t = math.exp(rng.uniform(-3.0, 3.0))
        sigma = rng.uniform(-0.5, 0.5)
        x = rng.uniform(-2.0, 2.0)
        plain = theta_phase(t, sigma, x) / theta_phase(t, sigma, 0.0)
        worst = max(worst, abs(phase_ratio(t, sigma, x) - plain))
    return worst


CASES = (
    ((3, 1), 0, "half loop link", {((0, 0), (2,)): Fr(1, 2)}, (0.3, 0.7)),
    ((2, 3), 0, "one link 1", {((0, 0), (1,)): 1}, (0.3, 0.5)),
    ((2, 3), 0, "one link 2", {((0, 0), (2,)): 1}, (0.3, 0.5)),
    ((3, 3), 0, "one link", {((0, 0), (1,)): 1}, (0.4,)),
    ((3, 3), 0, "two links", {((0, 0), (1,)): 1, ((1, 0), (2,)): 1}, (0.4,)),
    ((2, 2, 1), 0, "one link 1", {((0, 0, 0), (1,)): 1}, (0.4,)),
    ((2, 2, 1), 1, "plaquette (1,2)", {((0, 0, 0), (1, 2)): 1}, (0.4,)),
    ((2, 2, 1), 1, "half plaquette (1,3)", {((0, 0, 0), (1, 3)): Fr(1, 2)}, (0.4,)),
    ((2, 2, 2), 1, "plaquette", {((0, 0, 0), (1, 2)): 1}, (0.45, 0.6)),
    ((2, 2, 2), 1, "two plaquettes", {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (1, 2)): 1}, (0.45, 0.6)),
    ((2, 2, 2), 1, "half plaquette", {((0, 0, 0), (2, 3)): Fr(1, 2)}, (0.6,)),
    ((2, 2, 2), 1, "charge 2", {((0, 0, 0), (1, 3)): 2}, (0.6,)),
    ((2, 2, 3), 1, "plaquette (1,2)", {((0, 0, 0), (1, 2)): 1}, (0.45,)),
    ((2, 2, 3), 1, "plaquette (1,3)", {((0, 0, 0), (1, 3)): 1}, (0.45,)),
    ((2, 2, 3), 1, "1 x 2 in (1,3)", {((0, 0, 0), (1, 3)): 1, ((0, 0, 1), (1, 3)): 1}, (0.45,)),
)


def check_expectations():
    """c, d, e"""
    global CUT
    lines, worst = [], 0.0
    for dims, p, name, data, betas in CASES:
        lat = Torus(dims)
        green = green_matrix(lat)
        svec = combo(lat, p + 1, data)
        pairs = monopole_pairs(lat, p)
        CUT = mono.CUT = 26.0 if dims == (2, 2, 3) else 30.0
        for beta in betas:
            dual = dual_expectation(lat, beta, svec, p)
            gas = gas_enumerated(lat, green, beta, svec, p)
            free = expectation(lat, beta, svec, p)
            first = gas_expectation(lat, green, beta, svec, pairs, p)
            assert abs(dual - gas) < (1e-6 if dims == (2, 2, 3) else 1e-8), (dims, name, beta)
            worst = max(worst, abs(dual - gas))
            lines.append((dims, p, name, beta, dual, abs(dual - gas), free, first))
            if dims == (3, 1):
                q = math.exp(-1 / (2 * beta))
                theta2 = sum(q ** ((b - 0.5) ** 2) for b in range(-40, 41))
                theta3 = sum(q ** (b * b) for b in range(-40, 41))
                assert abs(gas - theta2 / theta3) < 1e-12 and abs(dual - theta2 / theta3) < 1e-9
    CUT = mono.CUT = 30.0
    return worst, lines


def check_field(rng):
    """the strings of monopole_field: dn is the given charge"""
    count = 0
    for dims in ((3, 4), (2, 3, 4), (2, 2, 2), (3, 3, 3), (2, 2, 2, 3)):
        lat = Torus(dims)
        top = cells(lat, lat.d)
        for trial in range(4):
            sites = rng.sample([c[0] for c in top], 4)
            values = [rng.randint(-3, 3) for _ in range(3)]
            charges = dict(zip(sites, values + [-sum(values)]))
            nvec = monopole_field(lat, charges)
            assert coboundary(lat, nvec, lat.d - 1) == [charges.get(c[0], 0) for c in top]
            count += 1
    return count


def check_pairs_only():
    """e: the smallest monopole configurations only, at larger couplings,
    against the integer dual model"""
    global CUT
    CUT = mono.CUT = 30.0
    lines = []
    lat = Torus((2, 2, 2))
    green = green_matrix(lat)
    svec = combo(lat, 2, {((0, 0, 0), (1, 2)): 1})
    pairs = monopole_pairs(lat, 1)
    for beta in (0.7, 0.9, 1.1):
        dual = dual_expectation(lat, beta, svec, 1)
        free = expectation(lat, beta, svec, 1)
        first = gas_expectation(lat, green, beta, svec, pairs, 1)
        lines.append((beta, dual, free - dual, first - dual))
    CUT = mono.CUT = 30.0
    return lines


def test_numbers():
    """the numbers used in Tests/Villain.wlt"""
    out = []
    out.append(("the number of VillainMonopolePairs: (3,4) p=0, (2,2,2) p=1, (2,3,4) p=1, (2,3,4) p=0, (2,1) p=0, (3,4) p=1",
                [len(monopole_pairs(Torus(dims), p)) for dims, p in (((3, 4), 0), ((2, 2, 2), 1), ((2, 3, 4), 1),
                                                                      ((2, 3, 4), 0), ((2, 1), 0), ((3, 4), 1))]))
    lat = Torus((2, 3, 4))
    green = green_matrix(lat)
    plaq = {S: unit(lat, 2, ((0, 0, 0), S)) for S in ((1, 2), (1, 3), (2, 3))}
    other = unit(lat, 2, ((1, 1, 2), (1, 2)))
    rect = combo(lat, 2, {((0, 0, 0), (2, 3)): 1, ((0, 0, 1), (2, 3)): 1, ((0, 1, 0), (2, 3)): 1, ((0, 1, 1), (2, 3)): 1})
    out.append(("2x3x4: flux of plaquette (1,2) with (1,2) elsewhere, with (1,3), with (2,3); of the 2x2 rectangle in (2,3) "
                "with the plaquettes (2,3), (1,2)",
                [str(flux(lat, green, plaq[(1, 2)], v, 2)) for v in (other, plaq[(1, 3)], plaq[(2, 3)])]
                + [str(flux(lat, green, rect, v, 2)) for v in (plaq[(2, 3)], plaq[(1, 2)])]))
    shifted = unit(lat, 2, ((1, 0, 0), (2, 3)))
    out.append(("2x3x4, beta = 0.5: sector expectation of the plaquette (2,3) in the sector of the plaquette (2,3) at "
                "(1,0,0), of (1,3) at the origin; of the rectangle in the sector of (2,3) at (1,0,0)",
                [sector_expectation(lat, green, 0.5, plaq[(2, 3)], shifted, 1),
                 sector_expectation(lat, green, 0.5, plaq[(2, 3)], plaq[(1, 3)], 1),
                 sector_expectation(lat, green, 0.5, rect, shifted, 1)]))
    pairs = monopole_pairs(lat, 1)
    out.append(("2x3x4, beta = 0.5 and 0.8: free, and with the pairs: plaquette (2,3); beta = 0.8: the rectangle",
                [expectation(lat, 0.5, plaq[(2, 3)], 1), gas_expectation(lat, green, 0.5, plaq[(2, 3)], pairs, 1),
                 expectation(lat, 0.8, plaq[(2, 3)], 1), gas_expectation(lat, green, 0.8, plaq[(2, 3)], pairs, 1),
                 expectation(lat, 0.8, rect, 1), gas_expectation(lat, green, 0.8, rect, pairs, 1)]))
    field = monopole_field(lat, {(1, 2, 3): 1, (0, 1, 0): -2, (1, 0, 2): 1})
    out.append(("2x3x4: the field of the charges 1 at (1,2,3), -2 at (0,1,0), 1 at (1,0,2): the number of nonzero cells, "
                "the energy, the flux through the plaquette (2,3) and the rectangle",
                [sum(1 for v in field if v != 0), str(monopole_energy(lat, green, field, 2)),
                 str(flux(lat, green, plaq[(2, 3)], field, 2)), str(flux(lat, green, rect, field, 2))]))
    out.append(("2x3x4, beta = 0.5: the weight of this sector, the expectation of the plaquette (2,3) in it, "
                "the plaquette with the pairs and this sector",
                [sector_weight(lat, green, 0.5, field, 1), sector_expectation(lat, green, 0.5, plaq[(2, 3)], field, 1),
                 gas_expectation(lat, green, 0.5, plaq[(2, 3)], pairs + [field], 1)]))
    lat = Torus((3, 4))
    green = green_matrix(lat)
    link = unit(lat, 1, ((0, 0), (1,)))
    path = combo(lat, 1, {((0, 0), (1,)): 1, ((1, 0), (2,)): 1})
    pairs = monopole_pairs(lat, 0)
    out.append(("3x4 XY, beta = 0.6: one link, a path of two links: free and with the vortex pairs",
                [expectation(lat, 0.6, link, 0), gas_expectation(lat, green, 0.6, link, pairs, 0),
                 expectation(lat, 0.6, path, 0), gas_expectation(lat, green, 0.6, path, pairs, 0)]))
    lat = Torus((2, 2, 2))
    green = green_matrix(lat)
    plaquette = unit(lat, 2, ((0, 0, 0), (1, 2)))
    pairs = monopole_pairs(lat, 1)
    out.append(("2x2x2, beta = 0.9: plaquette: free, with the pairs, exact (integer dual model)",
                [expectation(lat, 0.9, plaquette, 1), gas_expectation(lat, green, 0.9, plaquette, pairs, 1),
                 dual_expectation(lat, 0.9, plaquette, 1)]))
    return out


def main():
    import random
    rng = random.Random(20261130)
    print("<s, P_coexact n>: the Green function against the projections ", check_flux(rng))
    print("the strings of monopole_field: dn is the given charge ", check_field(rng))
    worst = check_theta(rng)
    print("the ratio of theta functions with a phase against the plain sums   largest error %.1e" % worst)
    assert worst < 1e-12
    worst, lines = check_expectations()
    for dims, p, name, beta, dual, diff, free, first in lines:
        print("  %-10s p = %d  %-22s beta = %-4s  exact %.10f   monopole gas - exact %8.1e   free %.6f   pairs %.6f"
              % (dims, p, name, beta, dual, diff, free, first))
    print("the integer dual model against the sum over the monopole sectors   True   largest difference %.1e" % worst)
    for beta, dual, dfree, dfirst in check_pairs_only():
        print("  2x2x2 plaquette  beta = %.1f  exact %.10f   free - exact %9.2e   with the pairs - exact %9.2e"
              % (beta, dual, dfree, dfirst))
    for name, value in test_numbers():
        print(" ", name, ":", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
