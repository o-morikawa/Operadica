"""
Reference for the 't Hooft operators of the modified Villain theory and for the
duality with operators (VillainDualCochain, VillainTHooftExpectation of
Operadica`Villain`).

The modified Villain theory of a p-cochain a on a periodic lattice: integers n
on the (p+1)-cells with dn = 0, weight exp(-(beta / 2) |F|^2), F = da - 2 pi n.
The 't Hooft operator of an integer (p+1)-cochain n0 replaces the constraint
dn = 0 by dn = d n0: it creates the monopoles d n0, and n0 is its Dirac sheet.
Together with the Wilson operator exp(i <s, F>) of a (p+1)-cochain s:

    Q_beta(s, n0) = < exp(i <s, F>) T(n0) >
                  = W(n0) * < exp(i <s, F>) >_(sector of n0)
                  = exp(-G(s) / (2 beta) - 2 pi^2 beta E(n0) - 2 pi i <s, P_coexact n0>)
                      * prod_S vartheta_S(sigma_S(n0), -shat_S(s)) / vartheta_S(0, 0)

in the notation of monopole_reference.py (W: VillainSectorWeight) and
gas_reference.py (VillainSectorExpectation); the normalization is the
partition function of the modified Villain theory.

The dual cochain of a k-cochain c is the (d-k)-cochain *c with

    (*c)(x + e_S, complement of S) = sign(S, complement of S) c(x, S),

e_S the sum of the unit vectors of the directions S; then the integral of
a cup *c is <a, c>, the sum of a c over the k-cells.

The duality.  With beta' = 1 / (4 pi^2 beta) and Q' the same function for the
theory of a (d-p-2)-cochain, for real s and n0 of degree k = p + 1, 1 <= k <= d - 1:

    Q_beta(s, n0) = exp(-2 pi i <s, n0>) * Q'_beta'(*n0, -*s).

For integer s and n0 the phase is 1: the Wilson operator of s becomes the
't Hooft operator of -*s, and the 't Hooft operator of n0 becomes the Wilson
operator of *n0.  For a Wilson operator of a charge that is not an integer the
two sides differ by the phase: such an operator depends on its surface, and
the phase counts the crossings of this surface with the Dirac sheet.

Why: * is an isometry with d * = +-* d^dagger, so it exchanges the exact and
the coexact parts (G(*n) = E(n), E(*s) = G(s)); t'_(complement of S) = 1 / t_S;
the Poisson formula gives
    vartheta(sigma, -x; t) = t^(-1/2) exp(-2 pi i sigma x) vartheta(x, sigma; 1 / t);
and <s, P_coexact n> + <s, P_harmonic n> = <s, n> - <s, P_exact n>.

Checked here:

 a. the dual cochain: the integral of a cup *c is <a, c>; * is an isometry;
    ** is (-1)^(k(d-k)) times the translation by one step in every direction;
    d * c = (-1)^k * d^dagger c;  G(*c) = E(c) and E(*c) = G(c); the sums over
    the cells of the directions S;
 b. Q against a computation that does not use the Hodge decomposition of
    this package: the exact part is projected out by solving the normal
    equations of the coboundary, and the closed integer fields are summed as
    the classes z_S times the integer cocycles (1 on the cells (x, S) with
    x_mu = 0 for mu in S);
 c. the duality for integer s and n0, with both sides from b (no formula of
    the package) and with both sides from the formula;
 d. the duality with the phase for rational s and n0;
 e. on large lattices (Fourier transformation): the vortex-antivortex
    correlation function of the XY-type model in two dimensions against the
    correlation function of the two ends of the path at the dual coupling;
    the monopole-antimonopole correlation function in three dimensions against
    the correlation function of the dual scalar; in four dimensions at the
    self-dual coupling beta = 1 / (2 pi) the 't Hooft loop against the Wilson loop.

Run:  python3 reference/thooft_reference.py      (about 30 seconds)
"""

import cmath
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns
from expectation_reference import dot, self_energy, expectation
from monopole_reference import volume, area, subsets, green_matrix, monopole_energy, sums, sector_weight, unit
import gas_reference as gas
import fourier_reference as fou
from fourier_reference import combo, rectangle

TWO_PI = 2 * math.pi


def dual_coupling(beta):
    return 1.0 / (4 * math.pi ** 2 * beta)


# --------------------------------------------------------------------------
# the dual cochain
# --------------------------------------------------------------------------

def perm_sign(seq):
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1


def complement(lat, S):
    return tuple(mu for mu in range(1, lat.d + 1) if mu not in S)


def dual_cochain(lat, vec, k):
    """VillainDualCochain: (*c)(x + e_S, complement) = sign(S, complement) c(x, S)"""
    index = {c: i for i, c in enumerate(cells(lat, lat.d - k))}
    out = [0] * len(index)
    for value, (x, S) in zip(vec, cells(lat, k)):
        if value != 0:
            rest = complement(lat, S)
            out[index[(lat.shift(x, S), rest)]] = perm_sign(S + rest) * value
    return out


def negative(vec):
    return [-v for v in vec]


def cup_integral(lat, avec, bvec, k):
    """the integral of a cup b for a k-cochain a and a (d-k)-cochain b"""
    index = {c: i for i, c in enumerate(cells(lat, lat.d - k))}
    tot = 0
    for value, (x, S) in zip(avec, cells(lat, k)):
        if value != 0:
            rest = complement(lat, S)
            tot += perm_sign(S + rest) * value * bvec[index[(lat.shift(x, S), rest)]]
    return tot


def coboundary_of(lat, vec, k):
    cols = coboundary_columns(lat, k)
    rows = len(cells(lat, k + 1))
    return [sum(v * col[r] for v, col in zip(vec, cols) if v != 0) for r in range(rows)]


def adjoint_of(lat, vec, k):
    """d^dagger of the k-cochain: a (k-1)-cochain"""
    return [dot(col, vec) for col in coboundary_columns(lat, k - 1)]


def translate_all(lat, vec, k):
    """the cochain moved by one step in every direction: value at x + (1, ..., 1) is the old value at x"""
    index = {c: i for i, c in enumerate(cells(lat, k))}
    out = [0] * len(vec)
    everything = tuple(range(1, lat.d + 1))
    for value, (x, S) in zip(vec, cells(lat, k)):
        out[index[(lat.shift(x, everything), S)]] = value
    return out


# --------------------------------------------------------------------------
# the expectation value of a Wilson and a 't Hooft operator: the formula
# --------------------------------------------------------------------------

def thooft(lat, green, beta, svec, nvec, k):
    """VillainTHooftExpectation[beta, s, n, dims]: Q_beta(s, n) for k-cochains (the theory of a (k-1)-cochain)"""
    return sector_weight(lat, green, beta, nvec, k - 1) * gas.sector_expectation(lat, green, beta, svec, nvec, k - 1)


def pairing(u, v):
    return sum(Fr(a) * Fr(b) for a, b in zip(u, v))


# --------------------------------------------------------------------------
# the same without the Hodge decomposition of the package
# --------------------------------------------------------------------------

def solve_any(mat, rhs):
    """a solution of a consistent linear system (the free variables are 0)"""
    rows = [[Fr(v) for v in r] + [Fr(b)] for r, b in zip(mat, rhs)]
    ncols = len(mat[0])
    pivots, r = [], 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = 1 / rows[r][c]
        rows[r] = [v * inv for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
    assert all(row[-1] == 0 for row in rows[r:])
    out = [Fr(0)] * ncols
    for i, c in enumerate(pivots):
        out[c] = rows[i][-1]
    return out


class Projector:
    """the projection of the k-cochains on the complement of the exact ones"""

    def __init__(self, lat, k):
        self.cols = coboundary_columns(lat, k - 1)
        self.normal = [[dot(a, b) for b in self.cols] for a in self.cols]

    def __call__(self, vec):
        a = solve_any(self.normal, [dot(col, vec) for col in self.cols])
        exact = [sum(ai * col[r] for ai, col in zip(a, self.cols) if ai != 0) for r in range(len(vec))]
        return [Fr(v) - e for v, e in zip(vec, exact)]


def class_cocycle(lat, S):
    """the integer cocycle of the class S: 1 on the cells (x, S) with x_mu = 0 for mu in S"""
    return [1 if T == S and all(x[mu - 1] == 0 for mu in S) else 0 for x, T in cells(lat, len(S))]


def plain_sum(lat, proj, beta, svec, nvec, k, cut):
    """the sum over the classes z of exp(-2 pi^2 beta |v|^2 - 2 pi i <s, v>), v = (1 - P_exact)(n + z omega)"""
    base = proj(nvec)
    reps = [proj(class_cocycle(lat, S)) for S in subsets(lat, k)]
    vectors = [base] + reps
    gram = [[float(pairing(u, v)) for v in vectors] for u in vectors]
    lin = [float(pairing(svec, v)) for v in vectors]
    tot = 0j
    for z in itertools.product(range(-cut, cut + 1), repeat=len(reps)):
        coeff = (1,) + z
        norm = sum(coeff[i] * coeff[j] * gram[i][j] for i in range(len(coeff)) for j in range(len(coeff)))
        re = -2 * math.pi ** 2 * beta * norm
        if re > -700:
            tot += cmath.exp(complex(re, -TWO_PI * sum(c * l for c, l in zip(coeff, lin))))
    return tot


def plain(lat, proj, beta, svec, nvec, k, cut):
    """Q_beta(s, n) from the definition"""
    zero = [0] * len(svec)
    exact = pairing(svec, svec) - pairing(svec, proj(svec))
    return (math.exp(-float(exact) / (2 * beta)) * plain_sum(lat, proj, beta, svec, nvec, k, cut)
            / plain_sum(lat, proj, beta, zero, zero, k, cut).real)


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def random_sparse(lat, k, rng, count, values=(-2, -1, 1, 2)):
    cs = cells(lat, k)
    data = {}
    for _ in range(count):
        data[rng.choice(cs)] = rng.choice(values)
    return combo(lat, k, data)


def check_dual(rng):
    """a"""
    count = 0
    for dims in ((2, 3), (3, 3), (3, 1), (2, 2, 2), (2, 2, 3), (2, 3, 4), (2, 2, 2, 2), (2, 1, 2, 3)):
        lat = Torus(dims)
        green = green_matrix(lat)
        for k in range(0, lat.d + 1):
            for _ in range(3):
                c = [rng.randint(-2, 2) for _ in cells(lat, k)]
                a = [rng.randint(-2, 2) for _ in cells(lat, k)]
                star = dual_cochain(lat, c, k)
                assert cup_integral(lat, a, star, k) == dot(a, c)
                assert dot(star, star) == dot(c, c)
                twice = dual_cochain(lat, star, lat.d - k)
                assert twice == [(-1) ** (k * (lat.d - k)) * v for v in translate_all(lat, c, k)]
                if k >= 1:
                    lhs = coboundary_of(lat, star, lat.d - k)
                    rhs = dual_cochain(lat, adjoint_of(lat, c, k), k - 1)
                    assert lhs == [(-1) ** k * v for v in rhs], (dims, k)
                if 1 <= k <= lat.d - 1:
                    assert self_energy(lat, star, lat.d - k - 1) == monopole_energy(lat, green, c, k)
                    assert monopole_energy(lat, green, star, lat.d - k) == self_energy(lat, c, k - 1)
                for S, total in zip(subsets(lat, k), sums(lat, c, k)):
                    rest = complement(lat, S)
                    other = dict(zip(subsets(lat, lat.d - k), sums(lat, star, lat.d - k)))
                    assert other[rest] == perm_sign(S + rest) * total
                count += 1
    return count


def gauss_factor(lat, green, beta, svec, nvec, k):
    """exp(-G(s) / (2 beta) - 2 pi^2 beta E(n)): the size of Q without the flux sectors"""
    return math.exp(-float(self_energy(lat, svec, k - 1)) / (2 * beta)
                    - 2 * math.pi ** 2 * beta * float(monopole_energy(lat, green, nvec, k)))


def difference(lhs, rhs, size):
    """the difference relative to the larger of |lhs| and 10^-6 times the size
    (Q vanishes for some s and n, by the sum over the flux sectors)"""
    return abs(lhs - rhs) / max(abs(lhs), 1e-6 * size)


def class_cut(lat, beta, k):
    """the classes z with exp(-2 pi^2 beta V z^2 / L_S^2) above exp(-28)"""
    slowest = min(TWO_PI * math.pi * beta * volume(lat) / area(lat, S) ** 2 for S in subsets(lat, k))
    return math.ceil(math.sqrt(28.0 / slowest))


def check_plain(rng):
    """b and c"""
    worst_formula, worst_duality, count = 0.0, 0.0, 0
    cases = (((2, 2), 1, 0.3), ((2, 3), 1, 0.21), ((3, 3), 1, 0.17), ((2, 2, 2), 1, 0.11),
             ((2, 2, 2), 2, 0.3), ((2, 2, 3), 2, 0.25), ((2, 2, 2, 2), 2, 1 / TWO_PI))
    for dims, k, beta in cases:
        lat = Torus(dims)
        green = green_matrix(lat)
        proj, dual_proj = Projector(lat, k), Projector(lat, lat.d - k)
        other = dual_coupling(beta)
        cut, dual_cut = class_cut(lat, beta, k), class_cut(lat, other, lat.d - k)
        for trial in range(3):
            s = random_sparse(lat, k, rng, 2, values=(-1, 1))
            n = random_sparse(lat, k, rng, 1 + trial % 2, values=(-1, 1))
            size = gauss_factor(lat, green, beta, s, n, k)
            direct = plain(lat, proj, beta, s, n, k, cut)
            formula = thooft(lat, green, beta, s, n, k)
            worst_formula = max(worst_formula, difference(direct, formula, size))
            star_n, star_s = dual_cochain(lat, n, k), negative(dual_cochain(lat, s, k))
            dual_direct = plain(lat, dual_proj, other, star_n, star_s, lat.d - k, dual_cut)
            worst_duality = max(worst_duality, difference(direct, dual_direct, size))
            count += 1
    return worst_formula, worst_duality, count


def check_duality(rng):
    """c and d, from the formula"""
    worst_integer, worst_real, count = 0.0, 0.0, 0
    for dims in ((2, 3), (3, 3), (3, 1), (2, 2, 2), (2, 2, 3), (2, 3, 4), (2, 2, 2, 2), (2, 1, 2, 3)):
        lat = Torus(dims)
        green = green_matrix(lat)
        for k in range(1, lat.d):
            for beta in (0.05, 0.3, 1.1):
                other = dual_coupling(beta)
                for trial in range(2):
                    s = random_sparse(lat, k, rng, 2)
                    n = random_sparse(lat, k, rng, 2, values=(-1, 1))
                    size = gauss_factor(lat, green, beta, s, n, k)
                    if size < 1e-250:
                        continue
                    lhs = thooft(lat, green, beta, s, n, k)
                    rhs = thooft(lat, green, other, dual_cochain(lat, n, k), negative(dual_cochain(lat, s, k)), lat.d - k)
                    worst_integer = max(worst_integer, difference(lhs, rhs, size))
                    s = [Fr(v, rng.choice((2, 3, 5))) for v in s]
                    n = [Fr(v, rng.choice((1, 2, 3))) for v in n]
                    size = gauss_factor(lat, green, beta, s, n, k)
                    lhs = thooft(lat, green, beta, s, n, k)
                    rhs = thooft(lat, green, other, dual_cochain(lat, n, k), negative(dual_cochain(lat, s, k)), lat.d - k)
                    rhs *= cmath.exp(-2j * math.pi * float(pairing(s, n)))
                    worst_real = max(worst_real, difference(lhs, rhs, size))
                    count += 1
    return worst_integer, worst_real, count


# --------------------------------------------------------------------------
# large lattices
# --------------------------------------------------------------------------

def fourier_thooft(lat, beta, svec, nvec, k):
    """VillainTHooftExpectation[..., Method -> "Fourier"]"""
    return fou.fourier_sector_weight(lat, beta, nvec, k) * fou.fourier_sector_expectation(lat, beta, svec, nvec, k)


def path(lat, mu, length):
    data = {}
    for i in range(length):
        x = [0] * lat.d
        x[mu - 1] = i
        data[(tuple(x), (mu,))] = 1
    return combo(lat, 1, data)


def check_large():
    """e"""
    worst = 0.0
    out = []
    lat = Torus((32, 32))
    for beta in (0.4, 0.8, 2 / math.pi):
        for r in (1, 4, 8, 16):
            string = dual_cochain(lat, path(lat, 1, r), 1)
            vortex = fou.fourier_sector_weight(lat, beta, string, 1)
            spin = fou.fourier_expectation(lat, dual_coupling(beta), path(lat, 1, r), 1)
            worst = max(worst, abs(vortex - spin) / spin)
            out.append((beta, r, vortex))
    lat = Torus((16, 16, 16))
    for beta in (0.5, 1.0):
        for r in (1, 4, 8):
            sheet = gas.monopole_field(lat, {(0, 0, 0): -1, (r, 0, 0): 1})
            pair = fou.fourier_sector_weight(lat, beta, sheet, 2)
            scalar = fou.fourier_expectation(lat, dual_coupling(beta), dual_cochain(lat, sheet, 2), 1)
            worst = max(worst, abs(pair - scalar) / scalar)
    lat = Torus((8, 8, 8, 8))
    beta = 1 / TWO_PI
    for r, t in ((1, 1), (2, 2), (2, 3)):
        rect = rectangle(lat, 1, r, 2, t)
        loop = fou.fourier_sector_weight(lat, beta, dual_cochain(lat, rect, 2), 2)
        wilson = fou.fourier_expectation(lat, beta, rect, 2)
        worst = max(worst, abs(loop - wilson) / wilson)
    return worst, out


# --------------------------------------------------------------------------
# the numbers of the tests
# --------------------------------------------------------------------------

def test_numbers():
    out = []
    lat = Torus((2, 3, 4))
    green = green_matrix(lat)
    c = combo(lat, 2, {((0, 0, 0), (1, 2)): 1, ((1, 2, 3), (1, 3)): -2, ((0, 1, 2), (2, 3)): 3})
    a = combo(lat, 1, {((1, 1, 0), (3,)): 5, ((0, 2, 0), (2,)): 7, ((0, 1, 2), (1,)): 2, ((0, 0, 0), (1,)): 1})
    star = dual_cochain(lat, c, 2)
    out.append(("2x3x4: the nonzero cells of the dual of c",
                [(cell, v) for cell, v in zip(cells(lat, 1), star) if v != 0]))
    out.append(("2x3x4: integral of a cup *c; E(c), G(*c); G(c), E(*c)",
                [cup_integral(lat, a, star, 1), monopole_energy(lat, green, c, 2), self_energy(lat, star, 0),
                 self_energy(lat, c, 1), monopole_energy(lat, green, star, 1)]))

    lat = Torus((2, 2, 3))
    green = green_matrix(lat)
    s = rectangle(lat, 1, 1, 2, 2)
    n = combo(lat, 2, {((0, 0, 1), (1, 2)): 1, ((1, 0, 0), (1, 3)): -1})
    for beta in (0.5, 0.37):
        other = dual_coupling(beta)
        out.append(("2x2x3, beta = %g: Q(s, n); Q'(*n, -*s) at the dual coupling; T(n); W(*n) at the dual coupling" % beta,
                    [thooft(lat, green, beta, s, n, 2),
                     thooft(lat, green, other, dual_cochain(lat, n, 2), negative(dual_cochain(lat, s, 2)), 1),
                     sector_weight(lat, green, beta, n, 1),
                     expectation(lat, other, dual_cochain(lat, n, 2), 0)]))
    half = [Fr(v, 2) for v in s]
    m = combo(lat, 2, {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (1, 3)): -1})
    other = dual_coupling(0.5)
    out.append(("2x2x3, beta = 0.5, s/2 and m (<s/2, m> = %s): Q(s/2, m); Q'(*m, -*s/2)" % pairing(half, m),
                [thooft(lat, green, 0.5, half, m, 2),
                 thooft(lat, green, other, dual_cochain(lat, m, 2), negative(dual_cochain(lat, half, 2)), 1)]))

    lat = Torus((3, 3))
    green = green_matrix(lat)
    s = combo(lat, 1, {((0, 0), (1,)): 1, ((1, 0), (2,)): 1})
    n = combo(lat, 1, {((2, 1), (2,)): 1})
    beta = 0.25
    out.append(("3x3, beta = 1/4: Q(s, n); Q(*n, -*s) at the dual coupling",
                [thooft(lat, green, beta, s, n, 1),
                 thooft(lat, green, dual_coupling(beta), dual_cochain(lat, n, 1), negative(dual_cochain(lat, s, 1)), 1)]))

    lat = Torus((2, 2, 2, 2))
    green = green_matrix(lat)
    beta = 1 / TWO_PI
    s = rectangle(lat, 1, 1, 2, 1)
    n = combo(lat, 2, {((0, 0, 0, 0), (3, 4)): 1, ((1, 0, 1, 0), (1, 3)): 1})
    out.append(("2x2x2x2, beta = 1/(2 pi): Q(s, n); Q(*n, -*s); T(*s); W(s)",
                [thooft(lat, green, beta, s, n, 2),
                 thooft(lat, green, beta, dual_cochain(lat, n, 2), negative(dual_cochain(lat, s, 2)), 2),
                 sector_weight(lat, green, beta, dual_cochain(lat, s, 2), 1),
                 expectation(lat, beta, s, 1)]))

    lat = Torus((32, 32))
    beta = 0.8
    line = path(lat, 1, 8)
    string = dual_cochain(lat, line, 1)
    out.append(("32x32, beta = 0.8: vortex pair at distance 8; the path at the dual coupling",
                [fou.fourier_sector_weight(lat, beta, string, 1), fou.fourier_expectation(lat, dual_coupling(beta), line, 1)]))
    out.append(("32x32, beta = 2/pi: vortex pairs at the distances 1, 2, 4, 8, 16",
                [fou.fourier_sector_weight(lat, 2 / math.pi, dual_cochain(lat, path(lat, 1, r), 1), 1) for r in (1, 2, 4, 8, 16)]))
    lat = Torus((16, 16, 16))
    sheet = gas.monopole_field(lat, {(0, 0, 0): -1, (4, 0, 0): 1})
    out.append(("16^3, beta = 1: monopole pair at distance 4; the dual scalar at the dual coupling",
                [fou.fourier_sector_weight(lat, 1.0, sheet, 2),
                 fou.fourier_expectation(lat, dual_coupling(1.0), dual_cochain(lat, sheet, 2), 1)]))
    out.append(("16^3, beta = 1: monopole pairs at the distances 1, 2, 4, 8",
                [fou.fourier_sector_weight(lat, 1.0, gas.monopole_field(lat, {(0, 0, 0): -1, (r, 0, 0): 1}), 2)
                 for r in (1, 2, 4, 8)]))
    loop = rectangle(lat, 2, 4, 3, 4)
    inside = gas.monopole_field(lat, {(0, 1, 1): -1, (4, 1, 1): 1})
    out.append(("16^3, beta = 1: 4x4 Wilson loop in the plane (2,3) with the monopole pair (0,1,1), (4,1,1): Q; the dual",
                [fourier_thooft(lat, 1.0, loop, inside, 2),
                 fourier_thooft(lat, dual_coupling(1.0), dual_cochain(lat, inside, 2), negative(dual_cochain(lat, loop, 2)), 1)]))
    lat = Torus((8, 8, 8, 8))
    beta = 1 / TWO_PI
    rect = rectangle(lat, 1, 2, 2, 2)
    out.append(("8^4, beta = 1/(2 pi): 't Hooft loop 2x2 (the dual of the rectangle); Wilson loop 2x2",
                [fou.fourier_sector_weight(lat, beta, dual_cochain(lat, rect, 2), 2), fou.fourier_expectation(lat, beta, rect, 2)]))
    return out


def main():
    rng = random.Random(20261201)
    count = check_dual(rng)
    print("a. the dual cochain: %d cochains" % count)
    worst_formula, worst_duality, count = check_plain(rng)
    print("b. the formula against the definition: %d cases, largest relative difference %.2e" % (count, worst_formula))
    print("c. the duality from the definition: largest relative difference %.2e" % worst_duality)
    assert worst_formula < 1e-9 and worst_duality < 1e-9
    worst_integer, worst_real, count = check_duality(rng)
    print("c. the duality from the formula, integer cochains: %d cases, largest relative difference %.2e" % (count, worst_integer))
    print("d. the duality with the phase, rational cochains: largest relative difference %.2e" % worst_real)
    assert worst_integer < 1e-9 and worst_real < 1e-9
    worst, table = check_large()
    print("e. large lattices: largest relative difference %.2e" % worst)
    assert worst < 1e-9
    for beta, r, value in table:
        print("   32x32, beta = %.4f, distance %2d: %.6e" % (beta, r, value))
    print()
    for label, values in test_numbers():
        print(label)
        print("   ", values)
    print()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
