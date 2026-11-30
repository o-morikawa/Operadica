"""
Reference for the partition function of the Villain theories on the torus:
the modified Villain theory in closed form, its exact duality, and the
decomposition of the original Villain model into the modified theory and a
gas of monopoles (TorusSpanningTreeCount, CoboundaryLatticeDeterminant,
VillainPartitionFunction, VillainDualCoupling, VillainDualityFactor,
VillainMonopoleEnergy, VillainSectorWeight of Operadica`Villain`).

Notation: a periodic lattice with the sides dims, d directions, V sites,
N_k = binom(d, k) V cells of dimension k, r_k = binom(d-1, k) (V - 1) the rank
of the coboundary d: C^k -> C^(k+1), tau the number of spanning trees of the
lattice as a graph, L_S the product of the sides in the directions S.

1. Lattices of integer cochains.  The cohomology of the torus has no torsion,
   so the integer coboundaries dC^(k-1)(Z) are a primitive sublattice of
   C^k(Z).  Its determinant (the squared covolume) is

       D_k = tau^binom(d-2, k-1) V^binom(d-2, k-2)        (d >= 2),

   computed here from the recursion D_0 = 1,
   D_(k+1) D_k = tau^binom(d-1, k) V^binom(d-1, k-1).  For k = 1 this is the
   classical statement that the lattice of integer cuts of a graph has the
   determinant tau.  The integer k-cycles (the orthogonal complement) have the
   same determinant.

2. The modified Villain theory (no monopoles):

       Z_p(beta) = int_[0, 2 pi)^(N_p) da  sum_(n in C^(p+1)(Z), dn = 0)
                       exp(-(beta / 2) |da - 2 pi n|^2)
                 = (2 pi)^(N_p - r_p) (2 pi / beta)^(r_p / 2) D_(p+1)^(-1/2)
                       prod_(|S| = p+1) theta_3(0, exp(-2 pi^2 beta V / L_S^2)).

   (Closed n = dl + class; the sum over l unfolds a to R^(N_p) modulo 2 pi
   times the closed integer p-cochains; the Gaussian integral over the coexact
   part of a gives (2 pi / beta)^(r_p / 2) det'(d*d)^(-1/2); the classes give
   the theta functions; det'(d*d) = det Z^p(Z) * D_(p+1).)  p = -1 means: no
   field a, and the sum over the constant integers n.

3. Duality (Poisson summation over n with a Lagrange multiplier for dn = 0):

       Z_p(beta) = (2 pi)^(N_p - N_(p+2)) (2 pi beta)^(-N_(p+1) / 2)
                       Z_(d-p-2)(1 / (4 pi^2 beta)).

4. The original Villain model (n is summed freely):

       Z^V_p(beta) = int da sum_(n in C^(p+1)(Z)) exp(-(beta / 2) |da - 2 pi n|^2)
                   = (2 pi)^(N_p) (2 pi beta)^(-N_(p+1) / 2)
                         sum_(m: integer (p+1)-cycle) exp(-|m|^2 / (2 beta))

   (character expansion: the integer dual model), and also

       Z^V_p(beta) = Z_p(beta) * sum_([n]) W(n),
       W(n) = exp(-2 pi^2 beta E(n)) prod_S vartheta_S(sigma_S(n)) / vartheta_S(0),

   the sum over the classes of n modulo the closed integer cochains (that is,
   over the monopole configurations dn), with E(n) = |P_coexact n|^2
   = <dn, Laplacian^+ dn> the Coulomb energy of the monopoles dn,
   sigma_S(n) = (sum of n over the cells with the directions S) L_S / V, and
   vartheta_S(sigma) = sum_z exp(-2 pi^2 beta V (z + sigma)^2 / L_S^2).

Checked here:

 a. tau by the matrix-tree theorem against the eigenvalues of the Laplacian;
    det'(d*d) = (V tau)^binom(d-1, k) on the k-cochains; the determinants of
    the lattices of integer coboundaries (bases by integer row reduction)
    against the formula; the integer cycles (boundaries and coordinate tori)
    have the same determinant;
 b. |n|^2 = |P_exact n|^2 + |P_harmonic n|^2 + |P_coexact n|^2;
 c. the duality 3 (logarithms, machine numbers), for all p from -1 to d - 1;
 d. p = d - 1 and d = 1 against the character expansion;
 e. the two forms of 4 against each other, by enumerating the integer cycles
    and the monopole configurations (terms below exp(-cut) are dropped): the
    XY model in two dimensions (2 x 2, 2 x 3, 3 x 3), the gauge theory in three
    dimensions (2 x 2 x 2, 2 x 2 x 3), lattices with sides of length 1
    (2 x 2 x 1, and the gauge theory on 2 x 2 x 1 x 1, where the monopoles are
    loops), and the XY model on 2 x 2 x 2 (vortex loops; here the truncation
    limits the agreement to 1e-4); on the lattice 2 x 1 the sum over the
    monopoles is theta_3(0, exp(-2 pi^2 beta))^2 / theta_3(0, exp(-4 pi^2 beta)),
    and on 3 x 1 both sides are sums that are written out.

Run:  python3 reference/monopole_reference.py      (about one minute)
"""

import itertools
import math
import random
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells, coboundary_columns
from expectation_reference import solve, dot, self_energy

CUT = 30.0          # terms below exp(-CUT) are dropped in the enumerations
TWO_PI = 2 * math.pi


# --------------------------------------------------------------------------
# exact linear algebra over the integers
# --------------------------------------------------------------------------

def det(mat):
    """the determinant of an integer matrix (Bareiss)"""
    a = [list(r) for r in mat]
    n = len(a)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if piv is None:
                return 0
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def lattice_basis(gens, width=None):
    """a basis of the lattice generated by the integer vectors gens, by row
    reduction on the first width entries (all entries by default).  Returns
    (basis, kernel): the rows whose first width entries vanish are returned
    separately (with width = None they are the zero rows and are dropped)."""
    rows = [list(v) for v in gens]
    if not rows:
        return [], []
    width = len(rows[0]) if width is None else width
    basis = []
    for col in range(width):
        active = [r for r in rows if r[col] != 0]
        rows = [r for r in rows if r[col] == 0]
        while len(active) > 1:
            active.sort(key=lambda r: abs(r[col]))
            piv, new = active[0], [active[0]]
            for r in active[1:]:
                f = r[col] // piv[col]
                r2 = [u - f * v for u, v in zip(r, piv)]
                (new if r2[col] != 0 else rows).append(r2)
            active = new
        if active:
            basis.append(active[0])
    return basis, [r for r in rows if any(r)]


def gram(vectors):
    return [[dot(u, v) for v in vectors] for u in vectors]


def lattice_det(vectors):
    """the determinant of the lattice with the basis vectors"""
    return det(gram(vectors))


# --------------------------------------------------------------------------
# the lattice: Laplacian, spanning trees, the lattices of integer cochains
# --------------------------------------------------------------------------

def volume(lat):
    return math.prod(lat.dims)


def binom(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def laplacian(lat):
    cols0 = coboundary_columns(lat, 0)
    return [[dot(u, v) for v in cols0] for u in cols0]


def spanning_trees(lat):
    """TorusSpanningTreeCount: the matrix-tree theorem"""
    if volume(lat) == 1:
        return 1
    return det([row[1:] for row in laplacian(lat)[1:]])


def spanning_trees_spectrum(lat):
    """(1 / V) times the product of the nonzero eigenvalues of the Laplacian"""
    prod = 1.0
    for k in itertools.product(*[range(L) for L in lat.dims]):
        if any(k):
            prod *= sum(2 - 2 * math.cos(TWO_PI * ki / L) for ki, L in zip(k, lat.dims))
    return prod / volume(lat)


def coboundary_lattice_det(k, d, vol, tau):
    """CoboundaryLatticeDeterminant: the recursion D_0 = 1,
    D_(j+1) D_j = tau^binom(d-1, j) vol^binom(d-1, j-1)"""
    acc = Fr(1)
    for j in range(k):
        acc = Fr(tau) ** binom(d - 1, j) * Fr(vol) ** binom(d - 1, j - 1) / acc
    return acc


def area(lat, S):
    return math.prod(lat.dims[mu - 1] for mu in S)


def subsets(lat, k):
    return list(itertools.combinations(range(1, lat.d + 1), k)) if 0 <= k <= lat.d else []


def torus_cycle(lat, S):
    """the coordinate torus in the directions S through the origin: 1 on the
    cells (x, S) with x_nu = 0 for the directions nu outside S"""
    return [1 if T == S and all(x[nu - 1] == 0 for nu in range(1, lat.d + 1) if nu not in S) else 0
            for x, T in cells(lat, len(S))]


def boundaries(lat, k):
    """the boundaries of the (k+1)-cells, as vectors on the k-cells"""
    cols = coboundary_columns(lat, k)
    return [[col[r] for col in cols] for r in range(len(cells(lat, k + 1)))]


def cycle_basis(lat, k):
    """a basis of the integer k-cycles: the boundaries and the coordinate tori"""
    gens = boundaries(lat, k) + [torus_cycle(lat, S) for S in subsets(lat, k)]
    return lattice_basis(gens)[0]


# --------------------------------------------------------------------------
# the Hodge decomposition of a cochain
# --------------------------------------------------------------------------

def green_matrix(lat):
    """the inverse of the Laplacian with the first site pinned"""
    vol = volume(lat)
    pinned = [row[1:] for row in laplacian(lat)[1:]]
    cols = [solve(pinned, [Fr(int(i == j)) for i in range(vol - 1)]) for j in range(vol - 1)]
    return [[cols[j][i] for j in range(vol - 1)] for i in range(vol - 1)]


def coulomb(lat, green, u, v, k):
    """<u, Laplacian^+ v> for k-cochains whose components each sum to 0"""
    comps, vol = binom(lat.d, k), volume(lat)
    tot = Fr(0)
    for t in range(comps):
        ju = [u[site * comps + t] for site in range(1, vol)]
        jv = [v[site * comps + t] for site in range(1, vol)]
        tot += sum(a * dot(row, jv) for a, row in zip(ju, green) if a != 0)
    return tot


def coboundary(lat, nvec, k):
    """d of the k-cochain with the values nvec"""
    cols = coboundary_columns(lat, k)
    rows = len(cells(lat, k + 1))
    return [sum(nv * col[r] for nv, col in zip(nvec, cols) if nv != 0) for r in range(rows)]


def monopole_energy(lat, green, nvec, k):
    """VillainMonopoleEnergy: |P_coexact n|^2 = <dn, Laplacian^+ dn>"""
    if k >= lat.d or volume(lat) == 1:
        return Fr(0)
    dn = coboundary(lat, nvec, k)
    return coulomb(lat, green, dn, dn, k + 1)


def sums(lat, nvec, k):
    """for every set S of k directions, the sum of n over the cells (x, S)"""
    cs = cells(lat, k)
    return [sum(v for v, c in zip(nvec, cs) if c[1] == S) for S in subsets(lat, k)]


def harmonic_energy(lat, nvec, k):
    return sum(Fr(s * s, volume(lat)) for s in sums(lat, nvec, k))


# --------------------------------------------------------------------------
# theta functions
# --------------------------------------------------------------------------

def theta(t, sigma=0.0):
    """sum over the integers z of exp(-pi t (z + sigma)^2); for t < 1 by the
    Poisson-resummed series.  Terms below exp(-700) are dropped."""
    if t >= 1:
        rad = math.sqrt(700.0 / (math.pi * t))
        return sum(math.exp(-math.pi * t * (z + sigma) ** 2)
                   for z in range(math.ceil(-rad - sigma), math.floor(rad - sigma) + 1))
    rad = math.floor(math.sqrt(700.0 * t / math.pi))
    return sum(math.exp(-math.pi * w * w / t) * math.cos(TWO_PI * w * sigma)
               for w in range(-rad, rad + 1)) / math.sqrt(t)


def flux_t(lat, beta, S):
    return TWO_PI * beta * volume(lat) / area(lat, S) ** 2


# --------------------------------------------------------------------------
# the partition functions
# --------------------------------------------------------------------------

def log_modified(lat, beta, p, tau):
    """log of VillainPartitionFunction: the modified Villain theory"""
    d, vol = lat.d, volume(lat)
    n_p, r_p = binom(d, p) * vol, binom(d - 1, p) * (vol - 1)
    out = (n_p - r_p) * math.log(TWO_PI) + 0.5 * r_p * math.log(TWO_PI / beta)
    out -= 0.5 * math.log(coboundary_lattice_det(p + 1, d, vol, tau))
    for S in subsets(lat, p + 1):
        out += math.log(theta(flux_t(lat, beta, S)))
    return out


def log_duality_factor(lat, beta, p):
    """log of VillainDualityFactor"""
    d, vol = lat.d, volume(lat)
    return ((binom(d, p) - binom(d, p + 2)) * vol * math.log(TWO_PI)
            - 0.5 * binom(d, p + 1) * vol * math.log(TWO_PI * beta))


def dual_coupling(beta):
    return 1.0 / (4 * math.pi ** 2 * beta)


def log_top_characters(lat, beta):
    """p = d - 1: (2 pi)^(N_p) sum_m c_m^V"""
    d, vol = lat.d, volume(lat)
    cut = int(math.sqrt(2 * beta * 700.0 / vol)) + 1
    total = sum(math.exp(-vol * m * m / (2 * beta)) for m in range(-cut, cut + 1)
                if vol * m * m / (2 * beta) < 700)
    return binom(d, d - 1) * vol * math.log(TWO_PI) - 0.5 * vol * math.log(TWO_PI * beta) + math.log(total)


# --------------------------------------------------------------------------
# enumeration of the integer points of an ellipsoid
# --------------------------------------------------------------------------

def cholesky(a):
    n = len(a)
    r = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            s = a[i][j] - sum(r[k][i] * r[k][j] for k in range(i))
            if i == j:
                assert s > 1e-12, "the form is not positive definite"
                r[i][i] = math.sqrt(s)
            else:
                r[i][j] = s / r[i][i]
    return r


def short_vectors(a, bound, visit):
    """calls visit(x, value) for all integer vectors x with x^T a x <= bound"""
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
        part = sum(r[i][j] * x[j] for j in range(i + 1, n))
        rad = math.sqrt(max(bound - acc, 0.0))
        lo = math.ceil((-rad - part) / r[i][i] - 1e-9)
        hi = math.floor((rad - part) / r[i][i] + 1e-9)
        for v in range(lo, hi + 1):
            x[i] = v
            term = r[i][i] * v + part
            if acc + term * term <= bound + 1e-9:
                rec(i - 1, acc + term * term)
        x[i] = 0

    rec(n - 1, 0.0)


def log_original_cycles(lat, beta, p):
    """log of the original Villain partition function by the integer dual
    model: the sum over the integer (p+1)-cycles m of exp(-|m|^2 / (2 beta))"""
    d, vol = lat.d, volume(lat)
    basis = cycle_basis(lat, p + 1)
    a = [[v / (2.0 * beta) for v in row] for row in gram(basis)]
    total, count = [0.0], [0]

    def visit(x, value):
        total[0] += math.exp(-value)
        count[0] += 1

    short_vectors(a, CUT, visit)
    return (binom(d, p) * vol * math.log(TWO_PI) - 0.5 * binom(d, p + 1) * vol * math.log(TWO_PI * beta)
            + math.log(total[0])), count[0]


def sector_basis(lat, p):
    """a basis M_i of the integer coboundaries of degree p+2 (the monopole
    configurations) with integer (p+1)-cochains n_i, d n_i = M_i"""
    n1, n2 = len(cells(lat, p + 1)), len(cells(lat, p + 2))
    cols = coboundary_columns(lat, p + 1)
    gens = [list(col) + [int(i == j) for j in range(n1)] for i, col in enumerate(cols)]
    basis, _ = lattice_basis(gens, width=n2)
    return [(row[:n2], row[n2:]) for row in basis]


def sector_weight(lat, green, beta, nvec, p):
    """VillainSectorWeight: W(n)"""
    vol = volume(lat)
    out = math.exp(-2 * math.pi ** 2 * beta * float(monopole_energy(lat, green, nvec, p + 1)))
    for S, s in zip(subsets(lat, p + 1), sums(lat, nvec, p + 1)):
        sigma = Fr(s * area(lat, S), vol)
        sigma = float(sigma - round(sigma))
        t = flux_t(lat, beta, S)
        out *= theta(t, sigma) / theta(t)
    return out


def log_monopole_gas(lat, green, beta, p):
    """log of the sum of W(n) over the monopole configurations"""
    vol = volume(lat)
    basis = sector_basis(lat, p)
    energy = [[float(coulomb(lat, green, mi, mj, p + 2)) for mj, _ in basis] for mi, _ in basis]
    a = [[2 * math.pi ** 2 * beta * v for v in row] for row in energy]
    S_list = subsets(lat, p + 1)
    # sigma_S = (an integer) / vol: the numerators of the basis, and a table of
    # the ratios of theta functions for the numerators 0 .. vol - 1
    shifts = [[s * area(lat, S) for S, s in zip(S_list, sums(lat, n_i, p + 1))] for _, n_i in basis]
    ts = [flux_t(lat, beta, S) for S in S_list]
    table = [[theta(t, float(Fr(num, vol) - round(Fr(num, vol)))) / theta(t) for num in range(vol)] for t in ts]
    total, count = [0.0], [0]

    def visit(x, value):
        w = math.exp(-value)
        for j, row in enumerate(table):
            w *= row[sum(xi * sh[j] for xi, sh in zip(x, shifts)) % vol]
        total[0] += w
        count[0] += 1

    short_vectors(a, CUT, visit)
    return math.log(total[0]), count[0]


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def pseudo_det_laplacian(lat, k):
    """the product of the nonzero eigenvalues of d*d on the k-cochains:
    det(d*d + K K^T) / det(K^T K), with K a basis of the closed k-cochains
    (the coboundaries and the constants on the cells of each set of directions)"""
    cols = coboundary_columns(lat, k)
    cs = cells(lat, k)
    a = [[dot(u, v) for v in cols] for u in cols]
    kernel = lattice_basis(coboundary_columns(lat, k - 1))[0] if k >= 1 else []
    kernel = kernel + [[int(c[1] == S) for c in cs] for S in subsets(lat, k)]
    full = [[a[i][j] + sum(v[i] * v[j] for v in kernel) for j in range(len(cs))] for i in range(len(cs))]
    return Fr(det(full), det(gram(kernel)))


def check_lattices():
    """a"""
    count = 0
    for dims in ((3,), (5,), (2, 2), (2, 3), (3, 3), (3, 4), (1, 3), (2, 2, 2), (2, 2, 3), (2, 3, 4), (3, 3, 3),
                 (1, 2, 3), (2, 2, 2, 2), (2, 2, 2, 3)):
        lat = Torus(dims)
        d, vol = lat.d, volume(lat)
        tau = spanning_trees(lat)
        assert abs(spanning_trees_spectrum(lat) / tau - 1) < 1e-9, dims
        if binom(d, d // 2) * vol <= 100:
            for k in range(0, d):
                assert pseudo_det_laplacian(lat, k) == Fr(vol * tau) ** binom(d - 1, k), (dims, k)
        for k in range(1, d + 1):
            expected = coboundary_lattice_det(k, d, vol, tau)
            if d >= 2:
                assert expected == Fr(tau) ** binom(d - 2, k - 1) * Fr(vol) ** binom(d - 2, k - 2)
            basis, _ = lattice_basis(coboundary_columns(lat, k - 1))
            assert len(basis) == binom(d - 1, k - 1) * (vol - 1)
            assert lattice_det(basis) == expected, (dims, k)
            cyc = cycle_basis(lat, k)
            assert all(dot(col, c) == 0 for c in cyc for col in coboundary_columns(lat, k - 1))
            assert len(cyc) == binom(d, k) * vol - binom(d - 1, k - 1) * (vol - 1)
            assert lattice_det(cyc) == expected, (dims, k)
            count += 1
    return count


def check_pythagoras(rng):
    """b"""
    count = 0
    for dims in ((3, 4), (2, 3, 4), (3, 3, 3), (2, 2, 2, 2), (1, 2, 3)):
        lat = Torus(dims)
        green = green_matrix(lat)
        for k in range(0, lat.d + 1):
            nvec = [rng.randint(-3, 3) for _ in cells(lat, k)]
            exact = self_energy(lat, nvec, k - 1) if k >= 1 else Fr(0)
            assert exact + harmonic_energy(lat, nvec, k) + monopole_energy(lat, green, nvec, k) == dot(nvec, nvec)
            count += 1
    return count


def check_duality():
    """c, d"""
    worst, count = 0.0, 0
    for dims in ((4,), (7,), (2, 2), (3, 4), (2, 5), (1, 4), (2, 2, 2), (2, 3, 4), (3, 3, 3), (3, 4, 5),
                 (2, 2, 2, 2), (2, 2, 3, 3)):
        lat = Torus(dims)
        tau = spanning_trees(lat)
        for beta in (0.05, 0.3, 1.0, 2.5):
            for p in range(-1, lat.d):
                lhs = log_modified(lat, beta, p, tau)
                rhs = log_duality_factor(lat, beta, p) + log_modified(lat, dual_coupling(beta), lat.d - p - 2, tau)
                worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
                count += 1
            top = abs(log_modified(lat, beta, lat.d - 1, tau) - log_top_characters(lat, beta))
            worst = max(worst, top / (1 + abs(log_top_characters(lat, beta))))
    return worst, count


def check_monopole_gas():
    """e: (dims, p, the couplings, the cut, the tolerance).  The last cases
    are lattices of integer points of rank 14 to 17, where the tails beyond
    the cut are not small; the difference decreases with the cut."""
    global CUT
    lines = []
    for dims, p, betas, cut, tol in (
            ((2, 1), 0, (0.2, 0.5, 1.0), 30.0, 1e-8), ((3, 1), 0, (0.3, 0.8), 30.0, 1e-8),
            ((2, 2), 0, (0.2, 0.4, 0.8), 30.0, 1e-8), ((2, 3), 0, (0.3, 0.5), 30.0, 1e-8),
            ((3, 3), 0, (0.4,), 30.0, 1e-8), ((2, 2, 1), 0, (0.3, 0.5), 30.0, 1e-8),
            ((2, 2, 1), 1, (0.3, 0.5), 30.0, 1e-8), ((2, 2, 2), 1, (0.45, 0.6), 30.0, 1e-8),
            ((2, 3), 1, (0.5,), 30.0, 1e-8), ((4,), 0, (0.7,), 30.0, 1e-8),
            ((2, 2, 3), 1, (0.45,), 26.0, 1e-7), ((2, 2, 1, 1), 1, (0.2,), 27.0, 1e-6),
            ((2, 2, 2), 0, (0.3,), 18.0, 2e-3), ((2, 2, 2), 0, (0.3,), 22.0, 3e-4)):
        lat = Torus(dims)
        tau = spanning_trees(lat)
        green = green_matrix(lat)
        CUT = cut
        for beta in betas:
            cycles, n_cycles = log_original_cycles(lat, beta, p)
            gas, n_gas = log_monopole_gas(lat, green, beta, p)
            diff = abs(cycles - (log_modified(lat, beta, p, tau) + gas))
            assert diff < tol, (dims, p, beta, diff)
            lines.append((dims, p, beta, cut, n_cycles, n_gas, gas, diff))
    CUT = 30.0
    assert lines[-1][-1] < lines[-2][-1]
    return lines


def check_two_by_one():
    """e: on the lattice 2 x 1 the monopoles are n = k on one link of the
    direction 2, and the sum of W is a ratio of theta functions"""
    lat = Torus((2, 1))
    green = green_matrix(lat)
    cs = cells(lat, 1)
    worst = 0.0
    for beta in (0.1, 0.4, 1.0):
        total = 0.0
        for k in range(-12, 13):
            nvec = [k if c == ((0, 0), (2,)) else 0 for c in cs]
            total += sector_weight(lat, green, beta, nvec, 0)
        closed = theta(TWO_PI * beta) ** 2 / theta(4 * math.pi * beta)
        worst = max(worst, abs(total / closed - 1))
    return worst


def check_three_by_one():
    """e: on the lattice 3 x 1 the monopoles are n = k0, k1 on two links of
    the direction 2; the integer 1-cycles are the constants in the direction 1
    and anything on the three loops of the direction 2"""
    lat = Torus((3, 1))
    green = green_matrix(lat)
    tau = spanning_trees(lat)
    cs = cells(lat, 1)
    worst = 0.0
    for beta in (0.3, 0.7):
        total = 0.0
        for k0 in range(-9, 10):
            for k1 in range(-9, 10):
                nvec = [k0 if c == ((0, 0), (2,)) else k1 if c == ((1, 0), (2,)) else 0 for c in cs]
                total += sector_weight(lat, green, beta, nvec, 0)
        original = (3 * math.log(TWO_PI) - 3 * math.log(TWO_PI * beta)
                    + math.log(theta(3 / (TWO_PI * beta))) + 3 * math.log(theta(1 / (TWO_PI * beta))))
        worst = max(worst, abs(math.log(total) + log_modified(lat, beta, 0, tau) - original))
    return worst


def unit(lat, k, cell, value=1):
    return [value if c == cell else 0 for c in cells(lat, k)]


def test_numbers():
    """the numbers used in Tests/Villain.wlt"""
    out = []
    out.append(("tau of (3), (2,2), (3,3), (2,2,2), (3,4), (2,3,4), (3,3,3), (2,2,2,2)",
                [spanning_trees(Torus(dims)) for dims in ((3,), (2, 2), (3, 3), (2, 2, 2), (3, 4), (2, 3, 4),
                                                          (3, 3, 3), (2, 2, 2, 2))]))
    for dims in ((7,), (3, 4), (2, 3, 4), (2, 2, 2, 2)):
        lat = Torus(dims)
        tau = spanning_trees(lat)
        out.append(("D_k of %s, k = 0 .. d" % (dims,),
                    [str(coboundary_lattice_det(k, lat.d, volume(lat), tau)) for k in range(lat.d + 1)]))
    lat = Torus((3, 4))
    green = green_matrix(lat)
    link = unit(lat, 1, ((0, 0), (1,)))
    out.append(("3x4: E of one link in the direction 1, of the direction 2, of 2 link1 - 3 link2",
                [str(monopole_energy(lat, green, v, 1)) for v in (
                    link, unit(lat, 1, ((0, 0), (2,))),
                    [2 * a - 3 * b for a, b in zip(link, unit(lat, 1, ((1, 2), (2,))))])]))
    lat = Torus((2, 3, 4))
    green = green_matrix(lat)
    out.append(("2x3x4: E of the plaquettes (1,2), (1,3), (2,3) at the origin and of one link in the direction 3",
                [str(monopole_energy(lat, green, unit(lat, 2, ((0, 0, 0), S)), 2)) for S in ((1, 2), (1, 3), (2, 3))]
                + [str(monopole_energy(lat, green, unit(lat, 1, ((0, 0, 0), (3,))), 1))]))
    lat = Torus((2, 2, 2, 2))
    green = green_matrix(lat)
    out.append(("2^4: E of one plaquette and of one cube",
                [str(monopole_energy(lat, green, unit(lat, 2, ((0, 0, 0, 0), (1, 2))), 2)),
                 str(monopole_energy(lat, green, unit(lat, 3, ((0, 0, 0, 0), (1, 2, 3))), 3))]))
    lat = Torus((2, 1))
    out.append(("2x1: E of one link in the direction 2",
                [str(monopole_energy(lat, green_matrix(lat), unit(lat, 1, ((0, 0), (2,))), 1))]))
    lat = Torus((2, 3, 4))
    green = green_matrix(lat)
    data = {((0, 0, 0), (1, 2)): 2, ((1, 2, 3), (1, 3)): -3, ((1, 0, 2), (2, 3)): 1, ((0, 1, 1), (1, 2)): 1}
    nvec = [data.get(c, 0) for c in cells(lat, 2)]
    out.append(("2x3x4: n = 2, -3, 1, 1 on four plaquettes: exact, harmonic, coexact, |n|^2",
                [str(self_energy(lat, nvec, 1)), str(harmonic_energy(lat, nvec, 2)),
                 str(monopole_energy(lat, green, nvec, 2)), str(dot(nvec, nvec))]))
    # sector weights
    lat = Torus((3, 4))
    green = green_matrix(lat)
    out.append(("3x4, beta = 0.6: W of one link in the direction 1, in the direction 2, of twice the first",
                [sector_weight(lat, green, 0.6, v, 0) for v in (
                    unit(lat, 1, ((0, 0), (1,))), unit(lat, 1, ((0, 0), (2,))), unit(lat, 1, ((0, 0), (1,)), 2))]))
    lat = Torus((2, 3, 4))
    green = green_matrix(lat)
    out.append(("2x3x4, beta = 0.5: W of the plaquettes (1,2), (1,3), (2,3)",
                [sector_weight(lat, green, 0.5, unit(lat, 2, ((0, 0, 0), S)), 1) for S in ((1, 2), (1, 3), (2, 3))]))
    lat = Torus((2, 2, 2, 2))
    green = green_matrix(lat)
    out.append(("2^4, beta = 0.3: W of one plaquette",
                [sector_weight(lat, green, 0.3, unit(lat, 2, ((0, 0, 0, 0), (1, 2))), 1)]))
    # partition functions
    for dims, beta in (((3, 4), 0.6), ((2, 3, 4), 0.5), ((2, 2, 2, 2), 0.3)):
        lat = Torus(dims)
        tau = spanning_trees(lat)
        out.append(("%s, beta = %s: log Z_p, p = -1 .. d-1" % (dims, beta),
                    [log_modified(lat, beta, p, tau) for p in range(-1, lat.d)]))
    return out


def main():
    rng = random.Random(20261130)
    print("lattices of integer coboundaries and cycles against tau^binom V^binom ", check_lattices())
    print("|n|^2 = exact + harmonic + coexact ", check_pythagoras(rng))
    worst, count = check_duality()
    print("duality of the modified Villain theory and the character expansion for p = d - 1 ", count,
          "  largest error %.1e" % worst)
    assert worst < 1e-12
    worst = max(check_two_by_one(), check_three_by_one())
    print("2 x 1 and 3 x 1: the sum over the monopoles against the theta functions   largest error %.1e" % worst)
    assert worst < 1e-12
    lines = check_monopole_gas()
    for dims, p, beta, cut, n_cycles, n_gas, gas, diff in lines:
        print("  %-12s p = %d  beta = %-4s  cut %2d  cycles %-7d monopole configurations %-7d log(gas) = %.10f"
              "   difference %.1e" % (dims, p, beta, cut, n_cycles, n_gas, gas, diff))
    print("the integer dual model against (modified Villain) x (monopole gas)   True",
          "  largest difference with the cut 30: %.1e" % max(line[-1] for line in lines if line[3] == 30.0))
    for name, value in test_numbers():
        print(" ", name, ":", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
