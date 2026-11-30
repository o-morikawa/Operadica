"""
Reference for Method -> "Fourier" of Operadica`Villain`: the lattice Coulomb
energies and the expectation values of the Villain theories with machine
numbers, by Fourier transformation, for lattices that are too large for exact
linear algebra (and VillainLogPartitionFunction).

The Hodge Laplacian of the periodic cubic lattice acts on every component of a
cochain as the scalar Laplacian, whose eigenvalue at the momentum k is
lambda(k) = sum_mu (2 - 2 cos(2 pi k_mu / L_mu)).  So for two cochains with
the coboundaries du, dv (arrays, one for every set of directions)

    <du, Laplacian^+ dv>  =  (1 / V) sum_(components) sum_(k != 0) conj(U(k)) V(k) / lambda(k),

with U, V the discrete Fourier transforms.  This gives

    E(n)      = <dn, Laplacian^+ dn>                 (VillainMonopoleEnergy),
    Phi(s, n) = <ds, Laplacian^+ dn>                 (VillainMonopoleFlux),
    G(s)      = |s|^2 - (harmonic part) - E(s)       (VillainSelfEnergy),

and the weights and expectation values as in monopole_reference.py and
gas_reference.py, with the sector weight formed in logarithms.  The number of
spanning trees is tau = (1 / V) prod_(k != 0) lambda(k).

Checked here (plain discrete Fourier transforms, standard library only):

 a. on small lattices, against the exact fractions of the other references:
    E, Phi, G, the sector weights, the expectation values without monopoles,
    in a sector and with the smallest sectors, and log Z;
 b. the plaquette of a lattice with equal sides: G = 2 (V - 1) / (d V), on
    16^3 and 8^4;
 c. values on 16^3, 8^4 and 32 x 32 for Tests/Villain.wlt.

Run:  python3 reference/fourier_reference.py      (about 20 seconds)
"""

import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells
from expectation_reference import self_energy, expectation
import monopole_reference as mono
from monopole_reference import volume, binom, area, subsets, green_matrix, monopole_energy, theta, flux_t, unit
import gas_reference as gas

TWO_PI = 2 * math.pi


# --------------------------------------------------------------------------
# arrays and Fourier transforms (flat lists, the last coordinate runs fastest)
# --------------------------------------------------------------------------

def strides(dims):
    out, step = [], 1
    for L in reversed(dims):
        out.append(step)
        step *= L
    return list(reversed(out))


def dft(values, dims):
    """the discrete Fourier transform sum_x v(x) exp(-2 pi i k x / L) in all directions"""
    out = [complex(v) for v in values]
    st = strides(dims)
    for axis, L in enumerate(dims):
        if L == 1:
            continue
        roots = [cmath.exp(-2j * math.pi * j / L) for j in range(L)]
        step = st[axis]
        new = out[:]
        for start in range(len(out)):
            if (start // step) % L != 0:
                continue
            line = [out[start + j * step] for j in range(L)]
            for k in range(L):
                new[start + k * step] = sum(line[j] * roots[(j * k) % L] for j in range(L))
        out = new
    return out


def eigenvalues(dims):
    return [sum(2 - 2 * math.cos(TWO_PI * k / L) for k, L in zip(ks, dims))
            for ks in itertools.product(*[range(L) for L in dims])]


def components(vec, comps, vol):
    """the vector on the cells (sites outside, sets of directions inside) as one array per set of directions"""
    return [[vec[site * comps + t] for site in range(vol)] for t in range(comps)]


def coboundary_fast(lat, vec, k):
    """d of the k-cochain vec, without the matrix of the coboundary"""
    d, dims = lat.d, lat.dims
    vol = volume(lat)
    st = strides(dims)
    low = subsets(lat, k)
    high = subsets(lat, k + 1)
    index = {S: i for i, S in enumerate(low)}
    clow = len(low)
    out = []
    for site, x in enumerate(itertools.product(*[range(L) for L in dims])):
        for S in high:
            total = 0
            for j, mu in enumerate(S):
                rest = S[:j] + S[j + 1:]
                shifted = site + st[mu - 1] * (1 if x[mu - 1] < dims[mu - 1] - 1 else 1 - dims[mu - 1])
                total += (-1) ** j * (vec[shifted * clow + index[rest]] - vec[site * clow + index[rest]])
            out.append(total)
    return out


def pairing(lat, du, dv, k):
    """<du, Laplacian^+ dv> for the (k)-cochains du, dv (coboundaries), by Parseval"""
    comps, vol = binom(lat.d, k), volume(lat)
    if comps == 0 or vol == 1:
        return 0.0
    lam = eigenvalues(lat.dims)
    total = 0.0
    for a, b in zip(components(du, comps, vol), components(dv, comps, vol)):
        if not any(a) or not any(b):
            continue
        fa = dft(a, lat.dims)
        fb = fa if a is b or a == b else dft(b, lat.dims)
        total += sum((fa[i].conjugate() * fb[i]).real / lam[i] for i in range(1, vol))
    return total / vol


def sums(lat, vec, k):
    comps, vol = binom(lat.d, k), volume(lat)
    return [sum(c) for c in components(vec, comps, vol)]


# --------------------------------------------------------------------------
# the quantities of the package
# --------------------------------------------------------------------------

def fourier_monopole_energy(lat, nvec, k):
    dn = coboundary_fast(lat, nvec, k)
    return pairing(lat, dn, dn, k + 1)


def fourier_flux(lat, svec, nvec, k):
    return pairing(lat, coboundary_fast(lat, svec, k), coboundary_fast(lat, nvec, k), k + 1)


def fourier_self_energy(lat, svec, k):
    """|s|^2 - harmonic part - coexact part"""
    harmonic = sum(float(t) ** 2 for t in sums(lat, svec, k)) / volume(lat)
    return float(sum(v * v for v in svec)) - harmonic - fourier_monopole_energy(lat, svec, k)


def reduced(sigma):
    return sigma - round(sigma)


def weight_from(exponent, ratios):
    if min(ratios, default=1.0) <= 0:
        return 0.0
    total = exponent + sum(math.log(r) for r in ratios)
    return 0.0 if total < -700 else math.exp(total)


def fourier_sector_weight(lat, beta, nvec, k):
    vol = volume(lat)
    ratios = []
    for S, total in zip(subsets(lat, k), sums(lat, nvec, k)):
        t = flux_t(lat, beta, S)
        sigma = float(reduced(Fr(total * area(lat, S), vol)))
        ratios.append(theta(t, sigma) / theta(t))
    return weight_from(-2 * math.pi ** 2 * beta * fourier_monopole_energy(lat, nvec, k), ratios)


def factor(lat, beta, svec, nvec, k):
    """the product of the ratios of the flux sectors with the phase of s"""
    vol = volume(lat)
    out = 1.0
    for S, ss, ns in zip(subsets(lat, k), sums(lat, svec, k), sums(lat, nvec, k)):
        sigma = float(reduced(Fr(ns * area(lat, S), vol)))
        out *= gas.phase_ratio(flux_t(lat, beta, S), sigma, -float(Fr(ss) / area(lat, S)))
    return out


def fourier_expectation(lat, beta, svec, k):
    zero = [0] * len(svec)
    return math.exp(-fourier_self_energy(lat, svec, k) / (2 * beta)) * complex(factor(lat, beta, svec, zero, k)).real


def fourier_sector_expectation(lat, beta, svec, nvec, k):
    gauss = math.exp(-fourier_self_energy(lat, svec, k) / (2 * beta))
    return gauss * cmath.exp(-2j * math.pi * fourier_flux(lat, svec, nvec, k)) * factor(lat, beta, svec, nvec, k)


def fourier_gas(lat, beta, svec, sectors, k):
    num = fourier_expectation(lat, beta, svec, k)
    den = 1.0
    for nvec in sectors:
        w = fourier_sector_weight(lat, beta, nvec, k)
        num += 2 * w * fourier_sector_expectation(lat, beta, svec, nvec, k).real
        den += 2 * w
    return num / den


def log_spanning_trees(dims):
    return sum(math.log(v) for v in eigenvalues(dims)[1:]) - math.log(math.prod(dims))


def log_partition_function(dims, beta, p):
    """VillainLogPartitionFunction"""
    lat = Torus(dims)
    d, vol = lat.d, volume(lat)
    logtau = log_spanning_trees(dims)
    logdet = 0.0
    for j in range(p + 1):
        logdet = binom(d - 1, j) * logtau + binom(d - 1, j - 1) * math.log(vol) - logdet
    count, rank = binom(d, p) * vol, binom(d - 1, p) * (vol - 1)
    out = (count - rank) * math.log(TWO_PI) + 0.5 * rank * math.log(TWO_PI / beta) - 0.5 * logdet
    for S in subsets(lat, p + 1):
        out += math.log(theta(flux_t(lat, beta, S)))
    return out


# --------------------------------------------------------------------------
# cochains
# --------------------------------------------------------------------------

def combo(lat, k, data):
    return [data.get(c, 0) for c in cells(lat, k)]


def rectangle(lat, mu, r, nu, t, q=1):
    S = tuple(sorted((mu, nu)))
    data = {}
    for i in range(r):
        for j in range(t):
            x = [0] * lat.d
            x[mu - 1] = i % lat.dims[mu - 1]
            x[nu - 1] = j % lat.dims[nu - 1]
            data[(tuple(x), S)] = data.get((tuple(x), S), 0) + q
    return combo(lat, 2, data)


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_small(rng):
    """a"""
    worst, count = 0.0, 0
    for dims in ((3, 4), (2, 3, 4), (3, 3, 3), (2, 2, 2, 2), (1, 2, 3), (5,)):
        lat = Torus(dims)
        green = green_matrix(lat)
        tau = mono.spanning_trees(lat)
        for k in range(1, lat.d + 1):
            svec = [rng.randint(-2, 2) for _ in cells(lat, k)]
            nvec = [rng.randint(-2, 2) for _ in cells(lat, k)]
            assert coboundary_fast(lat, nvec, k) == mono.coboundary(lat, nvec, k) or k == lat.d
            errs = [
                fourier_monopole_energy(lat, nvec, k) - float(monopole_energy(lat, green, nvec, k)),
                fourier_flux(lat, svec, nvec, k) - float(gas.flux(lat, green, svec, nvec, k)),
                fourier_self_energy(lat, svec, k) - float(self_energy(lat, svec, k - 1)),
            ]
            small = unit(lat, k, cells(lat, k)[rng.randrange(len(cells(lat, k)))])
            probe = unit(lat, k, cells(lat, k)[rng.randrange(len(cells(lat, k)))])
            for beta in (0.4, 1.1):
                errs.append(fourier_sector_weight(lat, beta, small, k) - mono.sector_weight(lat, green, beta, small, k - 1))
                errs.append(fourier_expectation(lat, beta, probe, k) - expectation(lat, beta, probe, k - 1))
                errs.append(abs(fourier_sector_expectation(lat, beta, probe, small, k)
                                - gas.sector_expectation(lat, green, beta, probe, small, k - 1)))
            worst = max(worst, max(abs(e) for e in errs))
            count += 1
        for p in range(-1, lat.d):
            for beta in (0.3, 1.0):
                worst = max(worst, abs(log_partition_function(dims, beta, p) - mono.log_modified(lat, beta, p, tau))
                            / (1 + abs(mono.log_modified(lat, beta, p, tau))))
    # the gas with the smallest sectors
    for dims, p in (((3, 4), 0), ((2, 3, 4), 1)):
        lat = Torus(dims)
        green = green_matrix(lat)
        pairs = gas.monopole_pairs(lat, p)
        probe = unit(lat, p + 1, cells(lat, p + 1)[0])
        for beta in (0.5, 0.8):
            worst = max(worst, abs(fourier_gas(lat, beta, probe, pairs, p + 1)
                                   - gas.gas_expectation(lat, green, beta, probe, pairs, p)))
    return worst, count


def check_plaquette():
    """b"""
    worst = 0.0
    for dims in ((16, 16, 16), (8, 8, 8, 8)):
        lat = Torus(dims)
        vol = volume(lat)
        got = fourier_self_energy(lat, rectangle(lat, 1, 1, 2, 1), 2)
        worst = max(worst, abs(got - 2 * (vol - 1) / (lat.d * vol)))
    return worst


def test_numbers():
    out = []
    lat = Torus((16, 16, 16))
    rects = {(r, t): rectangle(lat, 1, r, 2, t) for r, t in ((1, 1), (2, 2), (4, 4), (4, 8))}
    out.append(("16^3: G of the 1x1, 2x2, 4x4, 4x8 rectangles",
                [fourier_self_energy(lat, rects[key], 2) for key in ((1, 1), (2, 2), (4, 4), (4, 8))]))
    out.append(("16^3, beta = 1: Wilson loops 1x1, 2x2, 4x4, 4x8; charge 2 2x2",
                [fourier_expectation(lat, 1.0, rects[key], 2) for key in ((1, 1), (2, 2), (4, 4), (4, 8))]
                + [fourier_expectation(lat, 1.0, rectangle(lat, 1, 2, 2, 2, 2), 2)]))
    near = unit(lat, 2, ((2, 2, 1), (1, 2)))
    far = unit(lat, 2, ((9, 9, 9), (1, 2)))
    side = unit(lat, 2, ((1, 1, 1), (1, 3)))
    out.append(("16^3: E of one plaquette; flux of the 4x4 rectangle through the sectors of the plaquettes (1,2) at (2,2,1), "
                "at (9,9,9), (1,3) at (1,1,1)",
                [fourier_monopole_energy(lat, near, 2)] + [fourier_flux(lat, rects[(4, 4)], v, 2) for v in (near, far, side)]))
    out.append(("16^3, beta = 1: weight of one plaquette; expectation of the 4x4 loop in the sector of (1,2) at (2,2,1)",
                [fourier_sector_weight(lat, 1.0, near, 2), fourier_sector_expectation(lat, 1.0, rects[(4, 4)], near, 2)]))
    out.append(("16^3, beta = 0.7: 4x4 loop: free, and with the three sectors above",
                [fourier_expectation(lat, 0.7, rects[(4, 4)], 2), fourier_gas(lat, 0.7, rects[(4, 4)], [near, far, side], 2)]))
    out.append(("16^3, beta = 1: log Z for p = -1, 0, 1, 2", [log_partition_function((16, 16, 16), 1.0, p) for p in range(-1, 3)]))
    out.append(("16^3: log of the number of spanning trees", [log_spanning_trees((16, 16, 16))]))
    lat = Torus((8, 8, 8, 8))
    out.append(("8^4: G of the 1x1 and 2x3 rectangles; beta = 1: the Wilson loops",
                [fourier_self_energy(lat, rectangle(lat, 1, 1, 2, 1), 2), fourier_self_energy(lat, rectangle(lat, 2, 2, 4, 3), 2),
                 fourier_expectation(lat, 1.0, rectangle(lat, 1, 1, 2, 1), 2),
                 fourier_expectation(lat, 1.0, rectangle(lat, 2, 2, 4, 3), 2)]))
    loop = unit(lat, 2, ((1, 2, 3, 4), (1, 2)))
    out.append(("8^4: E of one plaquette (a monopole loop); beta = 0.9: its weight", [
        fourier_monopole_energy(lat, loop, 2), fourier_sector_weight(lat, 0.9, loop, 2)]))
    lat = Torus((32, 32))
    path = combo(lat, 1, {((i, 0), (1,)): 1 for i in range(8)})
    link = unit(lat, 1, ((0, 0), (1,)))
    out.append(("32x32 XY: G of one link and of a straight path of 8 links; beta = 1.2: the two correlation functions",
                [fourier_self_energy(lat, link, 1), fourier_self_energy(lat, path, 1),
                 fourier_expectation(lat, 1.2, link, 1), fourier_expectation(lat, 1.2, path, 1)]))
    vortex = unit(lat, 1, ((3, 0), (2,)))
    out.append(("32x32 XY, beta = 1.2: weight of the vortex pair across the link (3,0;2), the path in its sector",
                [fourier_sector_weight(lat, 1.2, vortex, 1), fourier_sector_expectation(lat, 1.2, path, vortex, 1)]))
    return out


def main():
    import random
    rng = random.Random(20261130)
    worst, count = check_small(rng)
    print("small lattices: the Fourier method against the exact fractions ", count, "  largest error %.1e" % worst)
    assert worst < 1e-11
    worst = check_plaquette()
    print("the plaquette on 16^3 and 8^4 against 2 (V - 1) / (d V)   largest error %.1e" % worst)
    assert worst < 1e-11
    for name, value in test_numbers():
        print(" ", name, ":", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
