"""
Reference for Method -> "Translations" of VillainMonopoleGasExpectation and
for VillainMonopoleShapes (Operadica`Villain`): the sum over all translates of
a few monopole sectors, by Fourier transformation.

For a sector n with the monopole charge M = dn and its translates n_a:

  - the weight W and the ratios R of the flux sectors do not depend on a;
  - the flux is a correlation:  Phi(s, n_a) = C(a) = sum_y U(y + a) M(y),
    U = Laplacian^+ ds, computed for all a with one Fourier transformation;
  - the translates are not always different sectors.  With the correlation
    A(a) = sum_y M(y + a) M(y):  M_a = M exactly for the a with A(a) = A(0)
    (the stabilizer), and -M is a translate of M if some A(a) = -A(0).

So the sectors { +-M_a } contribute, each once,

    numerator    (m / |Stab|) W Re[ R sum_a exp(-2 pi i C(a)) ] exp(-G(s) / (2 beta))
    denominator  (m / |Stab|) W V,

with m = 1 if -M is a translate of M and m = 2 otherwise.  Shapes whose M is a
translate of +-M of an earlier shape are dropped (the largest absolute value
of the correlation of the two charges is then A(0)).

Checked here:

 a. against the explicit sum over the different sectors (all translates and
    negatives, with the duplicates removed), on small lattices: links in the
    XY model, plaquettes in three dimensions with sides of length 2 (where
    -M is a translate of M), a layer of monopoles (a stabilizer), a shape
    listed twice and a translated copy, and two shapes at once;
 b. with one basis cochain for every set of directions (VillainMonopoleShapes)
    the result is the sum over VillainMonopolePairs of gas_reference.py;
 c. values on 16^3, 8^4 and 32 x 32 for Tests/Villain.wlt.

Run:  python3 reference/translations_reference.py      (about 30 seconds)
"""

import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells
import monopole_reference as mono
from monopole_reference import volume, binom, subsets, green_matrix, unit
import gas_reference as gas
import fourier_reference as fr
from fourier_reference import (dft, eigenvalues, components, coboundary_fast, sums, factor, fourier_self_energy,
                               fourier_sector_weight, fourier_expectation, fourier_sector_expectation, strides,
                               combo, rectangle)

TWO_PI = 2 * math.pi


def idft(values, dims):
    vol = math.prod(dims)
    return [v.conjugate() / vol for v in dft([w.conjugate() for w in values], dims)]


def transforms(lat, vec, k):
    """the Fourier transforms of the components of the k-cochain vec"""
    comps, vol = binom(lat.d, k), volume(lat)
    return [dft(c, lat.dims) for c in components(vec, comps, vol)]


def correlation(lat, fu, fv):
    """sum over the components and y of u(y + a) v(y), for all a"""
    vol = volume(lat)
    out = [0.0] * vol
    for a, b in zip(fu, fv):
        corr = idft([x * y.conjugate() for x, y in zip(a, b)], lat.dims)
        out = [o + c.real for o, c in zip(out, corr)]
    return out


def translate(lat, vec, k, a):
    """the k-cochain n_a(x, S) = n(x - a, S)"""
    comps, vol = binom(lat.d, k), volume(lat)
    points = list(itertools.product(*[range(L) for L in lat.dims]))
    index = {x: i for i, x in enumerate(points)}
    out = [0] * len(vec)
    for i, x in enumerate(points):
        src = index[tuple((xi - ai) % L for xi, ai, L in zip(x, a, lat.dims))]
        out[i * comps:(i + 1) * comps] = vec[src * comps:(src + 1) * comps]
    return out


# --------------------------------------------------------------------------
# the sum over the translates
# --------------------------------------------------------------------------

def translation_gas(lat, beta, svec, shapes, k):
    """VillainMonopoleGasExpectation[..., Method -> "Translations"]; also
    returns the number of different sectors (without the negatives' doubling)"""
    vol = volume(lat)
    lam = eigenvalues(lat.dims)
    ds = coboundary_fast(lat, svec, k)
    fds = transforms(lat, ds, k + 1)
    fpot = [[v / lam[i] if i else 0.0 for i, v in enumerate(comp)] for comp in fds]
    gauss = math.exp(-fourier_self_energy(lat, svec, k) / (2 * beta))
    zero = [0] * len(svec)
    num = complex(factor(lat, beta, svec, zero, k)).real
    den = 1.0
    accepted, count = [], 0
    for nvec in shapes:
        fm = transforms(lat, coboundary_fast(lat, nvec, k), k + 1)
        auto = [round(v) for v in correlation(lat, fm, fm)]
        norm = auto[0]
        if norm == 0:
            continue
        if any(other_norm == norm and max(abs(round(v)) for v in correlation(lat, fm, other)) == norm
               for other, other_norm in accepted):
            continue
        accepted.append((fm, norm))
        stab = sum(1 for v in auto if v == norm)
        mult = 1 if any(v == -norm for v in auto) else 2
        w = fourier_sector_weight(lat, beta, nvec, k)
        ratio = factor(lat, beta, svec, nvec, k)
        phases = sum(cmath.exp(-2j * math.pi * c) for c in correlation(lat, fpot, fm))
        num += mult * w * (ratio * phases).real / stab
        den += mult * w * vol / stab
        count += mult * vol // stab
    return gauss * num / den, count


def explicit_gas(lat, beta, svec, shapes, k):
    """the same sum with every different sector listed"""
    seen, sectors = set(), []
    for nvec in shapes:
        for a in itertools.product(*[range(L) for L in lat.dims]):
            shifted = translate(lat, nvec, k, a)
            charge = coboundary_fast(lat, shifted, k)
            first = next((v for v in charge if v != 0), 0)
            key = tuple(-v for v in charge) if first < 0 else tuple(charge)
            if first != 0 and key not in seen:
                seen.add(key)
                sectors.append(shifted)
    return fr.fourier_gas(lat, beta, svec, sectors, k), 2 * len(sectors)


def shapes_of(lat, p):
    """VillainMonopoleShapes: the basis cochains of the (p+1)-cells at the origin"""
    origin = (0,) * lat.d
    return [unit(lat, p + 1, (origin, S)) for S in subsets(lat, p + 1)]


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_explicit():
    """a"""
    worst, lines = 0.0, []
    cases = []
    lat = Torus((3, 4))
    link = unit(lat, 1, ((0, 0), (1,)))
    path = combo(lat, 1, {((0, 0), (1,)): 1, ((1, 0), (2,)): 1})
    cases.append(("3x4 links", lat, 1, path, shapes_of(lat, 0), (0.4, 0.8)))
    cases.append(("3x4 a pair of links", lat, 1, link,
                  [combo(lat, 1, {((0, 0), (1,)): 1, ((0, 1), (1,)): 1})], (0.6,)))
    lat = Torus((2, 3, 4))
    probe = rectangle(lat, 2, 2, 3, 2)
    cases.append(("2x3x4 plaquettes", lat, 2, probe, shapes_of(lat, 1), (0.5, 0.8)))
    layer = combo(lat, 2, {((0, y, 0), (1, 2)): 1 for y in range(3)})
    cases.append(("2x3x4 a row of plaquettes (stabilizer)", lat, 2, probe, [layer], (0.5,)))
    twice = shapes_of(lat, 1) + [unit(lat, 2, ((1, 2, 3), (1, 2))), unit(lat, 2, ((0, 0, 0), (1, 3)), -1)]
    cases.append(("2x3x4 shapes listed twice", lat, 2, probe, twice, (0.5,)))
    lat = Torus((2, 2, 2))
    cases.append(("2x2x2 plaquettes", lat, 2, unit(lat, 2, ((0, 0, 0), (1, 2))), shapes_of(lat, 1), (0.6, 0.9)))
    lat = Torus((3, 3, 3))
    two = combo(lat, 2, {((0, 0, 0), (1, 2)): 1, ((1, 1, 0), (1, 2)): -1})
    cases.append(("3x3x3 plaquettes and a quadrupole", lat, 2, rectangle(lat, 1, 2, 2, 1),
                  shapes_of(lat, 1) + [two], (0.7,)))
    lat = Torus((2, 2, 1, 3))
    cases.append(("2x2x1x3 plaquettes (monopole loops)", lat, 2, unit(lat, 2, ((0, 0, 0, 0), (1, 2))),
                  shapes_of(lat, 1), (0.5,)))
    for name, lat, k, svec, shapes, betas in cases:
        for beta in betas:
            fast, count = translation_gas(lat, beta, svec, shapes, k)
            slow, count_slow = explicit_gas(lat, beta, svec, shapes, k)
            assert count == count_slow, (name, count, count_slow)
            worst = max(worst, abs(fast - slow))
            lines.append((name, beta, count, fast, abs(fast - slow)))
    return worst, lines


def check_pairs():
    """b"""
    worst = 0.0
    for dims, p, betas in (((3, 4), 0, (0.6,)), ((2, 3, 4), 1, (0.5, 0.8)), ((2, 2, 2), 1, (0.9,))):
        lat = Torus(dims)
        green = green_matrix(lat)
        pairs = gas.monopole_pairs(lat, p)
        probe = unit(lat, p + 1, cells(lat, p + 1)[0])
        for beta in betas:
            fast, count = translation_gas(lat, beta, probe, shapes_of(lat, p), p + 1)
            assert count == 2 * len(pairs)
            worst = max(worst, abs(fast - gas.gas_expectation(lat, green, beta, probe, pairs, p)))
    return worst


def test_numbers():
    out = []
    lat = Torus((2, 3, 4))
    probe = rectangle(lat, 2, 2, 3, 2)
    layer = combo(lat, 2, {((0, y, 0), (1, 2)): 1 for y in range(3)})
    out.append(("2x3x4, beta = 0.5: the 2x2 rectangle in (2,3) with all plaquette sectors; with the row of plaquettes; "
                "numbers of sectors",
                [translation_gas(lat, 0.5, probe, shapes_of(lat, 1), 2), translation_gas(lat, 0.5, probe, [layer], 2)]))
    lat = Torus((3, 3, 3))
    two = combo(lat, 2, {((0, 0, 0), (1, 2)): 1, ((1, 1, 0), (1, 2)): -1})
    out.append(("3x3x3, beta = 0.7: the 2x1 rectangle with the plaquettes and the quadrupole",
                [translation_gas(lat, 0.7, rectangle(lat, 1, 2, 2, 1), shapes_of(lat, 1) + [two], 2)]))
    lat = Torus((16, 16, 16))
    loop = rectangle(lat, 1, 4, 2, 4)
    shapes = shapes_of(lat, 1)
    for beta in (0.7, 1.0):
        out.append(("16^3, beta = %s: the 4x4 loop: free, with all nearest pairs; number of sectors" % beta,
                    [fourier_expectation(lat, beta, loop, 2), translation_gas(lat, beta, loop, shapes, 2)]))
    out.append(("16^3, beta = 0.7: the 1x1 loop: free, with all nearest pairs",
                [fourier_expectation(lat, 0.7, rectangle(lat, 1, 1, 2, 1), 2),
                 translation_gas(lat, 0.7, rectangle(lat, 1, 1, 2, 1), shapes, 2)]))
    lat = Torus((8, 8, 8, 8))
    out.append(("8^4, beta = 0.9: the plaquette: free, with all elementary monopole loops; number of sectors",
                [fourier_expectation(lat, 0.9, rectangle(lat, 1, 1, 2, 1), 2),
                 translation_gas(lat, 0.9, rectangle(lat, 1, 1, 2, 1), shapes_of(lat, 1), 2)]))
    lat = Torus((32, 32))
    path = combo(lat, 1, {((i, 0), (1,)): 1 for i in range(8)})
    out.append(("32x32 XY, beta = 0.9: the path of 8 links: free, with all nearest vortex pairs; number of sectors",
                [fourier_expectation(lat, 0.9, path, 1), translation_gas(lat, 0.9, path, shapes_of(lat, 0), 1)]))
    return out


def main():
    worst, lines = check_explicit()
    for name, beta, count, value, diff in lines:
        print("  %-40s beta = %-4s sectors %-5d value %.12f   difference %.1e" % (name, beta, count, value, diff))
    print("the sum over the translates against the explicit list of sectors   True   largest difference %.1e" % worst)
    assert worst < 1e-11
    worst = check_pairs()
    print("one shape for every set of directions against the sum over all nearest pairs   largest difference %.1e" % worst)
    assert worst < 1e-11
    for name, value in test_numbers():
        print(" ", name, ":", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
