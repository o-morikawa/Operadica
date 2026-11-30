"""
Reference for VillainMonopolePairExpectation (Operadica`Villain`): the sum
over all pairs of a monopole and an antimonopole, at any two cells of the top
dimension, in the Villain model of a (d-2)-cochain (the XY model in two
dimensions, the gauge theory in three), by Fourier transformation.

For the pair with the charge -1 at x and +1 at x + r (n a string from x to
x + r, r_mu steps forward in the direction mu):

  energy   E(r) = 2 (g(0) - g(r)),  g the Green function of the Laplacian
  shifts   sigma_S = -(-1)^(mu-1) r_mu / L_mu  for S = all directions but mu
  flux     Phi = U(x + r) - U(x),  U = Laplacian^+ ds

so the weight W(r) and the ratios R(r) of the flux sectors depend on r only,
and the sum over x of exp(-2 pi i Phi) is the correlation Psi(r) of the field
psi = exp(-2 pi i U) with itself.  With R_0 the factor without monopoles,

  pair weight  P = V sum_(r != 0) W(r)          (the sum of W over all pairs and their negatives)
  numerator    N = R_0 + sum_(r != 0) W(r) Re[R(r) Psi(r)]

  ratio          exp(-G / (2 beta)) N / (1 + P)          (at most one pair)
  first order    exp(-G / (2 beta)) (N - R_0 P)
  exponentiated  exp(-G / (2 beta)) R_0 exp(N / R_0 - 1 - P)   (independent pairs)

Checked here:

 a. P and N against the explicit list of all pairs (strings of
    gas_reference.monopole_field), on small lattices;
 b. the three estimates against the sum over all monopole configurations
    (gas_reference.gas_enumerated, which agrees with the integer dual model),
    at couplings where that sum converges fast: the errors are printed;
 c. values on larger lattices for Tests/Villain.wlt.

Run:  python3 reference/pairs_reference.py      (about 20 seconds)
"""

import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells
import monopole_reference as mono
from monopole_reference import volume, area, subsets, green_matrix, theta, flux_t, unit
import gas_reference as gas
import fourier_reference as fr
from fourier_reference import (dft, eigenvalues, components, coboundary_fast, sums, factor, fourier_self_energy,
                               fourier_sector_weight, fourier_sector_expectation, fourier_expectation, combo, rectangle)
from translations_reference import idft

TWO_PI = 2 * math.pi


def reduced(sigma):
    return sigma - round(sigma)


def pair_data(lat, beta, svec):
    """the pair weight P, the numerator N, R_0 and exp(-G / (2 beta))"""
    d, dims, vol = lat.d, lat.dims, volume(lat)
    k = d - 1
    lam = eigenvalues(dims)
    inv = [0.0] + [1.0 / v for v in lam[1:]]
    green = [v.real for v in idft([complex(v) for v in inv], dims)]
    charge = coboundary_fast(lat, svec, k)                       # one component
    pot = [v.real for v in idft([f * i for f, i in zip(dft(charge, dims), inv)], dims)]
    psi = [cmath.exp(-2j * math.pi * u) for u in pot]
    fpsi = dft(psi, dims)
    corr = idft([abs(v) ** 2 for v in fpsi], dims)               # sum_x psi(x + r) conj(psi(x))
    ssum = dict(zip(subsets(lat, k), sums(lat, svec, k)))
    wt, ph = [], []
    for mu in range(1, d + 1):
        S = tuple(nu for nu in range(1, d + 1) if nu != mu)
        t = flux_t(lat, beta, S)
        x = -float(Fr(ssum[S]) / area(lat, S))
        sig = [float(reduced(Fr(-(-1) ** (mu - 1) * j, dims[mu - 1]))) for j in range(dims[mu - 1])]
        wt.append([theta(t, s) / theta(t) for s in sig])
        ph.append([gas.phase_ratio(t, s, x) for s in sig])
    zero = [0] * len(svec)
    r0 = complex(factor(lat, beta, svec, zero, k)).real
    pair, num = 0.0, r0
    for i, r in enumerate(itertools.product(*[range(L) for L in dims])):
        if i == 0:
            continue
        logw = -4 * math.pi ** 2 * beta * (green[0] - green[i])
        ratio = 1.0
        for mu in range(d):
            w = wt[mu][r[mu]]
            logw += math.log(w) if w > 0 else -1e9
            ratio *= ph[mu][r[mu]]
        if logw < -600:
            continue
        w = math.exp(logw)
        pair += vol * w
        num += w * (ratio * corr[i]).real
    return pair, num, r0, math.exp(-fourier_self_energy(lat, svec, k) / (2 * beta))


def estimates(lat, beta, svec):
    pair, num, r0, gauss = pair_data(lat, beta, svec)
    return {"free": gauss * r0, "pair": pair, "ratio": gauss * num / (1 + pair),
            "first": gauss * (num - r0 * pair), "exp": gauss * r0 * math.exp(num / r0 - 1 - pair)}


def explicit_pairs(lat, beta, svec):
    """P and N from the list of all pairs"""
    k = lat.d - 1
    points = list(itertools.product(*[range(L) for L in lat.dims]))
    zero = [0] * len(svec)
    r0 = complex(factor(lat, beta, svec, zero, k)).real
    gauss = math.exp(-fourier_self_energy(lat, svec, k) / (2 * beta))
    pair, num = 0.0, r0
    for x, y in itertools.combinations(points, 2):
        nvec = gas.monopole_field(lat, {x: -1, y: 1})
        w = fourier_sector_weight(lat, beta, nvec, k)
        pair += 2 * w
        num += 2 * w * (fourier_sector_expectation(lat, beta, svec, nvec, k) / gauss).real
    return pair, num


def check_explicit():
    """a"""
    worst = 0.0
    for dims, data, betas in (((3, 4), {((0, 0), (1,)): 1, ((1, 0), (2,)): 1}, (0.5, 1.0)),
                              ((2, 3), {((0, 0), (2,)): 1}, (0.6,)),
                              ((2, 3, 4), {((0, 0, 0), (2, 3)): 1, ((0, 1, 0), (2, 3)): 1}, (0.5, 0.9)),
                              ((3, 3, 3), {((0, 0, 0), (1, 2)): 1}, (0.8,)),
                              ((2, 2, 2), {((0, 0, 0), (1, 3)): 2}, (0.7,))):
        lat = Torus(dims)
        svec = combo(lat, lat.d - 1, data)
        for beta in betas:
            pair, num, r0, gauss = pair_data(lat, beta, svec)
            pair2, num2 = explicit_pairs(lat, beta, svec)
            worst = max(worst, abs(pair - pair2) / (1 + pair2), abs(num - num2))
    return worst


def check_exact():
    """b: (lattice, s, couplings, cut)"""
    lines = []
    for dims, data, betas, cut in (((3, 3), {((0, 0), (1,)): 1}, (0.9, 1.2), 30.0),
                                   ((4, 4), {((0, 0), (1,)): 1, ((1, 0), (1,)): 1}, (1.0, 1.3), 28.0),
                                   ((2, 2, 3), {((0, 0, 0), (1, 2)): 1}, (1.0, 1.3), 28.0),
                                   ((3, 3, 3), {((0, 0, 0), (1, 2)): 1}, (1.4, 1.8), 26.0)):
        lat = Torus(dims)
        green = green_matrix(lat)
        svec = combo(lat, lat.d - 1, data)
        nearest = gas.monopole_pairs(lat, lat.d - 2)
        mono.CUT = gas.CUT = cut
        for beta in betas:
            exact = gas.gas_enumerated(lat, green, beta, svec, lat.d - 2)
            est = estimates(lat, beta, svec)
            near = fr.fourier_gas(lat, beta, svec, nearest, lat.d - 1)
            lines.append((dims, beta, exact, est["pair"], est["free"] - exact, near - exact, est["ratio"] - exact,
                          est["first"] - exact, est["exp"] - exact))
    mono.CUT = gas.CUT = 30.0
    return lines


def test_numbers():
    out = []
    for dims, data, beta in (((3, 4), {((0, 0), (1,)): 1, ((1, 0), (2,)): 1}, 0.6),
                             ((2, 3, 4), {((0, 0, 0), (2, 3)): 1, ((0, 1, 0), (2, 3)): 1}, 0.8)):
        lat = Torus(dims)
        est = estimates(lat, beta, combo(lat, lat.d - 1, data))
        out.append(("%s, beta = %s: free, pair weight, ratio, first order, exponentiated" % (dims, beta),
                    [est[key] for key in ("free", "pair", "ratio", "first", "exp")]))
    lat = Torus((16, 16, 16))
    for beta in (1.0, 1.5):
        est = estimates(lat, beta, rectangle(lat, 1, 4, 2, 4))
        out.append(("16^3, beta = %s, the 4x4 loop: free, pair weight, ratio, first order, exponentiated" % beta,
                    [est[key] for key in ("free", "pair", "ratio", "first", "exp")]))
    lat = Torus((32, 32))
    path = combo(lat, 1, {((i, 0), (1,)): 1 for i in range(8)})
    for beta in (0.9, 1.5):
        est = estimates(lat, beta, path)
        out.append(("32x32 XY, beta = %s, the path of 8 links: free, pair weight, ratio, first order, exponentiated" % beta,
                    [est[key] for key in ("free", "pair", "ratio", "first", "exp")]))
    return out


def main():
    worst = check_explicit()
    print("the pair weight and the numerator against the explicit list of all pairs   largest difference %.1e" % worst)
    assert worst < 1e-11
    for dims, beta, exact, pair, dfree, dnear, dratio, dfirst, dexp in check_exact():
        print("  %-10s beta = %-4s exact %.10f  pair weight %.2e  errors: free %9.2e  nearest %9.2e  ratio %9.2e"
              "  first order %9.2e  exponentiated %9.2e" % (dims, beta, exact, pair, dfree, dnear, dratio, dfirst, dexp))
    for name, value in test_numbers():
        print(" ", name, ":", value)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
