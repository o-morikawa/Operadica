"""
Reference for 't Hooft operators with the theta term on the four-dimensional
torus: the Witten effect (VillainWittenSurface, VillainDyonExpectation of
Operadica`Villain`).

The modified Villain gauge theory with the theta term (theta_reference.py),
now with the 't Hooft operator of an integer 2-cochain n0: the integer field
n has dn = d n0.  F = da - 2 pi n, weight

    exp(-(beta / 2) |F|^2 + i theta Q + i <s, F>),   Q = (1 / (8 pi^2)) sum of F cup F.

For 2-cochains u, v on a lattice with four directions

    sum of (u cup v + v cup u) = 2 <u, B v>,
    (B v)(y, S) = (sign(S, S') / 2) (v(y - e_S', S') + v(y + e_S, S')),   S' the complement of S:

B is the mean of the dual cochain (thooft_reference.py) and of the inverse
dual.  It is symmetric, vanishes between two exact, between two coexact,
and between a harmonic and an exact or coexact cochain.  So with
F = (exact part u) - 2 pi P_coexact n0 - 2 pi (harmonic part):

    Q = -(1 / (2 pi)) <u, B n0> + Pf(z + sigma),

and the Gauss integral over u gives

    Q_(beta, theta)(s, n0) = < exp(i <s, F>) T(n0) >_theta
        = exp(-G(s - (theta / (2 pi)) B n0) / (2 beta) - 2 pi^2 beta E(n0) - 2 pi i Phi(s, n0))
          * prod over the pairs (S, S') of
              sum of exp(-pi g (a (m + sigma_S)^2 + (n + sigma_S')^2 / a)
                         + i eps theta (m + sigma_S)(n + sigma_S') - 2 pi i ((m + sigma_S) x_S + (n + sigma_S') x_S'))
              / sum of exp(-pi g (a m^2 + n^2 / a) + i theta m n)

(G, E, Phi, sigma, x as in thooft_reference.py; g = 2 pi beta, a = V / L_S^2).
The Witten effect: the monopoles of n0 carry the electric charge
theta / (2 pi), as the Wilson operator of the surface -(theta / (2 pi)) B n0,
half of it on each of two copies of the dual of n0.

Under theta -> theta + 2 pi, exactly:

    Q_(theta + 2 pi)(s, n0) = (-1)^(sum of n0 cup n0) Q_theta(s - B n0, n0).

Checked here:

 a. the identity for B, its symmetry, and that it vanishes between exact
    cochains (integers, exact);
 b. Q against the definition: the Gauss integral by the normal equations of
    the coboundary, the closed integer fields as classes times integer
    cocycles, Q from the cup product of the actual fields;
 c. theta = 0 gives the value of thooft_reference.py, n0 = 0 the value of
    theta_reference.py;
 d. the shift theta -> theta + 2 pi;
 e. the numbers of the tests.

Run:  python3 reference/dyon_reference.py      (about 30 seconds)
"""

import cmath
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells
from monopole_reference import volume, area, subsets
import fourier_reference as fou
from fourier_reference import combo, rectangle
from thooft_reference import (Projector, class_cocycle, pairing, cup_integral, coboundary_of, dual_cochain,
                              perm_sign, complement, fourier_thooft)
from theta_reference import PAIRS, pair_sum, theta_expectation, aspect, rectangle_in

TWO_PI = 2 * math.pi


def witten_surface(lat, vec):
    """VillainWittenSurface: B v for a 2-cochain on a lattice with four directions"""
    index = {c: i for i, c in enumerate(cells(lat, 2))}
    out = [Fr(0)] * len(vec)
    for (y, S), i in index.items():
        rest = complement(lat, S)
        back = tuple((y[mu - 1] - (1 if mu in rest else 0)) % lat.dims[mu - 1] for mu in range(1, lat.d + 1))
        out[i] = Fr(perm_sign(S + rest), 2) * (vec[index[(back, rest)]] + vec[index[(lat.shift(y, S), rest)]])
    return out


def shifted_sum(g, theta, a, sigma, tau, x, y):
    """sum over m, n of exp(-pi g (a M^2 + N^2 / a) + i theta M N - 2 pi i (M x + N y)), M = m + sigma, N = n + tau"""
    rm = math.sqrt(700.0 / (math.pi * g * a))
    rn = math.sqrt(700.0 * a / (math.pi * g))
    tot = 0j
    for m in range(math.ceil(-rm - sigma), math.floor(rm - sigma) + 1):
        for n in range(math.ceil(-rn - tau), math.floor(rn - tau) + 1):
            big_m, big_n = m + sigma, n + tau
            re = -math.pi * g * (a * big_m ** 2 + big_n ** 2 / a)
            if re > -600:
                tot += cmath.exp(complex(re, theta * big_m * big_n - TWO_PI * (big_m * x + big_n * y)))
    return tot


def dyon(lat, beta, theta, svec, nvec):
    """VillainDyonExpectation[beta, theta, s, n, dims]"""
    g, vol = TWO_PI * beta, volume(lat)
    surface = witten_surface(lat, nvec)
    moved = [float(s) - theta / TWO_PI * float(b) for s, b in zip(svec, surface)]
    exponent = (-fou.fourier_self_energy(lat, moved, 2) / (2 * beta)
                - 2 * math.pi ** 2 * beta * fou.fourier_monopole_energy(lat, nvec, 2))
    phase = -TWO_PI * fou.fourier_flux(lat, svec, nvec, 2)
    stot = dict(zip(subsets(lat, 2), fou.sums(lat, svec, 2)))
    ntot = dict(zip(subsets(lat, 2), fou.sums(lat, nvec, 2)))
    out = cmath.exp(complex(exponent, phase))
    for S, T, eps in PAIRS:
        a = aspect(lat, S)
        first, second = area(lat, S), area(lat, T)
        out *= (shifted_sum(g, eps * theta, a, float(ntot[S]) * first / vol, float(ntot[T]) * second / vol,
                            float(stot[S]) / first, float(stot[T]) / second)
                / pair_sum(g, theta, a).real)
    return out


# --------------------------------------------------------------------------
# from the definition
# --------------------------------------------------------------------------

class Direct:
    def __init__(self, lat, cut):
        self.lat, self.cut = lat, cut
        self.proj = Projector(lat, 2)
        self.omegas = [class_cocycle(lat, S) for S in subsets(lat, 2)]
        self.p_classes = [self.exact(w) for w in self.omegas]
        self.q_classes = [self.exact(witten_surface(lat, w)) for w in self.omegas]
        self.zero = self.data([0] * len(self.omegas[0]), [0] * len(self.omegas[0]))
        self.normalization = {}

    def exact(self, vec):
        return [Fr(v) - c for v, c in zip(vec, self.proj(vec))]

    def data(self, svec, nvec):
        """the bilinear forms of the basis n0, omega_1, ..., omega_6 (they do not depend on beta and theta)"""
        basis = [nvec] + self.omegas
        p = [self.exact(nvec)] + self.p_classes
        q = [self.exact(witten_surface(self.lat, nvec))] + self.q_classes
        ps = self.exact(svec)

        def gram(us, vs):
            return [[float(pairing(u, v)) for v in vs] for u in us]

        return {"pp": gram(p, p), "pq": gram(p, q), "qq": gram(q, q),
                "ps": [float(pairing(u, ps)) for u in p], "qs": [float(pairing(u, ps)) for u in q],
                "ss": float(pairing(ps, ps)), "vv": gram(basis, basis),
                "vbv": [[float(cup_integral(self.lat, u, v, 2)) for v in basis] for u in basis],
                "sv": [float(pairing(svec, e)) for e in basis], "head": (1,) if any(nvec) else (0,)}

    def total(self, beta, theta, d):
        c = theta / (8 * math.pi ** 2)
        size = 7
        mat = [[(4 * math.pi ** 2 * (beta ** 2 * d["pp"][i][j] - 4j * beta * c * d["pq"][i][j] - 4 * c * c * d["qq"][i][j])
                 / (2 * beta) - 2 * math.pi ** 2 * beta * d["vv"][i][j] + 4j * math.pi ** 2 * c * d["vbv"][i][j])
                for j in range(size)] for i in range(size)]
        vec = [4j * math.pi * (beta * d["ps"][i] - 2j * c * d["qs"][i]) / (2 * beta) - TWO_PI * 1j * d["sv"][i]
               for i in range(size)]
        const = -d["ss"] / (2 * beta)
        tot = 0j
        for z in itertools.product(range(-self.cut, self.cut + 1), repeat=6):
            k = d["head"] + z
            value = const
            for i in range(size):
                if k[i]:
                    row = mat[i]
                    value += k[i] * (vec[i] + sum(k[j] * row[j] for j in range(size) if k[j]))
            if value.real > -600:
                tot += cmath.exp(value)
        return tot

    def expectation(self, beta, theta, d):
        key = (beta, theta)
        if key not in self.normalization:
            self.normalization[key] = self.total(beta, theta, self.zero)
        return self.total(beta, theta, d) / self.normalization[key]


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def sparse(lat, rng, count, values):
    out = [0] * len(cells(lat, 2))
    for _ in range(count):
        out[rng.randrange(len(out))] += rng.choice(values)
    return out


def check_surface(rng):
    """a"""
    count = 0
    for dims in ((2, 2, 2, 2), (2, 3, 2, 2), (3, 2, 2, 3)):
        lat = Torus(dims)
        for _ in range(4):
            u = [rng.randint(-2, 2) for _ in cells(lat, 2)]
            v = [rng.randint(-2, 2) for _ in cells(lat, 2)]
            bu, bv = witten_surface(lat, u), witten_surface(lat, v)
            assert cup_integral(lat, u, v, 2) + cup_integral(lat, v, u, 2) == 2 * pairing(u, bv)
            assert pairing(u, bv) == pairing(bu, v)
            assert cup_integral(lat, u, v, 2) == pairing(dual_cochain(lat, u, 2), v)
            a = [rng.randint(-2, 2) for _ in cells(lat, 1)]
            b = [rng.randint(-2, 2) for _ in cells(lat, 1)]
            da, db = coboundary_of(lat, a, 1), coboundary_of(lat, b, 1)
            assert pairing(da, witten_surface(lat, db)) == 0
            count += 1
    return count


def check_direct(rng):
    """b, c"""
    worst, worst_limits, count = 0.0, 0.0, 0
    for dims, beta in (((2, 2, 2, 2), 0.5), ((2, 2, 2, 3), 0.6)):
        lat = Torus(dims)
        direct = Direct(lat, 2)
        for trial in range(4):
            s = sparse(lat, rng, 2, (-1, 1))
            n = sparse(lat, rng, 1 + trial % 2, (-1, 1))
            data = direct.data(s, n)
            for theta in (0.0, 1.3, -2.0, math.pi):
                lhs = direct.expectation(beta, theta, data)
                rhs = dyon(lat, beta, theta, s, n)
                size = abs(dyon(lat, beta, 0.0, [0] * len(s), n))
                worst = max(worst, abs(lhs - rhs) / max(abs(rhs), 1e-6 * size))
                count += 1
            size = abs(dyon(lat, beta, 0.0, [0] * len(s), n))
            worst_limits = max(worst_limits, abs(dyon(lat, beta, 0.0, s, n) - fourier_thooft(lat, beta, s, n, 2)) / size)
            zero = [0] * len(s)
            value = theta_expectation(lat, beta, 1.3, s, fou.fourier_self_energy(lat, s, 2))
            worst_limits = max(worst_limits, abs(dyon(lat, beta, 1.3, s, zero) - value) / abs(value))
    return worst, worst_limits, count


def check_shift(rng):
    """d"""
    worst, count = 0.0, 0
    for dims in ((2, 2, 2, 2), (2, 2, 2, 3), (3, 2, 4, 2)):
        lat = Torus(dims)
        for _ in range(6):
            beta, theta = rng.uniform(0.3, 0.8), rng.uniform(-3.0, 3.0)
            s = sparse(lat, rng, 2, (-1, 1))
            n = sparse(lat, rng, rng.choice((1, 2, 3)), (-1, 1))
            sign = (-1) ** (cup_integral(lat, n, n, 2) % 2)
            moved = [Fr(u) - b for u, b in zip(s, witten_surface(lat, n))]
            lhs = dyon(lat, beta, theta + TWO_PI, s, n)
            rhs = sign * dyon(lat, beta, theta, moved, n)
            size = abs(dyon(lat, beta, 0.0, [0] * len(s), n))
            worst = max(worst, abs(lhs - rhs) / max(abs(lhs), 1e-6 * size))
            count += 1
    return worst, count


def test_numbers():
    out = []
    lat = Torus((2, 2, 2, 3))
    n = combo(lat, 2, {((0, 0, 0, 0), (1, 2)): 1, ((1, 1, 0, 0), (3, 4)): 1})
    s = combo(lat, 2, {((0, 0, 0, 0), (1, 2)): 1, ((1, 1, 0, 2), (2, 4)): 1})
    surface = witten_surface(lat, n)
    out.append(("2x2x2x3: the nonzero cells of B n", [(c, str(v)) for c, v in zip(cells(lat, 2), surface) if v != 0]))
    out.append(("2x2x2x3: sum of n cup n; <s, B n>", [cup_integral(lat, n, n, 2), str(pairing(s, surface))]))
    zero = [0] * len(n)
    for theta in (0.0, 1.3, math.pi):
        out.append(("2x2x2x3, beta = 0.6, theta = %.4f: Q(s, n); Q(0, n)" % theta,
                    [dyon(lat, 0.6, theta, s, n), dyon(lat, 0.6, theta, zero, n)]))
    moved = [Fr(u) - b for u, b in zip(s, surface)]
    out.append(("2x2x2x3, beta = 0.6: Q at theta = 1.3 + 2 pi; Q at 1.3 of (s - B n, n)",
                [dyon(lat, 0.6, 1.3 + TWO_PI, s, n), dyon(lat, 0.6, 1.3, moved, n)]))
    out.append(("2x2x2x3, beta = 0.6: the value of thooft_reference.py at theta = 0", [fourier_thooft(lat, 0.6, s, n, 2)]))

    lat = Torus((4, 4, 4, 4))
    rect = rectangle(lat, 1, 2, 2, 2)
    loop = dual_cochain(lat, rect, 2)
    zero = [0] * len(loop)
    out.append(("4^4, beta = 0.3: the 't Hooft loop (dual of the 2x2 rectangle) at theta = 0, pi/2, pi, 2 pi",
                [dyon(lat, 0.3, t, zero, loop) for t in (0.0, math.pi / 2, math.pi, TWO_PI)]))
    out.append(("4^4: E(n), G(B n) of this loop",
                [fou.fourier_monopole_energy(lat, loop, 2),
                 fou.fourier_self_energy(lat, [float(v) for v in witten_surface(lat, loop)], 2)]))
    wilson = rectangle_in(lat, (3, 4), 2, 2)
    out.append(("4^4, beta = 0.3: with the 2x2 Wilson loop in the plane (3,4), at theta = 0, pi/2, -pi/2",
                [dyon(lat, 0.3, t, wilson, loop) for t in (0.0, math.pi / 2, -math.pi / 2)]))
    return out


def main():
    rng = random.Random(20261203)
    print("a. the surface B: %d pairs of cochains" % check_surface(rng))
    worst, limits, count = check_direct(rng)
    print("b. against the definition: %d cases, largest relative difference %.2e" % (count, worst))
    print("c. theta = 0 and n = 0: largest relative difference %.2e" % limits)
    assert worst < 1e-9 and limits < 1e-10
    worst, count = check_shift(rng)
    print("d. theta -> theta + 2 pi: %d cases, largest relative difference %.2e" % (count, worst))
    assert worst < 1e-9
    print()
    for label, values in test_numbers():
        print(label)
        print("   ", values)
    print()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
