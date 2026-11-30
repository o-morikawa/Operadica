"""
Reference for the theta term of the modified Villain gauge theory on the
four-dimensional torus (VillainThetaFactor, VillainThetaDualCoupling,
VillainThetaExpectation of Operadica`Villain`).

The modified Villain theory of a 1-cochain a on a periodic lattice with four
directions: integers n on the plaquettes with dn = 0, F = da - 2 pi n, weight

    exp(-(beta / 2) |F|^2 + i theta Q),     Q = (1 / (8 pi^2)) sum of F cup F.

Because dn = 0, the terms with a are coboundaries and

    Q = (1 / 2) sum of n cup n = Pf(z) = z_12 z_34 - z_13 z_24 + z_14 z_23,

z_S the class of n (its flux through the planes S).  So theta is seen only by
the flux sectors, and with g = 2 pi beta, tau = theta / (2 pi) + i g:

    Z(beta, theta) / Z(beta, 0) = prod over the pairs (S, complement) of
                                  P_a(g, theta) / P_a(g, 0),
    P_a(g, theta) = sum over m, n of exp(-pi g (a m^2 + n^2 / a) + i theta m n),
    a = V / L_S^2  (L_S the product of the side lengths of the directions S).

The Poisson formula in n gives
    P_a = sqrt(a / g) sum over m, k of exp(-pi a |k + m tau|^2 / g),
a sum over the lattice Z + Z tau that does not change under SL(2, Z).  With
the Gaussian part of Z, which is a constant times beta^(-3 (V - 1) / 2):

    Z(tau) (Im tau)^(3 V / 2)  does not change under  tau -> tau + 1  and
    tau -> -1 / tau,   so   Z(-1 / tau) = |tau|^(3 V) Z(tau)

(3 V is half the number of plaquettes; at theta = 0 this is the duality of
monopole_reference.py).  In the second form the electric flux k is moved by
theta / (2 pi) times the magnetic flux m: the Witten effect, for the fluxes.

With a Wilson operator exp(i <s, F>) of a 2-cochain s (x_S the sum of s over
the plaquettes of the directions S, divided by L_S):

    < exp(i <s, F>) >_theta = exp(-G(s) / (2 beta)) prod over the pairs of
        P_a(g, eps theta; x_S, x_complement) / P_a(g, theta),
    P_a(g, theta; x, y) = sum of exp(-pi g (a m^2 + n^2 / a) + i theta m n - 2 pi i (m x + n y)),

eps = +1 for the pairs (12, 34), (14, 23) and -1 for (13, 24).

Checked here:

 a. sum of n cup n = 2 Pf(z) and sum of (da - T n) cup (da - T n) = 2 T^2 Pf(z)
    for closed integer n and rational a (T an integer in the place of 2 pi);
 b. the ratio Z(theta) / Z(0) and the expectation value against a computation
    from the definition: the exact part is projected out by the normal
    equations of the coboundary, the closed integer fields are the classes
    times integer cocycles, and Q is the cup product of these cocycles;
 c. Z(tau) (Im tau)^(3 V / 2) under tau -> tau + 1, tau -> -1 / tau and their
    products (the logarithm of Z(beta, 0) from fourier_reference.py);
 d. the second form of P_a (the Witten effect) with the Wilson operator;
 e. the numbers of the tests.

Run:  python3 reference/theta_reference.py      (about one minute)
"""

import cmath
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

from oddlevel_reference import Torus
from duality_reference import cells
from expectation_reference import self_energy, expectation
from monopole_reference import volume, area, subsets
import fourier_reference as fou
from fourier_reference import combo, rectangle
from thooft_reference import Projector, class_cocycle, pairing, cup_integral, coboundary_of

TWO_PI = 2 * math.pi
PAIRS = (((1, 2), (3, 4), 1), ((1, 3), (2, 4), -1), ((1, 4), (2, 3), 1))


def pfaffian(z):
    """z: the classes in the order of subsets(lat, 2): 12, 13, 14, 23, 24, 34"""
    return z[0] * z[5] - z[1] * z[4] + z[2] * z[3]


# --------------------------------------------------------------------------
# the sums over the fluxes of a pair of planes
# --------------------------------------------------------------------------

def pair_sum(g, theta, a, x=0.0, y=0.0):
    """sum over m, n of exp(-pi g (a m^2 + n^2 / a) + i theta m n - 2 pi i (m x + n y))"""
    rm = math.ceil(math.sqrt(700.0 / (math.pi * g * a)))
    rn = math.ceil(math.sqrt(700.0 * a / (math.pi * g)))
    tot = 0j
    for m in range(-rm, rm + 1):
        for n in range(-rn, rn + 1):
            re = -math.pi * g * (a * m * m + n * n / a)
            if re > -600:
                tot += cmath.exp(complex(re, theta * m * n - TWO_PI * (m * x + n * y)))
    return tot


def pair_sum_dual(g, theta, a, x=0.0, y=0.0):
    """the same after the Poisson formula in n: the electric flux k is moved by theta m / (2 pi)"""
    rm = math.ceil(math.sqrt(700.0 / (math.pi * g * a)))
    tot = 0j
    for m in range(-rm, rm + 1):
        shift = y - theta * m / TWO_PI
        rk = math.ceil(math.sqrt(700.0 * g / (math.pi * a)))
        centre = round(-shift)
        for k in range(centre - rk, centre + rk + 1):
            re = -math.pi * g * a * m * m - math.pi * a * (k + shift) ** 2 / g
            if re > -600:
                tot += cmath.exp(complex(re, -TWO_PI * m * x))
    return math.sqrt(a / g) * tot


def aspect(lat, S):
    return volume(lat) / area(lat, S) ** 2


def theta_factor(lat, beta, theta):
    """VillainThetaFactor: Z(beta, theta) / Z(beta, 0)"""
    g = TWO_PI * beta
    out = 1.0
    for S, _, _ in PAIRS:
        a = aspect(lat, S)
        out *= pair_sum(g, theta, a).real / pair_sum(g, 0.0, a).real
    return out


def dual_coupling(beta, theta):
    """VillainThetaDualCoupling: tau -> -1 / tau"""
    norm = (theta / TWO_PI) ** 2 + (TWO_PI * beta) ** 2
    return beta / norm, -theta / norm


def theta_expectation(lat, beta, theta, svec, energy=None):
    """VillainThetaExpectation"""
    g = TWO_PI * beta
    if energy is None:
        energy = float(self_energy(lat, svec, 1))
    totals = dict(zip(subsets(lat, 2), fou.sums(lat, svec, 2)))
    out = math.exp(-energy / (2 * beta))
    for S, T, eps in PAIRS:
        a = aspect(lat, S)
        x, y = totals[S] / area(lat, S), totals[T] / area(lat, T)
        out *= pair_sum(g, eps * theta, a, x, y).real / pair_sum(g, eps * theta, a).real
    return out


def log_invariant(dims, beta, theta):
    """log of Z(tau) (Im tau)^(3 V / 2)"""
    lat = Torus(dims)
    return (fou.log_partition_function(dims, beta, 1) + math.log(theta_factor(lat, beta, theta))
            + 1.5 * volume(lat) * math.log(TWO_PI * beta))


# --------------------------------------------------------------------------
# from the definition
# --------------------------------------------------------------------------

class Direct:
    """the sum over the closed integer fields n = sum of z_S omega_S (modulo coboundaries)"""

    def __init__(self, lat, cut):
        self.lat, self.cut = lat, cut
        proj = Projector(lat, 2)
        self.omegas = [class_cocycle(lat, S) for S in subsets(lat, 2)]
        self.reps = [proj(w) for w in self.omegas]
        self.proj = proj
        self.gram = [[float(pairing(u, v)) for v in self.reps] for u in self.reps]
        self.cup = [[cup_integral(lat, u, v, 2) for v in self.omegas] for u in self.omegas]

    def total(self, beta, theta, svec=None):
        lin = [0.0] * 6 if svec is None else [float(pairing(svec, v)) for v in self.reps]
        tot = 0j
        for z in itertools.product(range(-self.cut, self.cut + 1), repeat=6):
            norm = sum(z[i] * z[j] * self.gram[i][j] for i in range(6) for j in range(6))
            re = -2 * math.pi ** 2 * beta * norm
            if re > -600:
                charge = sum(z[i] * z[j] * self.cup[i][j] for i in range(6) for j in range(6)) / 2
                tot += cmath.exp(complex(re, theta * charge - TWO_PI * sum(c * l for c, l in zip(z, lin))))
        return tot

    def factor(self, beta, theta):
        return (self.total(beta, theta) / self.total(beta, 0.0)).real

    def expectation(self, beta, theta, svec):
        exact = pairing(svec, svec) - pairing(svec, self.proj(svec))
        value = self.total(beta, theta, svec) / self.total(beta, theta)
        return math.exp(-float(exact) / (2 * beta)) * value


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_charge(rng):
    """a"""
    count = 0
    for dims in ((2, 2, 2, 2), (2, 3, 2, 2), (3, 2, 2, 3)):
        lat = Torus(dims)
        omegas = [class_cocycle(lat, S) for S in subsets(lat, 2)]
        for T in (1, 3, 7):
            for _ in range(3):
                z = [rng.randint(-2, 2) for _ in range(6)]
                b = [rng.randint(-1, 1) for _ in cells(lat, 1)]
                n = [sum(zi * w[r] for zi, w in zip(z, omegas)) + db
                     for r, db in enumerate(coboundary_of(lat, b, 1))]
                assert not any(coboundary_of(lat, n, 2))
                assert cup_integral(lat, n, n, 2) == 2 * pfaffian(z)
                a = [Fr(rng.randint(-5, 5), rng.randint(1, 4)) for _ in cells(lat, 1)]
                curv = [da - T * nv for da, nv in zip(coboundary_of(lat, a, 1), n)]
                assert cup_integral(lat, curv, curv, 2) == 2 * T * T * pfaffian(z)
                count += 1
    return count


def check_direct(rng):
    """b"""
    worst, count = 0.0, 0
    for dims, beta in (((2, 2, 2, 2), 0.25), ((2, 2, 2, 3), 0.3)):
        lat = Torus(dims)
        direct = Direct(lat, 3)
        for theta in (0.7, math.pi, 4.0, -2.2):
            worst = max(worst, abs(direct.factor(beta, theta) / theta_factor(lat, beta, theta) - 1))
            count += 1
        for _ in range(3):
            s = [0] * len(cells(lat, 2))
            for _ in range(3):
                s[rng.randrange(len(s))] += rng.choice((-1, 1, 2))
            for theta in (0.0, 1.3, math.pi):
                lhs = direct.expectation(beta, theta, s)
                rhs = theta_expectation(lat, beta, theta, s)
                assert abs(lhs.imag) < 1e-12
                worst = max(worst, abs(lhs.real - rhs) / max(abs(rhs), 1e-6))
                count += 1
            assert abs(theta_expectation(lat, beta, 0.0, s) - expectation(lat, beta, s, 1)) < 1e-12
    return worst, count


def check_modular(rng):
    """c"""
    worst, count = 0.0, 0
    for dims in ((2, 2, 2, 2), (2, 2, 2, 3), (3, 2, 4, 2), (4, 4, 4, 4), (3, 4, 5, 6)):
        for _ in range(4):
            beta, theta = rng.uniform(0.08, 0.5), rng.uniform(-3.0, 3.0)
            base = log_invariant(dims, beta, theta)
            images = [(beta, theta + TWO_PI), (beta, theta - 2 * TWO_PI), dual_coupling(beta, theta)]
            b1, t1 = dual_coupling(beta, theta)
            images.append(dual_coupling(b1, t1 + TWO_PI))        # tau -> -1 / (-1 / tau + 1)
            b2, t2 = dual_coupling(beta, theta + TWO_PI)
            images.append((b2, t2 - TWO_PI))                     # tau -> -1 / (tau + 1) - 1
            for b, t in images:
                worst = max(worst, abs(log_invariant(dims, b, t) - base) / abs(base))
                count += 1
        b, t = dual_coupling(0.3, 0.0)
        assert abs(b - 1 / (4 * math.pi ** 2 * 0.3)) < 1e-15 and t == 0
    return worst, count


def check_witten(rng):
    """d"""
    worst, count = 0.0, 0
    for _ in range(40):
        g, a = rng.uniform(0.3, 3.0), rng.choice((0.25, 0.5, 1.0, 1.5, 4.0))
        theta, x, y = rng.uniform(-6.0, 6.0), rng.uniform(-1.0, 1.0), rng.uniform(-1.0, 1.0)
        lhs, rhs = pair_sum(g, theta, a, x, y), pair_sum_dual(g, theta, a, x, y)
        worst = max(worst, abs(lhs - rhs) / abs(pair_sum(g, 0.0, a)))
        count += 1
    return worst, count


def test_numbers():
    out = []
    lat = Torus((2, 2, 2, 2))
    out.append(("2^4, beta = 1/4: Z(theta)/Z(0) at theta = 1, pi, 2 pi - 1, 2 pi",
                [theta_factor(lat, 0.25, t) for t in (1.0, math.pi, TWO_PI - 1.0, TWO_PI)]))
    lat = Torus((2, 2, 2, 3))
    out.append(("2x2x2x3, beta = 0.3: Z(theta)/Z(0) at theta = 1, pi",
                [theta_factor(lat, 0.3, t) for t in (1.0, math.pi)]))
    lat = Torus((8, 8, 8, 8))
    out.append(("8^4 (and every lattice with equal sides): Z(theta)/Z(0) at theta = pi for beta = 0.1, 1/(2 pi), 0.3, 1",
                [theta_factor(lat, b, math.pi) for b in (0.1, 1 / TWO_PI, 0.3, 1.0)]))
    out.append(("the dual couplings of (beta, theta) = (0.2, 1.5) and (1/(2 pi), 0)",
                [dual_coupling(0.2, 1.5), dual_coupling(1 / TWO_PI, 0.0)]))
    for dims in ((2, 2, 2, 3), (4, 4, 4, 4)):
        beta, theta = 0.2, 1.5
        b1, t1 = dual_coupling(beta, theta)
        out.append(("%s: log of Z (Im tau)^(3V/2) at (0.2, 1.5), at theta + 2 pi, at the dual coupling" % (dims,),
                    [log_invariant(dims, beta, theta), log_invariant(dims, beta, theta + TWO_PI),
                     log_invariant(dims, b1, t1)]))
    lat = Torus((2, 2, 2, 3))
    s = combo(lat, 2, {((0, 0, 0, 0), (1, 2)): 1, ((1, 0, 1, 2), (3, 4)): 1, ((0, 1, 0, 1), (1, 3)): -1})
    out.append(("2x2x2x3, beta = 0.3, s = three plaquettes: expectation at theta = 0, 1.3, pi, -1.3",
                [theta_expectation(lat, 0.3, t, s) for t in (0.0, 1.3, math.pi, -1.3)]))
    lat = Torus((4, 4, 4, 4))
    rect = rectangle(lat, 1, 2, 2, 2)
    energy = fou.fourier_self_energy(lat, rect, 2)
    out.append(("4^4, beta = 0.3: 2x2 Wilson loop at theta = 0, pi",
                [theta_expectation(lat, 0.3, t, rect, energy) for t in (0.0, math.pi)]))
    both = [u + v for u, v in zip(rect, rectangle_in(lat, (3, 4), 2, 2))]
    energy = fou.fourier_self_energy(lat, both, 2)
    out.append(("4^4, beta = 0.3: the 2x2 loops in the planes (1,2) and (3,4) together, at theta = 0, pi, -pi/2, pi/2",
                [theta_expectation(lat, 0.3, t, both, energy) for t in (0.0, math.pi, -math.pi / 2, math.pi / 2)]))
    return out


def rectangle_in(lat, plane, r, t):
    data = {}
    for i in range(r):
        for j in range(t):
            x = [0] * lat.d
            x[plane[0] - 1], x[plane[1] - 1] = i, j
            data[(tuple(x), plane)] = 1
    return combo(lat, 2, data)


def main():
    rng = random.Random(20261202)
    print("a. the charge is the Pfaffian of the fluxes: %d fields" % check_charge(rng))
    worst, count = check_direct(rng)
    print("b. against the definition: %d cases, largest relative difference %.2e" % (count, worst))
    assert worst < 1e-9
    worst, count = check_modular(rng)
    print("c. Z (Im tau)^(3V/2) under SL(2, Z): %d cases, largest relative difference %.2e" % (count, worst))
    assert worst < 1e-11
    worst, count = check_witten(rng)
    print("d. the second form of the sums over the fluxes: %d cases, largest difference %.2e" % (count, worst))
    assert worst < 1e-12
    print()
    for label, values in test_numbers():
        print(label)
        print("   ", values)
    print()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
