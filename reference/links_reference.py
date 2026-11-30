"""
From compact U(1) link variables to Villain fields (Operadica`Villain`: VillainFromLinks,
VillainAdmissibleQ, VillainMonopoles, UniformFluxLinks, VillainChernSimonsPhase).

Angles are kept in turns (units of 2 pi) as exact fractions: t = theta / (2 pi).  For link
angles t on a periodic lattice of any dimension,

    alpha = t reduced to [-1/2, 1/2)                    (a = 2 pi alpha),
    f     = d alpha reduced to [-1/2, 1/2)              (F = 2 pi f, the plaquette angle),
    n     = d alpha - f                                 (an integer 2-cochain),

so that F = da - 2 pi n: the Villain field of the link configuration.

Statements checked:

 1. dn = - df, and the sum of f over the faces of a cube is an integer: the monopole number
    of DeGrand and Toussaint, up to the sign.  If |f| < 1/6 on every plaquette (admissible
    fields), then dn = 0: the Villain field is flat.  Rough configurations have monopoles;
    their charges sum to zero.
 2. a gauge transformation of the links, t -> t + d lambda, gives the Villain field
    transformed by lambda and by a large gauge transformation m (the integers of the
    reduction): alpha' = alpha + d lambda + m, n' = n + dm, f' = f.
 3. uniform_flux(z): link angles with the constant plaquette angle z_(mu nu) / (L_mu L_nu) in
    every plane.  Its Villain field has the fluxes THooftFlux[n] = - z (the first Chern
    numbers are z), and the Cech cocycle of the descent has the same Chern numbers.
 4. four dimensions: for admissible fields the sum of (1/2) f cup f (the topological charge,
    the sum of F cup F / (8 pi^2)) is the integer Pf(z) = z12 z34 - z13 z24 + z14 z23, and
    equals the sum of (1/2) n cup n: it does not change under admissible fluctuations and
    gauge transformations.
 5. three dimensions: for admissible fields the phase

        s_k = (k / 2) sum (alpha cup d alpha - alpha cup n - n cup alpha)
              + (1/2 if k is odd and z(n) = -1)                              modulo 1

    (the Chern-Simons weight at level k, with the sign z of a spin structure at odd level)
    does not change under gauge transformations of the links, for every k, and under the
    shifts t -> t + w / k by closed integer 1-cochains w (the Z_k 1-form symmetry).  Without
    the sign it changes by 1/2 at odd level for some gauge transformations.

Run:  python3 reference/links_reference.py
"""

import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import cubical_reference as cr
from oddlevel_reference import Torus, flux, integrate
from grassmann_reference import gu_wen
from cech_reference import chern_numbers


def principal(t):
    """t reduced to [-1/2, 1/2)"""
    return t - math.floor(t + Fr(1, 2))


def tabulate(lat, p, f):
    data = {c: f(*c) for c in lat.cells(p)}
    return lat.table(p, data)


def from_links(lat, t):
    """VillainFromLinks: (alpha, n, f) with a = 2 pi alpha, F = 2 pi f"""
    alpha = tabulate(lat, 1, lambda x, S: principal(Fr(t(x, S))))
    da = cr.delta(alpha)
    f = tabulate(lat, 2, lambda x, S: principal(da(x, S)))
    n = tabulate(lat, 2, lambda x, S: da(x, S) - f(x, S))
    return alpha, n, f


def admissible(lat, f, bound=Fr(1, 6)):
    """VillainAdmissibleQ (the bound pi / 3 in turns)"""
    return all(abs(f(*c)) < bound for c in lat.cells(2))


def monopoles(lat, n):
    """VillainMonopoles: the 3-cells with dn != 0"""
    dn = cr.delta(n)
    return {c: dn(*c) for c in lat.cells(3) if dn(*c) != 0}


def uniform_flux(lat, z):
    """UniformFluxLinks, in turns; z = {(mu, nu): integer} for mu < nu"""
    dims = lat.dims

    def t(x, S):
        nu = S[0]
        tot = Fr(0)
        for mu in range(1, nu):
            tot += Fr(z.get((mu, nu), 0) * x[mu - 1], dims[mu - 1] * dims[nu - 1])
        if x[nu - 1] == dims[nu - 1] - 1:
            for rho in range(nu + 1, lat.d + 1):
                tot -= Fr(z.get((nu, rho), 0) * x[rho - 1], dims[rho - 1])
        return tot
    return cr.Cochain(lat, 1, t)


def add(lat, p, *terms):
    return cr.comb(lat, p, [(1, u) for u in terms])


def noise(lat, rng, den):
    table = {c: Fr(rng.randint(-3, 3), den) for c in lat.cells(1)}
    return lat.table(1, table)


def pfaffian(z):
    g = lambda mu, nu: z.get((mu, nu), 0)
    return g(1, 2) * g(3, 4) - g(1, 3) * g(2, 4) + g(1, 4) * g(2, 3)


def charge(lat, f):
    """the sum of F cup F / (8 pi^2)"""
    return Fr(1, 2) * integrate(lat, cr.cup(f, f))


def cs_phase(lat, k, alpha, n, hol=(1, 1, 1), sign=True):
    """VillainChernSimonsPhase[k, dims, signs]: hol = SpinStructureHolonomy[signs]"""
    lag = cr.comb(lat, 3, [(Fr(k, 2), cr.cup(alpha, cr.delta(alpha))), (Fr(-k, 2), cr.cup(alpha, n)),
                           (Fr(-k, 2), cr.cup(n, alpha))])
    s = integrate(lat, lag)
    if sign and k % 2 == 1 and gu_wen(lat, hol)(n) == -1:
        s += Fr(1, 2)
    return s % 1


def random_gauge(lat, rng, den=7, big=5):
    table = {c: Fr(rng.randint(-big * den, big * den), den) for c in lat.cells(0)}
    return lat.table(0, table)


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_general(dims, rng):
    """statements 1 and 2 for rough configurations"""
    lat = Torus(dims)
    found = 0
    for _ in range(4):
        t = lat.table(1, {c: Fr(rng.randint(-20, 20), 9) for c in lat.cells(1)})
        alpha, n, f = from_links(lat, t)
        dn, df = cr.delta(n), cr.delta(f)
        assert all(dn(*c) == -df(*c) for c in lat.cells(3))
        assert all(Fr(n(*c)).denominator == 1 for c in lat.cells(2))
        mono = monopoles(lat, n)
        found += len(mono)
        if lat.d == 3:
            assert sum(mono.values()) == 0
        lam = random_gauge(lat, rng)
        alpha2, n2, f2 = from_links(lat, add(lat, 1, t, cr.delta(lam)))
        m = cr.comb(lat, 1, [(1, alpha2), (-1, alpha), (-1, cr.delta(lam))])
        assert all(Fr(m(*c)).denominator == 1 for c in lat.cells(1))
        dm = cr.delta(m)
        assert all(n2(*c) == n(*c) + dm(*c) and f2(*c) == f(*c) for c in lat.cells(2))
    return found


def smooth(lat, z, rng):
    """an admissible configuration with the Chern numbers z: uniform flux, noise, a gauge transformation"""
    area = min(lat.dims[mu - 1] * lat.dims[nu - 1] for (mu, nu) in z if z[(mu, nu)] != 0) if any(z.values()) else 100
    biggest = max([abs(v) for v in z.values()] + [0])
    room = Fr(1, 6) - Fr(biggest, area)
    assert room > 0
    den = int(12 / room) + 1                       # 4 links, each at most 3 / den
    return add(lat, 1, uniform_flux(lat, z), noise(lat, rng, den), cr.delta(random_gauge(lat, rng)))


def check_three(dims, rng):
    lat = Torus(dims)
    odd = 0
    for z in ({(1, 2): 1, (1, 3): 0, (2, 3): 0}, {(1, 2): 1, (1, 3): -1, (2, 3): 0}, {(1, 2): 0, (1, 3): 1, (2, 3): 1}):
        t = smooth(lat, z, rng)
        alpha, n, f = from_links(lat, t)
        assert admissible(lat, f) and monopoles(lat, n) == {}
        fl = flux(lat, n)
        assert all(fl[pl] == -z[pl] for pl in z)
        # the descent
        assert chern_numbers(n, dims) == fl
        # the Chern-Simons phase
        lam = random_gauge(lat, rng)
        alpha2, n2, f2 = from_links(lat, add(lat, 1, t, cr.delta(lam)))
        w = cr.delta(lat.table(0, {c: rng.randint(-2, 2) for c in lat.cells(0)}))
        w = add(lat, 1, w, lat.formula(1, lambda x, S: int(S == (2,) and x[1] == 0)))     # a closed integer 1-cochain
        dw = cr.delta(w)
        assert all(dw(*c) == 0 for c in lat.cells(2))
        for k in (1, 2, 3, 4):
            for hol in ((1, 1, 1), (-1, 1, -1)):
                s = cs_phase(lat, k, alpha, n, hol)
                assert cs_phase(lat, k, alpha2, n2, hol) == s
                alpha3, n3, f3 = from_links(lat, add(lat, 1, t, cr.comb(lat, 1, [(Fr(1, k), w)])))
                assert cs_phase(lat, k, alpha3, n3, hol) == s
            if k % 2 == 1:
                odd += int(cs_phase(lat, k, alpha2, n2, sign=False) != cs_phase(lat, k, alpha, n, sign=False))
    return odd


def check_four(dims, rng):
    lat = Torus(dims)
    for z in ({(1, 2): 1, (3, 4): 1}, {(1, 2): 1, (3, 4): -1, (1, 3): 1, (2, 4): 1}, {(1, 4): 1, (2, 3): 1, (1, 2): 1}):
        t = smooth(lat, z, rng)
        alpha, n, f = from_links(lat, t)
        assert admissible(lat, f) and monopoles(lat, n) == {}
        q = charge(lat, f)
        assert q == pfaffian(z) == Fr(1, 2) * integrate(lat, cr.cup(n, n))
        fl = flux(lat, n)
        assert all(fl[pl] == -z.get(pl, 0) for pl in fl)
    return True


# the fields of Tests/Villain.wlt
def test_noise(lat, den):
    return lat.formula(1, lambda x, S: Fr((x[0] + 2 * x[1] + 3 * x[2] + S[0] * (1 + x[0] * x[1]) + (x[3] if lat.d == 4 else 0)) % 7 - 3, den))


def test_gauge(lat):
    return lat.formula(0, lambda x, S: Fr((2 * x[0] + x[1] * x[2] + 3 * x[1] + (x[3] * x[0] if lat.d == 4 else 0)) % 11, 3))


def test_numbers():
    out = {}
    # three dimensions
    lat = Torus((3, 3, 3))
    z = {(1, 2): 1, (1, 3): -1, (2, 3): 0}
    t = add(lat, 1, uniform_flux(lat, z), test_noise(lat, 252))
    alpha, n, f = from_links(lat, t)
    assert admissible(lat, f) and monopoles(lat, n) == {}
    t2 = add(lat, 1, t, cr.delta(test_gauge(lat)))
    alpha2, n2, f2 = from_links(lat, t2)
    m = cr.comb(lat, 1, [(1, alpha2), (-1, alpha), (-1, cr.delta(test_gauge(lat)))])
    out["3d flux"] = flux(lat, n)
    out["3d links moved by m"] = sum(1 for c in lat.cells(1) if m(*c) != 0)
    out["3d phases"] = [[str(cs_phase(lat, k, al, nn, hol)) for k in (1, 2, 3)]
                        for (al, nn) in ((alpha, n), (alpha2, n2)) for hol in ((1, 1, 1), (-1, 1, -1))]
    out["3d phases without the sign"] = [[str(cs_phase(lat, k, al, nn, sign=False)) for k in (1, 2, 3)]
                                         for (al, nn) in ((alpha, n), (alpha2, n2))]
    out["3d signs"] = [gu_wen(lat)(n), gu_wen(lat)(n2)]
    rough = lat.formula(1, lambda x, S: Fr((x[0] + 3 * x[1] * x[2] + 2 * S[0] * x[0] + S[0] * S[0] * x[1]) % 5, 5))
    ra, rn, rf = from_links(lat, rough)
    mono = monopoles(lat, rn)
    out["rough"] = (admissible(lat, rf), len(mono), sum(mono.values()), sorted(mono.items())[:3])
    # four dimensions
    lat4 = Torus((3, 3, 3, 3))
    z4 = {(1, 2): 1, (3, 4): -1, (1, 3): 1, (2, 4): 1}
    t4 = add(lat4, 1, uniform_flux(lat4, z4), test_noise(lat4, 252), cr.delta(test_gauge(lat4)))
    a4, n4, f4 = from_links(lat4, t4)
    assert admissible(lat4, f4) and monopoles(lat4, n4) == {}
    out["4d charge"] = (str(charge(lat4, f4)), pfaffian(z4), str(Fr(1, 2) * integrate(lat4, cr.cup(n4, n4))))
    out["4d flux"] = flux(lat4, n4)
    return out


def main():
    rng = random.Random(20261201)
    counts = [check_general(dims, rng) for dims in ((3, 3, 3), (3, 4, 5), (3, 3, 3, 3))]
    assert all(c > 0 for c in counts)
    print("  monopoles found in rough configurations:", counts)
    print("the Villain field of a link configuration: dn = - df, gauge transformations  True")
    odd = [check_three(dims, rng) for dims in ((3, 3, 3), (3, 4, 5))]
    print("  odd-level phases that change without the sign:", odd)
    assert sum(odd) > 0
    print("three dimensions: fluxes, the descent, the Chern-Simons phase and its invariance  True")
    for dims in ((3, 3, 3, 3), (3, 4, 3, 4)):
        assert check_four(dims, rng)
    print("four dimensions: the topological charge is the Pfaffian of the Chern numbers  True")
    for name, val in test_numbers().items():
        print("  %-28s %s" % (name, val))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as err:
        print("CHECK FAILED:", err)
        sys.exit(1)
