"""
Reference for the evaluation of cochain expressions on arrays
(CochainArray and ArrayCochain of Operadica`Lattice`, and the array forms of
VillainFromLinks, VillainAdmissibleQ and VillainMonopoles).

A p-cochain on the periodic lattice with the sides dims is stored as a dict
S -> array of the dimensions dims, S an increasing tuple of p directions; the
entry at the index x is the value on the cell (x, S).  The array of the values
at x + e_mu is the array rotated to the left by one step along the axis mu
(RotateLeft at the level mu in the Wolfram Language).  The class Arr below is
such an array: the values at the points in lexicographic order, with the
entrywise operations and the rotation.  All numbers are exact (integers and
fractions); only the standard library is used.

Checked here:

 1. coboundary, cup products and higher cup products on arrays agree, on every
    cell, with the cell-by-cell formulas of cubical_reference.py: lattices with
    unequal sides in dimensions 2, 3, 4, every degree and every i;
 2. the same for local multilinear operations (LocalOperation) with random
    lists of terms, of arity 2 and 3;
 3. the Villain field of link variables computed on arrays agrees with
    links_reference.py, and so do the admissibility test and the monopoles;
 4. on larger lattices (sides 6 in four dimensions, 6 in three dimensions) the
    topological charge of an admissible configuration is the Pfaffian of its
    Chern numbers, and the phase of the Chern-Simons weight is invariant under
    gauge transformations of the links.

The numbers printed at the end are the expected values of the tests
Lattice-array-*, EInfinity-array-* and Villain-links-arrays* of the package.

Run:  python3 reference/array_reference.py      (about 1 second)
"""

import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import cubical_reference as cr
import links_reference as lk
from oddlevel_reference import Torus, flux, integrate
from grassmann_reference import gu_wen


# --------------------------------------------------------------------------
# arrays
# --------------------------------------------------------------------------

def subsets(d, p):
    if p < 0 or p > d:
        return []
    return list(itertools.combinations(range(1, d + 1), p))


_rotations = {}


def rotation(dims, mu):
    """the index map of RotateLeft at the level mu: new[i] = old[rotation[i]]"""
    key = (dims, mu)
    if key not in _rotations:
        pts = list(itertools.product(*[range(L) for L in dims]))
        pos = {x: i for i, x in enumerate(pts)}
        out = []
        for x in pts:
            y = list(x)
            y[mu - 1] = (y[mu - 1] + 1) % dims[mu - 1]
            out.append(pos[tuple(y)])
        _rotations[key] = out
    return _rotations[key]


class Arr:
    """an array of the dimensions dims, stored as the list of its entries at the
    points in lexicographic order"""

    def __init__(self, dims, flat):
        self.dims, self.flat = tuple(dims), list(flat)

    def __getitem__(self, x):
        i = 0
        for xi, L in zip(x, self.dims):
            i = i * L + xi
        return self.flat[i]

    def rotate(self, mu):
        return Arr(self.dims, [self.flat[j] for j in rotation(self.dims, mu)])

    def map(self, f):
        return Arr(self.dims, [f(v) for v in self.flat])

    def __add__(self, other):
        return Arr(self.dims, [u + v for u, v in zip(self.flat, other.flat)])

    def __sub__(self, other):
        return Arr(self.dims, [u - v for u, v in zip(self.flat, other.flat)])

    def __mul__(self, other):
        if isinstance(other, Arr):
            return Arr(self.dims, [u * v for u, v in zip(self.flat, other.flat)])
        return Arr(self.dims, [other * u for u in self.flat])

    __rmul__ = __mul__


def zeros(dims):
    n = 1
    for L in dims:
        n *= L
    return Arr(dims, [0] * n)


def shift(arr, dirs):
    """the array of the values at x + sum of e_mu, mu in dirs"""
    for mu in dirs:
        arr = arr.rotate(mu)
    return arr


def tabulate(lat, u):
    return {S: Arr(lat.dims, [u(x, S) for x in lat.points()]) for S in subsets(lat.d, u.p)}


def total(terms, dims):
    out = zeros(dims)
    for t in terms:
        out = out + t
    return out


def a_delta(lat, a, p):
    out = {}
    for S in subsets(lat.d, p + 1):
        terms = []
        for k, mu in enumerate(S):
            face = a[S[:k] + S[k + 1:]]
            terms.append((-1) ** k * (shift(face, [mu]) - face))
        out[S] = total(terms, lat.dims)
    return out


def a_cup(lat, a, p, b, q):
    out = {}
    for S in subsets(lat.d, p + q):
        terms = []
        for A in itertools.combinations(S, p):
            B = tuple(m for m in S if m not in A)
            terms.append(cr.perm_sign(A + B) * a[A] * shift(b[B], A))
        out[S] = total(terms, lat.dims)
    return out


def split(w, S):
    """hcSplit: (directions of a, directions of b, shift of a, shift of b)"""
    t = 0
    SA, SB, sha, shb = [], [], [], []
    for mu, s in zip(S, w):
        if s == 'a':
            SA.append(mu)
            if t % 2 == 0:
                shb.append(mu)
        elif s == 'b':
            SB.append(mu)
            if t % 2 == 1:
                sha.append(mu)
        else:
            SA.append(mu)
            SB.append(mu)
            t += 1
    return tuple(SA), tuple(SB), sha, shb


def a_higher_cup(lat, i, a, p, b, q):
    n = p + q - i
    out = {}
    for S in subsets(lat.d, n):
        if i < 0 or i > min(p, q):
            out[S] = zeros(lat.dims)
            continue
        terms = []
        for w in cr.words(n, i):
            if sum(1 for s in w if s == 'a') != p - i:
                continue
            SA, SB, sha, shb = split(w, S)
            terms.append(cr.word_sign(w) * shift(a[SA], sha) * shift(b[SB], shb))
        out[S] = (-1) ** (i * (p + q + 1)) * total(terms, lat.dims)
    return out


def a_local(lat, f, d0, args, degs):
    """LocalOperation[f, d0] on arrays; f(n) is a list of terms (c, rows)"""
    out = {}
    for S in subsets(lat.d, sum(degs) - d0):
        terms = []
        for c, rows in f(len(S)):
            if [sum(1 for e in row if e == 2) for row in rows] != list(degs):
                continue
            prod = c
            for arr, row in zip(args, rows):
                ext = tuple(mu for mu, e in zip(S, row) if e == 2)
                prod = prod * shift(arr[ext], [mu for mu, e in zip(S, row) if e == 1])
            terms.append(prod)
        out[S] = total(terms, lat.dims)
    return out


def local_operation(lat, f, d0, args):
    """LocalOperation[f, d0] cell by cell (the formula of cv in Lattice.wl)"""
    degs = [a.p for a in args]

    def val(x, S):
        tot = 0
        for c, rows in f(len(S)):
            if [sum(1 for e in row if e == 2) for row in rows] != degs:
                continue
            prod = c
            for a, row in zip(args, rows):
                prod *= a(lat.shift(x, [mu for mu, e in zip(S, row) if e == 1]),
                          tuple(mu for mu, e in zip(S, row) if e == 2))
            tot += prod
        return tot
    return cr.Cochain(lat, sum(degs) - d0, val)


def same(lat, arrs, u):
    """the arrays agree with the cochain u on every cell"""
    if sorted(arrs) != subsets(lat.d, u.p):
        return False
    return all(arrs[S][x] == u(x, S) for x, S in lat.cells(u.p))


def a_integrate(lat, arrs):
    top = tuple(range(1, lat.d + 1))
    return sum(arrs[top].flat) if top in arrs else 0


# --------------------------------------------------------------------------
# 1, 2.  the operations
# --------------------------------------------------------------------------

def check_operations(dims, rng):
    lat = Torus(dims)
    d = lat.d
    us = {p: lat.random_cochain(p, rng, bound=4) for p in range(d + 1)}
    vs = {p: lat.random_cochain(p, rng, bound=4) for p in range(d + 1)}
    au = {p: tabulate(lat, us[p]) for p in us}
    av = {p: tabulate(lat, vs[p]) for p in vs}
    count = 0
    for p in range(d + 1):
        assert same(lat, au[p], us[p])
        if p < d:
            assert same(lat, a_delta(lat, au[p], p), cr.delta(us[p]))
            count += 1
        for q in range(d + 1):
            if p + q <= d:
                assert same(lat, a_cup(lat, au[p], p, av[q], q), cr.cup(us[p], vs[q]))
                count += 1
            for i in range(0, min(p, q) + 2):
                if 0 <= p + q - i <= d:
                    assert same(lat, a_higher_cup(lat, i, au[p], p, av[q], q), cr.higher_cup(i, us[p], vs[q]))
                    count += 1
    # dd = 0 on arrays
    for p in range(d - 1):
        dd = a_delta(lat, a_delta(lat, au[p], p), p + 1)
        assert all(not any(arr.flat) for arr in dd.values())
    return count


def random_terms(rng, n, degs, d0, count=6):
    """random terms {c, rows} for an operation of the degrees degs on an n-cell"""
    terms = []
    for _ in range(count):
        rows = []
        for deg in degs:
            if deg > n:
                return []
            ext = set(rng.sample(range(n), deg))
            rows.append(tuple(2 if k in ext else rng.choice((0, 1)) for k in range(n)))
        terms.append((rng.randint(-3, 3), tuple(rows)))
    # a term with other degrees, which must be skipped
    terms.append((5, tuple(tuple(0 for _ in range(n)) for _ in degs)))
    return terms


def check_local(dims, rng):
    lat = Torus(dims)
    d = lat.d
    count = 0
    for degs, d0 in (((1, 1), 0), ((1, 2), 1), ((2, 2), 1), ((1, 1, 1), 1), ((1, 2, 1), 1), ((2, 1, 2), 2)):
        n = sum(degs) - d0
        if n > d:
            continue
        table = {m: random_terms(rng, m, degs, d0) for m in range(d + 1)}
        f = lambda m: table[m]
        args = [lat.random_cochain(p, rng, bound=3) for p in degs]
        arrs = [tabulate(lat, a) for a in args]
        assert same(lat, a_local(lat, f, d0, arrs, degs), local_operation(lat, f, d0, args))
        count += 1
    # the cup product of two 1-cochains as a local operation (Tests/Lattice.wlt)
    f = lambda m: [(1, ((2, 0), (1, 2))), (-1, ((0, 2), (2, 1)))] if m == 2 else []
    a, b = lat.random_cochain(1, rng), lat.random_cochain(1, rng)
    if d == 2:
        assert same(lat, a_local(lat, f, 0, [tabulate(lat, a), tabulate(lat, b)], (1, 1)), cr.cup(a, b))
        count += 1
    return count


# --------------------------------------------------------------------------
# 3.  link variables (in turns: a = 2 pi alpha, F = 2 pi f)
# --------------------------------------------------------------------------

def vfloor(arr):
    """the integers nearest to the entries (half-integers are rounded up)"""
    return arr.map(lambda t: math.floor(t + Fr(1, 2)))


def a_from_links(lat, t):
    """VillainFromLinks on arrays: t is the dict of the arrays of the link angles"""
    alpha = {S: arr - vfloor(arr) for S, arr in t.items()}
    da = a_delta(lat, alpha, 1)
    n = {S: vfloor(arr) for S, arr in da.items()}
    f = {S: da[S] - n[S] for S in da}
    return alpha, n, f


def a_admissible(f, bound=Fr(1, 6)):
    return all(abs(v) < bound for arr in f.values() for v in arr.flat)


def a_monopoles(lat, n):
    dn = a_delta(lat, n, 2)
    out = {}
    for S, arr in dn.items():
        for x in lat.points():
            if arr[x] != 0:
                out[(x, S)] = arr[x]
    return out


def check_links(dims, rng):
    lat = Torus(dims)
    found = 0
    for trial in range(4):
        den = rng.choice((5, 7, 12))
        table = {c: Fr(rng.randint(-3 * den, 3 * den), den) for c in lat.cells(1)}
        t = lat.table(1, table)
        alpha, n, f = lk.from_links(lat, t)
        aa, an, af = a_from_links(lat, tabulate(lat, t))
        assert same(lat, aa, alpha) and same(lat, an, n) and same(lat, af, f)
        assert a_admissible(af) == lk.admissible(lat, f)
        assert a_monopoles(lat, an) == lk.monopoles(lat, n)
        found += len(a_monopoles(lat, an))
    return found


# --------------------------------------------------------------------------
# 4.  larger lattices
# --------------------------------------------------------------------------

def a_charge(lat, f):
    return Fr(1, 2) * a_integrate(lat, a_cup(lat, f, 2, f, 2))


def a_cs_phase(lat, k, alpha, n, hol=(1, 1, 1)):
    """the phase of the Chern-Simons weight of a flat field, on arrays"""
    da = a_delta(lat, alpha, 1)
    top = (1, 2, 3)
    lag = Fr(k, 2) * (a_cup(lat, alpha, 1, da, 2)[top] - a_cup(lat, alpha, 1, n, 2)[top] - a_cup(lat, n, 2, alpha, 1)[top])
    s = sum(lag.flat)
    if k % 2 == 1:
        ncell = cr.Cochain(lat, 2, lambda x, S: n[S][x])
        if gu_wen(lat, hol)(ncell) == -1:
            s += Fr(1, 2)
    return s % 1


def check_large(rng):
    # four dimensions
    lat4 = Torus((6, 6, 6, 6))
    z4 = {(1, 2): 1, (3, 4): -1, (1, 3): 1, (2, 4): 1}
    t4 = lk.add(lat4, 1, lk.uniform_flux(lat4, z4), lk.noise(lat4, rng, 252), cr.delta(lk.random_gauge(lat4, rng)))
    alpha, n, f = a_from_links(lat4, tabulate(lat4, t4))
    assert a_admissible(f) and a_monopoles(lat4, n) == {}
    q = a_charge(lat4, f)
    assert q == lk.pfaffian(z4) == Fr(1, 2) * a_integrate(lat4, a_cup(lat4, n, 2, n, 2))
    # three dimensions: gauge invariance of the phase
    lat3 = Torus((6, 6, 6))
    z3 = {(1, 2): 1, (1, 3): -1, (2, 3): 0}
    t3 = lk.add(lat3, 1, lk.uniform_flux(lat3, z3), lk.noise(lat3, rng, 252))
    alpha, n, f = a_from_links(lat3, tabulate(lat3, t3))
    assert a_admissible(f) and a_monopoles(lat3, n) == {}
    t3g = lk.add(lat3, 1, t3, cr.delta(lk.random_gauge(lat3, rng)))
    alpha2, n2, f2 = a_from_links(lat3, tabulate(lat3, t3g))
    assert all(f[S].flat == f2[S].flat for S in f)
    for hol in ((1, 1, 1), (-1, 1, -1)):
        for k in (1, 2, 3):
            assert a_cs_phase(lat3, k, alpha, n, hol) == a_cs_phase(lat3, k, alpha2, n2, hol)
    return q


# --------------------------------------------------------------------------
# the numbers of the tests of the package
# --------------------------------------------------------------------------

def test_fields(lat):
    d = lat.d
    w = lambda x: x[3] if d == 4 else 0
    ee = lat.formula(0, lambda x, S: (x[0] + 2 * x[1] + 3 * x[2] + x[0] * x[2] + w(x)) % 5 - 2)
    aa = lat.formula(1, lambda x, S: (x[0] * x[1] + 2 * x[2] + S[0] * (1 + x[1]) + x[0] + w(x) * S[0]) % 7 - 3)
    bb = lat.formula(1, lambda x, S: (2 * x[0] + x[1] * x[2] + S[0] * S[0] + S[0] * x[2] + 2 * w(x)) % 5 - 2)
    cc = lat.formula(2, lambda x, S: (x[0] + x[1] + x[2] * x[0] + S[0] + 2 * S[1] + S[1] * x[1] + w(x) * x[1]) % 6 - 2)
    return ee, aa, bb, cc


def test_numbers():
    out = {}
    # ---- Lattice-array-operations, Lattice-array-integrate: dims {2, 3, 4}
    lat = Torus((2, 3, 4))
    ee, aa, bb, cc = test_fields(lat)
    A = {u: tabulate(lat, u) for u in (ee, aa, bb, cc)}
    dcc = cr.delta(cc)
    exprs = [
        (a_integrate(lat, a_cup(lat, A[aa], 1, A[cc], 2)), integrate(lat, cr.cup(aa, cc))),
        (a_integrate(lat, a_cup(lat, A[aa], 1, a_delta(lat, A[bb], 1), 2)), integrate(lat, cr.cup(aa, cr.delta(bb)))),
        (a_integrate(lat, a_higher_cup(lat, 1, A[cc], 2, A[cc], 2)), integrate(lat, cr.higher_cup(1, cc, cc))),
        (a_integrate(lat, a_higher_cup(lat, 2, a_delta(lat, A[cc], 2), 3, A[cc], 2)),
         integrate(lat, cr.higher_cup(2, dcc, cc))),
        (a_integrate(lat, a_cup(lat, a_cup(lat, A[aa], 1, A[bb], 1), 2, A[aa], 1)),
         integrate(lat, cr.cup(cr.cup(aa, bb), aa))),
    ]
    assert all(x == y for x, y in exprs)
    out["3d integrals (a.c, a.db, c u1 c, dc u2 c, a.b.a)"] = [x for x, y in exprs]
    mix = cr.comb(lat, 3, [(1, cr.cup(aa, cr.delta(bb))), (Fr(-1, 2), cr.higher_cup(1, cr.delta(aa), cr.delta(bb)))])
    out["3d integral of a.db - (1/2) da u1 db"] = str(integrate(lat, mix))
    out["3d value of c at {1, 2, 3}, {1, 3} and of dc at {1, 2, 3} (= {1, 2, 3} mod dims)"] = (
        cc((1, 2, 3), (1, 3)), dcc((1, 2, 3), (1, 2, 3)))
    # ---- four dimensions: dims {2, 3, 2, 3}
    lat4 = Torus((2, 3, 2, 3))
    ee, aa, bb, cc = test_fields(lat4)
    A = {u: tabulate(lat4, u) for u in (ee, aa, bb, cc)}
    dcc = cr.delta(cc)
    adcc = a_delta(lat4, A[cc], 2)
    exprs = [
        (a_integrate(lat4, a_cup(lat4, A[cc], 2, A[cc], 2)), integrate(lat4, cr.cup(cc, cc))),
        (a_integrate(lat4, a_higher_cup(lat4, 1, A[cc], 2, adcc, 3)), integrate(lat4, cr.higher_cup(1, cc, dcc))),
        (a_integrate(lat4, a_higher_cup(lat4, 2, adcc, 3, a_cup(lat4, A[aa], 1, A[cc], 2), 3)),
         integrate(lat4, cr.higher_cup(2, dcc, cr.cup(aa, cc)))),
        (a_integrate(lat4, a_cup(lat4, A[aa], 1, adcc, 3)), integrate(lat4, cr.cup(aa, dcc))),
    ]
    assert all(x == y for x, y in exprs)
    out["4d integrals (c.c, c u1 dc, dc u2 (a.c), a.dc)"] = [x for x, y in exprs]
    out["4d Pontryagin square"] = exprs[0][0] - exprs[1][0]
    # ---- Villain-links-arrays: the configurations of Villain-from-links
    lat = Torus((3, 3, 3))
    z = {(1, 2): 1, (1, 3): -1, (2, 3): 0}
    t = lk.add(lat, 1, lk.uniform_flux(lat, z), lk.test_noise(lat, 252))
    alpha, n, f = a_from_links(lat, tabulate(lat, t))
    out["3^3 phases on arrays"] = [[str(a_cs_phase(lat, k, alpha, n, hol)) for k in (1, 2, 3)]
                                   for hol in ((1, 1, 1), (-1, 1, -1))]
    rough = lat.formula(1, lambda x, S: Fr((x[0] + 3 * x[1] * x[2] + 2 * S[0] * x[0] + S[0] * S[0] * x[1]) % 5, 5))
    ra, rn, rf = a_from_links(lat, tabulate(lat, rough))
    mono = a_monopoles(lat, rn)
    out["3^3 rough on arrays"] = (a_admissible(rf), len(mono), sorted(mono.items())[:3])
    # ---- Villain-links-arrays-large
    lat4 = Torus((6, 6, 6, 6))
    z4 = {(1, 2): 1, (3, 4): -1, (1, 3): 1, (2, 4): 1}
    t4 = lk.add(lat4, 1, lk.uniform_flux(lat4, z4), lk.test_noise(lat4, 252), cr.delta(lk.test_gauge(lat4)))
    a4, n4, f4 = a_from_links(lat4, tabulate(lat4, t4))
    fl = flux(lat4, cr.Cochain(lat4, 2, lambda x, S: n4[S][x]))
    out["6^4"] = (a_admissible(f4), a_monopoles(lat4, n4), str(a_charge(lat4, f4)), lk.pfaffian(z4),
                  str(max(abs(v) for arr in f4.values() for v in arr.flat)), fl)
    lat3 = Torus((6, 6, 6))
    t3 = lk.add(lat3, 1, lk.uniform_flux(lat3, z), lk.test_noise(lat3, 252))
    a3, n3, f3 = a_from_links(lat3, tabulate(lat3, t3))
    t3g = lk.add(lat3, 1, t3, cr.delta(lk.test_gauge(lat3)))
    a3g, n3g, f3g = a_from_links(lat3, tabulate(lat3, t3g))
    assert a_admissible(f3) and a_monopoles(lat3, n3) == {}
    out["6^3 phases"] = [[str(a_cs_phase(lat3, k, al, nn)) for k in (1, 2, 3)] for al, nn in ((a3, n3), (a3g, n3g))]
    out["6^3 signs"] = [gu_wen(lat3)(cr.Cochain(lat3, 2, lambda x, S, nn=nn: nn[S][x])) for nn in (n3, n3g)]
    out["6^3 phases at level 2 and 4 (no sign)"] = [str(a_cs_phase(lat3, k, a3, n3)) for k in (2, 4)]
    return out


def main():
    rng = random.Random(20261202)
    counts = [check_operations(dims, rng) for dims in ((2, 3), (2, 3, 4), (3, 2, 2), (2, 3, 2, 3))]
    print("coboundary, cup and higher cup products on arrays agree with the cells  True", counts)
    counts = [check_local(dims, rng) for dims in ((2, 3), (2, 3, 4), (2, 3, 2, 3))]
    print("local operations on arrays agree with the cells  True", counts)
    found = [check_links(dims, rng) for dims in ((3, 3, 3), (3, 4, 5), (3, 3, 3, 3))]
    assert all(c > 0 for c in found)
    print("the Villain field of link variables on arrays agrees with the cells  True   monopoles:", found)
    q = check_large(rng)
    print("6^4: the charge is the Pfaffian; 6^3: the phase is gauge invariant  True   charge", q)
    for key, val in test_numbers().items():
        print(" ", key, val)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
