"""
The formulas of arXiv:2601.15939 (Y. Ikeda, version 1), evaluated literally, against the
construction of star_reference.py (Operadica`Villain`: LatticeDBCycle, LatticeDBStarIntegral,
CechDeRhamHalfIntegral).

The patch x_(s1 s2 s3) of that paper is the unit cube centred at x + (s1, s2, s3) / 2: in the
labelling by the lowest corner, the cube x + (s - 1) / 2.  From the paper:

 (6.2), (6.9)   products of cochains that are alternating in the patches: the patches of a
                simplex are sorted by a total order of the patches, fixed once and for all,
                the ordered product is taken (the first factor on the first patches, the
                second on the last ones, one patch shared), and the sign of the sorting
                permutation is put in front;
 (6.15)         the star product (A cup dA', Lambda cup dA', N A', N Lambda', N N');
 (7.9)          the integral: the sum of the pairings with s30, s21, s12, s03;
 (7.36)-(7.43)  the lattice DB cycle of the three-torus;
 (7.48)         gauge transformations (A + d xi, Lambda + dc xi - m, N + dc m);
 (7.53)         the half-integer integral
                    H(w, e) = (1/2) [ I(w, e) + I(e, w) + < N cup_1 N', s03 > ];
 (13.1)         the change of the integral of a square under a gauge transformation,
                    - < n cup m + m cup n + m cup dm, s03 >.

Statements checked:

 1. s30, s21, s12 of (7.36), (7.38), (7.41) satisfy b s30 + bc s21 = 0 and b s21 - bc s12 = 0,
    and b s12 is the middle line of (7.42).  With s03 as printed in (7.43), bc s03 = + b s12:
    the third condition b s12 + bc s03 = 0 fails by the overall sign (the last equality of
    (7.42)).  With - (7.43) the three conditions hold.  Below, "the cycle of the paper" is
    (7.36), (7.38), (7.41) and - (7.43).
 2. the tetrahedra of s03 triangulate every dual cube with six tetrahedra: four around the
    body diagonal from x_(+--) to x_(-++) and one at each of the corners x_(-+-), x_(+-+).
    It is a closed 3-manifold (every triangle in two tetrahedra) and not the triangulation
    of kuhn_reference.py (six tetrahedra around the diagonal from x_(---) to x_(+++)).
    s30 and s21 are the chains of star_reference.py; s12 and s03 are different chains.
 3. the integral with the cycle of the paper and the product of the paper (the lexicographic
    order of the lowest corners, a random total order, or the local order of
    star_reference.py) is unchanged by xi, changes by an integer under m, and differs from
    the integral of star_reference.py by an integer: the two constructions agree modulo 1.
    With s03 as printed the integral changes by a non-integer under xi.
    The integer difference depends on the order and can be odd.
 4. (13.1): the change of I(w, w) under a gauge transformation (xi, m) is
    - < n cup m + m cup n + m cup dm, s03 >, for both cycles and every order; on the closed
    chain m cup dm and dm cup m have the same sum (CechDeRhamAnomaly uses the second).
 5. (7.53): H changes by an integer under the gauge transformations of either factor (the
    average of the two orders alone changes by half-integers), for both cycles and every
    order; H(w, w) = I(w, w) modulo 1.
 6. in the variables of the Villain form, with the cycle and the product of
    star_reference.py, for flat Villain fields A = (a, n), B = (b, n'):

        H(A, B) = I(B, A) - (1/2) sum (F_A / tau) cup_1 (F_B / tau)        modulo 1,

    and for B = (0, - b), b the Poincare dual of a curve of the dual lattice,

        H(A, B) = (1 / tau) sum W_b(a, n)                                   modulo 1

    with W_b the framed Wilson loop of wilson_reference.py: the framed Wilson line of
    table 1 of the paper is the framed Wilson loop of arXiv:2303.06160.

Run:  python3 reference/latticedb_reference.py
"""

import itertools
import random
import sys
from fractions import Fraction as Fr

import cubical_reference as cr
from oddlevel_reference import Torus, thooft, add, integrate, PLANES
from cech_reference import addv, unit, rel, test_fields
from star_reference import (explicit_cycle, villain_triple, star_integral, gauge_transform, random_gauge,
                            boundary, cech_boundary, combine, curvature, trivial_mm, test_xi, test_mm,
                            poly_in_period)
from wilson_reference import wilson


# --------------------------------------------------------------------------
# the cycle of the paper
# --------------------------------------------------------------------------

S21 = (((2, 3), ("+++", "-++")), ((1, 3), ("+-+", "+++")), ((1, 2), ("+++", "++-")))
S12 = (((1,), ("+++", "++-", "+--")), ((1,), ("+++", "+--", "+-+")),
       ((2,), ("+++", "-++", "++-")), ((2,), ("-+-", "++-", "-++")),
       ((3,), ("+++", "+-+", "--+")), ((3,), ("+++", "--+", "-++")))
# (7.43) as printed: the coefficients and the patches
S03 = ((-1, ("---", "-++", "++-", "-+-")), (1, ("+++", "+--", "--+", "+-+")),
       (-1, ("---", "+--", "++-", "-++")), (1, ("+++", "-++", "--+", "+--")),
       (-1, ("---", "--+", "+--", "-++")), (1, ("+++", "++-", "-++", "+--")))


def patch(x, s, dims):
    return addv(x, tuple(0 if c == "+" else -1 for c in s), dims)


def paper_cycle(dims, printed=False):
    """(7.36), (7.38), (7.41) and - (7.43); printed: + (7.43)"""
    lat = Torus(dims)
    s30, s21, s12, s03 = {}, {}, {}, {}
    for x in lat.points():
        s30[(x, (1, 2, 3), (x,))] = 1
        for dirs, ss in S21:
            s21[(x, dirs, tuple(patch(x, s, dims) for s in ss))] = -1
        for dirs, ss in S12:
            s12[(x, dirs, tuple(patch(x, s, dims) for s in ss))] = -1
        for c, ss in S03:
            s03[(x, (), tuple(patch(x, s, dims) for s in ss))] = c if printed else -c
    return s30, s21, s12, s03


def perm_sign(seq):
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def canon(chain):
    """chains modulo the antisymmetry in the patches"""
    out = {}
    for (x, dirs, ps), c in chain.items():
        if len(set(ps)) < len(ps):
            continue
        order = sorted(range(len(ps)), key=lambda i: ps[i])
        key = (x, dirs, tuple(ps[i] for i in order))
        v = out.get(key, 0) + c * perm_sign(order)
        if v == 0:
            out.pop(key, None)
        else:
            out[key] = v
    return out


def conditions(cyc, dims):
    s30, s21, s12, s03 = cyc
    return (canon(combine(boundary(s30, dims), cech_boundary(s21))) == {},
            canon(combine(boundary(s21, dims), cech_boundary(s12), -1)) == {},
            canon(combine(boundary(s12, dims), cech_boundary(s03))) == {})


def check_cycle(dims):
    assert conditions(paper_cycle(dims), dims) == (True, True, True)
    printed = paper_cycle(dims, printed=True)
    assert conditions(printed, dims) == (True, True, False)
    # as printed, the Cech boundary of s03 is + the boundary of s12
    assert canon(combine(boundary(printed[2], dims), cech_boundary(printed[3]), -1)) == {}
    # the middle line of (7.42): b s12 at a site
    x0 = (1, 1, 1)
    middle = {}
    for c, ss in ((1, ("-++", "-+-", "---")), (-1, ("+++", "++-", "+--")), (1, ("-++", "---", "--+")),
                  (-1, ("+++", "+--", "+-+")), (1, ("+-+", "--+", "+--")), (-1, ("+++", "-++", "++-")),
                  (1, ("---", "+--", "--+")), (-1, ("-+-", "++-", "-++")), (1, ("++-", "+--", "---")),
                  (-1, ("+++", "+-+", "--+")), (1, ("++-", "---", "-+-")), (-1, ("+++", "--+", "-++"))):
        middle[(x0, (), tuple(patch(x0, s, dims) for s in ss))] = -c
    at = {k: v for k, v in canon(boundary(printed[2], dims)).items() if k[0] == x0}
    assert at == canon(middle)
    # s30 and s21 are those of star_reference.py; s12 and s03 are not
    own, paper = explicit_cycle(dims), paper_cycle(dims)
    assert [canon(own[i]) == canon(paper[i]) for i in range(4)] == [True, True, False, False]
    return True


def check_triangulation(dims):
    tets = [frozenset(ps) for (x, dirs, ps) in paper_cycle(dims)[3]]
    kuhn = {frozenset(ps) for (x, dirs, ps) in explicit_cycle(dims)[3]}
    count = {}
    for t in tets:
        for f in itertools.combinations(sorted(t), 3):
            count[f] = count.get(f, 0) + 1
    vol = dims[0] * dims[1] * dims[2]
    assert len(set(tets)) == 6 * vol and len(count) == 12 * vol and set(count.values()) == {2}
    x0 = (1, 1, 1)
    here = [set(ps) for (x, dirs, ps) in paper_cycle(dims)[3] if x == x0]
    diagonal = {patch(x0, "+--", dims), patch(x0, "-++", dims)}
    corners = [patch(x0, "-+-", dims), patch(x0, "+-+", dims)]
    assert sum(1 for t in here if diagonal <= t) == 4
    assert all(sum(1 for t in here if c in t) == 1 for c in corners)
    return len(set(tets) & kuhn)


# --------------------------------------------------------------------------
# the product and the integral of the paper
# --------------------------------------------------------------------------

def lex_key(p, x, dims):
    """the total order used in LatticeDBStarIntegral: the lexicographic order of the lowest corners"""
    return p


def local_key(p, x, dims):
    """a translation-invariant order of the cubes that contain x (the order of star_reference.py)"""
    r = rel(x, p, dims)
    return -(r[0] + 2 * r[1] + 4 * r[2])


def random_key(lat, rng):
    order = list(lat.points())
    rng.shuffle(order)
    rank = {p: i for i, p in enumerate(order)}
    return lambda p, x, dims: rank[p]


def pairing(t1, t2, dims, cyc, key):
    """LatticeDBStarIntegral (with the cycle of the paper and lex_key): the four contributions"""
    conn1, lam1, nn1 = t1
    conn2, lam2, nn2 = t2
    curv2 = curvature(conn2, dims)
    out = [0, 0, 0, 0]
    for idx, part in enumerate(cyc):
        for (x, dirs, ps), c in part.items():
            order = sorted(range(len(ps)), key=lambda i: key(ps[i], x, dims))
            sg = perm_sign(order)
            s = [ps[i] for i in order]
            if idx == 0:
                p = s[0]
                v = (conn1(p, x, 1) * curv2(p, addv(x, unit(1), dims), 2, 3)
                     - conn1(p, x, 2) * curv2(p, addv(x, unit(2), dims), 1, 3)
                     + conn1(p, x, 3) * curv2(p, addv(x, unit(3), dims), 1, 2))
            elif idx == 1:
                v = lam1(s[0], s[1], x) * curv2(s[1], x, dirs[0], dirs[1])
            elif idx == 2:
                v = nn1(s[0], s[1], s[2]) * conn2(s[2], x, dirs[0])
            else:
                v = nn1(s[0], s[1], s[2]) * lam2(s[2], s[3], x)
            out[idx] += c * sg * v
    return out


def cup1_pairing(nn1, nn2, dims, s03, key):
    """< N cup_1 N', s03 > with the cup-1 product (6.3)"""
    tot = 0
    for (x, dirs, ps), c in s03.items():
        order = sorted(range(4), key=lambda i: key(ps[i], x, dims))
        s = [ps[i] for i in order]
        tot += c * perm_sign(order) * (nn1(s[0], s[2], s[3]) * nn2(s[0], s[1], s[2])
                                       + nn1(s[0], s[1], s[3]) * nn2(s[1], s[2], s[3]))
    return tot


def anomaly(mm, nn, dims, s03, key, paper_form=True):
    """< n cup m + m cup n + m cup dm, s03 >; otherwise with dm cup m"""
    tot = 0
    for (x, dirs, ps), c in s03.items():
        order = sorted(range(4), key=lambda i: key(ps[i], x, dims))
        p, q, r, s = [ps[i] for i in order]
        if paper_form:
            v = nn(p, q, r) * mm(r, s) + mm(p, q) * nn(q, r, s) + mm(p, q) * (mm(r, s) - mm(q, s) + mm(q, r))
        else:
            v = mm(p, q) * nn(q, r, s) + nn(p, q, r) * mm(r, s) + (mm(q, r) - mm(p, r) + mm(p, q)) * mm(r, s)
        tot += c * perm_sign(order) * v
    return tot


def half_integral(t1, t2, dims, cyc, key):
    """(7.53)"""
    return Fr(1, 2) * (sum(pairing(t1, t2, dims, cyc, key)) + sum(pairing(t2, t1, dims, cyc, key))
                       + cup1_pairing(t1[2], t2[2], dims, cyc[3], key))


def integer(v):
    return Fr(v).denominator == 1


def random_fields(lat, rng, tau):
    zf = {pl: rng.randint(-2, 2) for pl in PLANES}
    n = add(lat, 2, thooft(lat, zf), cr.delta(lat.random_cochain(1, rng)))
    a = lat.random_cochain(1, rng, 5)
    return a, n, villain_triple(a, n, lat.dims, tau)


def check_integral(dims, rng, tau=7, trials=2):
    lat = Torus(dims)
    pc, printed, cc = paper_cycle(dims), paper_cycle(dims, printed=True), explicit_cycle(dims)
    keys = {"lex": lex_key, "random": random_key(lat, rng), "local": local_key}
    odd, broken, printed_bad = 0, 0, 0
    for _ in range(trials):
        t1 = gauge_transform(random_fields(lat, rng, tau)[2], *random_gauge(dims, rng), dims)
        t2 = gauge_transform(random_fields(lat, rng, tau)[2], *random_gauge(dims, rng), dims)
        xi, mm = random_gauge(dims, rng)
        xi2, mm2 = random_gauge(dims, rng)
        x1, x2 = gauge_transform(t1, xi, trivial_mm, dims), gauge_transform(t2, xi2, trivial_mm, dims)
        g1, g2 = gauge_transform(t1, xi, mm, dims), gauge_transform(t2, xi2, mm2, dims)
        mine = sum(star_integral(t1, t2, dims))
        for name, key in keys.items():
            for cyc in (pc, cc):
                val = lambda u, v: sum(pairing(u, v, dims, cyc, key))
                base = val(t1, t2)
                # statement 3
                assert val(x1, t2) == base and val(t1, x2) == base and val(x1, x2) == base
                assert integer(val(g1, t2) - base) and integer(val(t1, g2) - base) and integer(val(g1, g2) - base)
                assert integer(base - mine)
                odd += int((base - mine) % 2 == 1)
                # statement 4
                change = val(g1, g1) - val(t1, t1)
                assert change == -anomaly(mm, t1[2], dims, cyc[3], key)
                assert change == -anomaly(mm, t1[2], dims, cyc[3], key, paper_form=False)
                # statement 5
                h = half_integral(t1, t2, dims, cyc, key)
                for (u, v) in ((g1, t2), (t1, g2), (g1, g2)):
                    assert integer(half_integral(u, v, dims, cyc, key) - h)
                assert integer(half_integral(t1, t1, dims, cyc, key) - val(t1, t1))
        assert pairing(t1, t2, dims, cc, local_key) == star_integral(t1, t2, dims)
        both = lambda u, v: sum(star_integral(u, v, dims)) + sum(star_integral(v, u, dims))
        for (u, v) in ((g1, t2), (t1, g2), (g1, g2)):
            broken += int(not integer(Fr(1, 2) * (both(u, v) - both(t1, t2))))
        # with (7.43) as printed the integral is not invariant under xi
        bad = sum(pairing(x1, x2, dims, printed, lex_key)) - sum(pairing(t1, t2, dims, printed, lex_key))
        assert bad != 0
        printed_bad += int(not integer(bad))
    return odd, broken, printed_bad


def check_villain(dims, rng, tau=7, trials=3):
    """statement 6, with the cycle and the product of star_reference.py"""
    lat = Torus(dims)
    cc = explicit_cycle(dims)
    for _ in range(trials):
        a, n, t1 = random_fields(lat, rng, tau)
        b, n2, t2 = random_fields(lat, rng, tau)
        h = half_integral(t1, t2, dims, cc, local_key)
        fa = cr.comb(lat, 2, [(Fr(1, tau), cr.delta(a)), (-1, n)])
        fb = cr.comb(lat, 2, [(Fr(1, tau), cr.delta(b)), (-1, n2)])
        assert integer(h - (sum(star_integral(t2, t1, dims)) - Fr(1, 2) * integrate(lat, cr.higher_cup(1, fa, fb))))
        assert (cup1_pairing(t1[2], t2[2], dims, cc[3], local_key) - integrate(lat, cr.higher_cup(1, n, n2))) % 2 == 0
        # the framed Wilson loop
        zb = {pl: rng.randint(-1, 1) for pl in PLANES}
        curve = add(lat, 2, thooft(lat, zb), cr.delta(lat.random_cochain(1, rng, 1)))
        dual = villain_triple(lat.table(1, {}), cr.comb(lat, 2, [(-1, curve)]), dims, tau)
        loop = Fr(integrate(lat, wilson(lat, curve, a, n, tau)), tau)
        assert integer(half_integral(t1, dual, dims, cc, local_key) - loop)
        assert sum(star_integral(dual, t1, dims)) == Fr(integrate(lat, cr.cup(curve, a)), tau)
    return True


def test_numbers():
    """the numbers of Tests/Villain.wlt (3 x 3 x 3): contributions as (c0, c1, c2), the value
    being c0 + c1 / tau + c2 / tau^2"""
    dims = (3, 3, 3)
    lat = Torus(dims)
    a, n = test_fields(lat)
    b = lat.formula(1, lambda x, S: (x[0] * x[1] + 2 * x[2] + S[0] * (x[0] + 1)) % 5 - 2)
    n2 = thooft(lat, {(1, 2): 2, (1, 3): 0, (2, 3): -1})
    tube = thooft(lat, {(1, 2): 1})
    xi, mm = test_xi(dims), test_mm(dims)
    pc, cc = paper_cycle(dims), explicit_cycle(dims)

    def cases(tau):
        t1, t2 = villain_triple(a, n, dims, tau), villain_triple(b, n2, dims, tau)
        x1, x2 = gauge_transform(t1, xi, trivial_mm, dims), gauge_transform(t2, xi, trivial_mm, dims)
        g1, g2 = gauge_transform(t1, xi, mm, dims), gauge_transform(t2, xi, mm, dims)
        dual = villain_triple(lat.table(1, {}), cr.comb(lat, 2, [(-1, tube)]), dims, tau)
        val = lambda u, v: pairing(u, v, dims, pc, lex_key)
        own = lambda u, v: sum(star_integral(u, v, dims))
        half = lambda u, v: Fr(1, 2) * (own(u, v) + own(v, u) + cup1_pairing(u[2], v[2], dims, cc[3], local_key) % 2)
        p12, px = val(t1, t2), val(x1, x2)
        fa = cr.comb(lat, 2, [(Fr(1, tau), cr.delta(a)), (-1, n)])
        fb = cr.comb(lat, 2, [(Fr(1, tau), cr.delta(b)), (-1, n2)])
        return {
            "paper pair": p12,
            "paper pair - own": [sum(p12) - own(t1, t2)],
            "paper xi": [sum(px) - sum(p12)],
            "printed xi": [(sum(px) - 2 * px[3]) - (sum(p12) - 2 * p12[3])],
            "paper gauge self": [sum(val(g1, g1)) - sum(val(t1, t1))],
            "half": [half(t1, t2)],
            "half changes": [half(g1, t2) - half(t1, t2), half(t1, g2) - half(t1, t2)],
            "average changes": [Fr(1, 2) * (own(g1, t2) + own(t2, g1) - own(t1, t2) - own(t2, t1))],
            "half - villain": [half(t1, t2) - (own(t2, t1) - Fr(1, 2) * integrate(lat, cr.higher_cup(1, fa, fb)))],
            "half - wilson": [half(t1, dual) - Fr(integrate(lat, wilson(lat, tube, a, n, tau)), tau)],
            "half self": [half(t1, t1) - own(t1, t1)],
        }

    tables = {tau: cases(tau) for tau in (1, 2, 3, 5)}
    out = {}
    for name in tables[1]:
        out[name] = [poly_in_period(lambda tau, i=i: Fr(tables[tau][name][i])) for i in range(len(tables[1][name]))]
    x0 = (1, 1, 1)
    out["site"] = {idx: sorted((c, dirs, ps) for (x, dirs, ps), c in pc[idx].items() if x == x0) for idx in (1, 3)}
    out["anomaly"] = anomaly(mm, villain_triple(a, n, dims, 1)[2], dims, pc[3], lex_key)
    return out


def main():
    rng = random.Random(20261130)
    for dims in ((3, 3, 3), (3, 4, 5)):
        assert check_cycle(dims)
        common = check_triangulation(dims)
        print("  %s  tetrahedra in common with the triangulation of kuhn_reference.py: %d of %d"
              % (dims, common, 6 * dims[0] * dims[1] * dims[2]))
    print("the cycle of the paper: two conditions, the third with - (7.43); the triangulation of its sites  True")
    seen = [0, 0, 0]
    for dims in ((3, 3, 3), (3, 3, 4)):
        res = check_integral(dims, rng)
        seen = [u + v for u, v in zip(seen, res)]
        print("  %s  odd differences from star_reference.py: %d of 12, half-integer changes of the average: %d of 6,"
              " non-integer changes under xi with (7.43) as printed: %d of 2" % ((dims,) + res))
    assert all(v > 0 for v in seen)
    print("the integral of the paper: invariance, agreement modulo 1, (13.1), (7.53)  True")
    for dims in ((3, 3, 3), (3, 3, 4)):
        assert check_villain(dims, rng)
    print("the half-integer integral in the Villain form, and the framed Wilson loop  True")
    out = test_numbers()
    for name, val in out.items():
        if name == "site":
            for idx, terms in val.items():
                print("  site", idx, terms)
        elif name == "anomaly":
            print("  anomaly (paper cycle, test mm):", val)
        else:
            print("  %-18s %s" % (name, [[str(c) for c in poly] for poly in val]))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as err:
        print("CHECK FAILED:", err)
        sys.exit(1)
