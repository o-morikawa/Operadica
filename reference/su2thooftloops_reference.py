"""SU(2): 't Hooft loops of other shapes on the lattice, for commuting links.  What is left of the shape of a
loop in the phases of Eq. (49) of Zhang and Chen (arXiv:2411.07195), and what the 16 conventions of the cup
product change.  A reference by exploration: no function of the package computes these numbers.

Setting, as in su2thooft_reference.py (chosen here; not in the paper).  B is a cochain with integer values on
the plaquettes; a cube with dB odd is a Z_2 monopole, a closed line of such cubes a 't Hooft loop.  A hypercube
is flat when dB is even on its eight cubes; there the links are multiplied by signs whose coboundary is B mod 2
and the phase of Eq. (49) is computed.  For links exp(i a sigma_3), f = da + pi B, and the phase of a flat
hypercube h is Phi_h(f) = (1 / 2 pi) [mean over the 16 conventions eps of (f u_eps f) - dM]_h (su2abelian).

Here B is built from a closed word of steps of the dual lattice: the dual plaquettes that the word sweeps while
it is reduced to nothing are a sheet, and B is +-1 on the plaquettes that they cross, with the signs for which
dB is +-1 on the cubes of the loop and 0 elsewhere.  a is the minimum of the sum of f^2 ("the field of the loop
itself").  Notation:
  W_eps = (1 / 2 pi) sum over all hypercubes of f u_eps f;  hol_eps = (1 / 2) sum (a u_eps dB - dB u_eps a);
  Cnf, Mnf = (1 / 2 pi) times the mean cup product, and dM, summed over the hypercubes that are not flat;
  F = the sum of Phi_h over the flat hypercubes = (mean of W_eps) - Cnf + Mnf;
  n = the six sums of B over the lattice, one for each plane;  Pf = n12 n34 - n13 n24 + n14 n23.

What is checked (floating point; the numbers are those of an exploration whose predictions were written first):
 a. For 26 configurations (a planar rectangle; the skew octagon 1 2 3 4 -1 -2 -3 -4, which no reflection maps to
    itself, and five images of it; three loops A, B, C with fewer symmetries and five images of B and of C; the
    octagon of twice the size on 6^4; a closed sheet with a strip between two straight lines, five widths):
    - hol_eps is half the sum of the holonomies of a along the loop moved by -eps / 2 and by +eps / 2, so the
      convention says on which two translates of the loop the charge sits (to 1e-11);
    - W_eps = hol_eps + (pi / 2) sum B u_eps B (the Leibniz rule; to 1e-11);
    - W_eps = pi Pf / L^4 for every eps (to 1e-11): the field of the loop itself gives no term that depends on
      the shape of the loop or on the convention.  (The sum of f u_eps g is the inner product of f with the dual
      of g moved by eps / 2; a minimum is co-exact plus a constant, and co-exact and exact are orthogonal.)
    The values of Cnf, Mnf and F of six of them (to 1e-8).
 b. For the octagon, sum B u_eps B is 1 for two conventions and 0 for 14, and hol_eps differs by pi / 2.
 c. Under the reflections of the directions 1 and 4, Cnf and Mnf change sign; under the exchange of 1 and 2 and
    under two proper rotations Cnf is covariant and Mnf is not (the values for B and C, to 1e-8): the part dM of
    Eq. (49) depends on the order of the axes.
 d. The reason of a: for the adjoint of d on a random 3-cochain, the sums of f0 u_eps f0 vanish (1e-10).  With a
    smooth alpha added to a, W_eps = pi Pf / L^4 + half the holonomies of alpha along the two moved loops
    (1e-11), and the 16 conventions take 8 values.
 e. The closed sheet with a strip of the width |S|: W_eps = pi |S| / 4; F = 0, pi / 2 - pi / 64, pi for
    |S| = 0, 2, 4, and F(1) + F(3) = pi - pi / 32 (1e-9).
 f. The functions of the SU(2) references, 8 intervals: for loop C and for its copy rotated by (1 2 3), the
    phases of the 248 flat hypercubes agree with Phi_h (1e-6); their sums, -0.045239 and -0.064448, differ: the
    sum over the flat hypercubes depends on how the loop lies with respect to the axes.

With the argument long: the SU(2) functions for five more configurations (the octagon, the rectangle, the strip
of the widths 2 and 4, loop C with 1 and 2 exchanged).  About 2 minutes more; nothing is asserted there.

Limits.  Commuting links; the minimum of the sum of f^2, and one smooth noise; 4^4 but for one loop on 6^4;
8 intervals.  No term is defined on the hypercubes that are not flat for links that do not commute.  What Cnf is
for large loops was not looked at.  The framing anomaly of Chern-Simons theory is another object, not looked at.

Run:  python3 reference/su2thooftloops_reference.py      (about 35 seconds)
      python3 reference/su2thooftloops_reference.py long

Standard library only; floating point.  Prints ALL CHECKS PASSED.
"""
import itertools
import math
import random
import sys

import cubical_reference as cr
import cupconvention_reference as cc
import su2abelian_reference as ab
import su2grid_reference as grid
import su2saddle_reference as sad
from su2interpolation_reference import qexp

PI = math.pi
DIRS = (1, 2, 3, 4)
EPS = list(itertools.product((1, -1), repeat=4))
PLANES = list(itertools.combinations(DIRS, 2))

MAPS = [
    ("direction 1 reflected", {1: -1, 2: 2, 3: 3, 4: 4}),
    ("direction 4 reflected", {1: 1, 2: 2, 3: 3, 4: -4}),
    ("1 and 2 exchanged", {1: 2, 2: 1, 3: 3, 4: 4}),
    ("rotated by (1 2)(3 4)", {1: 2, 2: 1, 3: 4, 4: 3}),
    ("rotated by (1 2 3)", {1: 2, 2: 3, 3: 1, 4: 4}),
]
RECTANGLE = [1, 1, 4, 4, -1, -1, -4, -4]
OCTAGON = [1, 2, 3, 4, -1, -2, -3, -4]
LOOP_A = [1, 2, 3, -1, 4, -2, -3, -4]
LOOP_B = [1, 1, 2, 3, 3, 4, -1, -2, -1, -3, -4, -3]
LOOP_C = [1, 2, -1, 3, 4, -2, -3, -4]
BIG = [1, 1, 2, 2, 3, 3, 4, 4, -1, -1, -2, -2, -3, -3, -4, -4]


# ---------------------------------------------------------------------------------------------
# sheets from closed words of steps of the dual lattice
# ---------------------------------------------------------------------------------------------

def image(word, g):
    return [(1 if s > 0 else -1) * g[abs(s)] for s in word]


def moved(P, s):
    Q = list(P)
    Q[abs(s) - 1] += 1 if s > 0 else -1
    return tuple(Q)


def sweep(word, origin):
    """the dual plaquettes (base, plane) that the closed word sweeps while it is reduced to the empty word"""
    word, found = list(word), set()
    while word:
        pairs = [(j - i, i, j) for i in range(len(word)) for j in range(i + 1, len(word)) if word[j] == -word[i]]
        assert pairs, "the word is not closed"
        gap, i, j = min(pairs)
        if gap == 1:
            del word[i:j + 1]
            continue
        u, v = word[j - 1], word[j]
        base = origin
        for s in word[:j - 1]:
            base = moved(base, s)
        for s in (u, v):
            if s < 0:
                base = moved(base, s)
        found ^= {(base, tuple(sorted((abs(u), abs(v)))))}
        word[j - 1], word[j] = v, u
    return sorted(found)


def crossed(L, dual):
    """the plaquette of the lattice that the dual plaquette (base, plane) crosses"""
    X, (mu, nu) = dual
    x = list(X)
    x[mu - 1] += 1
    x[nu - 1] += 1
    return tuple(c % L for c in x), tuple(d for d in DIRS if d not in (mu, nu))


def incidences(L, p):
    """(cube, the coefficient of B(p) in dB(cube))"""
    y, R = p
    out = []
    for mu in DIRS:
        if mu not in R:
            S = tuple(sorted(R + (mu,)))
            k = S.index(mu)
            back = list(y)
            back[mu - 1] = (back[mu - 1] - 1) % L
            out.append(((y, S), -(-1) ** k))
            out.append(((tuple(back), S), (-1) ** k))
    return out


def sheet_of(L, word, origin=(1, 1, 1, 1)):
    """B = +-1 on the plaquettes of the sheet of the word, with dB = 0 on every cube that holds two of them"""
    plaquettes = [crossed(L, d) for d in sweep(word, origin)]
    by_cube = {}
    for p in plaquettes:
        for c, coef in incidences(L, p):
            by_cube.setdefault(c, []).append((p, coef))
    sign, todo = {plaquettes[0]: 1}, [plaquettes[0]]
    while todo:
        p = todo.pop()
        for c, coef in incidences(L, p):
            members = by_cube[c]
            assert len(members) in (1, 2)
            if len(members) == 2:
                (p2, coef2), = [m for m in members if m[0] != p]
                if p2 not in sign:
                    sign[p2] = -sign[p] * coef * coef2
                    todo.append(p2)
                assert sign[p2] == -sign[p] * coef * coef2, "the sheet cannot be oriented"
    assert len(sign) == len(plaquettes), "the sheet is not connected"
    return sign


def strip(L, S):
    """a closed sheet of (1, 2) plaquettes, and (3, 4) plaquettes on a strip of x1 in S"""
    B = {(x, (1, 2)): 1 for x in itertools.product(range(L), repeat=4) if x[0] == 1 and x[1] == 1}
    B.update({(x, (3, 4)): 1 for x in itertools.product(range(L), repeat=4) if x[2] == 1 and x[3] == 1 and x[0] in S})
    return B


# ---------------------------------------------------------------------------------------------
# a lattice with a cochain B
# ---------------------------------------------------------------------------------------------

class Setup:
    def __init__(self, L, B):
        self.L = L
        self.lat = cr.Lattice(4, L)
        self.sites = list(itertools.product(range(L), repeat=4))
        self.plaqs = [(x, s) for x in self.sites for s in PLANES]
        self.keys = [(x, mu) for x in self.sites for mu in DIRS]
        self.B = {k: v for k, v in B.items() if v}
        self.BC = cr.Cochain(self.lat, 2, lambda x, s: self.B.get((x, s), 0))
        self.DB = cr.delta(self.BC)
        self.cubes = {c: self.DB(*c) for c in self.lat.cells(3) if self.DB(*c)}
        assert all(abs(q) == 1 for q in self.cubes.values())
        self.flat = [n for n in self.sites if all(self.DB(x, s) % 2 == 0 for x, s in self.cubes_of(n))]
        flat = set(self.flat)
        self.others = [n for n in self.sites if n not in flat]

    def cubes_of(self, n):
        for mu in DIRS:
            rest = tuple(d for d in DIRS if d != mu)
            yield n, rest
            yield self.lat.shift(n, [mu]), rest

    def boundary(self, x, s):
        mu, nu = s
        sh = self.lat.shift
        return (((sh(x, [mu]), nu), 1), ((x, nu), -1), ((sh(x, [nu]), mu), -1), ((x, mu), 1))

    def d_links(self, a):
        return {p: sum(sign * a[link] for link, sign in self.boundary(*p)) for p in self.plaqs}

    def d_transpose(self, v):
        out = {k: 0.0 for k in self.keys}
        for p in self.plaqs:
            for link, sign in self.boundary(*p):
                out[link] += sign * v[p]
        return out

    def minimum(self):
        """a with the smallest sum of (da + pi B)^2: conjugate gradients on the normal equations, from zero"""
        r = self.d_transpose({p: -PI * self.B.get(p, 0) for p in self.plaqs})
        a = {k: 0.0 for k in self.keys}
        p = dict(r)
        rr = first = sum(v * v for v in r.values())
        count = 0
        while first > 0 and rr > 1e-28 * first and count < 5000:
            ap = self.d_transpose(self.d_links(p))
            step = rr / sum(p[k] * ap[k] for k in self.keys)
            for k in self.keys:
                a[k] += step * p[k]
                r[k] -= step * ap[k]
            new = sum(v * v for v in r.values())
            for k in self.keys:
                p[k] = r[k] + (new / rr) * p[k]
            rr = new
            count += 1
        return a

    def flux(self, a):
        da = self.d_links(a)
        table = {p: da[p] + PI * self.B.get(p, 0) for p in self.plaqs}
        return cr.Cochain(self.lat, 2, lambda x, s: table[(x, s)])

    def pushed(self, a, eps):
        """half the sum of the holonomies of a along the dual loop moved by -eps / 2 and by +eps / 2;
        the dual link of the cube (c, rest) has the weight (-1)^(mu - 1) dB(c, rest)"""
        total = 0.0
        for (c, rest), q in self.cubes.items():
            mu, = [d for d in DIRS if d not in rest]
            x = list(c)
            x[mu - 1] = (x[mu - 1] - 1) % self.L
            minus = self.lat.shift(tuple(x), [nu for nu in DIRS if eps[nu - 1] == -1])
            plus = self.lat.shift(tuple(x), [nu for nu in DIRS if eps[nu - 1] == 1])
            total += (-1) ** (mu - 1) * q * 0.5 * (a[(minus, mu)] + a[(plus, mu)])
        return total

    def constant(self):
        """the sums of B over the six planes, their Pfaffian, and pi Pf / L^4"""
        n = {s: sum(self.B.get((x, s), 0) for x in self.sites) for s in PLANES}
        pf = n[(1, 2)] * n[(3, 4)] - n[(1, 3)] * n[(2, 4)] + n[(1, 4)] * n[(2, 3)]
        return [n[s] for s in PLANES], pf, PI * pf / self.L ** 4

    def parts(self, a):
        f = self.flux(a)
        one = cr.Cochain(self.lat, 1, lambda x, s: a[(x, s[0])])
        rows = []
        for eps in EPS:
            w = cc.integrate(self.lat, cc.displaced_cup(eps, f, f)) / (2 * PI)
            hol = 0.5 * (cc.integrate(self.lat, cc.displaced_cup(eps, one, self.DB))
                         - cc.integrate(self.lat, cc.displaced_cup(eps, self.DB, one)))
            bb = cc.integrate(self.lat, cc.displaced_cup(eps, self.BC, self.BC))
            rows.append({"eps": eps, "W": w, "hol": hol, "BB": bb, "pushed": self.pushed(a, eps)})
        mean, edge = ab.mean_cup(f), cr.delta(ab.middle(f))
        phi = {n: (mean(n, DIRS) - edge(n, DIRS)) / (2 * PI) for n in self.sites}
        return {"rows": rows, "phi": phi, "largest": max(abs(f(*p)) for p in self.plaqs),
                "W": sum(r["W"] for r in rows) / 16,
                "Cnf": sum(mean(n, DIRS) for n in self.others) / (2 * PI),
                "Mnf": sum(edge(n, DIRS) for n in self.others) / (2 * PI),
                "F": sum(phi[n] for n in self.flat)}

    def signs(self, n):
        """lambda on the 32 links of the hypercube at n with d lambda = B (mod 2), as in su2thooft_reference.py"""
        L = self.L
        at = lambda y: tuple((p + q) % L for p, q in zip(n, y))
        lam = {}

        def value(y, mu):
            if (y, mu) not in lam:
                later = [nu for nu in DIRS if nu > mu and y[nu - 1]]
                if not later:
                    lam[(y, mu)] = 0
                else:
                    nu = later[-1]
                    y0 = tuple(c - (i == nu - 1) for i, c in enumerate(y))
                    y1 = tuple(c + (i == mu - 1) for i, c in enumerate(y0))
                    lam[(y, mu)] = (value(y0, mu) + value(y0, nu) + value(y1, nu) + self.B.get((at(y0), (mu, nu)), 0)) % 2
            return lam[(y, mu)]
        return {(at(y), mu): value(y, mu) for y in itertools.product((0, 1), repeat=4) for mu in DIRS if not y[mu - 1]}

    def phase(self, links, n, size):
        local = {k: tuple(-t for t in links[k]) if s else links[k] for k, s in self.signs(n).items()}
        field = sad.Cached((self.L,) * 4, local, {})
        w, p = grid.extrapolated(field, n, DIRS, grid.adapted_grids(field, n, DIRS, size))[2]
        return sad.wrap(w + p)


WORST = {"constant": 0.0, "leibniz": 0.0, "moved": 0.0, "count": 0}


def solved(setup):
    """the minimum and its parts, with the three identities of a. checked for the 16 conventions"""
    a = setup.minimum()
    res = setup.parts(a)
    const = setup.constant()[2]
    for key, value in (("constant", max(abs(r["W"] - const) for r in res["rows"])),
                       ("leibniz", max(abs(r["W"] - r["hol"] - 0.5 * PI * r["BB"]) for r in res["rows"])),
                       ("moved", max(abs(r["hol"] - r["pushed"]) for r in res["rows"]))):
        assert value < 1e-11, (key, value)
        WORST[key] = max(WORST[key], value)
    WORST["count"] += 1
    assert abs(res["W"] - res["Cnf"] + res["Mnf"] - res["F"]) < 1e-11
    return a, res


def su2_sum(setup, a, res, size=8):
    links = {k: qexp(v, (0.0, 0.0, 1.0)) for k, v in a.items()}
    phases = {n: setup.phase(links, n, size) for n in setup.flat}
    return sum(phases.values()), max(abs(sad.wrap(phases[n] - res["phi"][n])) for n in setup.flat)


def close(x, y, tol=1e-8):
    return abs(x - y) < tol


def shown(x):
    """for printing: a rounding residue as zero"""
    return 0.0 if abs(x) < 5e-10 else x


def main(long_run):
    # a. six configurations
    print("a. B from a closed word of steps of the dual lattice; a = the minimum of the sum of (da + pi B)^2; W_eps = (1 / 2 pi) sum f u_eps f")
    expected = {"rectangle": (0, 0.0, 0.0, 0.0), "octagon": (1, 0.056527192, 0.0, -0.044255346), "loop A": (0, 0.0, 0.0, 0.0),
                "loop B": (1, 0.009660457, 0.022194480, 0.024805869), "loop C": (1, 0.051208114, -0.006302470, -0.045238737),
                "octagon of twice the size": (16, 0.029154360, 0.0, 0.009630735)}
    kept = {}
    for name, L, word, origin in (("rectangle", 4, RECTANGLE, (0, 1, 1, 0)), ("octagon", 4, OCTAGON, (1, 1, 1, 1)), ("loop A", 4, LOOP_A, (1, 1, 1, 1)),
                                  ("loop B", 4, LOOP_B, (1, 1, 1, 1)), ("loop C", 4, LOOP_C, (1, 1, 1, 1)), ("octagon of twice the size", 6, BIG, (1, 1, 1, 1))):
        s = Setup(L, sheet_of(L, word, origin))
        a, res = solved(s)
        sums, pf, const = s.constant()
        kept[name] = (s, a, res)
        print("   %s (%s), %d^4: B on %d plaquettes, dB on %d cubes, %d hypercubes not flat, largest |f| %.4f; Pf = %d, pi Pf / L^4 = %.6f; Cnf = %+.6f, Mnf = %+.6f, F = %+.6f"
              % (name, " ".join(str(c) for c in word), L, len(s.B), len(s.cubes), len(s.others), res["largest"], pf, const, shown(res["Cnf"]), shown(res["Mnf"]), shown(res["F"])))
        want = expected[name]
        assert pf == want[0] and close(res["Cnf"], want[1]) and close(res["Mnf"], want[2]) and close(res["F"], want[3]) and len(s.cubes) == len(word)

    # b. the conventions for the octagon
    rows = kept["octagon"][2]["rows"]
    ones = ["".join("+" if e > 0 else "-" for e in r["eps"]) for r in rows if r["BB"] == 1]
    hol_one = [r["hol"] for r in rows if r["BB"] == 1]
    hol_zero = [r["hol"] for r in rows if r["BB"] == 0]
    print("b. the octagon: sum B u_eps B = 1 for eps = %s and 0 for the other %d; hol_eps = %.6f there (pi / 256 - pi / 2) and %.6f (pi / 256) elsewhere"
          % (" and ".join(ones), len(hol_zero), hol_one[0], hol_zero[0]))
    assert ones == ["++++", "----"] and len(hol_zero) == 14
    assert all(close(h, PI / 256 - PI / 2, 1e-11) for h in hol_one) and all(close(h, PI / 256, 1e-11) for h in hol_zero)

    # c. images
    print("c. Cnf and Mnf of the images: " + "; ".join(label for label, _ in MAPS))
    table = {}
    for name, word in (("octagon", OCTAGON), ("loop B", LOOP_B), ("loop C", LOOP_C)):
        base = kept[name][2]
        values = []
        for label, g in MAPS:
            res = solved(Setup(4, sheet_of(4, image(word, g))))[1]
            values.append((res["Cnf"], res["Mnf"]))
            assert close(abs(res["Cnf"]), abs(base["Cnf"]), 1e-10)
        table[name] = values
        print("   %s (Cnf %+.6f, Mnf %+.6f): Cnf %s; Mnf %s" % (name, base["Cnf"], shown(base["Mnf"]), ", ".join("%+.6f" % v[0] for v in values), ", ".join("%+.6f" % shown(v[1]) for v in values)))
        for k in (0, 1):
            assert close(values[k][0], -base["Cnf"], 1e-10) and close(values[k][1], -base["Mnf"], 1e-10), "the reflections of 1 and 4"
        assert close(values[2][0], -base["Cnf"], 1e-10) and close(values[3][0], base["Cnf"], 1e-10) and close(values[4][0], base["Cnf"], 1e-10)
    assert all(abs(v[1]) < 1e-11 for v in table["octagon"])
    assert close(table["loop B"][2][1], 0.022244608) and close(table["loop B"][3][1], 0.020220180) and close(table["loop B"][4][1], 0.002347325)
    assert close(table["loop C"][2][1], 0.005615465) and close(table["loop C"][3][1], -0.005615465) and close(table["loop C"][4][1], -0.025511470)

    # d. the reason, and a field that is not the minimum
    lat = cr.Lattice(4, 4)
    rng = random.Random(20261230)
    omega = {c: rng.uniform(-1, 1) for c in lat.cells(3)}
    co = {p: sum(coef * omega[c] for c, coef in incidences(4, p)) for p in ((x, s) for x in itertools.product(range(4), repeat=4) for s in PLANES)}
    f0 = cr.Cochain(lat, 2, lambda x, s: co[(x, s)])
    largest = max(abs(cc.integrate(lat, cc.displaced_cup(eps, f0, f0))) for eps in EPS)
    print("d. f0 = the adjoint of d on a random 3-cochain (sum of f0^2 = %.3f): largest |sum f0 u_eps f0| over the 16 conventions %s" % (sum(v * v for v in co.values()), "< 1e-10" if largest < 1e-10 else "%.1e" % largest))
    assert largest < 1e-10
    s, a0, _ = kept["octagon"]
    alpha = {(x, mu): 0.15 * math.sin(1.3 * x[0] + 2.1 * x[1] + 0.7 * x[2] + 1.9 * x[3] + 0.9 * mu) for (x, mu) in s.keys}
    res = s.parts({k: a0[k] + alpha[k] for k in s.keys})
    const = s.constant()[2]
    off = max(abs(r["W"] - const - s.pushed(alpha, r["eps"])) for r in res["rows"])
    values = sorted({round(r["W"], 6) for r in res["rows"]})
    print("   the octagon with a smooth alpha added to a: largest |f| %.4f; W_eps takes %d values, from %+.6f to %+.6f, mean %+.6f; largest |W_eps - pi Pf / L^4 - the two moved loops of alpha| %s"
          % (res["largest"], len(values), values[0], values[-1], res["W"], "< 1e-11" if off < 1e-11 else "%.1e" % off))
    assert off < 1e-11 and len(values) == 8 and close(values[0], -0.531824, 2e-6) and close(values[-1], 0.561878, 2e-6) and close(res["W"], -0.107887628)

    # e. a closed sheet and a strip
    out = []
    for S in ((), (1,), (1, 2), (1, 2, 3), (0, 1, 2, 3)):
        s = Setup(4, strip(4, S))
        res = solved(s)[1]
        assert close(res["W"], PI * len(S) / 4, 1e-11) and abs(res["Mnf"]) < 1e-11 and len({r["BB"] for r in res["rows"]}) == 1
        out.append((len(S), res["W"], res["Cnf"], res["F"], res["rows"][0]["BB"]))
    print("e. a closed sheet and a strip of the width |S| = 0, ..., 4: W = %s; sum B u_eps B = %s (the same for every eps); Cnf = %s; F = %s"
          % (", ".join("%.6f" % o[1] for o in out), ", ".join("%d" % o[4] for o in out), ", ".join("%+.6f" % shown(o[2]) for o in out), ", ".join("%.6f" % shown(o[3]) for o in out)))
    print("   pi / 2 - pi / 64 = %.6f; F(1) + F(3) = %.6f, pi - pi / 32 = %.6f" % (PI / 2 - PI / 64, out[1][3] + out[3][3], PI - PI / 32))
    assert abs(out[0][3]) < 1e-11 and close(out[2][3], PI / 2 - PI / 64, 1e-9) and close(out[4][3], PI, 1e-9) and close(out[1][3] + out[3][3], PI - PI / 32, 1e-9)
    assert [o[4] for o in out] == [0, 1, 2, 2, 2]
    print("   in all %d configurations and the 16 conventions: largest |W_eps - pi Pf / L^4|, |W_eps - hol_eps - (pi / 2) sum B u_eps B| and |hol_eps - the two moved loops| %s"
          % (WORST["count"], "< 1e-11" if max(WORST[k] for k in ("constant", "leibniz", "moved")) < 1e-11 else "too large"))
    assert WORST["count"] == 26

    # f. the SU(2) functions
    print("f. the SU(2) functions, 8 intervals, on the flat hypercubes:")
    s, a, res = kept["loop C"]
    turned = Setup(4, sheet_of(4, image(LOOP_C, dict(MAPS)["rotated by (1 2 3)"])))
    sums = []
    for name, (s, a, res) in (("loop C", (s, a, res)), ("loop C, rotated by (1 2 3)", (turned,) + solved(turned))):
        total, worst = su2_sum(s, a, res)
        sums.append(total)
        print("   %s: %d hypercubes, largest |phase - Phi_h| %s; the sum of the phases %+.6f, F = %+.6f" % (name, len(s.flat), "< 1e-6" if worst < 1e-6 else "%.1e" % worst, total, res["F"]))
        assert worst < 1e-6 and abs(sad.wrap(total - res["F"])) < 1e-6 and len(s.flat) == 248
    assert close(sums[0], -0.045239, 2e-6) and close(sums[1], -0.064448, 2e-6)

    if long_run:
        print("long. the SU(2) functions, 8 intervals, for five more configurations (nothing is asserted):")
        more = [("octagon",) + kept["octagon"], ("rectangle",) + kept["rectangle"]]
        for name, s in (("strip, |S| = 2", Setup(4, strip(4, (1, 2)))), ("strip, |S| = 4", Setup(4, strip(4, (0, 1, 2, 3)))),
                        ("loop C, 1 and 2 exchanged", Setup(4, sheet_of(4, image(LOOP_C, dict(MAPS)["1 and 2 exchanged"]))))):
            more.append((name, s) + solved(s))
        for name, s, a, res in more:
            total, worst = su2_sum(s, a, res)
            print("   %s: %d hypercubes, largest |phase - Phi_h| %.1e; the sum of the phases %+.6f, F = %+.6f" % (name, len(s.flat), worst, shown(total), shown(res["F"])))

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(len(sys.argv) > 1 and sys.argv[1] == "long")
