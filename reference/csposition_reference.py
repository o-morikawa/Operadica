#!/usr/bin/env python3
"""Operadica reference: the lattice Chern-Simons-Maxwell theory in position space, with a cup
product that may change from place to place in any way (ChernSimonsMaxwellKernel and
ChernSimonsMaxwellWilsonLoop[beta, k, s, product, dims] of Operadica`ChernSimonsMaxwell`; Section 7.2 of
Xu and Chen, arXiv:2410.11034).

The other references work in momentum space: cscup_reference.py for one cup product, and
cslayer_reference.py, with a matrix in tau for every (q_x, q_y), for a product that depends
on tau.  Here nothing is assumed about the product.  The 1-cochain A has one variable for
every link of the periodic lattice, and

    M = beta d^T d - (i k / 4 pi) (K + K^T),      A^T K A = sum over the cubes of F(A, dA),

for F = InterpolatedCup[chi, eps, mu] with any 0-cochain chi:

    F(a, b) = cup_eps(a, b) + chi (cup_eps'(a, b) - cup_eps(a, b)) + (d chi) cup H(a, b).

M vanishes on the closed 1-cochains (the gauge transformations d(lambda) and the three
constants).  The Wilson loop along the boundary of the 2-cochain s is exp(-J^T x / 2) with
J = d^T s and (M + G G^T + N N^T) x = J, where G is the coboundary of the 0-cochains and N
has the three constant 1-cochains as its columns.

Statements, written before the computation (the numbers of 6 were found with this program):

1. (K + K^T) d(lambda) = 0 and (K + K^T) N = 0 for every integer chi, also when chi depends
   on x and y (integers).  For chi F(a, b) without the last term this fails.
2. K + K^T of F minus that of cup_eps is the matrix of the sum of chi H(dA, dA), for every
   chi (integers; the statement of csquadrant_reference.py, here also for a chi that depends
   on x and y).
3. With one cup product the value agrees with cscup_reference.log_wilson (momentum space).
4. With chi a step in tau the value agrees with cslayer_reference.responses, and with chi
   rising over two layers with csramp_reference.Ramp.
5. The terms of this file for chi a function of tau are those of cslayer_reference.Product.
6. The numbers of the tests Villain-chern-simons-maxwell-kernel and
   Villain-chern-simons-maxwell-position-space of Tests/Villain.wlt.

Run:  python3 reference/csposition_reference.py      (about 5 seconds)
Only the standard library is used.
"""

import math
import random
from fractions import Fraction

import cscup_reference as cc
import cslayer_reference as cl
import csramp_reference as cr
from cswilson_reference import currents

SIGN = {1: 1, 2: -1, 3: 1}
REST = {1: (2, 3), 2: (1, 3), 3: (1, 2)}
TWIST = {((0, 0, 0), (1, 2)): 1, ((1, 0, 0), (2, 3)): 1, ((1, 0, 1), (1, 2)): -1, ((1, 1, 1), (1, 3)): 1}


def unit(mu):
    return tuple(1 if i == mu - 1 else 0 for i in range(3))


def plus(*offsets):
    return tuple(sum(c) for c in zip(*offsets)) if offsets else (0, 0, 0)


def move(x, offset, dims):
    return tuple((a + b) % n for a, b, n in zip(x, offset, dims))


def sites(dims):
    return [(i, j, t) for i in range(dims[0]) for j in range(dims[1]) for t in range(dims[2])]


def flip(eps, mu):
    return tuple(-e if i == mu - 1 else e for i, e in enumerate(eps))


# -- the products on one cube: terms (coefficient, offset of the link, its direction, offset of the plaquette, its plane)

def displaced_terms(eps):
    """DisplacedCup[eps][a, b] for a 1-cochain a and a 2-cochain b (Kernel/Lattice.wl): the sum over the direction
    nu of a of sign a(e_(B-); nu) b(e_(A+); B)"""
    out = []
    for nu in (1, 2, 3):
        off_a = plus(*[unit(r) for r in REST[nu] if eps[r - 1] == -1])
        off_b = unit(nu) if eps[nu - 1] == 1 else (0, 0, 0)
        out.append((SIGN[nu], off_a, nu, off_b, REST[nu]))
    return out


def homotopy_terms(eps, mu):
    """CupHomotopy[eps, mu][a, b] on the plaquette at 0 in the plane s, for a 1-cochain a and a 2-cochain b:
    eps_mu a(e_(nu-); mu) b(0; s) for mu in s and nu the other direction of s; {s: term}"""
    out = {}
    for s in ((1, 2), (1, 3), (2, 3)):
        if mu in s:
            nu = s[0] if s[1] == mu else s[1]
            off_a = unit(nu) if eps[nu - 1] == -1 else (0, 0, 0)
            out[s] = (eps[mu - 1], off_a, mu, (0, 0, 0), s)
    return out


def interpolated_terms(chi, eps, mu, x, dims, last=True):
    """InterpolatedCup[chi, eps, mu][a, b] on the cube at x; chi is a function of the site"""
    terms = list(displaced_terms(eps))
    here = chi(x)
    if here:
        terms += [(here * t[0],) + t[1:] for t in displaced_terms(flip(eps, mu))]
        terms += [(-here * t[0],) + t[1:] for t in displaced_terms(eps)]
    if last:
        # Cup[d chi, H]: the sum over nu of sign (d chi)(x; nu) H(x + e_nu; the plane without nu)
        hom = homotopy_terms(eps, mu)
        for nu in (1, 2, 3):
            if REST[nu] in hom:
                step = chi(move(x, unit(nu), dims)) - here
                if step:
                    c, off_a, d, off_b, s = hom[REST[nu]]
                    terms.append((SIGN[nu] * step * c, plus(off_a, unit(nu)), d, plus(off_b, unit(nu)), s))
    return terms


def field_strength_terms(eps, mu):
    """CupHomotopy[eps, mu][F, G] on the cube at 0 for two 2-cochains: terms (coefficient, offset of F, its plane,
    offset of G, its plane)"""
    out = []
    for nu in (1, 2, 3):
        if nu == mu:
            continue
        other = [r for r in (1, 2, 3) if r not in (mu, nu)][0]
        sa, sb = tuple(sorted((mu, nu))), tuple(sorted((mu, other)))
        sign = (-1) ** (sum(1 for i in sa for j in sb if i > j) + sum(1 for i in sa if i < mu) + sum(1 for j in sb if j < mu))
        off_a = unit(other) if eps[other - 1] == -1 else (0, 0, 0)
        off_b = unit(nu) if eps[nu - 1] == 1 else (0, 0, 0)
        out.append((eps[mu - 1] * sign, off_a, sa, off_b, sb))
    return out


# -- matrices in position space; the links are numbered by the direction first

def link_index(x, mu, dims):
    return (mu - 1) * dims[0] * dims[1] * dims[2] + (x[0] * dims[1] + x[1]) * dims[2] + x[2]


def plaquette_links(x, plane, dims):
    m, n = plane
    return [(1, link_index(x, m, dims)), (1, link_index(move(x, unit(m), dims), n, dims)),
            (-1, link_index(move(x, unit(n), dims), m, dims)), (-1, link_index(x, n, dims))]


def zero_matrix(size):
    return [[0] * size for _ in range(size)]


def chern_simons_form(dims, terms_at):
    """K + K^T for the terms of the product on every cube"""
    size = 3 * dims[0] * dims[1] * dims[2]
    k = zero_matrix(size)
    for x in sites(dims):
        for c, off_a, mu, off_b, plane in terms_at(x):
            row = link_index(move(x, off_a, dims), mu, dims)
            for sign, col in plaquette_links(move(x, off_b, dims), plane, dims):
                k[row][col] += c * sign
    return [[k[i][j] + k[j][i] for j in range(size)] for i in range(size)]


def field_strength_form(dims, chi, eps, mu):
    """the matrix of the second derivatives of the sum of chi H(dA, dA)"""
    size = 3 * dims[0] * dims[1] * dims[2]
    k = zero_matrix(size)
    for x in sites(dims):
        here = chi(x)
        if here:
            for c, off_a, sa, off_b, sb in field_strength_terms(eps, mu):
                for s1, row in plaquette_links(move(x, off_a, dims), sa, dims):
                    for s2, col in plaquette_links(move(x, off_b, dims), sb, dims):
                        k[row][col] += here * c * s1 * s2
    return [[k[i][j] + k[j][i] for j in range(size)] for i in range(size)]


def maxwell_form(dims):
    """d^T d"""
    size = 3 * dims[0] * dims[1] * dims[2]
    m = zero_matrix(size)
    for x in sites(dims):
        for plane in ((1, 2), (1, 3), (2, 3)):
            links = plaquette_links(x, plane, dims)
            for s1, row in links:
                for s2, col in links:
                    m[row][col] += s1 * s2
    return m


def gradient(dims, lam):
    """d(lambda) as a vector"""
    out = [0] * (3 * dims[0] * dims[1] * dims[2])
    for x in sites(dims):
        for mu in (1, 2, 3):
            out[link_index(x, mu, dims)] = lam[move(x, unit(mu), dims)] - lam[x]
    return out


def closed_part(dims):
    """G G^T + N N^T"""
    size = 3 * dims[0] * dims[1] * dims[2]
    vol = size // 3
    m = zero_matrix(size)
    for y in sites(dims):
        lam = {x: 0 for x in sites(dims)}
        lam[y] = 1
        column = [(i, v) for i, v in enumerate(gradient(dims, lam)) if v]
        for i, v in column:
            for j, w in column:
                m[i][j] += v * w
    for i in range(size):
        for j in range(size):
            if i // vol == j // vol:
                m[i][j] += 1
    return m


def apply(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector) if a) for row in matrix]


def log_wilson(dims, form, beta, level, surfaces):
    """-(1/2) J^T x with (M + G G^T + N N^T) x = J, for every surface"""
    size = 3 * dims[0] * dims[1] * dims[2]
    dd, fix = maxwell_form(dims), closed_part(dims)
    cc_level = level / (4 * math.pi)
    matrix = [[beta * dd[i][j] - 1j * cc_level * form[i][j] + fix[i][j] for j in range(size)] for i in range(size)]
    columns = []
    for s in surfaces:
        col = [0j] * size
        for (x, mu), v in cl.boundary(dims, s).items():
            col[link_index(x, mu, dims)] += v
        columns.append(col)
    xs = cl.solve(matrix, columns)
    return [-sum(a * b for a, b in zip(col, x)) / 2 for col, x in zip(columns, xs)]


def step_in_tau(lower, length):
    return lambda x: 1 if lower <= x[2] < length else 0


def box(x):
    return 1 if (1 <= x[0] <= 2 and 1 <= x[1] <= 2 and 3 <= x[2] <= 4) else 0


def main():
    rng = random.Random(72)

    # 1., 2. integers
    dims = (3, 3, 4)
    size = 3 * dims[0] * dims[1] * dims[2]
    vol = size // 3
    lam = {x: rng.randint(-3, 3) for x in sites(dims)}
    dlam = gradient(dims, lam)
    constants = [[1 if i // vol == n else 0 for i in range(size)] for n in range(3)]
    values = {x: rng.randint(-2, 2) for x in sites(dims)}
    generic = lambda x: values[x]
    worst, count = 0, 0
    for eps in ((1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, -1)):
        for mu in (1, 2, 3):
            form = chern_simons_form(dims, lambda x: interpolated_terms(generic, eps, mu, x, dims))
            assert all(form[i][j] == form[j][i] for i in range(size) for j in range(size))
            for vector in [dlam] + constants:
                worst = max(worst, max(abs(t) for t in apply(form, vector)))
            plain = chern_simons_form(dims, lambda x: displaced_terms(eps))
            extra = field_strength_form(dims, generic, eps, mu)
            assert all(form[i][j] - plain[i][j] == extra[i][j] for i in range(size) for j in range(size))
            count += 1
    print("1. (K + K^T) d(lambda) and (K + K^T) N for a random integer chi on 3 x 3 x 4, %d products: the largest entry %d" % (count, worst))
    assert worst == 0
    broken = chern_simons_form(dims, lambda x: interpolated_terms(generic, (1, 1, 1), 1, x, dims, last=False))
    defect = max(abs(t) for t in apply(broken, dlam))
    print("   without the term (d chi) cup H: the largest entry %d" % defect)
    assert defect > 0
    print("2. K + K^T of F minus that of cup_eps equals the matrix of chi H(dA, dA): True for the %d products" % count)
    dd = maxwell_form(dims)
    assert max(abs(t) for t in apply(dd, dlam)) == 0 and all(max(abs(t) for t in apply(dd, c)) == 0 for c in constants)

    # 5. the terms of cslayer_reference.Product
    length, lower = 8, 4
    for change in (1, 2):
        product = cl.Product(length, [(lower, length, change)])
        for tau in range(length):
            mine = interpolated_terms(step_in_tau(lower, length), (1, 1, 1), change, (0, 0, tau), (4, 4, length))
            theirs = [(c, off_a, mu, off_b, plane) for c, mu, off_a, plane, off_b in product.cube_terms(tau)]
            assert sorted(mine) == sorted(theirs)
    print("5. the terms for a step in tau are those of cslayer_reference.Product (the directions 1 and 2, 8 layers)")

    # 3. one cup product
    dims, beta, level = (4, 4, 6), 0.2, 2
    numbers = {}
    for sigma in ((1, 1, 1), (-1, 1, 1), (1, -1, -1)):
        form = chern_simons_form(dims, lambda x: displaced_terms(sigma))
        here = log_wilson(dims, form, beta, level, [TWIST])[0]
        there = cc.log_wilson(beta, level, currents(dims, TWIST), sigma)
        numbers[sigma] = here
        print("3. 4 x 4 x 6, beta = 0.2, k = 2, sigma = %s: log W = %.12f %+.12f i; momentum space differs by %.1e"
              % (sigma, here.real, here.imag, abs(here - there)))
        assert abs(here - there) < 1e-11
    assert abs(numbers[(1, 1, 1)].imag + 0.89378922898294) < 1e-11 and abs(numbers[(-1, 1, 1)].imag + 0.5311354264729) < 1e-11

    # 4. a step and a ramp in tau
    dims = (4, 4, 8)
    ry, rx = cl.rect((2, 3), (1, 1, 2), 2, 4), cl.rect((1, 3), (1, 1, 2), 2, 4)
    chi = step_in_tau(lower, length)
    form = chern_simons_form(dims, lambda x: interpolated_terms(chi, (1, 1, 1), 1, x, dims))
    here = log_wilson(dims, form, beta, level, [ry, rx, TWIST])
    there = cl.responses(dims, cl.Product(length, [(lower, length, 1)]), beta, level, [ry, rx, TWIST])
    print("4. 4 x 4 x 8, chi = 1 for 4 <= tau < 8, rectangles 2 x 4 in the (y, tau) and (x, tau) planes, and the twisted surface:")
    for a, b in zip(here, there):
        print("   log W = %.12f %+.12f i; cslayer_reference differs by %.1e" % (a.real, a.imag, abs(a - b)))
        assert abs(a - b) < 1e-11
    numbers["step"] = here
    ramp = cr.linear(lower, 2)
    chi = lambda x: Fraction(ramp(x[2])).limit_denominator(4)
    form = chern_simons_form(dims, lambda x: interpolated_terms(chi, (1, 1, 1), 1, x, dims))
    here = log_wilson(dims, [[float(t) for t in row] for row in form], beta, level, [ry, rx])
    there = cl.responses(dims, cr.Ramp(length, ramp), beta, level, [ry, rx])
    print("   chi = 0, 1/2, 1 at tau = 3, 4, 5 (a rise over two layers):")
    for a, b in zip(here, there):
        print("   log W = %.12f %+.12f i; csramp_reference differs by %.1e" % (a.real, a.imag, abs(a - b)))
        assert abs(a - b) < 1e-11
    numbers["ramp"] = here

    # 6. chi on a box, the direction 3
    lam = {x: rng.randint(-3, 3) for x in sites(dims)}
    form = chern_simons_form(dims, lambda x: interpolated_terms(box, (1, 1, 1), 3, x, dims))
    assert max(abs(t) for t in apply(form, gradient(dims, lam))) == 0
    here = log_wilson(dims, form, beta, level, [ry, rx, TWIST])
    plain = cl.responses(dims, cl.Product(length, []), beta, level, [ry, rx, TWIST])
    print("6. chi = 1 on the box 1 <= x, y <= 2, 3 <= tau <= 4, the sign of the direction 3 changed:")
    for a, b in zip(here, plain):
        print("   log W = %.12f %+.12f i (with one cup product %.12f %+.12f i)" % (a.real, a.imag, b.real, b.imag))
    assert max(abs(a - b) for a, b in zip(here, plain)) > 1e-3 and max(abs(b.imag) for b in plain[:2]) < 1e-12
    # the numbers of the test Villain-chern-simons-maxwell-kernel
    dims = (3, 3, 4)
    size = 3 * dims[0] * dims[1] * dims[2]
    chosen = {(0, 0, 0): 1, (1, 2, 3): -2, (2, 1, 1): 3, (2, 2, 1): 1}
    chi = lambda x: chosen.get(x, 0)
    lam = {x: 0 for x in sites(dims)}
    lam.update({(0, 1, 0): 2, (1, 1, 2): -1, (2, 0, 3): 3, (1, 2, 1): 1})
    dlam = gradient(dims, lam)
    sums = []
    for eps, mu in (((1, 1, 1), 1), ((1, -1, 1), 3)):
        form = chern_simons_form(dims, lambda x: interpolated_terms(chi, eps, mu, x, dims))
        assert max(abs(t) for t in apply(form, dlam)) == 0
        sums.append(sum(abs(t) for row in form for t in row))
    plain = chern_simons_form(dims, lambda x: displaced_terms((1, 1, 1)))
    broken = chern_simons_form(dims, lambda x: interpolated_terms(chi, (1, 1, 1), 1, x, dims, last=False))
    defect = max(abs(t) for t in apply(broken, dlam))
    print("   Villain-chern-simons-maxwell-kernel: the sum of the absolute values of K + K^T: %d (one cup product), %d and %d;"
          % (sum(abs(t) for row in plain for t in row), sums[0], sums[1]))
    print("   without the term of H the largest entry of (K + K^T) d(lambda) is %d" % defect)
    assert defect > 0
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
