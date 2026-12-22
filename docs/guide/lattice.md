# Cochains on the lattice and gauge variations

The layers ``Operadica`Lattice` ``, ``Operadica`Gauge` `` and
``Operadica`Simplicial` `` of [Operadica](../../README.md). This text was part
of the README up to version 0.89.0 and was moved here unchanged.

Cochain expressions stay symbolic until they are evaluated on a cell, and
values use lattice index notation: `f[x, {mu, nu}]` is the component of `f` on
the plaquette at `x` in the `(mu, nu)` plane.

```wolfram
a = Cochain[1, A];  b = Cochain[1, B];

CochainValue[Coboundary[a], {x1, x2}, {1, 2}]
(* A[{x1, x2}, {1}] + A[{1 + x1, x2}, {2}] - A[{x1, 1 + x2}, {1}] - A[{x1, x2}, {2}] *)

CochainValue[Cup[a, b], {x1, x2}, {1, 2}]
(* A[{x1, x2}, {1}] B[{1 + x1, x2}, {2}] - A[{x1, x2}, {2}] B[{x1, 1 + x2}, {1}] *)
```

`Cup` is the built-in symbol, so `a \[Cup] b` works as input.

**Identities are proved, not sampled.** With generic cochains (`Cochain[p, f]`
with `f` an undefined symbol) the values are independent variables. The
operations are local and translation invariant, so a check at one symbolic
base point holds on every hypercubic lattice of that dimension and over every
commutative coefficient ring.

```wolfram
(* Leibniz rule in four dimensions *)
CochainEqualQ[
  Coboundary[Cup[a, b]],
  Cup[Coboundary[a], b] - Cup[a, Coboundary[b]],
  4]
```

**Numbers on a periodic lattice: arrays.** `CochainValue` evaluates an
expression on one cell. `CochainArray[c, dims]` evaluates it on all cells of
the periodic lattice with side lengths `dims` at once. The result,
`ArrayCochain[p, dims, data]`, holds one array of dimensions `dims` for every
set of `p` directions; the coboundary and the products act on whole arrays by
cyclic shifts, so the cost is linear in the number of sites. An `ArrayCochain`
is again a cochain expression, and `CochainIntegrate` evaluates every
expression that contains one on arrays. The entries may be exact numbers,
symbols or machine numbers.

```wolfram
h = Cochain[0, H];
CochainValue[CochainArray[Coboundary[h], {2, 2}], {1, 1}, {2}]
(* H[{1, 0}, {}] - H[{1, 1}, {}]: the lattice is periodic *)
```

The symbolic tools (`CochainExpand`, `GaugeVariation`) do not act on an
`ArrayCochain`; arrays are for evaluation once the fields are given.

**Gauge variations.** Replace a field, expand by multilinearity, and verify a
proposed total derivative:

```wolfram
lam = Cochain[0, L];
var = GaugeVariation[Cup[a, Coboundary[b]], a -> a + Coboundary[lam]]
(* Cup[Coboundary[lam], Coboundary[b]] *)
TotalDerivativeQ[var, Cup[lam, Coboundary[b]], 3]      (* True *)
```

The 0-form gauge invariance of the modified Villain Chern-Simons action of
[arXiv:2303.06160](https://arxiv.org/abs/2303.06160), eq. (17), for every
Villain field `n`:

```wolfram
a = Cochain[1, A];  n = Cochain[2, NN];  phi = Cochain[0, F];  lam = Cochain[0, L];
TotalDerivativeQ[
  ModifiedVillainCS[k][a + Coboundary[lam], n, phi - k lam] - ModifiedVillainCS[k][a, n, phi],
  (k/(4 Pi)) Cup[lam, Coboundary[a]] - k Cup[lam, n] + (k/2) HigherCup[1][Coboundary[lam], n],
  3]                                                    (* True *)
```

The cup-1 term of that Lagrangian can be found instead of checked.
`CochainLinearSolve` looks for the coefficients that make a cochain expression
a combination of given candidates. Take the Lagrangian without its cup-1 term;
its gauge variation is a unique combination of the variation of a candidate
correction term and of three coboundaries:

```wolfram
bare[u_, ph_] := ModifiedVillainCS[k][u, n, ph] + (k/2) HigherCup[1][u, Coboundary[n]];

CochainLinearSolve[
  bare[a + Coboundary[lam], phi - k lam] - bare[a, phi],
  {HigherCup[1][Coboundary[lam], Coboundary[n]],       (* the variation of a cup_1 dn *)
   Coboundary[Cup[lam, Coboundary[a]]],
   Coboundary[Cup[lam, n]],
   Coboundary[HigherCup[1][Coboundary[lam], n]]},
  3]
(* <|"Solvable" -> True, "Unique" -> True, "Coefficients" -> {k/2, k/(4 Pi), -k, k/2}|> *)
```

The first coefficient says that the correction term is `-(k/2) a cup_1 dn`.
Without that candidate there is no solution.

The Pontryagin square on a 't Hooft flux background of the four-torus:

```wolfram
z = {{0, 1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, -1, 0}};
flux = THooftFluxCochain[z, {4, 4, 4, 4}];
ZNFlatQ[flux, {4, 4, 4, 4}, 4]                          (* True *)
CochainIntegrate[PontryaginSquare[flux], {4, 4, 4, 4}]  (* 2 = 2 Pf(z) *)
```

Conventions:

- `(dc)(x; m1 < ... < mk) = Sum_j (-1)^(j-1) [ c(x + e_mj; without mj) - c(x; without mj) ]`
- `(a u b)(x; s) = Sum_{A, B} sign(A, B) a(x; A) b(x + e_A; B)` over splittings of `s` into
  a front part `A` of size `p` and the rest `B`.
- `HigherCup[i]` follows eq. (A3) of Jacobson and Sulejmanpasic,
  [arXiv:2303.06160](https://arxiv.org/abs/2303.06160), and reproduces the component
  formulas of its Appendix A, which follow Chen and Tata,
  [arXiv:2106.05274](https://arxiv.org/abs/2106.05274).
- Steenrod's original convention differs by `SteenrodCupSign[p, q, i] = (-1)^(i (p + q + 1))`.
- `PontryaginSquare[b] = Cup[b, b] - HigherCup[1][b, Coboundary[b]]`.

## Cochains on simplices

``Operadica`Simplicial` `` evaluates the same expressions on an ordered simplex
`{v0, ..., vn}`; a generic cochain `Cochain[p, f]` has the value
`f[{v0, ..., vp}]`. `HigherCup[i]` is then Steenrod's cup-i product, with the
sign for which the identity relating cup-i and cup-(i+1) (arXiv:2303.06160,
(A3)) has the same form on both lattices. Identities that follow from it, such
as the gauge variation of the Pontryagin square, hold on both.

```wolfram
Needs["Operadica`Simplicial`"]

a = Cochain[1, fa]; b = Cochain[1, fb]; c = Cochain[1, fc]; u = Cochain[2, fu];

SimplexValue[Coboundary[a], {0, 1, 2}]       (* fa[{1, 2}] - fa[{0, 2}] + fa[{0, 1}] *)
SimplexValue[HigherCup[1][u, a], {0, 1, 2}]  (* fu[{0, 1, 2}] fa[{0, 1}] + fu[{0, 1, 2}] fa[{1, 2}] *)

(* an identity is proved by one evaluation on the simplex {0, ..., p} *)
SimplexCochainEqualQ[Coboundary[Cup[a, u]], Cup[Coboundary[a], u] - Cup[a, Coboundary[u]]]   (* True *)

(* the Hirsch formula: exact on simplices, a defect on plaquettes *)
hirsch = HigherCup[1][Cup[a, b], c] - Cup[a, HigherCup[1][b, c]] - Cup[HigherCup[1][a, c], b];
{SimplexCochainZeroQ[hirsch], CochainZeroQ[hirsch, 2]}     (* {True, False} *)

(* Steenrod squares, on simplices and on cubes: Sq^k x = x cup_(p-k) x *)
c3 = Cochain[3, fc];
SteenrodSquare[2][c3]                                      (* HigherCup[1][c3, c3] *)
SimplexCochainEqualQ[Coboundary[SteenrodSquare[2][c3]],
  -2 Cup[c3, c3] + HigherCup[1][Coboundary[c3], c3] - HigherCup[1][c3, Coboundary[c3]]]   (* True *)
```

If the coboundary of `x` is even, the right-hand side is even: `Sq^k x` is a
cocycle modulo 2. For even `k` the first term is twice `Sq^(k+1) x`, so that
`Sq^(k+1)` is the Bockstein of `Sq^k`.
