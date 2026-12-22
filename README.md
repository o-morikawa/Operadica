# Operadica

Operads, E_n-monoidal categories and lattice cochains, computed in the Wolfram Language.

A Mathematica expression is a tree, and grafting trees is operadic composition.
Operadica uses that to make the standard theory of operads something you can
run, with two neighbours that physicists meet in practice: pointed braided
categories (anyons, higher-form symmetries) and cochains on the hypercubic
lattice (coboundary, cup product, Steenrod's higher cup products, and the
E-infinity structure they are part of). The aim is a path from the definitions
to May's recognition theorem in which every statement along the way is checked
by computation.

A second direction is lattice gauge theory built constructively on cochains:
actions are written with the operations of an E-infinity operad (cup-i products
and the homotopies between them), checked symbolically, and read as cocycles on
K(A, n).
This part is work in progress; so far it reproduces known constructions
(Pontryagin square, modified Villain Chern-Simons, Dijkgraaf-Witten).

The design and the roadmap are in [docs/DESIGN.ja.md](docs/DESIGN.ja.md) (Japanese).

## Start here

Open [Examples/Operadica-Tour.nb](Examples/Operadica-Tour.nb) in Mathematica and
evaluate it from the top. It loads the package from the folder above it and
walks through the three parts with pictures: operads by computation (trees,
associahedra, rewriting, little squares), categories by running them (the
pentagon with phases, braiding tables), and lattice computations (the terms of
the cup and higher cup products as cell pictures, gauge variations, 't Hooft
flux). [Examples/ZnAnyons.nb](Examples/ZnAnyons.nb) is a minimal example: for
which `n` and `p` the anyons `Z_n^(p)` satisfy the hexagon equations.

## Templates

`Templates/` has five notebooks to start from: a lattice action and its gauge
variation, a background field and its anomaly, exact expectation values, link
configurations, and the comparison with a paper. Each has a plain `.wl` copy;
see `Templates/README.md`. `Scripts/ExtractTemplates.wls` writes the `.wl`
files from the notebooks, and `Scripts/RunExamples.wls` runs the notebooks of
`Examples/` and `Templates/`.

## Layers

Each layer is its own context and can be loaded alone. Dependencies are loaded
automatically; the lattice and category layers do not need the operad layer.

| Layer | Context | Depends on | What it gives |
|---|---|---|---|
| operad | ``Operadica`Trees` `` | | planar trees, grafting, enumeration |
| operad | ``Operadica`Operads` `` | Trees | operad objects, axiom and equivariance verifiers, algebras |
| operad | ``Operadica`Rewriting` `` | Trees | quotient operads, normal forms, confluence |
| operad | ``Operadica`LittleCubes` `` | | the little n-cubes operads (E_n), nerves and Betti numbers of their spaces |
| operad | ``Operadica`Loops` `` | LittleCubes | the action of the little n-cubes on n-fold loop spaces, the approximation map, braids of paths of configurations |
| operad | ``Operadica`Graded` `` | Trees | linear combinations, graded operads with Koszul signs, differentials, integral homology of chain complexes |
| operad | ``Operadica`AInfinity` `` | Trees, Graded, Rewriting | the A-infinity operad, associahedra |
| operad | ``Operadica`Presented` `` | Graded | symmetric operads by generators and relations: Com, Lie, Ass, Poisson, Gerstenhaber, P_n |
| operad | ``Operadica`BarrattEccles` `` | Graded | the Barratt-Eccles operad (E-infinity), its E_n stages, its action on cubes, unordered configurations and the homology of braid groups |
| operad | ``Operadica`BarConstruction` `` | Graded | delooping: the iterated bar construction of an abelian group, the Eilenberg-MacLane spaces K(A, n) |
| category | ``Operadica`EnCategories` `` | | pointed E_n-monoidal categories: pentagon, hexagons, spins |
| lattice gauge theory | ``Operadica`Lattice` `` | | cochains, coboundary, cup and higher cup products, local multilinear operations, evaluation on arrays |
| lattice gauge theory | ``Operadica`Gauge` `` | Lattice | multilinear expansion, gauge variations, actions |
| lattice gauge theory | ``Operadica`Simplicial` `` | Lattice | the same cochain expressions on simplices: Steenrod's cup-i products |
| lattice gauge theory | ``Operadica`Villain` `` | Lattice | U(1) gauge fields in the modified Villain form, differential cochains, the Deligne-Beilinson product, BF and Chern-Simons actions, the theta term, the anomaly at odd level |
| lattice gauge theory | ``Operadica`NonAbelian` `` | Lattice | lattice gauge fields with the gauge groups SO(3), PSU(N) and O(r): the lifts to SU(2), SU(N) and Pin+(r), and the cochains with values in the center (the 't Hooft flux, the discrete Stiefel-Whitney classes); the Z_n monopoles and a bound under which there are none; for SU(2), the interpolation of a field into the plaquettes and the cubes of Zhang and Chen, and the saddle point of the Chern-Simons phase around a hypercube by numerical integration, on equal intervals, on grids that follow the field, and extrapolated; the charge at the saddle point; the links of an instanton cut to the lattice |
| bridge | ``Operadica`EInfinity` `` | Graded, BarrattEccles, Lattice | the E-infinity operad acts on lattice cochains: higher cup products and the homotopies between them |
| bridge | ``Operadica`Bridge` `` | Trees, Operads, LittleCubes, Loops, Graded, Presented, BarrattEccles, BarConstruction, Lattice, Simplicial, Villain, EnCategories | statements connecting the layers |

```wolfram
PacletDirectoryLoad["/path/to/Operadica"];

Needs["Operadica`"]            (* everything *)
Needs["Operadica`Gauge`"]      (* only the lattice gauge theory layer *)
```

Requires Wolfram Language 12.1 or later.

## Which layer do I need?

- **I work with lattice gauge fields and want to check an identity or a gauge
  variation.** Load ``Operadica`Gauge` ``. You never have to touch an operad.
- **My lattice is a triangulation, not a hypercubic lattice.** Load
  ``Operadica`Simplicial` `` and evaluate the same expressions with
  `SimplexValue` and `SimplexCochainEqualQ`.
- **I want to build a lattice action for U(1) gauge fields from cochains (BF,
  Chern-Simons) and see how it transforms.** Load ``Operadica`Villain` ``.
- **I want to check F- and R-symbols of an abelian anyon theory, or see what
  E_1, E_2, E_3 mean concretely.** Load ``Operadica`EnCategories` ``.
- **I want to learn operads by computing.** Load ``Operadica`Operads` ``,
  ``Operadica`Rewriting` ``, ``Operadica`LittleCubes` `` and ``Operadica`AInfinity` ``.
- **I want to know whether an identity follows from the Jacobi and Leibniz
  rules, with the right signs for a bracket of odd degree.** Load
  ``Operadica`Presented` `` and ask `OperadZeroQ`.
- **I use higher cup products and want the identities beyond arity two: what
  replaces the Leibniz rule for the cup-1 product, and where the correction
  terms come from.** Load ``Operadica`EInfinity` ``.
- **I want the homology of an Eilenberg-MacLane space K(A, n), or the reason
  why Z_N carries N gcd(2, N) braided structures and gcd(2, N) symmetric ones.**
  Load ``Operadica`BarConstruction` ``, and ``Operadica`Bridge` `` for the
  comparison with categories.
- **I want to see why these are the same subject.** Load ``Operadica`Bridge` ``.

## Lattice gauge theory layer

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

### Cochains on simplices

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

### U(1) gauge fields: the Villain form and the Deligne-Beilinson product

``Operadica`Villain` `` treats abelian gauge fields as differential cohomology
on the lattice. A field of degree `p` is a pair `(a, n)`: a real `p`-cochain,
the connection, and an integer `(p+1)`-cochain, the flux, with the curvature
`F = da - 2 Pi n`. Actions are built with the Deligne-Beilinson product
`A * B = (a cup F_B / 2 Pi + (-1)^p n cup b, -n cup n')`.

```wolfram
A = VillainField[Cochain[1, fa], Cochain[2, fn]];
B = VillainField[Cochain[1, fb], Cochain[2, fn2]];
m = Cochain[1, fm];

(* large gauge transformations do not change the curvature *)
CochainEqualQ[VillainCurvature[VillainLargeGaugeTransform[A, m]], VillainCurvature[A], 2]   (* True *)

(* the BF Lagrangian is the connection of A * B *)
VillainConnection[DeligneProduct[A, B]]

(* a large gauge transformation of A changes it by 2 Pi times an integer cochain
   and a total derivative: the level of BF theory is an integer *)
CochainEqualQ[
  VillainConnection[DeligneProduct[VillainLargeGaugeTransform[A, m], B]],
  VillainConnection[DeligneProduct[A, B]] - 2 Pi Cup[m, VillainFlux[B]] - Coboundary[Cup[m, VillainConnection[B]]],
  3]                                                                                        (* True *)

(* Chern-Simons theory is half of A * A with a cup-1 correction: eq. (17) of arXiv:2303.06160 *)
phi = Cochain[0, fp];
CochainEqualQ[VillainChernSimons[k][A, phi], ModifiedVillainCS[k][Cochain[1, fa], Cochain[2, fn], phi], 3]   (* True *)
```

The identities hold for generic cochains, on cubes and on simplices, with the
terms proportional to `dn` written out; for flat fluxes the product is defined
on gauge classes.

The product is graded commutative up to a gauge transformation, and the
homotopy is the cup-1 product. On the lattice one more term appears, the gauge
invariant `F_A cup_1 F_B / 2 Pi`, which has no counterpart for differential
forms and vanishes if one of the two fields has no curvature:

```wolfram
{lam, mm} = DeligneSwapGauge[A, B];

(* the two BF Lagrangians, a db and b da; the last line holds the terms with dn *)
CochainEqualQ[
  VillainConnection[DeligneProduct[A, B]] - VillainConnection[DeligneProduct[B, A]],
  Coboundary[lam] + 2 Pi mm + DeligneSwapDefect[A, B] -
    (HigherCup[1][Cochain[1, fa], Coboundary[Cochain[2, fn2]]] - HigherCup[1][Coboundary[Cochain[2, fn]], Cochain[1, fb]]),
  3]                                                                                        (* True *)
```

The theta term `(theta / 8 Pi^2) F cup F` is `theta / 4 Pi` times the curvature
of `A * A`, plus a coupling of the connection to the monopole current `dn`. That
coupling transforms like an electric charge `theta / 2 Pi` on the monopole (the
Witten effect). On the four-torus the topological charge is the Pfaffian of the
flux, for any connection:

```wolfram
CochainEqualQ[
  VillainThetaTerm[theta][A],
  (theta / (4 Pi)) VillainCurvature[DeligneProduct[A, A]] + VillainWittenTerm[theta][A],
  4]                                                                                        (* True *)

z = {{0, 1, 2, -1}, {-1, 0, 3, 5}, {-2, -3, 0, 7}, {1, -5, -7, 0}};
dims = {2, 2, 2, 2};
T = VillainField[(1/3) RandomCochain[1, dims], THooftFluxCochain[z, dims]];
Expand[CochainIntegrate[VillainThetaTerm[1][T], dims]]                                      (* -6 *)
```

A Villain field is a differential cochain: the differential cocycle of Hopkins
and Singer with the differential form replaced by a cochain. A differential
cochain of degree `k` is a triple `(c, h, w)` of an integer `k`-cochain, a real
`(k-1)`-cochain and a real `k`-cochain, with `d(c, h, w) = (dc, w - c - dh, dw)`,
and the field `(a, n)` is `(-n, a / 2 Pi, F / 2 Pi)`. The definition of the
curvature is the vanishing of the middle component of `d`, `dn = 0` is the
cocycle condition, gauge transformations add coboundaries, and the
Deligne-Beilinson product is the product of differential cochains, which is
associative and satisfies the Leibniz rule:

```wolfram
x = VillainDifferentialCochain[A];
y = VillainDifferentialCochain[B];

(* d(x . y) = dx . y + (-1)^k x . dy, here k = 2 *)
DifferentialCochainEqualQ[
  DifferentialCoboundary[DifferentialProduct[x, y]],
  DifferentialComponents[DifferentialProduct[DifferentialCoboundary[x], y]] +
    DifferentialComponents[DifferentialProduct[x, DifferentialCoboundary[y]]],
  5]                                                                                        (* True *)

(* the homotopy for commutativity has the components (-m, -lam / 2 Pi, defect / 2 Pi) *)
DifferentialCochainEqualQ[
  DifferentialSwapHomotopy[x, y],
  {-mm, -lam / (2 Pi), DeligneSwapDefect[A, B] / (2 Pi)},
  3]                                                                                        (* True *)
```

Towards the quantum theory: besides gauge transformations and flat connections,
the quadratic form `sum of a cup da` on a three-torus has two zero modes for
each momentum with `p1 + p2 + p3 = Pi`, the staggered modes of arXiv:2303.06160.
There are none if all sides are odd:

```wolfram
ChernSimonsZeroModeCount /@ {{2, 2, 2}, {3, 3, 3}, {2, 3, 4}}   (* {8, 0, 4} *)
StaggeredMomentumCount /@ {{2, 2, 2}, {3, 3, 3}, {2, 3, 4}}     (* {4, 0, 2} *)
```

Odd level. In four dimensions the Chern-Simons Lagrangian `L` is a primitive of
the theta term at `theta = 2 Pi k` up to an integer part,

    dL = (k / 4 Pi) Q(F) - k Pi Q(n) + (k a + d phi) cup dn,     Q(x) = x cup x + x cup_1 dx,

and `k Pi Q(n)` is `2 Pi` times an integer cochain only for even `k`. In three
dimensions this is the anomaly of the large gauge transformations: `exp(i S)`
changes by `(-1)^(k times the sum of q(m, n))` with the integer cochain
`q = ChernSimonsLargeGaugeAnomaly[m, n]`, and the sum can be odd. On a
three-torus the anomaly is cancelled by a sign `z(n)` with
`z(n + dm) = z(n) (-1)^(sum of q(m, n))`. Eight such functions are quadratic
refinements of the cup-1 pairing; they play the role of the spin structures:

```wolfram
dims = {3, 3, 3};
two = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1|>];
zero = PeriodicCochain[2, dims, <||>];
CochainIntegrate[ChernSimonsLargeGaugeAnomaly[two, zero], dims]     (* 1: odd *)

z = SpinStructureSign[dims, {1, 1, 1}];    (* the signs of the three unit fluxes *)
z[Coboundary[two]]                                                  (* -1 *)
z[THooftFluxCochain[{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, dims]]      (* 1 *)
SpinStructureHolonomy[{1, 1, 1}]           (* {-1, -1, -1}: antiperiodic in all three directions *)
```

On fluxes whose dual curves lie in a coordinate plane, `z` depends only on the
class of the curve in that plane: it is 1 on contractible curves and minus the
holonomy otherwise. This is the quadratic form of a spin structure on the
two-torus, which identifies the eight functions with boundary conditions: the
fermion is periodic in a direction exactly if the straight flux tube along it
has the sign -1.

The same functions have a local formula, a Grassmann integral of the Gu-Wen
type: two Grassmann variables on every plaquette with odd `n`, one in each of
its two cubes; the product of the variables of each cube in the order front 1,
back 2, front 3, back 1, front 2, back 3; and a boundary condition across a
wall in each direction.

```wolfram
GuWenGrassmannSign[dims][Coboundary[two]]                           (* -1 *)
GuWenGrassmannSign[dims][THooftFluxCochain[{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, dims]]
(* -1: a straight closed world line with periodic boundary conditions *)
GuWenGrassmannSign[dims, SpinStructureHolonomy[s]][n] === SpinStructureSign[dims, s][n]    (* True *)
```

Among the 720 orders of the six faces of a cube, only this cyclic order gives
a quadratic refinement of the cup-1 pairing. The formula has not been compared
term by term with the Grassmann and Majorana weights of the literature.

Compact U(1) link variables give Villain fields: `VillainFromLinks[theta, dims]`
reduces the link angles and the plaquette angles to the interval from `-Pi` to
`Pi` and reads off the integers `n`. If every plaquette angle is smaller than
`Pi / 3` (an admissible field), `n` is closed and everything above applies; a
gauge transformation of the links becomes a gauge transformation and a large
gauge transformation of the Villain field.

```wolfram
dims = {3, 3, 3, 3};
z = {{0, 1, 1, 0}, {-1, 0, 0, 1}, {-1, 0, 0, -1}, {0, -1, 1, 0}};
A = VillainFromLinks[UniformFluxLinks[z, dims], dims];    (* constant curvature, Chern numbers z *)
VillainAdmissibleQ[A, dims]                               (* True *)
VillainMonopoles[A, dims]                                 (* {} *)
CochainIntegrate[VillainThetaTerm[1][A], dims]            (* -2: the topological charge, the Pfaffian of z *)
```

In three dimensions `VillainChernSimonsPhase[k, dims, {h1, h2, h3}][A]` is the
phase of the Chern-Simons weight at level `k`, with the sign of the spin
structure at odd level; it is invariant under gauge transformations of the
links and under the Z_k 1-form symmetry. This reads invariants off a given
configuration; generating configurations (Monte Carlo) is not part of the
package.

For larger lattices give the angles as an `ArrayCochain`: the field, the
admissibility test, the monopoles and the sums are then computed on arrays,
with the same results.

```wolfram
dims = {6, 6, 6, 6};
theta = CochainArray[UniformFluxLinks[z, dims], dims];    (* or arrays of angles from a simulation *)
A = VillainFromLinks[theta, dims];
{VillainAdmissibleQ[A, dims], VillainMonopoles[A, dims]}  (* {True, {}} *)
CochainIntegrate[VillainThetaTerm[1][A], dims]            (* -2 *)
```

`Scripts/Benchmark.wls` prints timings for sides 4 to 16 in four dimensions.
With machine numbers, on an ARM Mac with Wolfram Language 15.0.1, the field,
the admissibility test, the monopoles and the charge of a 16^4 lattice take
about one second together, and the time grows linearly with the number of
sites.

Wilson loops and Polyakov loops are read off the same angles.
`WilsonLoopAngles[theta, {mu, r}, {nu, t}, dims]` is the array of the angles
of the `r x t` rectangular loops at all base points,
`WilsonLoopAverage[theta, r, t, dims]` the mean of their cosines over all base
points and planes (the mean plaquette for `r = t = 1`),
`PolyakovLoopAngles[theta, mu, dims]` the angles of the straight loops around
the direction `mu`, and `LinkPathAngle[theta, x, steps]` the sum along any
lattice path. The angle of a rectangular loop differs from the sum of the
curvature of the Villain field over the rectangle by a multiple of `2 Pi`.

```wolfram
dims = {4, 4, 4};  z3 = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}};
theta = UniformFluxLinks[z3, dims];
WilsonLoopAverage[theta, 2, 2, dims]                             (* 1/3 *)
Mod[PolyakovLoopAngles[theta, 2, dims] / (2 Pi), 1][[All, 1]]    (* {0, 1/4, 1/2, 3/4} *)
LinkPathAngle[Cochain[1, A], {x1, x2}, {1, 2, -1, -2}]           (* around a plaquette: the value of Coboundary *)
```

These are values on one configuration; averages over an ensemble are left to
the user.

**The Villain weight and an exact duality.** `VillainWeight[beta][x]` is the
weight of one cell of the Villain model when the integers are summed freely,
the sum over `n` of `Exp[-(beta/2) (x - 2 Pi n)^2]`, and
`VillainCharacter[beta][m]` is its Fourier coefficient. For the subgroups Z_n
of U(1) the sums over configurations are finite.
`ZNPartitionFunction[w, p, dims]` is the partition function of a Z_n valued
p-cochain with the weight `w` on the (p+1)-cells, a polynomial in the weights,
and `ZNDualityQ[n, p, dims]` checks, for generic even weights, the duality
with the model of (d-p-2)-cochains summed over twisted boundary conditions
(Kramers-Wannier on a torus, Wegner in three dimensions). The duality is
Poisson summation on the cochain complex.

```wolfram
Expand[ZNPartitionFunction[{w0, w1}, 0, {2, 2}]]   (* 2 w0^8 + 12 w0^4 w1^4 + 2 w1^8: the Ising model on a 2 x 2 torus *)
ZNDualWeights[{w0, w1, w1}]                        (* {w0 + 2 w1, w0 - w1, w0 - w1} *)
ZNDualityQ[2, 1, {2, 2, 2}]                        (* True: the Z_2 gauge theory and the Ising model with twists *)
```

The subgroups are enumerated, so this is for small lattices. For U(1) itself,
see the partition function and the monopole sectors below.

**Exact expectation values.** Without monopoles the Villain theory is a free
field, and on a torus it is solved exactly.
`VillainWilsonLoopExpectation[beta, q, {mu, r}, {nu, t}, dims]` is the
expectation value of a rectangular Wilson loop of charge `q` in the modified
Villain U(1) gauge theory: `Exp[-G / (2 beta)]`, with `G` the lattice Coulomb
energy of the loop (`VillainSelfEnergy`, an exact rational number), times a
ratio of theta functions from the flux sectors of the torus
(`VillainFluxFactor`). `VillainExpectation[beta, s, dims]` is the same for
`Exp[I <s, F>]` with any cochain `s`.

```wolfram
VillainSelfEnergy[RectangleSurface[{1, 1}, {2, 1}, {4, 4, 4}], {4, 4, 4}]   (* 21/32, which is 2 (V - 1) / (d V) *)
VillainWilsonLoopExpectation[1., 1, {1, 2}, {2, 2}, {4, 4, 4}]              (* 0.386053 *)
```

In two dimensions this agrees with the character expansion. In three
dimensions it is checked as the term without monopoles of the sum over
monopole sectors below (on 2 x 2 x 2 and 2 x 2 x 3 lattices). In four and more
dimensions the value has not been compared with an independent computation.

**The partition function, duality and monopoles.**
`VillainPartitionFunction[beta, p, dims]` is the partition function of the
modified Villain theory of a p-cochain on a torus, in closed form: powers of
`2 Pi` and `beta`, the theta functions of the flux sectors, and the determinant
of the lattice of integer coboundaries (`CoboundaryLatticeDeterminant`), which
is a power of the number of spanning trees of the lattice
(`TorusSpanningTreeCount`) times a power of the number of sites. The duality
between `beta` and `1 / (4 Pi^2 beta)` is exact, with an explicit factor:

```wolfram
TorusSpanningTreeCount[{3, 4}]   (* 367500 *)
N[VillainPartitionFunction[3/5, 0, {3, 4}] /
    (VillainDualityFactor[3/5, 0, {3, 4}] VillainPartitionFunction[VillainDualCoupling[3/5], 0, {3, 4}]), 20]
                                 (* 1.0000000000000000000: the XY model in two dimensions is self-dual *)
```

The original Villain model, where the integer field is summed freely, is the
modified theory times a gas of monopoles. `VillainSectorWeight[beta, n, dims]`
is the weight of the monopole configuration `dn`, relative to the sector
without monopoles: `Exp[-2 Pi^2 beta E]`, with `E` the Coulomb energy of the
monopoles (`VillainMonopoleEnergy`, an exact rational number), times a ratio of
theta functions.

```wolfram
plaquette = PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, {2, 3}} -> 1|>];
VillainMonopoleEnergy[plaquette, {2, 3, 4}]      (* 8983/33264: a monopole and an antimonopole in adjacent cubes *)
VillainSectorWeight[0.5, plaquette, {2, 3, 4}]   (* 0.0688918 *)
```

The decomposition is checked against the character expansion (a sum over
integer cycles) by enumeration on small lattices: the XY model in two
dimensions and the gauge theory in three dimensions. The sum over the monopole
configurations is left to the user.

**Wilson loops with monopoles.** In the sector of a monopole configuration the
Wilson loop gets the phase of the Coulomb flux of the monopoles through the loop
(`VillainMonopoleFlux`, an exact rational number in units of `2 Pi`), and the
flux sectors of the torus are shifted (`VillainSectorExpectation`).
`VillainMonopoleGasExpectation[beta, s, sectors, dims]` is the average over the
sector without monopoles, the listed sectors and their negatives, with the
weights `VillainSectorWeight`. Sectors are made with `VillainMonopolePairs` (a
monopole and an antimonopole in adjacent cubes) and with `VillainMonopoleField`
(any charges on the cubes).

```wolfram
dims = {2, 2, 2}; plaquette = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1|>];
VillainExpectation[0.9, plaquette, dims]                                             (* 0.722996: no monopoles *)
VillainMonopoleGasExpectation[0.9, plaquette, VillainMonopolePairs[1, dims], dims]   (* 0.717624: with the 12 nearest pairs *)
```

The exact value in this example is 0.714931 (the character expansion, summed
in `reference/gas_reference.py`). With all sectors the sum agrees with the
character expansion: this is checked by enumeration on 2 x 2 x 2 and 2 x 2 x 3
lattices, and for the XY model in two dimensions, where `s` is a path of links
and the result is the two-point function. With a finite list of sectors the
result is an approximation, and its error is not estimated.

**Large lattices.** The functions above solve linear equations with exact
numbers, which is meant for a few hundred sites. With `Method -> "Fourier"` as
the last argument, `VillainSelfEnergy`, `VillainMonopoleEnergy`,
`VillainMonopoleFlux`, `VillainExpectation`, `VillainWilsonLoopExpectation`,
`VillainSectorWeight`, `VillainSectorExpectation` and
`VillainMonopoleGasExpectation` use machine numbers and Fourier transformation
instead, and `VillainLogPartitionFunction` gives the logarithm of the partition
function in the same way.

```wolfram
VillainWilsonLoopExpectation[1., 1, {1, 4}, {2, 4}, {16, 16, 16}, Method -> "Fourier"]   (* 0.0542512 *)
VillainLogPartitionFunction[1., 1, {16, 16, 16}]                                         (* 11630. *)
```

On small lattices the two methods agree to rounding errors. The exact method
is still the default.

With `Method -> "Translations"`, `VillainMonopoleGasExpectation` sums over all
translates of the listed sectors and of their negatives, every different
sector once, by Fourier transformation. `VillainMonopoleShapes[p, dims]` lists
one smallest sector for every set of directions.

`VillainMonopolePairExpectation[beta, s, dims]` sums over all pairs of a
monopole and an antimonopole at any two cells (vortices of the XY model in two
dimensions, monopoles of the gauge theory in three), and returns the estimates
together with the total weight of the pairs:

```wolfram
dims = {16, 16, 16}; loop = RectangleSurface[{1, 4}, {2, 4}, dims];
VillainMonopolePairExpectation[2.5, loop, dims]
(* <|"Free" -> 0.313579, "PairWeight" -> 0.00285994, "Ratio" -> 0.313561, "FirstOrder" -> 0.313561, "Exponentiated" -> 0.313561|> *)
```

The pair weight tells whether such a sum means anything: it must be small. On
this lattice it is 0.003 at `beta = 2.5`, but 14 at `beta = 1.5` and 1400 at
`beta = 1`. There the monopoles are not dilute, and a sum over sectors with a
single pair, whether nearest pairs or all pairs, is not an approximation to
the Villain model. Where the pair weight is small, the estimates agree with
the sum over all monopole configurations on small lattices: on 3 x 3 x 3 at
`beta = 1.8` the error goes from 3e-5 without monopoles to 2e-7.

**'t Hooft operators and the duality.** In the modified Villain theory the
't Hooft operator of an integer cochain `n` replaces the condition `dn = 0` by
the monopoles `dn` of this `n` (its Dirac sheet), and its expectation value is
the weight of the sector. `VillainTHooftExpectation[beta, s, n, dims]` gives it
together with the Wilson operator of `s`. `VillainDualCochain[c, dims]` is the
Hodge dual of a cochain on the periodic lattice, fixed so that the integral of
the cup product of `a` with the dual of `c` is the sum of `a c`. The exact
duality then holds with the operators:

```wolfram
dims = {2, 2, 3}; s = RectangleSurface[{1, 1}, {2, 2}, dims];
n = PeriodicCochain[2, dims, <|{{0, 0, 1}, {1, 2}} -> 1, {{1, 0, 0}, {1, 3}} -> -1|>];
N[VillainTHooftExpectation[1/2, s, n, dims], 12]     (* 0.000455872617311 + 0.000219536681906 I *)
N[VillainTHooftExpectation[VillainDualCoupling[1/2],
    VillainDualCochain[n, dims], -VillainDualCochain[s, dims], dims], 12]     (* the same *)
```

The Wilson operator of `s` at `beta` is the 't Hooft operator of the dual of
`s` in the dual theory at `1 / (4 Pi^2 beta)`, and conversely. This holds for
integer `s` and `n`. A Wilson operator of a charge that is not an integer
depends on its surface, and then the two sides differ by the phase
`Exp[-2 Pi I <s, n>]`. In four dimensions at the self-dual coupling
`1 / (2 Pi)` the 't Hooft loop equals the Wilson loop of the same shape
(0.013555 for the 2 x 2 loop on 8^4, with `Method -> "Fourier"`).

**The theta term.** On a lattice with four directions the theta term
`(theta / (8 Pi^2)) F cup F` of the modified Villain theory sums to `theta`
times the Pfaffian of the fluxes of `n`, because `dn = 0`. So `theta` is seen
only by the flux sectors. `VillainThetaFactor[beta, theta, dims]` gives
`Z(beta, theta) / Z(beta, 0)`, and `VillainThetaExpectation[beta, theta, s, dims]`
the expectation value of a Wilson operator.

```wolfram
VillainThetaFactor[0.1, Pi, {8, 8, 8, 8}]     (* 0.742615 *)
VillainThetaDualCoupling[0.2, 1.5]            (* {0.12224, -0.916798} *)
```

With `tau = theta / (2 Pi) + 2 Pi I beta`, the partition function times
`(2 Pi beta)^(3 V / 2)` does not change under `tau -> tau + 1` and
`tau -> -1 / tau`, on every periodic lattice with four directions (`V` is the
number of sites). The dependence on `theta` is an effect of the finite torus:
on a lattice with equal sides the factor does not depend on the side length,
and at `beta = 1` it is 1 within rounding.

**'t Hooft operators with the theta term.** With monopoles the theta term is
no longer seen by the flux sectors only: it couples the connection to the
monopole current. `VillainDyonExpectation[beta, theta, s, n, dims]` gives the
expectation value of the Wilson operator of `s` together with the 't Hooft
operator of `n`. The monopoles carry the electric charge `theta / (2 Pi)` (the
Witten effect): on the lattice it is the Wilson operator of the surface
`-(theta / (2 Pi)) VillainWittenSurface[n, dims]`, with half of the charge on
each of two copies of the dual of `n`.

```wolfram
dims = {4, 4, 4, 4}; loop = VillainDualCochain[RectangleSurface[{1, 2}, {2, 2}, dims], dims];
Table[Re[VillainDyonExpectation[0.3, theta, loop, dims]], {theta, {0, Pi, 2 Pi}}]
(* {0.000304402, 0.000231142, 0.000101418} *)
```

The shift `theta -> theta + 2 Pi` is exact: the value at `(s, n)` becomes
`(-1)^(sum of n cup n)` times the value at `(s - VillainWittenSurface[n, dims], n)`.
The transformation `tau -> -1 / tau` with operators at nonzero `theta` is not
checked, and with this theta term it is not expected to hold in the form of the
duality above (arXiv:2201.09468 constructs a theta term that keeps it).

**Comparison with Xu and Chen.** As a first step towards the non-abelian
constructions of J.-Y. Chen, formulas of the lattice Chern-Simons-Maxwell
theory of Xu and Chen (arXiv:2410.11034, published as JHEP 08 (2025) 062, and
arXiv:2601.04318) are turned into tests.
`TorusReidemeisterTorsion[{2, 2, 3}]` is 1 (their Eq. (5.12)), from
`CoboundaryPseudoDeterminant[k, dims]`, which is `(V tau)^Binomial[d - 1, k]`.
`GaussMilgramSum[ChernSimonsAnyons[k]]` is `Sqrt[k] Exp[2 Pi I / 8]` at even
levels and 0 at odd levels.

`ChernSimonsMaxwellLogPartitionFunction[beta, k, {L1, L2, L3}]` is the
logarithm of the partition function of their theory on the three-torus
(`beta = 1 / e^2`), from their Eq. (5.10) in momentum space, and the
ground state degeneracy can be read from it:

```wolfram
Table[ChernSimonsMaxwellDegeneracy[1., k, {3, 3}, 32], {k, {2, 4, 6}}]     (* {2.00068, 4., 6.} *)
```

This is `Z(L)^(L + 1) / Z(L + 1)^L`, which tends to `Abs[k]` with corrections
that decay with the length `L`. At odd levels the theory has the fermionic
sign of J.-Y. Chen (arXiv:1902.06756), which is 1 on the only flux class that
contributes: the formula is the same, and the degeneracy is 3.00001 for
`k = 3` in this example. The framing anomaly is not compared yet.

`ChernSimonsMaxwellInversePropagator[beta, k, q]` is
`G(q) = lam(q) + m^2 (1 + Cos[q1 + q2 + q3]) / 2` with `m = k / (2 Pi beta)`: the
product of the two eigenvalues of the kernel outside the gauge direction is
`beta^2 lam(q) G(q)` (Section 3 of the paper in Euclidean signature). The
partition function is then `Abs[k]` divided by the product over all momenta of
`2 Pi beta Sqrt[G(q)]`, which is positive, and the factor of `q = 0` is the
origin of the degeneracy. Along an axis the Fourier transform of `1 / G` is
exactly `rho^Abs[r] / (2 m)` with `rho = (2 - m) / (2 + m)`
(`ChernSimonsMaxwellDecayFactor`): the sign alternates for `m > 2`, and `rho`
is 0 at `beta / k = 1 / (4 Pi)`.

`ChernSimonsMaxwellEdgeMode[beta, k, qx]` is the chiral edge mode on the half
space with vanishing field strength on the boundary plane (Section 4 of the
paper): the pair `{z1, z3}` of the factors per lattice step along the
boundary and into the bulk, with `Abs[z3] < 1`. It is the solution of the
third column of the kernel continued to complex momenta, and it agrees with
Eqs. (6.20)-(6.22) of the paper. Around `qx = 0` it is
`z1 = Exp[2 Sign[k] ArcSinh[Sin[qx / 2]]]`: after the rotation to real time, a
mode with a linear dispersion that moves in one direction only, given by the
sign of `k`. At `qx = 0` the factor `z3` is the `rho` above.

`ChernSimonsMaxwellEdgePhase[beta, k, T, qx]` is the contribution of this mode
to the phase of the square of the partition function when the identification
of the time direction (`T` sites) is shifted by one site along the boundary
(Eq. (6.23) of the paper). Summed over the momenta of a boundary of `L` sites
and compared between a low and a high temperature, the part that is not
proportional to `L` is `(1/12) (2 Pi / L) Sign[k]` (0.99995 to 1.00000 of it in
`reference/csanomaly_reference.py`): the gravitational anomaly
`2 Pi Sign[k] / (24 L)`, the chiral central charge `Sign[k]`. This is the
contribution of the edge mode. The bulk modes do not contribute: for real
momenta the two zeros of `G` in `z = Exp[I q]` of the time direction are `z1`
(`ChernSimonsMaxwellBulkRoot`, `Abs[z1] < 1`) and `1 / Conjugate[z1]`, and the
phases of such a pair add up to `qx` times the shift for every `T`. Which
momenta into the bulk occur on the half space, and the overall sign of
Eq. (6.24) of the paper, are not computed here.

**SO(3) lattice gauge fields** (``Operadica`NonAbelian` ``). `SO3CenterFlux[links, dims]` is the first step
beyond U(1): the 2-cochain `z` with values in Z_2 of an SO(3) lattice gauge
field, from the discrete second Stiefel-Whitney class of Shiozaki and Chen
(arXiv:2412.18796) for `r = 3`. Each link is lifted to the element of SU(2)
with positive trace (`SO3SpinLift`), and `z` is 1 on the plaquettes where the
product of the lifts has a negative trace. For rotations about one axis it is
the integer of the Villain form mod 2; a gauge transformation changes it by a
coboundary; its sum over a two-torus is the 't Hooft flux; and in three
dimensions the cubes where its coboundary is odd are the Z_2 monopoles.
`SUNCenterFlux[links, n, dims]` is the same for PSU(n) = SU(n) / Z_n, with
values in Z_n: the links are lifted to the elements of SU(n) whose traces have
their arguments between `-Pi / n` and `Pi / n`, and `z` is the sector of the
trace of the product around the plaquette. For `n = 2` it agrees with
`SO3CenterFlux`. `PinLift[w]` is the lift of an element of O(r) to Pin+(r) of
Shiozaki and Chen for any `r`, computed without a logarithm as the normalized
sum over the subsets `I` of `gamma'_I gamma_I^-1`, and
`StiefelWhitneyFlux[links, dims]` gives the two cochains `s` and `z` of an
O(r) lattice gauge field. For sums of real line bundles on the two-torus the
sum of `z` follows the Whitney sum formula: 1 for the sum of the two Moebius
bundles along the two directions, 0 for twice the same bundle. Weights with
`z` as a dynamical variable are not implemented.

`PlaquetteAngle[links, dims]` is the 2-cochain `2 ArcSin[Sqrt[r - Tr[W]] / 2]`
of the plaquette holonomies `W` of an O(r) lattice gauge field: the angle of
rotation for `r = 2` and `r = 3`, and an upper bound for the length of the
rotation in general. `StiefelWhitneyAdmissibleQ[links, dims]` is True if it is
smaller than `Pi / 3` on every plaquette, that is, if `Tr[W] > r - 1`. Then `s`
and `z` are closed mod 2, and there are no Z_2 monopoles. The paper of Shiozaki
and Chen assumes a sufficiently fine lattice and gives no bound; this one is
derived here. The six lifted loops of a cube multiply to 1 in Pin+(r), and -1
is at the distance `2 Pi` from 1 in Spin(r), so a cube whose six angles add up
to less than `2 Pi` has no monopole. For rotations about one axis it is the
bound of `VillainAdmissibleQ`. For one cube it cannot be improved: there are
fields with a monopole on a cube whose six angles add up to exactly `2 Pi`.

```wolfram
(* a U(1) field around one cube of a 3 x 3 x 3 lattice, as rotations in SO(3) after a gauge transformation *)
CenterMonopoles[SO3CenterFlux[links, {3, 3, 3}], 2, {3, 3, 3}]
(* {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1}: the six angles of the cube at {1, 1, 1} add up to 2 Pi *)
```

`CenterMonopoles[z, n, dims]` lists the cubes where the coboundary of `z` is not
0 mod `n`, and `BocksteinCochain[z, n, dims]` is `(coboundary of Z) / n` for the
lift `Z` of `z` with the values 0, ..., n - 1. For `n = 2` and no monopoles it
is the cochain of the third integral Stiefel-Whitney class of the paper
(Sec. II D). On the periodic lattice this cochain is always the coboundary of
an integer cochain, so it gives no new invariant there. The bound is checked on
random fields and by a search on one cube in the Python reference. The
derivation has not been compared with the literature, and the bound is
sufficient, not necessary.

`WhitneySumLift[w, wp]` is the lift `u(w) u'(wp)` in Pin+(r + rp) of a direct
sum (Sec. II C of the paper), and `LiftedFlux[lifts, dims]` is the 2-cochain of
link variables that are already lifted. With these lifts the Whitney sum
formula holds for the cochains themselves, mod 2 and on every plaquette of the
cubic lattice (Eq. (23) of the paper, there on triangles):

```wolfram
{s1, z1} = StiefelWhitneyFlux[links1, dims];
{s2, z2} = StiefelWhitneyFlux[links2, dims];
lifts = Association[KeyValueMap[Function[{key, w}, key -> WhitneySumLift[w, Lookup[links2, Key[key]]]], links1]];
CochainEqualQ[LiftedFlux[lifts, dims], z1 + z2 + Cup[s2, s1], dims, Modulus -> 2]     (* True *)
```

With the two fields in the other order the cochain is `z1 + z2 + Cup[s1, s2]`.
The two lifts differ by the sign `(-1)^(s1 s2)` on each link (Eq. (21)), and
this product on the links is the cup-1 product of `s1` and `s2`, so the two
cochains differ by the coboundary of `HigherCup[1][s1, s2]`. The paper notes
that this lift depends on the branching structure (footnote 7); for cochains
this is the statement that the cup product is commutative only up to the cup-1
product. The equalities need closed `s1` and `s2`, and no condition on the
size of the plaquettes.

`SimplexStiefelWhitneyFlux[links]` and `SimplexLiftedFlux[lifts]` give the same
cochains on a simplicial complex with ordered vertices (a branching structure),
as in the paper: `links` is an association from the edges `{i, j}`, `i < j`, to
orthogonal matrices, and the cochains are evaluated with `SimplexValue` of the
Simplicial layer. Eq. (23) holds there on every triangle, with the cup product
on simplices. The cochain `z` of one field does not depend on the order of the
vertices (with the transpose on the edges whose order is reversed), because
`PinLift` of the transpose is the inverse. The cochain of the lifts
`WhitneySumLift` does depend on it: it changes by the sum of `s1 s2` over the
reversed edges of the triangle, mod 2. A plaquette of the cubic lattice, cut by
a diagonal with the product of the lifts of two of its links on it, has `z`
equal to the sum of the values on the two triangles. These are checked on the
complex with all the simplices on five vertices and on single plaquettes. This
complex is one 4-simplex, so all the classes are trivial there. On a
tetrahedron there is no Z_2 monopole when the angles
`2 ArcSin[Sqrt[r - Tr[W]] / 2]` of its four faces add up to less than `2 Pi`,
by the same argument as for the cube; this is checked on random fields in the
Python reference only.

On a triangulated closed surface the classes of `s` and `z` can be compared
with the topology of the bundle. Every 2-cochain is closed there, and its class
with Z_2 coefficients is its sum over all the triangles, mod 2. The tests take
the projective plane with 6 vertices and the torus with 7 vertices, and sums of
real line bundles on them: for closed 1-cochains `s1, ..., sr` with the values
0 and 1, the links are
`g_i . DiagonalMatrix[(-1)^{s1, ..., sr}] . Transpose[g_j]` with generic `g_i`
in O(r). The class of `s` is that of `s1 + ... + sr`, and the sum of `z` is the
sum of `Cup[sk, sl]` over `k < l` and over the triangles, as the Whitney sum
formula says. With the nontrivial line bundle `L` on the projective plane,
`L + L` has `w1 = 0` and `w2 != 0`: it can be oriented but is not trivial.
There is no such example on a torus, where the cup product of a class with
itself vanishes. For rotations by the angles `t` in SO(2), `z` on a triangle is
`n` mod 2 for the integer `n` with `t01 + t12 - t02 = F + 2 Pi n` and
`-Pi < F < Pi`, and on the torus the sum of `z` is the first Chern number of
the lattice field mod 2. The bundles in these checks are sums of line bundles
and SO(2) fields only; there are no new functions for them.

`BandLinks[h, r, dims]` gives the O(r) lattice gauge field of the `r` lowest
bands of a band model on the mesh `k = 2 Pi x / dims` of the Brillouin zone
torus (Sec. III of the paper). Here `h[k]` is a real symmetric matrix. The
frames of the lowest eigenvectors at neighboring points have the overlap
`Transpose[phi1] . phi2`, and `OverlapLink[phi1, phi2]` normalizes it to an
orthogonal matrix with the singular value decomposition (Eq. (4)); this is the
element `w` of O(r) with the largest `Tr[Transpose[w] . overlap]`. The frames
are `OccupiedFrame[h[k], r, trial]`, fixed by trial vectors, so that the
cochains do not depend on the choice of the eigenvectors that `Eigensystem`
makes; other trial vectors are a gauge transformation. The sum of `z` over the
plaquettes mod 2 is the second Stiefel-Whitney number of the bands:

```wolfram
sx = KroneckerProduct[PauliMatrix[1], IdentityMatrix[2]];
sy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]];
sz = KroneckerProduct[PauliMatrix[3], IdentityMatrix[2]];
h[m_] := Function[k, Sin[k[[1]]] sx + Sin[k[[2]]] sy + (m - Cos[k[[1]]] - Cos[k[[2]]]) sz];
{s, z} = StiefelWhitneyFlux[BandLinks[h[1.], 2, {6, 6}], {6, 6}];
Mod[Total[Flatten[Table[CochainValue[z, {i, j}, {1, 2}], {i, 0, 5}, {j, 0, 5}]]], 2]     (* 1 *)
```

The numbers of Eqs. (28) and (31) of the paper are reproduced on the meshes
4 x 4, 6 x 6, 8 x 8 and 12 x 12: 1 for `0 < |m| < 2` in the model above
(Eq. (27)), and
the product of the two first classes for the direct sum of two models with a
Moebius band (the Whitney sum formula). For the model above the number is also
the Chern number of a two-band model mod 2, which the Python reference computes
from U(1) links without a lift. On the 3 x 3 mesh some values of `m` give
another number or none. The paper does not say how fine the mesh has to be; for
its models the condition is given below.

The same functions give the cochains of a bundle that is the image of a
projector `p` at every vertex of a triangulated surface: the frames are
`OccupiedFrame[-p, r, trial]`, the links are `OverlapLink` of the frames on the
edges, and `SimplexStiefelWhitneyFlux` gives `s` and `z`. Such bundles do not
have to be sums of line bundles. On the icosahedron, the tangent bundle of the
sphere (the planes orthogonal to the position vector) has the sum of `z` equal
to 0; after the frames are oriented the links are rotations, and their field
strengths on the triangles add up to `2 Pi` times 2, the Euler number, up to
the sign of the orientation. The image of `(1 + p.sigma) / 2`, the spin-1/2
states as a real bundle of rank 2, has the sum 1, which is its Chern number
mod 2, and with a trivial line added it is the SO(3) bundle on the sphere that
is not trivial. On the projective plane with 6 vertices, the planes `E`
orthogonal to the lines of the tautological bundle `L` have `w1 != 0` and the
sum of `z` equal to 1; the total class `1 + a + a^2` of `E` is not a product
of the classes of two line bundles. The tangent bundle, the tensor product of
`L` and `E`, has the sum 1, the Euler number mod 2. For `E + L`, which is
trivial, the lifts of the direct sum give `z` of `E` plus `Cup[s of L, s of E]`
on every triangle, with the sum 0. The triangulation has to be fine enough: on
the tetrahedron `s` of the tangent bundle is not closed, and on the octahedron
there are no links, because two neighboring planes are orthogonal in one
direction. A general condition is not known here. There are no new functions
for these checks.

For these two bundles on the sphere the links are parallel transports. Between
two points at an angle below `Pi / 2`, the link of the tangent bundle is the
parallel transport of the sphere along the arc of the great circle, written in
the two frames; above `Pi / 2` it is the transport times a reflection. This is
why coarse triangulations fail: `s` is closed only if every triangle has an
even number of such edges. The link of the spin-1/2 states is the parallel
transport of the Berry connection for every angle below `Pi`. So the angle of
the rotation `w01 . w12 . Inverse[w02]` of a triangle is its solid angle for
the tangent bundle and half of it for the spin-1/2 states, and the sums over a
triangulated sphere are `4 Pi` and `2 Pi`: the Euler number 2 and the Chern
number 1. These are known facts, and for the spin-1/2 states Sec. IV of the
paper describes the link as the geodesic interpolation on the sphere. The
tests check them on four points and on an icosahedron with moved vertices, and
the Python reference on the convex hulls of random points. Among those, all
310 hulls of 6 to 12 points and 15 of the 20 hulls of 30 points have an edge
above `Pi / 2`.

For the model of Eq. (27) the other values on a coarse mesh can be explained.
On the eigenspaces of `1 x sy` it is a two-band model `d . sigma`, the links
are parallel transports on the Bloch sphere, and the phase of a plaquette of
U(1) links is half the solid angle of the geodesic quadrilateral of its four
corners. The Chern number of the mesh, whose parity is the sum of `z`, can
change only where the gap closes at a point of the mesh, where the states at
two neighboring points are orthogonal, or where the phase of a plaquette is
`Pi`. With `c = Cos[Pi / L]` and `L` odd this happens at `m = -2 c`, `1 - c`
and `2` and nowhere else, so that the sum of `z` is 0 in place of 1 for
`-2 < m < -2 c`, which is `-2 < m < -1` on the 3 x 3 mesh and
`-2 < m < -1.618` on the 5 x 5 mesh. A mesh with `L` even and at least 4
contains the four points where the gap can close, and it gives the right value
for every `m` with a gap. In the same way the sum of `s` along the cycle of
`sin k sx + (m - cos k) sz` (Eq. (29)) is 0 in place of 1 for `-1 < m < -c`
when `L` is odd. For a two-band model it is sufficient that the image of every
plaquette on the Bloch sphere lies in an open hemisphere; for Eq. (27) this
failed only where the number was wrong. The formulas were derived here. The
Chern number from U(1) links is that of Fukui, Hatsugai and Suzuki (J. Phys.
Soc. Jpn. 74 (2005) 1674, arXiv:cond-mat/0503172). There are no new functions
for these checks.

These statements were compared with the paper of Fukui, Hatsugai and Suzuki
and with its sequel (arXiv:cond-mat/0507466). The two papers say that the
number can change only where the field strength of a plaquette is `Pi`, and
that a link that is not defined can be avoided by a small shift of the mesh.
The places of the changes and the sufficient condition above are not in these
two papers; other literature has not been searched. Their numbers are
reproduced: -2 for the middle band of their 3 x 3 Hamiltonian with the flux
1/3, and with the next nearest neighbor hopping `t'` on the 15 x 45 mesh, -2 at
`t' = 0.267` and 1 at `t' = 0.268`. In that model the gap closes at
`t' = 2 - Sqrt[3]` (found numerically) at three momenta that belong to every
mesh of the papers, and the number changes exactly there for every mesh size.
On a mesh shifted by half a plaquette it changes at two other values, with -1
in between (from 0.259 to 0.279 for the 9 x 27 mesh). In the same way the model
of Eq. (27) on a shifted mesh with `L` even gives 0 in place of 1 for
`2 Cos[Pi / L] < |m| < 2`: what matters is whether the mesh contains the
momenta where the gap closes. Where the gap closes at a momentum that is not on
the mesh, the mesh still has links, and all its field strengths are below `Pi`.
In Operadica the number is minus the flux of `VillainFromLinks` of the link
angles, `-THooftFlux[VillainFlux[A], dims][[1, 2]]`, and for real frames the
link of Eq. (16) of the first paper is `(-1)^s`.

**SU(2) lattice gauge fields: the interpolation into the plaquettes and the
cubes** (``Operadica`NonAbelian` ``). For the gauge group SU(2) itself, Zhang
and Chen (arXiv:2411.07195) make the construction of J.-Y. Chen
(arXiv:2406.06673) explicit: beside the links there are a sign and a unit vector
on every plaquette, a phase on every cube and an integer on every hypercube. The
weight of a cube is centered at a saddle point of its phase, and the sum of the
saddle points over the cubes of a hypercube mod 2 Pi (Eq. (49) of the paper) is
an integral over Wilson lines of the field interpolated into the cubes. The
functions of the interpolation (Sec. 3.1 and Eqs. (45)-(48) of the paper) are
here; the integral follows below. `SU2PlaquetteInterpolation[u, y]` is the first
way of interpolating the holonomy `u` of a plaquette, `u^y` on the geodesic from
1 (Eq. (23)), and with a unit vector `k` as the third argument it is the second
way, from 1 to -1 in the direction `k` and then from -1 to `u` (Eq. (24)). A
field is given by two associations: the links, from `{x, mu}` to the Wilson line
from `x + mu` to `x`, and the vectors `k` of the plaquettes `{x, {a, b}}` that
are interpolated in the second way. `SU2CubeHolonomy` is the loop `u_c` around
the section of a cube at a height (Eq. (28)), and `SU2CubeInterpolation` is its
interpolation `h` into the section, one of four functions by the ways of the
bottom and the top of the cube (Eqs. (34)-(44)); `SU2DirectionInterpolation` is
the vector between two vectors that these use (Eqs. (36), (37)). `SU2CubeLine`
is the Wilson line `R` in a cube (Eqs. (45), (46)), and `SU2HypercubeLine` is
the line `T` for a point on the boundary of a cube of a hypercube (Eq. (48)):

```wolfram
links = Association[Flatten[Table[{x, mu} -> IdentityMatrix[2], {x, Tuples[{0, 1}, 4]}, {mu, 4}]]];
SU2CubeHolonomy[links, <|{{0, 0, 0, 0}, {3, 4}} -> {0, 0, 1}|>, {2, 2, 2, 2}, {{0, 0, 0, 0}, {1, 3, 4}}, 0.3]
(* the diagonal matrix with the entries -0.309 + 0.951 I and -0.309 - 0.951 I:
   all links are 1, and one plaquette of the cube is interpolated in the
   second way, along Exp[2 Pi I y sigma_3] from 1 to -1; at y = 0.8 the result
   is $Failed, because the second way is not defined for the holonomy 1 *)
SU2HypercubeLine[links, <||>, {2, 2, 2, 2}, {{0, 0, 0, 0}, {1, 2, 3, 4}}, {3, 1}, {0.3, 0.6}]
(* the unit matrix: T at the point with the coordinates 0.3 and 0.6 in the
   directions 2 and 4, on the face of the cube {x + 1, {2, 3, 4}} where the
   coordinate in the direction 3 is that of x + 3 *)
```

The paper states the properties that these functions must have, and they were
checked for random elements of SU(2) and for a field on 2^4 whose links are far
from 1 and a third of whose plaquettes are interpolated in the second way
(`reference/su2interpolation_reference.py`; the predictions were written first):
the end values and the conjugation under a gauge transformation of the paths in
a plaquette (Eqs. (21), (26), (42)) and of the four functions `h` (Eqs.
(29)-(31), (33)), the gauge transformation of `R` (Eq. (52)), and the agreement
of the values of `T` on two faces of the cube on each of the 12 edges, with
which `T` maps the boundary of the cube, a sphere, continuously to SU(2). All of
them hold to rounding. The vector of Eqs. (36), (37) stays on the arc between
the two vectors and is the middle of the arc at `y = 1/2`, but its angle from
the first vector is not `y` times the whole angle: for two vectors 2 rad apart
it is 0.214 of the whole angle at `y = 1/4`, and for 3 rad apart 0.043 (the
prediction was a difference of a few percent from a quarter; the paper does not
say that the angle is proportional to `y`). `h` is continuous, with kinks at
`yb = 1/2` and at `yc = 1/2`. These checks rest on the reading of the figures of
the paper, the numbering of the vertices and the sense of the loops, which was
not confirmed with the authors. A reading with every loop in the other sense
would probably not be found by them (this was not tried); the comparison with
the continuum below tells it apart. The paper has no numbers to compare with.

**SU(2) lattice gauge fields: the saddle point of the Chern-Simons phase around
a hypercube** (``Operadica`NonAbelian` ``).
`SU2SaddleTerms[links, directions, dims, {x, {d1, d2, d3, d4}}, size]` gives the
two terms of the right-hand side of Eq. (49) of Zhang and Chen
(arXiv:2411.07195) by numerical integration, and `SU2SaddlePhase` gives their
sum in (-Pi, Pi]. The first term is -1/Pi times the oriented volume of the unit
3-sphere SU(2) that the image under `T` of the boundary of a cube encloses, so
it is defined mod 2 Pi; it is computed as a sum over the six faces (the formula
of the paper with a diagonalization of `T`, Eq. (51), is not implemented). The
second term is an integral over two faces of the cube of the lines `R` and their
derivatives. Every face is cut into `size` x `size` cells of the same size, with
`size` even:

```wolfram
links = Association[Flatten[Table[
  With[{a = (0.25 Sin[1.7 mu + 2.3 Range[4]]) . x},
    {x, mu} -> {{Cos[a] + I Sin[a], 0}, {0, Cos[a] - I Sin[a]}}],
  {x, Tuples[{0, 1}, 4]}, {mu, 4}]]];
SU2SaddleTerms[links, <||>, {2, 2, 2, 2}, {{0, 0, 0, 0}, {1, 2, 3, 4}}, 8]
(* {0, 0.0169992} to rounding: the links are Exp[I a sigma_3] and the
   plaquette angles f are the same everywhere; then the first term is 0 and
   the second goes to (f12 f34 - f13 f24 + f14 f23) / Pi = 0.0169969 as size
   grows, which is 2 Pi times the density (1 / 4 Pi^2) f ^ f *)
```

What was checked (`reference/su2saddle_reference.py`; the predictions were
written first). The limit in the example was derived by hand before computing,
and the difference from it falls as `1/size^2`. Each term is unchanged by a
gauge transformation, to rounding at a fixed `size`, and the first term does not
depend on the base point of the volume, up to a difference that falls as
`1/size^2`. On the periodic lattice 2^4 the sum over the 16 hypercubes must be 0
mod 2 Pi (Eq. (53)): with all plaquettes interpolated in the first way and link
angles up to 1.6 it is -0.073, -0.016, -0.004 at `size = 16, 32, 64`, while the
sums of the two terms are -0.98 and +0.97. For one small hypercube of side `a`
in a smooth non-abelian field `A`, with the links `P exp(i int A)`, the ratio of
the result to `(1 / 4 Pi) int tr(F ^ F)` is 1.114, 1.051, 1.024 at
`a = 0.1, 0.05, 0.025` (the prediction was a difference from 1 of the order
`a^2`; it is of the order `a`), and the ratio to the integral for the field `-A`
is -3.13, -2.46, -2.23. Reading every product of the paper in the other order
amounts to transposing the links and changing the sign of the first term (an
argument made here), and that result goes to the integral for `-A`. So this
comparison tells the two readings apart; the two integrals differ in the sign of
the term with the commutator, not by an overall sign.

With equal intervals the sum over the lattice could not be followed to its limit
with plaquettes interpolated in the second way or for rough fields. For one link
multiplied by -1 and the six plaquettes around it interpolated in the second
way, the sum at `size = 16, 32, 64` is -0.165, -0.055, -0.006 for link angles up
to 1.0; for angles up to 1.3 the sum at `size = 16, 32, 64, 128`
is -0.277, +0.153, +0.192, +0.034. For the field of the checks of the
interpolation above, the sum at `size = 16, 32, 64` is +0.117, +0.162, +0.043,
and for link angles up to 2.4 with all plaquettes in the first way the sum at
`size = 16, 32, 64, 128` is +0.640, +0.547, +0.282, +0.055. The tests of these
two functions in the Wolfram Language fix the values and the gauge invariance at
`size = 4` and 8, not the convergence.

**SU(2) lattice gauge fields: grids that follow the field, and the
extrapolation** (``Operadica`NonAbelian` ``). The two sums use only the values
at the corners of the cells, and both integrands are 2-forms on a face. So the
last argument of `SU2SaddleTerms` and of `SU2SaddlePhase` can also be three
lists of coordinates `{g2, g3, g4}`, one for each of the directions `d2`, `d3`,
`d4`, each from 0 to 1, increasing, and with 1/2 in it.
`SU2SaddleGrid[links, directions, dims, {x, {d1, d2, d3, d4}}, size]` gives
lists that follow the field: it starts from the equal intervals and moves the
points two times, so that the intervals carry equal shares of a weight, which is
the largest change of the lines `T` and `R` over an interval plus a share for
its length.
`SU2SaddleExtrapolation[links, directions, dims, {x, {d1, d2, d3, d4}}, size]`
gives three pairs of terms: on those lists, on the lists with the middle of
every interval added, and the extrapolation `(4 fine - coarse) / 3`, which
removes the leading error of the sums (they are of the second order):

```wolfram
(* with the links of the example above the lists stay the equal intervals *)
SU2SaddleGrid[links, <||>, {2, 2, 2, 2}, {{0, 0, 0, 0}, {1, 2, 3, 4}}, 4]
(* three times {0., 0.25, 0.5, 0.75, 1.}, to rounding *)
SU2SaddleExtrapolation[links, <||>, {2, 2, 2, 2}, {{0, 0, 0, 0}, {1, 2, 3, 4}}, 4]
(* {{0, 0.0170062}, {0, 0.0169992}, {0, 0.0169969}} to rounding: on 4 and
   on 8 intervals, and extrapolated; the closed form is 0.0169969 *)
```

What was found (`reference/su2grid_reference.py`; the predictions were written
first, but the extrapolation was added after the first results). The lists, and
the terms on them, do not change under a gauge transformation. With plaquettes
interpolated in the second way, a grid that follows the field does not help by
itself: such a plaquette goes through half a circle while its coordinate goes
from 0 to 1/2, so the lines turn fast on the whole face and not in a narrow
region, and it is the extrapolation that helps (this was not expected). For
rough fields in the first way the lines turn fast in narrow regions, and there
the grid helps: for link angles up to 2.4 the sum over the lattice from 32
intervals is +0.547 with equal intervals and +0.014 on the grid. With both, the
sum over the 16 hypercubes, extrapolated from 32 intervals and their refinement
to 64, is -0.0009, -0.0104, +0.0004 for one link multiplied by -1 with link
angles up to 1.0, 1.3, 1.6; it is -0.0071 for the field of the checks of the
interpolation, where a third of the plaquettes are in the second way and all
four combinations of the two ways on the bottom and the top of a cube occur; and
it is +0.0015 and -0.0005 for link angles up to 2.4 and 2.0 in the first way.
From 64 intervals the two slowest give -0.0005 and -0.0011. So Eq. (53) holds
within these numbers also with plaquettes interpolated in the second way. Eq.
(53) is not one of the formulas that were implemented, so this checks the
reading of the formulas of the second way (Eq. (24) and those of Eqs. (34)-(44)
with a plaquette in the second way) from another side.

Limits. The extrapolation means something only when the two grids already give
close values: from 16 intervals it is off by 0.22 for one of the fields, and
with the second way 4 intervals are too few. The tests in the Wolfram Language
use 4 and 8 intervals; they fix values and the gauge invariance, not the
convergence, which is in the reference with the argument `long`. No error
estimate is returned beyond the three pairs. The number of rounds and the form
of the weight were not tuned. Only the six fields named above were tried, on one
lattice 2^4, and the plaquettes of the second way were placed in two ways only:
around one link, and by a rule on a third of the plaquettes. The paper has no
numbers for Eq. (49), and the reading of its figures was not confirmed with the
authors. Not done: the function `|nu_c|` (Eqs. (54)-(57)), the weights and the
integers on the hypercubes, the comparison with the construction of Luescher,
and SU(N) for `N >= 3`.

**SU(2) lattice gauge fields: the charge at the saddle point**
(``Operadica`NonAbelian` ``). In the path integral of Zhang and Chen a hypercube
has `q = (d alpha) / (2 Pi) + s` with an integer `s`, and the charge is the sum
of `q` over the hypercubes (Eqs. (7), (8) of the paper). At the saddle point `s`
makes `|q|` smallest, so that `q` is the phase of Eq. (49) in (-Pi, Pi] over
`2 Pi`. `SU2SaddleCharge[links, directions, dims, size]` is the sum of
`SU2SaddlePhase` over all hypercubes of a periodic lattice with four dimensions,
over `2 Pi`: a real number, not rounded, that goes to an integer as `size`
grows. With `True` as a fifth argument every hypercube is extrapolated as in
`SU2SaddleExtrapolation`:

```wolfram
flux = Association[Flatten[Table[
  With[{a = (Pi/2) Which[mu == 1, -2 x[[1]] x[[2]], mu == 2, x[[1]],
      mu == 3, -2 x[[3]] x[[4]], True, x[[3]]]},
    {x, mu} -> {{Cos[a] + I Sin[a], 0}, {0, Cos[a] - I Sin[a]}}],
  {x, Tuples[{0, 1}, 4]}, {mu, 4}]]];
SU2SaddleCharge[flux, <||>, {2, 2, 2, 2}, 4]         (* 2.05255 *)
SU2SaddleCharge[flux, <||>, {2, 2, 2, 2}, 4, True]   (* 1.99971 *)
(* constant abelian flux on 2^4, one quantum in the plane 12 and one in the
   plane 34: the charge is 2 *)
```

It was checked on fields whose charge is known
(`reference/su2charge_reference.py`; the predictions were written first). For
constant abelian flux with `n` and `n'` quanta in the planes 12 and 34 the
charge is `2 n n'`: on 2^4 with one quantum each the result
is 2.053, 2.013, 2.003 with 4, 8, 16 equal intervals and 1.99998 extrapolated
from 8 intervals, the opposite when one flux is reversed, and 4.016 for two
quanta and one on 4^4 with 4 intervals. For the instanton of Belavin, Polyakov,
Schwarz and Tyupkin in the singular gauge, cut to a periodic lattice with its
centre at the centre of a hypercube, the sign was fixed before the lattice sum,
from the density of the continuum field. The result is +1.0034 on 4^4 with the
size 1.2 and 8 intervals (+1.000004 extrapolated), it is -1.0034 for the
anti-instanton, and it is +1.0024 on 6^4 with the size 1.5. A small instanton
falls through the lattice: on 4^4 with 8 intervals the result is below 0.01 up
to the size 0.90 and within 0.004 of 1 for the sizes 0.95, 1.00 and 1.2, because
for the smaller sizes the hypercube around the centre has `|q| > 1/2` before `s`
is chosen (the guess was a jump between 0.5 and 0.8). The result does not change
under a gauge transformation, and it stays at 1.004 when every link of the
instanton is multiplied by an element with an angle up to 0.1. This checks the
sign and the normalization of Eq. (49) by a quantity of the whole lattice.
Limits: the instanton is cut at the boundary of the lattice, without images; all
plaquettes were interpolated in the first way; other positions of the centre are
in the next paragraphs; the paper says that the construction of Luescher is this
saddle point for fields with plaquettes near 1, and that construction was not
compared; the test of `SU2SaddleCharge` in the Wolfram Language is on 2^4 with
the abelian flux.

**SU(2) lattice gauge fields: an instanton on the lattice, and where its charge
jumps** (``Operadica`NonAbelian` ``). `SU2InstantonLinks[dims, centre, rho]`
gives the links of the instanton of Belavin, Polyakov, Schwarz and Tyupkin in
the singular gauge, with the size `rho` and the centre `centre` anywhere, cut to
the periodic lattice `dims` without images, in the form that `SU2SaddleCharge`
takes; a fourth argument `-1` gives the anti-instanton. The links are in closed
form. On the axis through the centre the limit is taken: a link that holds the
centre in its inside is -1, and with the centre on a site the eight links at the
site are 1 (the field is not continuous in the centre there). The phase of one
hypercube next to the centre shows where the charge jumps:

```wolfram
dims = {4, 4, 4, 4};
phase[centre_, rho_] := SU2SaddlePhase[SU2InstantonLinks[dims, centre, rho],
  <||>, dims, {{1, 1, 1, 1}, {1, 2, 3, 4}}, 8];
phase[{3/2, 3/2, 3/2, 3/2}, 0.90]   (* -3.0457 *)
phase[{3/2, 3/2, 3/2, 3/2}, 0.95]   (*  2.8017: the phase has passed Pi *)
phase[{2, 3/2, 3/2, 3/2}, 0.70]     (* -0.8470 *)
phase[{2, 3/2, 3/2, 3/2}, 0.80]     (*  1.9678: a jump by Pi, not through Pi *)
SU2SaddleCharge[SU2InstantonLinks[dims, {3/2, 3/2, 3/2, 3/2}, 1.2],
  <||>, dims, 4]                    (*  1.01358; it goes to 1 *)
```

With the size falling from large values, where the charge at the saddle point
is 1 (all plaquettes interpolated in the first way), the charge jumps to 0 at a
size that depends on where the centre is (`reference/su2instanton_reference.py`;
the predictions were written first). With the centre at the centre of a
hypercube it jumps at 0.908: the phase of that hypercube passes Pi, that is, the
integer of the hypercube changes. With the centre at the centre of a cube, which
two hypercubes share, it jumps at 0.755: the loop of the cube at half its height
passes -1, where the interpolation into the cube is not defined (the paper asks
the factor `|nu_c|` of the cube to vanish there, Eq. (54)), and the phase of
each of the two hypercubes jumps by Pi. With the centre at the centre of a
plaquette, which four hypercubes share, it jumps at 0.558: the plaquette
passes -1, where the first way of interpolating is not defined, and each of the
four phases jumps by `Pi / 2`. This size is in closed form: the four links of
the plaquette have one axis and the angle `Pi / 2 - ArcTan[1 / (2 r)] / r` with
`r^2 = rho^2 + 1/4`, and the plaquette is -1 when four times the angle is Pi.
With the centre at the centre of a link the charge stays 1 for every size that
was tried, from 0.05 to 1.4: that link is -1. With the centre on a site the
charge is 0 for every size that was tried, from 0.2 to 2.0, and it is 1 again
when the centre is 0.1 away from the site (at the size 1.0). Between these
points, on the lines from the centre of the hypercube to them, the jump is the
passage of one hypercube through Pi, at sizes that fall from 0.908: halfway to
the centre of a cube, of a plaquette, of a link and to a site they
are 0.87, 0.84, 0.80 and 0.76. The size of the lattice does not enter: the phase
of a hypercube depends on its own links only, and they are the same on 4^4 and
on 6^4.

Two guesses failed: for the centre on a cube, a window of sizes with another
integer (there is none), and for the centre on a site, a charge that stays 1
down to small sizes. Limits: all plaquettes were interpolated in the first way,
and what the second way gives where the first is not defined is in the next
paragraphs; the field is the singular gauge cut to the lattice, without images;
the sizes 0.755 and 0.908 and the jumps by Pi and `Pi / 2` are read from the
numbers (the jumps to within 0.5 percent); on a site the value depends on taking
the eight links there as 1; the sizes at which an instanton falls through the
lattice with the construction of Luescher were not compared.

**SU(2) lattice gauge fields: the two values of the charge on the two branches
of the second way** (``Operadica`NonAbelian` ``). For the instanton with its
centre at the centre of a plaquette, the charge with every plaquette
interpolated in the first way is 0 below the size 0.558 and 1 above, and at that
size the plaquette is -1, where the first way is not defined. The plaquette is a
rotation about one axis by an angle that grows with the size from 0 through Pi
to `2 Pi`. When that plaquette alone is interpolated in the second way (from 1
to -1 along a direction `k`, then on to the plaquette; the direction goes into
the second argument of `SU2SaddlePhase`), only the four hypercubes that hold it
change:

```wolfram
dims = {4, 4, 4, 4};
links = SU2InstantonLinks[dims, {2, 2, 3/2, 3/2}, 0.6];
face = {{2, 2, 1, 1}, {3, 4}};
cell = {{1, 1, 1, 1}, {1, 2, 3, 4}};
SU2SaddlePhase[links, <||>, dims, cell, 8]                    (*  1.3575 *)
SU2SaddlePhase[links, <|face -> {0, 0, 1}|>, dims, cell, 8]   (* -0.2451 *)
SU2SaddlePhase[links, <|face -> {0, 0, -1}|>, dims, cell, 8]  (*  1.4049 *)
(* with more intervals: 1.3388, -0.2319, 1.3387; the last two differ by
   Pi / 2 *)
```

With `k` along the axis about which the plaquette turns for small sizes
(`{0, 0, 1}` here) the charge is 0 at every size that was tried, from 0.1
to 1.6: the value that the first way gives below 0.558 goes on through that
size. With the opposite direction the charge is 1 at every size that was tried:
the value of the first way above 0.558 goes on down to small sizes. At the size
where the plaquette is -1 the first way has no result and the second way has
both. The sum of the phases of the four hypercubes is larger by `2 Pi` on the
second branch (to 4 parts in 100000), and with the plaquette in the plane of the
directions 3 and 4 each phase is larger by `Pi / 2`. The same charges come out
with the plaquette in each of the six planes; in three of them the plaquette is
the bottom or the top of cubes, whose interpolation is then of the mixed kinds
of the paper. For a direction at an angle from the first one the charge is 0 up
to an angle and 1 beyond it, between 145 and 150 degrees at the size 0.5 and
between 135 and 140 at 0.6, and the jump is the passage of one hypercube through
Pi (`reference/su2secondway_reference.py`; the predictions were written first,
and the guess that this jump is at a place where the interpolation into a cube
is not defined failed). So the charge at the saddle point depends on the
variables of the plaquettes as well as on the links. In the paper the weight of
a plaquette is zero for the second way at 1 and for the first way at -1 (Eq.
(14)); the plaquette here is near 1 for small and for large sizes, so the first
way, with the charges 0 and 1, is favoured at the two ends, and both branches of
the second way matter near the size 0.558. No weights were put in here.

The phase around the place where the loop of a cube is -1 (all plaquettes in the
first way). With the centre at `{c1, 3/2, 3/2, 3/2}` the loop of the cube
between the hypercubes `{1, 1, 1, 1}` and `{2, 1, 1, 1}` is -1 at the
size 0.7551 and `c1 = 2`. Once around that point, in the plane of the size and
`c1`, the phase of the first hypercube changes by `-2 Pi` and that of the second
by `2 Pi`, and `2 + tr u_c`, the smallest over the height of the cube, grows
with the square of the distance from the point (the ratio is 3.94 and 3.99 when
the distance doubles). The paper asks the factor `|nu_c|` of the cube to vanish
where the interpolation is not defined (Eq. (54)), and says that the detailed
form of the weights does not follow from fundamental considerations and is to be
optimized numerically. A reading of these numbers, not a check: a function
`nu_c` with the phase of the cube has a zero with a winding phase there, so if
it is to be smooth, `|nu_c|` vanishes in proportion to the distance, as
`Sqrt[2 + tr u_c]` does and `2 + tr u_c` does not. Limits: only one plaquette
was interpolated in the second way, and the places where the interpolation into
a cube with such faces is not defined (Eqs. (55)-(57)) are in the next
paragraphs; the 252 other hypercubes are taken with 8 intervals; the winding was
looked at around one point in one plane.

**SU(2) lattice gauge fields: the places where the interpolation into a cube is
not defined** (``Operadica`NonAbelian` ``). For each of the four kinds of a cube
(its bottom and its top face interpolated in the first or in the second way) the
paper lists where the function that interpolates into the cube is not defined,
and asks the factor `|nu_c|` of the cube to vanish there (Eqs. (54)-(57)): where
the loop of the cube `u_c` is -1 or 1 at some height, depending on the kind, or
where the direction of a face is opposite to another direction. Here each item
was met on purpose, on a 2^4 lattice: one link of a cube is changed until the
loop of the cube is -1 or 1 at a quarter or at three quarters of its height, and
the phase of Eq. (49) of the two hypercubes that share the cube is followed once
around that place, on a small circle of fields; for the directions, on a circle
of directions (`reference/su2singular_reference.py`; the predictions were
written first).

| bottom, top | `u_c = -1` at 1/4 | `u_c = -1` at 3/4 | `u_c = 1` at 1/4 | `u_c = 1` at 3/4 | opposite direction |
|---|---|---|---|---|---|
| first, first | once | once | none | none | |
| second, second | none | none | once | once | once |
| second, first | none | once | once | none (in the list) | once |
| first, second | once | none | none (in the list) | once | once |

"once": the phase of one hypercube turns by `-2 Pi` and that of the other by
`2 Pi`; "none": neither turns. The phase turns around every item of the list of
the paper but one, and around none of the places that are not in the list (the
loop equal to 1 when both faces are in the first way and to -1 when both are in
the second, the loop equal to -1 on the half of a mixed cube next to the face in
the second way, a direction equal to the other one). The one item: in a mixed
cube, the loop equal to 1 on the half next to the face in the first way. The
function is not defined there (by Eq. (41) its path goes out from 1 along the
axis of the loop and comes back the same way, and a loop equal to 1 has no
axis), so the place is in the list; but the phase does not turn, and on circles
of radius 0.1, 0.05 and 0.025 around the place it varies by 0.249, 0.125
and 0.065 in one kind and by 1.196, 0.667 and 0.344 in the other, less and less
with the radius, as it does around places that are not in the list. The guess
that it turns once there failed. This does not contradict the condition of the
paper, which is about where the function is not defined; a reading, not a check:
the remark above, that a smooth `nu_c` vanishes in proportion to the distance
where the phase winds, applies to the items of Eqs. (55)-(57) as well, and says
nothing at this one place. The counts of nine of the cases, with 8 equal
intervals, are the test `NonAbelian-su2-cube-singular-places`. Limits: one
field, one cube, one pair of directions, the heights 1/4 and 3/4 only (not the
heights 0, 1/2 and 1, where the pieces of the function meet); the turns are
counted from 8, 12 or 16 points on a circle; the 14 other hypercubes were not
followed; that the phase is continuous where it does not turn is read from three
radii.

**SU(2) lattice gauge fields: Eq. (49) for another orientation of the axes**
(``Operadica`NonAbelian` ``). Eq. (49) of Zhang and Chen singles out one cube of
the hypercube, the one in the direction 1, and the paper does not say whether
the formula written with another cube agrees. With the lines of the paper
another cube cannot be singled out, since a line across a direction depends only
on the coordinates in the higher directions (a reading of Eqs. (45)-(48), not
checked with the authors). What can be compared is the formula with the roles of
the directions changed: for each of the 384 signed permutations of the four
axes, the determinant times the formula for the field written in the new
coordinates (a "version" below; `reference/su2axes_reference.py`; all plaquettes
interpolated in the first way; the predictions were written first, and three of
them failed). `SU2SaddlePhase` takes the directions in increasing order, so the
field is relabelled:

```wolfram
links = Association[Flatten[Table[
  With[{a = 0.4 Sin[{1.3, 2.1, 0.7, 1.9} . x + 0.9 mu]},
    {x, mu} -> {{Cos[a] + I Sin[a], 0}, {0, Cos[a] - I Sin[a]}}],
  {x, Tuples[{0, 1}, 4]}, {mu, 4}]]];
relabel[d_] := Association[Flatten[Table[
  {x, mu} -> Lookup[links, Key[{x[[Ordering[d]]], d[[mu]]}]],
  {x, Tuples[{0, 1}, 4]}, {mu, 4}]]];
cell = {{0, 0, 0, 0}, {1, 2, 3, 4}};
SU2SaddleTerms[links, <||>, {2, 2, 2, 2}, cell, 8]
(* {0, 0.0131798} to rounding; the limit is 0.0132004 *)
-SU2SaddleTerms[relabel[{2, 1, 3, 4}], <||>, {2, 2, 2, 2}, cell, 8]
(* {0, 0.0037562} to rounding; the limit is 0.0037848: the directions 1
   and 2 exchanged, times the signature -1.  The links are Exp[I a sigma_3]
   with plaquette angles that change over the hypercube *)
```

The value on one hypercube depends on the version, also for abelian links, as in
the example. For links `Exp[I a sigma_3]` the first term is 0 and the limit of
the second is a quadratic form in the plaquette angles, found here in closed
form (the two limits of the example); its term with `f12 f34`, for one, is
`1 / (4 Pi)` times the sum of the two plaquettes in the directions 3 and 4 on
the near side in the direction 2 times the sum of the two plaquettes in the
directions 1 and 2 on the far side in the direction 3. For plaquette angles that
are the same all over the hypercube it is the form
`(f12 f34 - f13 f24 + f14 f23) / Pi` of the example further up. The 384 versions
are 48 different forms, and their mean is the form of the multilinear
interpolation of the angles, in which every `f` is the mean of all four parallel
plaquettes (for the links of the example it is 0, to rounding). For a
non-abelian field with link angles up to 1.0 the 24 orders of the directions
give 24 different values on one hypercube, from -0.104 to 0.342 (0.274 for the
order of the paper, 0.290 with the directions 1 and 2 exchanged), and the 384
versions values from -0.215 to 0.469. Two reflections keep the value, that of
the direction 1 (to rounding) and that of the direction 4 (in the limit of many
intervals), so that the 384 versions are 96 sets of four.

What does not depend on the version. Every version is a sum of terms of the
eight boundary cubes, as Eq. (73) of the paper says of Eq. (49): when two links
that lie on no common boundary cube are changed, the change of the phase is the
sum of the two single changes (to 0.00014, with single changes of about 0.1; for
two links of one cube the difference is 0.03 and more; for the abelian forms
exactly). So two versions differ by terms of the cubes, and the sums over a
closed lattice agree: each goes to 0 mod `2 Pi`, and the sum of the differences
goes to 0, while on single hypercubes the versions differ by up to 1.2. For a
smooth field on a small hypercube every version over the integral of
`tr(F ^ F) / (4 Pi)` goes to 1; the difference of the order of the side of the
hypercube, seen above, belongs to the version: its sign changes when the
directions 2 and 3 are both reflected, and the mean over the versions has none.
For the instanton with its centre at the centre of a hypercube all versions
agree, by symmetry; with the centre elsewhere in the hypercube the size at which
the charge at the saddle point jumps moves in the fourth digit. A reading, not a
check: in the path integral of the paper the choice of the version is a choice
of the phases of the cubes, and it changes the charge of a hypercube by a term
that cancels in the total. The three predictions that failed were that abelian
links give the same value in every version, that every reflection keeps the
value, and that the directions 1 and 2 can be exchanged; they came from the idea
that the value is fixed by what is interpolated into the plaquettes and cubes,
which is not so. The test `NonAbelian-su2-saddle-direction-lists` holds four
orders, the reflection of the direction 1, the closed form for abelian links and
the two links on no common cube. Limits: only plaquettes interpolated in the
first way; the versions were compared on one hypercube of one field (all 384),
on the 16 hypercubes of that field for three versions, on one smooth field and
for two places of the instanton; sets of versions whose values are close are at
the limit of the accuracy; the relation of the abelian form to the cup products
of this package is the subject of the next paragraphs.

**SU(2) lattice gauge fields: abelian links and the cup product**
(``Operadica`NonAbelian` ``, ``Operadica`Villain` ``). For links
`Exp[I a sigma_3]` the limit of Eq. (49) can be written with the cup products of
the lattice layer (`reference/su2abelian_reference.py`; the predictions were
written first, and one of them failed). Let `f = da - 2 Pi n` be the plaquette
angles, with `n` the integers nearest to `da / (2 Pi)`: the curvature of a
Villain field. The limit is `1 / (2 Pi)` times the mean over the 16 conventions
`DisplacedCup[eps]` of `f cup f` on the hypercube, minus the coboundary of a
term `M` of the cubes. For a cube with the directions `a < b < c`, `M` is the
mean of its two plaquettes in the directions `a`, `b` times the mean of its two
plaquettes in the directions `b`, `c`. With the links of the example above,
where `n = 0`:

```wolfram
dims = {2, 2, 2, 2}; pts = Tuples[{0, 1}, 4]; top = {1, 2, 3, 4};
ang[x_, mu_] := 0.4 Sin[{1.3, 2.1, 0.7, 1.9} . x + 0.9 mu];
a = PeriodicCochain[1, dims,
  Association[Flatten[Table[{x, {mu}} -> ang[x, mu], {x, pts}, {mu, 4}]]]];
f = Coboundary[a];
half[x_, plane_, third_] := (CochainValue[f, x, plane] +
  CochainValue[f, x + UnitVector[4, third], plane]) / 2;
m = Cochain[3, Function[{x, s},
  half[x, s[[{1, 2}]], s[[3]]] half[x, s[[{2, 3}]], s[[1]]]]];
mean = Mean[Table[CochainValue[DisplacedCup[eps][f, f], {0, 0, 0, 0}, top],
  {eps, Tuples[{1, -1}, 4]}]];
(mean - CochainValue[Coboundary[m], {0, 0, 0, 0}, top]) / (2 Pi)
(* 0.0132004, the limit in the example above.  For these links mean is 0
   to rounding, so that all of it is the term with m;
   CochainValue[Cup[f, f], {0, 0, 0, 0}, top] / (2 Pi) is 0.0417257 *)
```

This is an identity of quadratic forms in the 32 links of the hypercube (with
fractions, against the closed form of the paragraphs above). Eq. (49) is none of
the 16 conventions and no linear combination of them. Their mean is the form of
the multilinear interpolation, and it is `Cup[f, f]` plus the coboundary of a
second term of the cubes, made of the means and the differences of parallel
plaquettes (an identity for closed 2-cochains, in the test
`Villain-Chen-abelian-instanton-number`). So for abelian links Eq. (49) is
`(f cup f) / (2 Pi)` plus the coboundary of a gauge invariant term of the cubes,
and the dependence on the order of the directions found above is all in `M`: for
another order, `M` is made with the directions of each cube in that order. On a
field with the flux (1, 1) on 2^4 and a noise, with plaquette angles up to 2.37
and `n = -1` on eight plaquettes, the numbers of `SU2SaddleExtrapolation` agree
with the formula on all 16 hypercubes (to 1.5e-5 from 8 intervals, and 16 times
better for each doubling); the sum of the formula over the lattice is 2 times
`2 Pi`, and the sum of `n cup n` is 2; on single hypercubes the formula and
`(f cup f) / (2 Pi)` differ by up to 0.35.

The U(1) formulas of Sec. 2.2 of Chen (arXiv:2406.06673) in the functions of the
Villain layer: the flux `f = da + 2 Pi s` of the paper is the curvature of
`VillainField[a, n]` with `s = -n`; the Chern-Simons density `C` of its Eq. (25)
is `VillainConnection[DeligneProduct[A, A]]`; the density `I` of Eq. (24) is
`VillainThetaTerm[2][A]`; the pairs of plaquettes of the cup product of its
footnote 22 are those of `Cup`. Eq. (25), `I = dC / (2 Pi) + s cup s` for
`ds = 0`, and Eq. (26), the sum of `I` over a closed lattice being the sum of
`s cup s` (an even integer on the 4-torus, twice the Pfaffian of the flux), hold
with fractions for each of the 16 conventions (on 2^4 and 3^4). Put into Eq.
(25), the formula above reads
`(d alpha)_h / (2 Pi) = d(C + G)_h / (2 Pi) + (s cup s)_h`, with `G` the gauge
invariant term of the cubes. This has the shape of Eq. (7) of Zhang and Chen,
`q_h = (d alpha)_h / (2 Pi) + s_h`; it compares the shapes of two formulas and
claims nothing more. The prediction that failed was that the abelian limit of
Eq. (49) can be written with products of plaquettes in complementary planes
only; the coboundary of `M` has products of plaquettes that share a direction.
The test `NonAbelian-su2-abelian-cup-product` holds the field with the flux.
Limits: fields with `dn = 0` only (no monopoles); plaquette angles folded by the
nearest integer, and at least 0.12 (in units of `2 Pi`) away from the fold; `M`
was found by exact linear algebra from the closed form, not derived, and what it
is for non-abelian links was not looked at; nothing of this was checked with the
authors.

`ChernSimonsMaxwellWilsonLoop[beta, k, s, dims]` is the expectation value of
the Wilson loop along the boundary of `s`. For two linked loops, the ratio of
the value for both to the product of the two values has a phase, and this
phase times `k / (2 Pi)` depends on `beta / k` only. For `beta / k = 0.1` it is
0.9992 on a 20^3 lattice (the distance of the loops is 4) and 1.00000 on a
32^3 lattice (the distance is 7): the mutual statistics of the lines. The
loops have to be far from each other. For `beta / k = 0.25` the two values are
0.81 and 0.97, and for `beta / k = 0.05` they are 1.013 and 0.9998: the
Chern-Simons term alone vanishes for the momenta with `q1 + q2 + q3 = Pi`,
and only the Maxwell term gives these modes a gap.

`DisplacedLinkingNumber[s, t, sigma, dims]` is the linking number of the
boundary of `s`, displaced by `sigma / 2`, with the boundary of `t`; for
`sigma = {1, 1, 1}` it is the sum of the cup product of the boundary with `t`.
The phase of one Wilson loop is `-(Pi / k)` times its self-linking number, the
spin `1 / (2 k)` of the line: on a 28^3 lattice at `beta / k = 0.1` the ratio is
1.00002 for a curve whose self-linking number is -1 for all eight displacements
and whose parts are 4 lattice units long or longer. When the number depends on
the displacement, the phase is a mean of the eight numbers, and the weights
depend on `beta / k`. For a curve with the numbers 0, 0, -1, -1 the phase times
`k / Pi` is 0.17 at `beta / k = 0.03` and 0.42 at `beta / k = 0.16`; it would be
0 for the displacement of the cup product alone and 0.5 for the writhe. This is
the interpolation between the two framings of Section 7.1 of arXiv:2410.11034.
This mean is Eq. (7.7) of that paper, a sum of the linking numbers of the loop
with the flux tubes attached to it; the paper describes the weights and does
not give them. `ChernSimonsMaxwellFramingWeights[beta, k, dims]` gives them: an
array `wt` whose entry `wt[[u + 1]]` is the weight of the copy of the curve
displaced by `u + (1/2, 1/2, 1/2)`. It is `(w(u) + w(u + (1, 1, 1))) / 2` with
`w` equal to `m^2` times the Fourier transform of
`1 / ChernSimonsMaxwellInversePropagator`, and the weights add up to 1. The
phase of the Wilson loop of `s` is `-(Pi / k)` times the sum over `u` of
`wt[[u + 1]]` times the linking number of that copy with the curve itself,
`DisplacedLinkingNumber[s, t, dims]` for `t` equal to `s` translated by `-u`.
This holds for every surface on every periodic lattice (on a 4 x 4 x 6 lattice
the two sides agree to rounding): the transpose of the matrix of the cup
product is the matrix of the cup product displaced the other way. For a curve
whose parts are long compared with the range of the weights only the octant of
the displacement matters, and the weight of a pair of opposite octants is the
sum of `wt` over the two: 0.4486 for the pair of the cup product and 0.1838 for
each of the three others at `beta / k = 0.1`. Summed over the direction of a
static line they are the flux of the line in the quadrants around it, 0.3162 in
each of the two quadrants of the diagonal and 0.1838 in each of the two others
(in units of the total flux). The two pairs off the diagonal carry 0.3676, and
the phase of the curve with the numbers 0, 0, -1, -1 times `k / Pi` is 0.3680
on the 28^3 lattice. At `beta / k = 0.25` they carry 0.457: the value 0.5 of
the writhe is approached only slowly when `beta / k` grows. The derivation of
the weights has not been checked independently.

`ChernSimonsMaxwellWilsonLoop[beta, k, s, sigma, dims]` uses the cup product
displaced along `sigma` in the Chern-Simons term (`{1, 1, 1}` is the cup
product used everywhere else, and `sigma` and `-sigma` give the same theory).
For the curve with the numbers 0, 0, -1, -1 the phase times `k / Pi` at
`beta / k = 0.03` is 0.17 with the cup products `{1, 1, 1}` and `{1, 1, -1}` and
0.79 with `{1, -1, 1}` and `{-1, 1, 1}`: the phase of the same loop depends on
the cup product. The difference grows when `beta / k` decreases (0.26 at 0.1,
0.61 at 0.03) towards `Pi / k`, which is `2 Pi` times the spin; the limit itself
is not computed. A curve whose self-linking number is the same for all
displacements has the same phase for the four. The cup product that changes
from place to place (Fig. 21 of arXiv:2410.11034) is `InterpolatedCup`, see
below; the Wilson loop with such a product is not computed.

`DisplacedCup[eps][a, b]` is the cup product with another convention: `eps` is
a list of signs 1 and -1, one for each direction, and in every term the cell of
`b` is displaced from the cell of `a` by `eps / 2`. `{1, ..., 1}` is `Cup`, and
`{-1, ..., -1}` is the product in the other order. All of them satisfy the
Leibniz rule. Two conventions that differ in one direction `mu` are related by
the homotopy `H = CupHomotopy[eps, mu]`,

    m2(a, b) - m(a, b) = d H(a, b) + H(da, b) + (-1)^p H(a, db),

and the sum of these homotopies from `{1, ..., 1}` to `{-1, ..., -1}`, changing
the last direction first, is `(-1)^(p + q) HigherCup[1][a, b]`. For a 0-cochain
`chi`, `InterpolatedCup[chi, eps, mu][a, b]` is

    (1 - chi) m(a, b) + chi m2(a, b) + Cup[Coboundary[chi], H(a, b)],

the product `m` where `chi` is 0 and `m2` where `chi` is 1. It satisfies the
Leibniz rule for every `chi`, because it is `m(a, b)` plus
`d(chi H(a, b)) + chi H(da, b) + (-1)^p chi H(a, db)`:

```wolfram
chi = Cochain[0, w]; a = Cochain[1, u]; b = Cochain[1, v];
m = InterpolatedCup[chi, {1, 1, 1}, 1];
CochainEqualQ[Coboundary[m[a, b]], m[Coboundary[a], b] - m[a, Coboundary[b]], 3]     (* True *)
```

With `chi` the step function of the time direction this changes the convention
across a layer of cubes, which Sec. 7.2 of arXiv:2410.11034 does to rotate the
framing of a Wilson line. On a cube of the layer the rule obtained here is the
product `m` plus `a(o + t; x) b(o + t; x y)`. It is not the rule of Fig. 21b of
that paper: read from the figure, with the signs fixed by gauge invariance,
that rule gives an action that differs from this one by the sum of
`dA(o; x t) dA(o + t; x y)` over the layer, a local term of the field strength.
Both keep the Leibniz rule. The reading of the figure has not been confirmed
with the authors.

The Gaussian integral with such a product is done on small lattices by
`ChernSimonsMaxwellWilsonLoop[beta, k, s, product, dims]` (below), and on the
lattices of the numbers that follow in the Python reference
(`reference/cslayer_reference.py`), for the rule obtained here and for the rule
read from Fig. 21b. Far below
the layer the flux attached to a static line sits on the diagonal next to the
line and far above on the antidiagonal, with the same values, as the paper says
(its Fig. 22). For a rectangular Wilson loop whose two sides along `t` cross the
layer, the phase of the loop in the `(x, t)` plane minus that of the loop in
the `(y, t)` plane is `Pi / k` times `e`, the flux of a static line in the two
quadrants of the diagonal minus the flux in the two other quadrants. This is
the conservation of flux, and it does not depend on the rule of the layer. The
sum of the two phases depends on the rule and on `beta / k`: measured by the
net flux, the change across the layer is neither a counterclockwise nor a
clockwise rotation. After four changes that bring the convention back, the
phase of a loop through the four layers is the sum of the four. In the terms of
Eq. (7.7) of the paper, one turn of every flux tube around the two sides of the
loop would give `2 Pi / k` or `-2 Pi / k` (the linking number 1 for each side,
in one sense or the other), and the motion of the excess `e` alone, by the
shortest way, `2 e Pi / k`. The phase is neither: `0.30 Pi / k` at
`beta / k = 0.1`, where `2 e = 0.53`. (Until v0.69.0 this text called `2 e` a
full twist; in the terms of the paper a full twist is the turn of every tube.)
Across one layer a quarter turn of every tube would give the sum `Pi / k` or
`-Pi / k` for the two phases. The sum grows when `beta / k` decreases: it is
0.15, 0.41, 0.73, 1.11 and 1.41 times `Pi / k` at `beta / k = 0.1`, 0.05, 0.03,
0.02 and 1/64 for the rule obtained here, and 0.12, 0.28, 0.47, 0.72 and 0.96
for the rule read from Fig. 21b (`reference/cstwist_reference.py`).
`beta / k = 1/64` is the value of Fig. 18(b) of the paper; there the sum for the
rule read from Fig. 21b is close to `Pi / k`, and the other rule is above it. It
does not stay there: at `beta / k = 1/80`, 1/100 and 1/125 the sums are 1.76,
2.20 and 2.74 for the rule obtained here and 1.25, 1.64 and 2.14 for the rule
read from Fig. 21b, about proportional to `k / beta`. The paper states the
rotation of the flux profile and a change of the linking number by 1, and no
phases, so that this is not treated as a discrepancy. It has not been discussed
with the authors. The numbers for four changes at `beta / k = 0.1`, for
`beta / k <= 1/80` and for small mass below were computed with the functions of
`reference/cslayer_reference.py` on lattices larger than those that the
reference files run.

Where the flux goes can be read from the field of a static line at `(x0, y0)`
(`reference/csflow_reference.py`). In units of `Pi / k` the two phases are
minus twice the flux that crosses a half plane through the line, summed over
`t`: the half plane `y = y0`, `x > x0` for the loop in the `(x, t)` plane and
the half plane `x = x0`, `y > y0` for the loop in the `(y, t)` plane. The flux
is counted in units of the total flux of the line, and in the sense in which
the displacement of the cup product turns, from `(1, 1)` to `(-1, 1)`. This was
checked to four digits. At `beta / k = 1/64` the flux below the layer sits on
the diagonal with alternating signs, 0.81, -0.55, 0.37, -0.25, ... from the
line outwards (compare Fig. 18(b) of the paper), and above the layer on the
antidiagonal, with the same numbers. Of the two arms of the diagonal one ends
at the layer and one before it, and of the two arms of the antidiagonal one
starts at the layer and one after it; at the distance `r` from the line the
arm that ends early does so about `r` planes before the layer, and the arm that
starts late about `r` planes after it. This agrees with the paper, where the
rotation takes a time of about `r` for the flux at the distance `r`. The flux
that crosses the half planes does not follow this picture. If every tube
carried its flux from the diagonal to the antidiagonal in the sense above, the
sum of the two phases would be `-Pi / k`. In the computation the flux crosses
the first half plane next to the line, more than 0.97 of it within two lattice
spacings, and in the other sense: 0.56 and 0.44 of the total flux for the two
rules. Across the second half plane the tubes at the distances 2 to 6 carry
0.2 to 0.35 of their flux in the sense above, and with their alternating signs
these terms nearly cancel. So the sum of the two phases is positive, and it is
decided next to the line, where the rule of the layer enters.

The change can also be made slowly (`reference/csramp_reference.py`).
`InterpolatedCup` keeps the Leibniz rule for every `chi`, and here `chi` rises
from 0 to 1 over `T` layers of cubes. The difference `e` of the two phases is
the same for every `T`. The sum for the two rules approaches a common value
when `T` grows: their difference is 0.026, 0.011, 0.003 and 0.0008 for
`T = 1`, 2, 4 and 8 at `beta / k = 0.1`, and it falls like `1 / T^2`. So there
is a number that does not depend on the rule of the layer. It is not
`Pi / k` either: the common value is 0.16, 0.52, 1.14 and 2.00 times `Pi / k`
at `beta / k = 0.1`, 0.05, 0.03 and 0.02, larger than the sum for one layer
with either rule, and still growing (the value 2.00 is not a limit). These
values are extrapolated in `1 / T^2` from `T = 8` and 16, and from `T = 16`
and 32 at `beta / k = 0.02`, on 32 x 32 x 64 and 32 x 32 x 96 lattices.

The common value can be computed without a ramp
(`reference/csadiabatic_reference.py`). When `chi` changes slowly, the field
of a static line at the time `t` is the static field of the theory with the
constant value `chi(t)`, plus a term proportional to the slope of `chi`. The
second term is the flux in transit; it is the linear response of the field to
a change of `chi`, expanded to the first order in the frequency. Let `G[w]` be
the inverse of the kernel of the theory with a constant `chi`, between plane
waves of the frequency `w` in `t`, and `P[w1, w2]` the change of the kernel
when `chi` is raised by 1 on one layer of cubes, between a plane wave of the
frequency `w2` and one of the frequency `w1`; both are 3 x 3 matrices for
every `(qx, qy)`, and `P[w, w]` is the derivative of the kernel by `chi`. For
a rectangle of the width `r` whose two long sides along `t` cross the layers
where `chi` rises from 0 to 1, the phase is the integral of `Phi[chi]` over
`chi` from 0 to 1 plus terms of the two ends, with

```
Phi[chi] = -(1/2) Sum over (qx, qy) of (2 - 2 Cos[q r]) / (Lx Ly) *
           Re[(D[G[w] . P[w, 0], w] . G[0])[[t, t]]]   at w = 0
```

(`q` is `qx` for the loop in the `(x, t)` plane and `qy` for the loop in the
`(y, t)` plane). The terms of the ends are equal up to the sign for the two
planes and for the two conventions, by the reflection of `x` and by the
exchange of `x` and `y`, and they cancel in the sum of the two phases. So the
sum of the two phases is the integral of `Phi` for one plane plus that for the
other. Neither the rule of the layer nor the shape of the ramp enters. With the
ends, the formula gives 0.21264 and -0.05221 times `Pi / k` for the two phases
at `beta / k = 0.1` (16 x 16, width 6); the ramps of 4 and 8 layers,
extrapolated in `1 / T^2`, give 0.21259 and -0.05225 for the rule obtained
here, and 0.21258 and -0.05226 for the rule read from Fig. 21b. A ramp of
another shape, `chi = s^2 (3 - 2 s)`, approaches the same sum (0.16041 and
0.16040 for the two rules, against 0.16043). The sum of the formula in units
of `Pi / k`:

| `beta / k` | 1 | 0.3 | 0.1 | 0.05 | 0.02 | 1/64 | 1/100 | 1/125 |
|---|---|---|---|---|---|---|---|---|
| sum | 0.00199 | 0.0209 | 0.160 | 0.521 | 1.996 | 2.745 | 4.720 | 6.109 |

So a slow change has a phase that does not depend on the rule of the layer,
and this phase is not fixed by topology either: it depends on `beta / k` and
is not an integer multiple of `Pi / k`. For small `m = k / (2 Pi beta)` it is
proportional to `m^2`; the ratio is 0.0769, 0.0786 and 0.0792 at
`beta / k = 0.5`, 1 and 2, and its limit is `1 / (4 Pi) = 0.0796` (below). For
large `m` it grows about like `m`; the ratio is 0.27, 0.28, 0.30 and 0.31 at
`beta / k = 1/64`, 1/80, 1/100 and 1/125, and its limit is `1 / (2 Sqrt[2])`.
At `beta / k <= 1/64` the sum is about 2 times that for one layer with the
rule obtained here and about 2.9 times that with the rule read from Fig. 21b.
The formula is of the first order in the slope of `chi`; in the ramps the
corrections fall like `1 / T^2`. The values of the table other than 0.1 and
0.05 were computed with a numpy version of the reference, on 64 x 64 to
128 x 128 lattices (256 x 256 at `beta / k = 2`). The formula was derived for
this package; it has not been discussed with the authors.

The formula has a closed form (`ChernSimonsMaxwellSlowChangeRate`,
`reference/csslow_reference.py`). In the theory with a constant `chi` the flux
of a static line, in units of its total flux, is in momentum space

```
b = m^2 c / (h1^2 + h2^2 + m^2 c^2),    h = 2 Sin[q / 2],
c = (1 - chi) Cos[(q1 + q2) / 2] + chi Cos[(q1 - q2) / 2]
```

(for the change from `{1, 1, 1}` to `{-1, 1, 1}`; at `chi = 0` and at
`chi = 1` this is the sum of `ChernSimonsMaxwellFramingWeights` over `t`). The
change of the kernel on one layer is a product of the field strength in the
`(x, t)` plane in the layer and the flux on its two sides. With the propagator
of the theory with a constant `chi`, the formula above gives three terms, of
which two are odd in `q` and drop out of every sum over the momenta. What is
left is

```wolfram
ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0.3, {16, 16}, 6]
(* {0.0731993, 0.084178}: the rates rx, ry of the two phases at chi = 0.3, in
   units of Pi / k, for rectangles of the width 6 on a 16 x 16 lattice;
   rx = Sum over q of (2 - 2 Cos[q1 w]) (h2^2 / (h1^2 + h2^2)) b^2 / (2 L1 L2),
   and ry has Cos[q2 w] in place of Cos[q1 w] *)
```

On a square lattice the sum `rx + ry` is the overlap of the flux with itself:
the sum over the plaquettes `p` of `b(p)` times
`b(p) - b(p + w e1) / 2 - b(p + w e2) / 2`. So for a wide rectangle the sum of
the two phases is `Pi / k` times the integral over `chi` of the sum of
`b(p)^2`. One plaquette with all the flux would give 1, the number of a quarter
turn of the framing, and two plaquettes with half of the flux each would give
1/2: the formula is quadratic in the flux, and it is not the picture of flux
tubes that turn. In this theory the flux is spread out for small `m`, and the
sum of the two phases is `m^2 / (4 Pi)` times `Pi / k`; for large `m` the flux
has alternating signs along a diagonal, 0.81, -0.55, 0.37, ... at
`beta / k = 1/64`, and the sum grows like `m / (2 Sqrt[2]) - 1`. The two
coefficients were derived before the numbers were computed. The constant -1 was
first read from the numbers (-0.970, -0.985 and -0.9985 at `m = 50`, 100 and
1000); it is derived below. The same value comes from the field of the Gaussian
integral alone, with no frequency and no change of the kernel: for the flux `B`
of two static lines of opposite charge at the distance `w`, the integral over
`chi` of a quarter of the sum of the squares of `B`, for the two planes
together, is 0.1604284 at `beta / k = 0.1` (16 x 16, `w = 6`), as is the
integral of `rx + ry`.

The four changes that bring the convention back are taken into each other by
the rotation by 90 degrees, which exchanges the two planes. So a rectangle
through four slow changes has the phase `2 (x + y) Pi / k`, and the terms of
the ends cancel. With four ramps of 4, 8 and 16 layers in one lattice the
Gaussian integral gives 0.31762, 0.31992 and 0.32061 for both planes, which
extrapolates to 0.32084; the formula gives 0.32086 (`beta / k = 0.1`,
16 x 16, width 6). In the terms of the paper this number would be 2 or -2 if the
linking number changed by 1. For a slow change it is 0.32 at `beta / k = 0.1`
and 5.49 at `beta / k = 1/64`. As above, this is not treated as a discrepancy,
and it has not been discussed with the authors.

The integral over `chi` has a closed form for every momentum:

```wolfram
ChernSimonsMaxwellSlowChangePhases[0.2, 2, {16, 16}, 6]
(* {0.0747232, 0.0857052}: the integrals of rx and ry over chi from 0 to 1;
   their sum 0.1604284 is the sum of the two phases in units of Pi / k. For
   one momentum the integral of b^2 is (Phi[c1] - Phi[c0]) / (c1 - c0) with
   c0 = Cos[(q1 + q2) / 2], c1 = Cos[(q1 - q2) / 2], h^2 = h1^2 + h2^2 and
   Phi[c] = (m / 2) (ArcTan[m c / h] / h - m c / (h^2 + m^2 c^2)) *)
```

With this form the sum of the two phases for large `m`, on an infinite lattice
and for a wide rectangle, is `x + y = m / (2 Sqrt[2]) - 1 + 3 / (2 m)` and
smaller terms (`reference/csconstant_reference.py`). The constant is exactly -1:
the expansion in `1 / m` is not uniform at the two momenta `(0, Pi)` and
`(Pi, 0)`, where the cup products of both ends and of every `chi` between them
have a zero, and a neighbourhood of the size `1 / m` of each of them gives -1/2.
The coefficient 3/2 is read from the numbers (1.50000 at `m = 3200`). The
derivation of the constant was done by hand; it agrees with the numbers and has
not been checked by a second person.

The constant is the number that flux tubes following the displacement would give
for one change, with its sign (-1, see above; for the cycle, four slow changes
give `X = m / Sqrt[2] - 2 + 3 / m`). The flux does not move in that way,
however, also when the change is slow. That it would was a guess written down
before the computation, and it failed. At `beta / k = 1/64`, for ramps of 1, 4
and 16 layers, the tubes far from the line cross the half plane between the old
and the new arm with a quarter to a third of their flux (0.24, 0.31 and 0.33 of
it at the distance 7), and those at the distances 2 to 5 with less for 16 layers
(0.12 to 0.29) than for 4 (0.30 to 0.34). The net flux crosses next to the line,
against the turn of the displacement: for 16 layers -0.69 and -0.72 of the total
flux cross the two half planes on the plaquettes at the line, where rigid tubes
would give +0.81 and +0.05. So the equality of the two numbers is not explained
by a turn of the tubes, and whether it means anything is not known to us.

A change on one layer can be solved exactly (`ChernSimonsMaxwellLayerPhases`,
`reference/cschain_reference.py`). For every momentum the flux `B` through the
plaquettes of the `(x, y)` plane on the slices of `t` obeys a recursion with
three terms, a chain with a complex hopping; for a static line `J` and one
convention it is

```
T B[t + 1] + Conjugate[T] B[t - 1] - (h1^2 + h2^2 + 2 + m^2 / 2) B[t] = m c J / beta,
T = 1 - (m^2 / 4) Exp[I (q1 + q2)],    c = Cos[(q1 + q2) / 2],    h = 2 Sin[q / 2]
```

(with `q2 - q1` in place of `q1 + q2` for the convention `{-1, 1, 1}`). For
`J / beta = 1` its constant solution is `-1 / m` times the static flux `b`
above, and the other solutions decay or grow by a factor from slice to slice.
When the convention changes on one layer, the chain of the first convention is
joined to that of the second, and the rule of the layer is what stands at the
junction: for the rule obtained here one term `I (m / 2) h2^2` on the slice of
the step, for the rule read from Fig. 21b a bond with other hoppings. The flux
is a geometric series on either side. By Stokes' theorem the phase of a loop is
half of the real part of the sum of its own field strength over a surface, and
with the field of two static lines this gives the two phases without terms of
the ends:

```wolfram
ChernSimonsMaxwellLayerPhases[0.2, 2, {16, 16}, 6]
(* {0.207471, -0.0572965}: x and y in units of Pi / k for the rule obtained
   here, rectangles of the width 6, a 16 x 16 lattice that is infinite in t;
   the Gaussian integral on 16 x 16 x 40 gives 0.2074708 and -0.0572965 *)
```

For both rules `x - y` comes out as the number `e` above (0.26484 at
`beta / k = 0.1`). The sum `x + y` on an infinite lattice with a wide rectangle
is

| `beta / k` | 0.3 | 0.1 | 0.05 | 0.02 | 1/64 | 1/100 | 1/125 |
|---|---|---|---|---|---|---|---|
| rule obtained here | 0.0209 | 0.1501 | 0.4067 | 1.1068 | 1.4141 | 2.1957 | 2.7373 |
| rule read from Fig. 21b | 0.0202 | 0.1243 | 0.2818 | 0.7189 | 0.9575 | 1.6376 | 2.1399 |
| slow change | 0.0209 | 0.1604 | 0.5211 | 1.9956 | 2.7454 | 4.7204 | 6.1087 |

The first two rows agree within 0.002 with the numbers above, which came from
Gaussian integrals on lattices up to 64 x 64 x 128. For small `m` the three rows
approach each other: at `beta / k = 2` they are 0.0793, 0.0792 and 0.0792 times
`m^2`. For large `m` the two rules have the same slope. The sum is concentrated
on the momenta with `q1 + q2 = Pi` and with `q2 - q1 = Pi`, where the static
flux changes its sign, and

```
x + y = c1 m + ...,
c1 = (1 / Pi) Integrate[Cos[q / 2]^2 / ((1 + Sqrt[1 + Sin[q]^2])^2 + 4 Cos[q / 2]^4), {q, -Pi, Pi}]
   = 0.136688
```

(derived for the rule obtained here before the numbers for `m >= 100` were
computed; for the rule read from Fig. 21b the same slope is seen in the
numbers). The remainder is below 0.01 for the first rule, and between -0.69 and
-0.76 for the second, at `m` between 50 and 500. A slow change has the slope
`1 / (2 Sqrt[2]) = 0.3536`. For large `m` the factor of the decay from slice to
slice approaches 1 (it is between 0.51 and 0.72 at `beta / k = 1/64`), so that
the lattices have to be long in `t` there. So the sum of the two phases is known
for one layer with either rule and for a slow change. In each of the three cases
it is a number that grows when `beta / k` decreases, and in the table it passes
the number 1 of a quarter turn of the framing once. The rule read from Fig. 21b
is our reading of the figure. As above, this is not treated as a discrepancy,
and it has not been discussed with the authors.

The recursion holds for every value of `chi` on the layers, so a profile over
several layers is solved in the same way (`reference/csprofile_reference.py`).
When `chi` is 0 below, `chi1, ..., chin` on `n` consecutive layers and 1 above,
the flux on the `n + 1` slices where `chi` changes solves a tridiagonal system,
and below and above these slices it is a geometric series as before:

```wolfram
ChernSimonsMaxwellLayerPhases[0.2, 2, {1/2}, {16, 16}, 6]
(* {0.210312, -0.0545106}: a ramp over two layers; the Gaussian integral on
   16 x 16 x 40 gives 0.2103119 and -0.0545106 *)
```

For a wide rectangle `x - y` is the same for every profile. For a ramp over `T`
layers (`chi = j / T` on the layer `j`) on an infinite lattice the sum `x + y`
is

| `beta / k` | `T = 1` | 2 | 4 | 8 | 16 | 32 | slow change |
|---|---|---|---|---|---|---|---|
| 0.1 | 0.1501 | 0.1558 | 0.1588 | 0.1600 | 0.1603 | 0.1604 | 0.1604 |
| 0.05 | 0.4067 | 0.4695 | 0.5033 | 0.5160 | 0.5198 | 0.5208 | 0.5211 |
| 0.02 | 1.1068 | 1.4705 | 1.7643 | 1.9157 | 1.9726 | 1.9896 | 1.9956 |
| 1/64 | 1.4141 | 1.8985 | 2.3320 | 2.5896 | 2.6982 | 2.7328 | 2.7454 |

It grows with `T`, and the difference from the slow change falls like `1 / T^2`,
with a coefficient of about `0.0127 m^3` for large `m`. For large `m` the sum
divided by its value for a slow change is a function of `T / m`: 0.61, 0.73,
0.85, 0.94 and 0.98 at `T / m` = 0.08, 0.16, 0.32, 0.64 and 1.28, for `m = 200`
and for `m = 400`. Before the computation the scale was expected to be `m^2`,
from the number of layers that the flux needs to follow the static flux. That
estimate holds for the flux but not for the phase, which is a sum over the
layers: at `m = 40` and `T = 160` the sum for one momentum is within 0.6 per
cent of its value at `T = 2560`, while the flux is still far from the static
flux. At a fixed `T` the sum is `0.136688 m` plus a remainder. This remainder
was expected to be bounded. It is not for `T = 2`, where it is 2.74, 4.13, 5.67
and 7.83 at `m` = 200, 500, 1000 and 2000, about like `Sqrt[m]`; for `T = 3` it
is 3.55, 3.97, 4.14 and 4.23 (a layer with `chi = 1/2` does not couple its two
slices at `q1 = Pi` to leading order). The function of `T / m`, the number
0.0127 and the coefficient of `Sqrt[m]` are numerical, and all of this is for
the rule obtained here.

The flux of the static line that crosses the two half planes can be read from
the chain as well, by the distance from the line
(`ChernSimonsMaxwellHalfPlaneFlux`, `reference/cscrossing_reference.py`):

```wolfram
ChernSimonsMaxwellHalfPlaneFlux[1 / 32, 2, Range[15] / 16, {32, 32}, 4]
(* {{-0.7171, -0.1340, -0.0213, -0.0034}, {-0.6874, 0.1883, 0.0460, -0.0436}}:
   the flux across the half planes x > x0 and y > y0 between the columns d
   and d + 1 of plaquettes, d = 0, ..., 3, for a ramp of 16 layers at
   beta / k = 1/64, in units of the total flux and in the sense in which the
   displacement turns; the field of the Gaussian integral on 32 x 32 x 128
   gives -0.717, -0.134, -0.021, -0.003 and -0.687, 0.188, 0.046, -0.044 *)
```

The formula was written down before the computation, with its signs: with the
quantities `G` and `db` of the chain for every momentum, the first list is `-m`
times the mean over the momenta of
`Sin[q1 (d + 1/2)] (h1 G - h2 db) / (h1^2 + h2^2)`, and the second has
`Sin[q2 (d + 1/2)] (h2 G + h1 db)`. The phases of the two rectangles are -2
times the sums of the two lists over `d`, exactly. For a slow change the part of
`G` that is even in `q` tends, for every momentum, to `h2^2 / (2 m)` times the
integral of `b^2` over `chi`, so that the limit has a closed form (`Infinity` in
place of the list). At `beta / k = 1/64` the limit is
`-0.713, 0.212, 0.033, -0.039, 0.041, -0.032` for the half plane `y > y0` and
`-0.728, -0.134, -0.022, -0.004` for `x > x0`, where the tubes of the arm carry
`0.809, -0.548, 0.372, -0.252, 0.170, -0.115`. In units of the flux of the tube
the flux across `y > y0` is `-0.88, -0.39, 0.09, 0.15, 0.24, 0.28`, and this
ratio grows slowly further out (0.35 at `d = 8`, 0.41 at `d = 16`, 0.64 at
`d = 40`); the guess that it tends to a constant near 1/3 failed. For one layer
it is 0.24 from `d = 5` on, and for 4 layers 0.31 to 0.32. In no case is it 1:
the flux does not cross the half planes as rigid tubes would, at no speed of the
change, and the net flux crosses next to the line. That the even part of `G` has
this limit is seen in the numbers (the difference falls like `1 / T^2`) and is
not derived from the chain.

The four changes of a full cycle of the convention, from `{1, 1, 1}` over
`{-1, 1, 1}`, `{-1, -1, 1}` and `{1, -1, 1}` back to `{1, 1, 1}`, are one chain
as well (`ChernSimonsMaxwellCyclePhases`, `reference/cscycle_reference.py`). For
every one of them the recursion holds with the term `-I (m / 2) h^2` on the
slice of the change, where `h = 2 Sin[q / 2]` belongs to the direction that is
not flipped. (In the action the four terms of the homotopies of a cycle add up
to the square of the flux through a plaquette.) The two ends have the same
convention, so that for a wide rectangle the phases `X` and `Y` of the two
rectangles through the whole cycle are equal:

```wolfram
ChernSimonsMaxwellCyclePhases[0.2, 2, {16, 16}, 6]
(* {0.284088, 0.284088}: the four changes on four consecutive slices; the
   Gaussian integral on 16 x 16 x 40 gives 0.284088025 and 0.284088027 *)
```

In units of `Pi / k`, `X` is minus twice the net flux of one static line that
crosses a half plane through the line during the cycle, counted in units of the
total flux of the line and in the sense in which the displacement of the cup
product turns; the four half planes are crossed by the same amount
(`reference/cssense_reference.py`). In the terms of Eq. (7.7) of the paper a
change of the linking number by 1 is `X = -2` or `X = 2`: flux tubes that follow
the displacement once around the line would give `X = -2`. The cycle in the
other sense, `ChernSimonsMaxwellCyclePhases[beta, k, {T, n, -1}, {L1, L2}, w]`,
has the opposite phases. On an infinite lattice, with the four changes on four
consecutive slices and with the four changes far apart (twice the sum `x + y` of
one layer),

| `beta / k` | 0.3 | 0.1 | 0.05 | 0.02 | 1/64 | 1/80 | 1/100 | 1/125 |
|---|---|---|---|---|---|---|---|---|
| `X`, consecutive slices | 0.0416 | 0.2839 | 0.7025 | 1.6011 | 1.9544 | 2.3451 | 2.8192 | 3.3904 |
| `X`, far apart | 0.0418 | 0.3002 | 0.8133 | 2.2136 | 2.8281 | 3.5242 | 4.3914 | 5.4746 |

So `X` is positive: measured by the net flux, the flux of the line goes around
the line against the turn of the displacement, and most of it next to the line.
`X` passes 2, the value of one turn in that sense, between `beta / k = 1/64` and
`1/80` (at 1/64 the net flux is 0.98 of the total flux); like the sums above it
is a number that depends on `beta / k`, and also on how the changes are
arranged. `ChernSimonsMaxwellCyclePhases[beta, k, {T, n}, {L1, L2}, w]` has
ramps over `T` layers and `n` layers of a fixed convention between two changes;
at the values of the table about ten layers between the changes are enough for
the second row. For small `m` the four changes add: `X + Y` approaches
`m^2 / Pi` (it is `0.317 m^2` at `beta / k = 2`). For large `m` and a fixed
number of layers between the changes, `X + Y = m / 5` plus a constant (6.0, 12.7
and 19.6 for 1, 2 and 3 layers at `m = 2000`). The coefficient `1 / 5` was
derived before the computation, from the momenta with `q1 + q2 = Pi`, where the
layers of the first and of the third convention are resonant. Four changes far
apart give `4 x 0.136688 m`, and the two regimes are joined at a number of
layers between the changes of the order of `m`. The paper states the rotation of
the flux profile and a change of the linking number by 1; how it counts the sign
and the value is not known to us. As above, this is not treated as a
discrepancy, and it has not been discussed with the authors.

With the homotopy `H` between the two products, the action with a product that
changes with the place is the action with one product plus the sum of
`chi H(dA, dA)`, for every `chi`; for the first change `H(F, G)(o)` is
`F(o; x t) G(o + t; x y) - F(o; x y) G(o + y; x t)`. So changing the convention
in a region adds a gauge invariant term of the field strength in that region,
and nothing at its boundary. The rule read from Fig. 21b has the first of the
two terms of `H` on one more layer of cubes. The phases above are the response
to such a term, so that they need not be topological. What is fixed is the
difference `e`, a number of the theory with one convention: computed there as
the flux by quadrants it is 0.264839 at `beta / k = 0.1`, and the difference of
the two phases across a layer is 0.264835 and 0.264826 times `Pi / k` for the
two rules (on a 16 x 16 x 24 lattice). How the flux divides between the two
planes through the line is not fixed. When the mass `m = k / (2 Pi beta)` is
small, the sum of the two phases is about `0.075 m^2` times `Pi / k` for both
rules, and `e` is larger by a logarithm,
`m^2 (Log[1 / m] + (5/2) Log[2] - 1) / (2 Pi)` for small `m`: the flux leaves
the diagonal through the two planes in nearly equal parts, and the sum becomes
small compared with the difference (0.18 of it at `beta / k = 1`). The form of
`e` follows from the weights above (the constant from an estimate in the
leading order, which agrees with the numbers to 6 x 10^-4 at `m = 0.02`). The
number 0.075 is read from four values of `beta / k` (lattices up to
64 x 64 x 96) and is not derived. (For a slow change the coefficient is
`1 / (4 Pi)`, above, and for one layer on an infinite lattice the chain gives
0.0786 and 0.0783 times `m^2` at `beta / k = 1` for the two rules: the number
0.075 was an effect of the size of the lattices.)

`ChernSimonsMaxwellKernel[beta, k, product, dims]` gives the matrix of the
action in position space for any product, and
`ChernSimonsMaxwellWilsonLoop[beta, k, s, product, dims]` the Wilson loop, with
the product in place of the list of signs:

```wolfram
dims = {4, 4, 8};
chi = PeriodicCochain[0, dims,                (* 1 for 4 <= t < 8 *)
  Association[Flatten[Table[{{i, j, t}, {}} -> 1, {i, 0, 3}, {j, 0, 3}, {t, 4, 7}]]]];
s = PeriodicCochain[2, dims,                  (* 2 x 4 in the (y, t) plane *)
  Association[Flatten[Table[{{1, 1 + i, 2 + j}, {2, 3}} -> 1, {i, 0, 1}, {j, 0, 3}]]]];
Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, s, InterpolatedCup[chi, {1, 1, 1}, 1], dims]]
(* -5.85921 - 0.104904 I *)
Dimensions[ChernSimonsMaxwellKernel[1, 2, InterpolatedCup[chi, {1, 1, 1}, 1], dims]]
(* {384, 384} *)
```

The matrix is not written down by hand. The sum of `product[A, dA]` is
evaluated for a 1-cochain `A` with a symbol on every link, and `K + K^T` is the
matrix of its second derivatives, so that the formula of the product stands in
one place only, in ``Operadica`Lattice` ``. `product` can be `Cup`,
`DisplacedCup[eps]`, `InterpolatedCup[chi, eps, mu]` or a pure function, and
`chi` may depend on all three coordinates. With exact arguments the matrix is
exact. When the product satisfies the Leibniz rule it vanishes on the
coboundaries of the 0-cochains and on the constants, and the matrix for
`InterpolatedCup` minus that for `DisplacedCup[eps]` is the matrix of
`chi H(dA, dA)`, the statement above, also for a `chi` that depends on `x` and
`y`. The Wilson loop is `Exp[-J^T x / 2]` with `(M + G G^T + N N^T) x = J`,
where `G G^T + N N^T` fixes the closed 1-cochains and does not change the
solution. With one cup product the value agrees with the form in momentum
space, and with `chi` a step or a rise in `t` with the Python references
(`reference/csposition_reference.py`). This is for small lattices: there is
one variable for every link, and the matrix is solved as a dense matrix. As an
example that the references in momentum space cannot do, with `chi = 1` on a
box of 2 x 2 x 2 sites and the sign of the third direction changed there, the
rectangles 2 x 4 at the box in the `(y, t)` and `(x, t)` planes have the phases
0.344 and -0.344 (in radians, `k = 2`) on a 4 x 4 x 8 lattice at
`beta / k = 0.1`; with one cup product they have no phase.

`ChenTataGrassmannSign[dims][n]` is the Grassmann integral of Chen and Tata
(Eqs. (51), (52) of arXiv:2106.05274, three dimensions), coded from their
formula. With the weight 1 for theta-bar theta it equals
`GuWenGrassmannSign[dims][n]`, although the faces of a cube are multiplied in
another order. The paper does not say which of theta-bar theta and
theta theta-bar has the integral 1; with the other choice the result is
`GuWenGrassmannSign[dims, {(-1)^L1, (-1)^L2, (-1)^L3}][n]`, another boundary
condition in the directions of odd length. `ChenFermionSign[dims][n]` is the
fermion path integral of J.-Y. Chen (Eqs. (82), (83) of arXiv:1902.06756), the
sign of the odd levels above; there the mass factor fixes the measure, and the
result equals `GuWenGrassmannSign[dims][n]`.

Framed Wilson loops follow arXiv:2303.06160: for the Poincare dual `b` of a
curve of the dual lattice, `VillainFramedWilsonLoop[b][A]` is the cochain
`(a cup b + b cup a) / 2 - Pi b cup_1 n`, two lines of charge 1/2 and the sheet
of `n` between them. It is the response of the Lagrangian to a background flux,
and moving the curve by `b -> b + dv` changes the expectation value by the
phase `-q / (2 k)`, with the same cochain `q` as the anomaly of large gauge
transformations:

```wolfram
one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>];
CochainIntegrate[ChernSimonsLargeGaugeAnomaly[one, zero], dims]     (* 0: no twist *)
CochainIntegrate[ChernSimonsLargeGaugeAnomaly[two, zero], dims]     (* 1: one twist, the spin 1 / (2 k) *)
```

For the charge `c` the phase is `c^2 / (2 k)` per twist, the spin of the line.
For `c = k` it is `(-1)^k`: the obstruction at odd level is the spin 1/2 of
the line of charge `k`, and with the sign `z` in the weight the value of that
line is the Grassmann sign of its world line.

Background fields of the 1-form symmetry enter as fractional fluxes `n + B / N`.
The level `k` is the level `k N^2` with fluxes in `Z / N`, and the anomaly of
the Z_N 1-form symmetry at level `K` is the class of the line of charge `K / N`,
whose spin `K / (2 N^2)` decides whether the symmetry can be gauged (0), needs a
spin structure (1/2) or neither:

```wolfram
ChernSimonsOneFormAnomalyQ[4, 2]                    (* True *)
TopologicalSpin[ChernSimonsAnyons[4], {2}]          (* 1/2: level 4 = 1 * 2^2, an odd level *)
TopologicalSpin[ChernSimonsAnyons[8], {4}]          (* 0: level 8 = 2 * 2^2 *)
```

A flat Villain field is also a cocycle of Cech-de Rham type for the cover of
the three-torus by the unit cubes, the form of the lattice Deligne-Beilinson
cohomology of Y. Ikeda (arXiv:2601.15939, published as JHEP 09 (2026) 059): a
local connection `A_p` on each cube, integer transition functions `Lambda_pq`
on intersections and integers `N_pqr` on triple intersections. They are built
from `(a, n)` by descent, and the Chern numbers of the Cech cocycle `N` are the
fluxes of `n`:

```wolfram
(* A = VillainField[a, n] with concrete fields on a periodic lattice, dims = {3, 3, 3} *)
CechDeRhamCocycleQ[A, dims]                         (* {True, True, True} *)
CechDeRhamChernNumbers[A, dims] === THooftFlux[n, dims]      (* True *)
```

The transition functions and `N` depend on the flux `n` alone, which is why the
modified Villain form needs no transition functions.

The star product of two such cocycles is summed over a chain of cells with
their cubes (`CechDeRhamFundamentalCycle`). The sum is defined modulo 1, and on
the cocycles of flat Villain fields its four contributions are, term by term,
those of the Villain form:

```wolfram
CechDeRhamStarIntegral[A, B, dims]
(* {sum of Cup[a, F_B] / (2 Pi)^2, 0, - sum of Cup[n, b] / (2 Pi), 0} *)
Total[CechDeRhamStarIntegral[A, A, dims]]
(* the sum of VillainChernSimons[2][A, phi] / (2 Pi): the action at level 2 *)
```

So `DeligneProduct` is this star product after the descent. The weight at an
even level `2 j` is `Exp[2 Pi I j (the integral)]`; half of the integral is not
defined modulo 1 (a large gauge transformation changes it by minus the sum of
`ChernSimonsLargeGaugeAnomaly`, which can be odd), the obstruction at odd level
again. On the Cech side the same integer is the pairing of
`m cup N + N cup m + dm cup m` (Cech cup product) with the sites of the chain
(`CechDeRhamAnomaly`), and a large gauge transformation of the Villain field
is a gauge transformation of the cocycle (`CechDeRhamLargeGauge`).
The sites of the chain are the tetrahedra of the triangulation of the dual
lattice with six tetrahedra in every dual cube, so this integer is a simplicial
expression; on the cocycles of that triangulation
`CechDeRhamSpinStructureSign` extends `SpinStructureSign`, cancels the integer
at odd level, and is a quadratic refinement of the cup-1 pairing of Steenrod.
It also has a local formula, the Grassmann integral of Gu and Wen on the
tetrahedra (`CechDeRhamGrassmannSign`): the chain of the second
Stiefel-Whitney class is the sum of all edges, and a spin structure is a chain
of triangles with that boundary.

The formulas of that paper are also implemented as they stand, for comparison.
There the patches of every simplex are sorted by a total order, and the cycle
of the three-torus is a different chain: its tetrahedra triangulate a dual cube
with four tetrahedra around a body diagonal and two at corners
(`LatticeDBCycle`). The integral computed that way agrees with the one above
modulo 1 (`LatticeDBStarIntegral`); the integer by which they differ depends
on the order and can be odd. The half-integer integral of the paper,

```wolfram
CechDeRhamHalfIntegral[A, B, dims]
(* (the two orders of the star integral + the cup-1 pairing) / 2, defined modulo 1 *)
```

is, in the Villain form, the star integral in one order minus half of the sum
of `F_A cup_1 F_B / (2 Pi)^2`, and against the dual of a curve it is the framed
Wilson loop above. The change of the integral of a square under a gauge
transformation has the form of eq. (13.1) of the paper.

One point differs from the printed text (version 1 of arXiv:2601.15939): with
the part of the cycle on the sites as printed in eq. (7.43), the third cycle
condition fails by the overall sign, and the integral changes under gauge
transformations with a real parameter. `LatticeDBCycle` uses the opposite sign,
with which the three conditions hold. The descent gives the correspondence
from the Villain form to these cocycles; the map in the other direction is not
there, so this is not a proof that the two formulations are equivalent.

## Category layer

A pointed E_n-monoidal category has the elements of a finite abelian group as
its simple objects. For ordinary categories E_1 means monoidal, E_2 braided,
and E_n for n >= 3 symmetric. The data are an associator `w[a, b, c]` and a
braiding `c[a, b]`; phases are rational numbers modulo 1 (`x` stands for
`exp(2 Pi I x)`), so every check is exact. Group elements are lists.

```wolfram
cat = ZNAnyons[4, 1];                 (* Z_4^(1) *)
{PentagonQ[cat], HexagonQ[cat]}       (* {True, True} *)
EnLevel[cat]                          (* 2: braided, not symmetric *)
SpinTable[cat]                        (* spins 0, 1/8, 1/2, 1/8 *)
ModularQ[cat]                         (* True *)

EnLevel /@ {VecZN[3, 1], Semion[], ToricCode[], SuperVec[]}
(* {1, 2, 2, Infinity} *)

MutualBraiding[ToricCode[], {1, 0}, {0, 1}]   (* 1/2: e and m braid with -1 *)

(* the braid group acts on a product of objects *)
BraidPhase[cat, {{1}, {3}, {2}}, 1]           (* 7/8: exchange the first two *)
BraidRelationQ[cat, 3]                        (* True *)

(* a braid is a list of generators, -i for the inverse of sigma_i *)
BraidPathPhase[Semion[], {{1}, {1}}, {1, 1}]  (* 1/2: one semion around another *)
```

The lines of U(1) Chern-Simons theory at level `k` are `ChernSimonsAnyons[k]`.
At odd level the category is not modular: the line `k` is a transparent
fermion, and the theory is a spin theory. As a category it is a bosonic theory
times `SuperVec[]`, and it sits inside the theory at level `4 k`:

```wolfram
MugerCenter[ChernSimonsAnyons[3]]       (* {{0}, {3}} *)
ChernSimonsSpinSplitQ[3]                (* True: ZNAnyons[3, 4] times SuperVec[] *)
ChernSimonsFermionCondensationQ[3]      (* True: the centralizer of the fermion at level 12 *)
```

Your own data go into `PointedCategory[{N1, ..., Nr}, w, c]`. Gauge
transformations (`GaugeTransformCategory`) change the data and leave
`PentagonQ`, `HexagonQ`, `SpinTable` and `MutualBraiding` unchanged.

Conventions: abelian 3-cocycles of Eilenberg and MacLane in the form used by
Joyal and Street; the equations are written out at the top of
`Kernel/EnCategories.wl`.

## Operad layer

```wolfram
(* a tree is OpLeaf or h[t1, ..., tk]; partial composition is grafting *)
OpCompose[m[OpLeaf, OpLeaf], 1, m[OpLeaf, OpLeaf]]
(* m[m[OpLeaf, OpLeaf], OpLeaf] *)

(* a basis of the free operad: Catalan numbers *)
Table[Length[OpPlanarTrees[{m -> 2}, n]], {n, 1, 7}]
(* {1, 1, 2, 5, 14, 42, 132} *)

(* every operad has the same interface, so the same verifiers check them all *)
OperadAxiomCheck[WordOperad[], 4]
OperadEquivarianceCheck[WordOperad[], 4]

(* associativity as a rewriting rule; the quotient is the operad As *)
as = QuotientOperad[{m -> 2}, {m[m[a_, b_], c_] :> m[a, m[b, c]]}];
OpLocallyConfluentQ[{m -> 2}, as["Rules"], 5]
Table[Length[as["Elements"][n]], {n, 1, 6}]      (* {1, 1, 1, 1, 1, 1} *)

(* the little 2-cubes operad: the axioms are identities in the endpoints *)
OperadAxiomCheck[LittleCubesOperad[2], 3]["Strength"]
OperadEquivariantQ[LittleCubesOperad[2], 3]

(* C_n(2) is a sphere of dimension n - 1 *)
Table[SimplicialBetti[SeparationNerve[n]], {n, 1, 3}]
(* {{2}, {1, 1}, {1, 0, 1}} *)

(* the A-infinity operad: generators OpM[n] of degree n - 2 *)
AInfinityDifferential[3]
(* -LBasis[OpM[2][OpM[2][OpLeaf, OpLeaf], OpLeaf]] + LBasis[OpM[2][OpLeaf, OpM[2][OpLeaf, OpLeaf]]] *)
StasheffRelationsQ[7]                      (* True: d d = 0 *)
DGOperadCheck[AInfinityOperad[4], 4]       (* axioms with Koszul signs, d d = 0, Leibniz *)

(* its arity-n part is the chain complex of the associahedron K_n *)
AssociahedronFVector[5]                    (* {14, 21, 9, 1} *)
AssociahedronBetti[5]                      (* {1, 0, 0, 0}: A-infinity resolves As *)
AssociahedronGraph[4]                      (* the pentagon *)
```

An operad is an `Association` with the keys `"Elements"`, `"Compose"`,
`"Unit"`, and optionally `"Equal"` and `"Action"`. To check your own, build
such an Association and pass it to `OperadAxiomCheck`.

### Operads by generators and relations

``Operadica`Presented` `` computes symmetric operads with binary generators and
quadratic relations by linear algebra. A labelled tree has the numbers of its
inputs at the leaves: `OpLie[OpLie[1, 2], 3]` is `[[x1, x2], x3]`.

```wolfram
lie = LieOperad[];  pois = PoissonOperad[];  ger = GerstenhaberOperad[];

Table[OperadDimension[lie, n], {n, 1, 5}]         (* {1, 1, 2, 6, 24} = (n - 1)! *)

(* the Jacobi relation as a rewriting rule: normal forms are left-normed brackets *)
OperadReduce[lie, LBasis[OpLie[1, OpLie[2, 3]]]]
(* LBasis[OpLie[OpLie[1, 2], 3]] - LBasis[OpLie[OpLie[1, 3], 2]] *)

(* in the Gerstenhaber operad the bracket has degree 1; the Koszul rule changes the sign *)
OperadReduce[ger, LBasis[OpLie[1, OpLie[2, 3]]]]
(* -LBasis[OpLie[OpLie[1, 2], 3]] - LBasis[OpLie[OpLie[1, 3], 2]] *)

(* does an identity follow from the relations?  {ab, cd} = a{b,c}d + ac{b,d} + b{a,c}d + bc{a,d} *)
OperadZeroQ[pois,
  LBasis[OpLie[OpCom[1, 2], OpCom[3, 4]]] -
    LBasis[OpCom[OpCom[1, OpLie[2, 3]], 4]] - LBasis[OpCom[OpCom[1, 3], OpLie[2, 4]]] -
    LBasis[OpCom[OpCom[2, OpLie[1, 3]], 4]] - LBasis[OpCom[OpCom[2, 3], OpLie[1, 4]]]]   (* True *)

(* P_n = H_*(E_n): dimensions by degree are the Betti numbers of configuration spaces *)
OperadDimensionsByDegree[ger, 4]                  (* <|0 -> 1, 1 -> 6, 2 -> 11, 3 -> 6|> *)
OperadDimensionsByDegree[PoissonOperad[3], 4]     (* <|0 -> 1, 2 -> 6, 4 -> 11, 6 -> 6|> *)

(* the quotient is an operad: axioms with Koszul signs *)
DGOperadQ[ger, 4]                                 (* True *)

(* the commutator of an associative product is a Lie bracket *)
OperadMorphismQ[lie, PresentedAssociativeOperad[],
  {OpLie -> LBasis[OpAss[1, 2]] - LBasis[OpAssOp[1, 2]]}]                                (* True *)
```

`OperadZeroQ` and `OperadReduce` decide by row reduction of the ideal of
relations in the arity of the expression, so a `True` is a proof that the
identity follows from the relations.

Your own operad goes into `PresentedOperad[{g1 -> s1, ...}, {relations}]`,
where `s` is `1` (symmetric), `-1` (antisymmetric) or the name of the opposite
operation, and `{s, d}` gives the generator the degree `d`.

Conventions: a tree is the tensor product of its vertices in preorder, as in
``Operadica`Graded` ``. Swapping the children of a vertex costs the sign of the
generator times `(-1)^(|a| |b|)`; plugging `x` into the input `k` of `t` costs
`(-1)^(|x| D)` with `D` the degree of the vertices of `t` after `k`; the
symmetric group acts by `(t.s)(x1, ..., xn) = t(x_{s^-1(1)}, ...)`. In
`PoissonOperad[n]` the bracket has degree `n - 1` and sign `(-1)^n` under the
swap, and the relations have the same form for every `n`: associativity,
`[[1,2],3] + [[2,3],1] + [[3,1],2] = 0`, and `[12, 3] = 1 [2,3] + [1,3] 2`.

Every check reports its strength in the key `"Strength"`:

| Strength | Meaning |
|---|---|
| by construction | free operads: grafting is associative; the test guards the code |
| exhaustive | all listed elements up to a total arity: a proof in that range |
| symbolic identity | generic elements with symbolic parameters: a proof for all parameters |
| confluence | critical pairs up to an arity: normal forms in all arities |
| supplied or sampled | only the elements you passed in |

The symmetric groups act on a presented operad, and the characters give the
free algebra on a graded vector space, arity by arity, with the Koszul signs:

```wolfram
OperadCharacter[LieOperad[], 3]            (* <|{3} -> <|0 -> -1|>, {2, 1} -> <||>, {1, 1, 1} -> <|0 -> 2|>|> *)
OperadCharacter[GerstenhaberOperad[], 3]   (* by cycle type and by the number of brackets *)

(* the free Lie algebra on two even generators: 2, 1, 2, 3 (Witt) *)
FreeAlgebraDimensions[LieOperad[], {2, 2}, 4]
(* the free Gerstenhaber algebra on a class x of degree 2: x^2 and [x, x] in arity 2 *)
FreeAlgebraDimensions[GerstenhaberOperad[], {2}, 2]   (* <|1 -> <|2 -> 1|>, 2 -> <|4 -> 1, 5 -> 1|>|> *)
```

### Loop spaces

``Operadica`Loops` `` makes the starting point of the recognition theorem
executable: an n-fold loop space is an algebra over the little n-cubes. A loop
is anything that can be applied to a point of the unit cube; a configuration of
little cubes acts by running each loop inside its cube.

```wolfram
half = {{{0, 1/2}}, {{1/2, 1}}};                       (* two little intervals *)
prod = LoopAction[half][GenericLoop[g1], GenericLoop[g2]];
{prod[{1/4}], prod[{7/8}], prod[{1/2}]}                (* {g1[{1/2}], g2[{3/4}], LoopBase} *)

(* (g1 g2) g3 and g1 (g2 g3) are two different configurations of three intervals *)
LittleCubesCompose[half, 1, half]                      (* {{{0, 1/4}}, {{1/4, 1/2}}, {{1/2, 1}}} *)
LittleCubesCompose[half, 2, half]                      (* {{{0, 1/2}}, {{1/2, 3/4}}, {{3/4, 1}}} *)

(* in two dimensions the two squares can move around each other: a b ~ b a *)
SwapPath[2][1] === LittleCubesAct[SwapPath[2][0], {2, 1}]            (* True *)

(* May's map C_n X -> Omega^n Sigma^n X *)
ApproximationMap[half, {x, y}][{1/4}]                  (* SuspensionPoint[{1/2}, x] *)

(* a path of configurations in the plane is a braid: half of SwapPath is the
   generator sigma (a counterclockwise exchange), all of it is sigma^2 *)
PathBraid[SwapPath[2], {0, 1}, 8]                      (* {1} *)
PathBraid[SwapPath[2], {0, 2}, 16]                     (* {1, 1} *)
```

`LoopEqualQ` compares two such maps at enough points of every cell of the grid
of endpoints to prove that they agree, for the given configurations; the tests
use it for the axioms of an algebra and for the statement that the
approximation map is a map of algebras.

### The Barratt-Eccles operad

``Operadica`BarrattEccles` `` is an E-infinity operad small enough to compute
with. An element of arity `r` and degree `d` is a list of `d + 1` words
(permutations of `1..r` written as lists), consecutive words different. In
degree 0 it is the operad of words.

```wolfram
e1 = HigherCupElement[1]                       (* {{1, 2}, {2, 1}} *)
BarrattEcclesDifferential[e1]                  (* LBasis[{{2, 1}}] - LBasis[{{1, 2}}] *)
BarrattEcclesCompose[e1, 1, {{1, 2}}]          (* LBasis[{{1, 2, 3}, {3, 1, 2}}] *)
DGOperadQ[BarrattEcclesOperad[1], 3]           (* True: a differential graded operad *)

(* Berger's filtration: the stage F_n is an E_n operad *)
BarrattEcclesLevel /@ {HigherCupElement[0], e1, HigherCupElement[2]}     (* {1, 2, 3} *)

(* its homology is P_n: three points in the plane, and in three dimensions *)
BarrattEcclesBetti[2, 3]                       (* {1, 3, 2, 0} *)
BarrattEcclesBetti[3, 3]                       (* {1, 0, 3, 0, 2, 0, 0} *)

(* the table reduction of Berger and Fresse, to the surjection operad *)
TableReduction[HigherCupElement[3]]            (* LBasis[{1, 2, 1, 2, 1}] *)
```

### Delooping: the bar construction and Eilenberg-MacLane spaces

``Operadica`BarConstruction` `` computes with the n-fold bar construction of a
finite abelian group `A` (given by the orders of its cyclic factors). Its
generators are words in words: `BarWord[{1}, {2}]` is `[a|b]` in the first bar
construction, and `BarWord[BarWord[{1}], BarWord[{2}]]` is `[a || b]` in the
second. Its homology is the integral homology of the Eilenberg-MacLane space
`K(A, n)`, given as a list of cyclic summands (`0` for Z, `t` for Z_t).

```wolfram
d = BarDifferential[{3}];
d[BarWord[{1}, {2}]]                       (* [b] - [a+b] + [a], and [0] is dropped:
                                              LBasis[BarWord[{2}]] + LBasis[BarWord[{1}]] *)
d[BarWord[BarWord[{1}], BarWord[{2}]]]     (* LBasis[BarWord[BarWord[{1}, {2}]]] -
                                              LBasis[BarWord[BarWord[{2}, {1}]]] *)

Table[BarHomology[{2}, 2, k], {k, 1, 6}]   (* K(Z_2, 2): {{}, {2}, {}, {4}, {2}, {2}} *)
BarHomology[{4}, 2, 4]                     (* {8}: H_4(K(Z_4, 2)) = Z_8 *)
BarHomology[{2, 2}, 2, 4]                  (* {2, 4, 4} *)
BarHomology[{4}, 3, 5]                     (* {2} *)
```

The space itself is there as a simplicial set. A `k`-simplex of `K(A, n)` is a
flat `n`-form gauge field on a simplex, so a flat `n`-form gauge field on a
triangulated space is a simplicial map to `K(A, n)`.

```wolfram
EilenbergMacLaneSimplices[{2}, 1, 2]       (* the four flat Z_2 gauge fields on a triangle *)
EilenbergMacLaneHomotopy[{2}, 2, 3]        (* {1, 1, 2, 1}: the only homotopy group is pi_2 = Z_2 *)
EilenbergMacLaneHomology[{2}, 2, 4]        (* {4}, from 41 and 768 nondegenerate simplices *)
```

`ChainHomology[bases, d]` in ``Operadica`Graded` `` does the same for any finite
chain complex with integer coefficients, torsion included; `ChainBetti` gives
the rational Betti numbers.

## E-infinity structure of lattice cochains

``Operadica`EInfinity` `` lets the Barratt-Eccles operad act on lattice cochains.
`EInfinityOperation[s][a1, ..., ar]` is a cochain expression like `Cup` and
`HigherCup`: it can be evaluated on a cell, differentiated and compared.

```wolfram
a = Cochain[1, A];  b = Cochain[1, B];  c = Cochain[2, W];

(* arity 2 is the higher cup product, up to a sign *)
CochainEqualQ[EInfinityOperation[{{1, 2}}][a, b], Cup[a, b], 3]                    (* True *)
EInfinityHigherCupQ[1, {1, 2}, 3]     (* theta(e_1)(a, b) = (-1)^(p+q) a u_1 b: True *)

(* the cup-1 product is not a derivation of the cup product ... *)
CochainEqualQ[HigherCup[1][Cup[a, b], c],
  Cup[a, HigherCup[1][b, c]] - Cup[HigherCup[1][a, c], b], 3]                       (* False *)

(* ... but it is one up to an explicit homotopy of arity 3 *)
HirschFormulaQ[{1, 1, 2}, 3]                                                        (* True *)
CochainValue[HirschHomotopy[a, b, c], {x1, x2}, {1, 2}]
(* -A[{x1, x2}, {2}] B[{x1, 1 + x2}, {1}] W[{x1, x2}, {1, 2}] *)
```

The three laws that make the cochains an algebra over the operad, for an
element `s` of degree `m` and cochains of degrees `p1, ..., pr`:

- (L) `d theta_s(a) = (-1)^m [ Sum_j (-1)^(p1+..+p(j-1)) theta_s(.., d aj, ..) - theta_(ds)(a) ]`
- (C) `theta_(s o_j t)(a) = (-1)^(|s||t| + |t|(p1+..+p(j-1))) theta_s(a1, .., theta_t(aj, ..), ..)`
- (E) `theta_(s.p)(a1, .., ar) = sign theta_s(a_(p^-1(1)), .., a_(p^-1(r)))`

They are checked on generic cochains by `EInfinityLeibnizQ`,
`EInfinityCompositionQ` and `EInfinityEquivarianceQ`. The Hirsch formula up to
homotopy, with `H = HirschHomotopy`, reads

```
(a u b) u_1 c - a u (b u_1 c) - (-1)^(q(r-1)) (a u_1 c) u b
   = (-1)^(p+q+r) [ dH(a,b,c) - H(da,b,c) - (-1)^p H(a,db,c) - (-1)^(p+q) H(a,b,dc) ]
```

`H` comes from the element `HirschElement[] = {{1,2,3},{1,3,2},{3,1,2}}`, which
lies in the E_2 stage: the Leibniz rule of the Gerstenhaber operad holds on
cochains up to this homotopy. Any other local multilinear formula can be
entered as `LocalOperation[f, d][a1, ..., ar]`.

Conventions: the action on the interval is the table reduction of Berger and
Fresse; cubes are tensor powers of the interval and the operad acts through
its diagonal. The cup-i products obtained in this way are those of the
lattice layer (Chen-Tata, arXiv:2106.05274, in the convention of
arXiv:2303.06160).

## Bridge

```wolfram
CupAlgebraOverAsQ[3]       (* cochains with the cup product are an As-algebra *)
EInfinityArityTwoQ[3]      (* higher cup products = arity-2 part of an E-infinity action *)

(* the pentagon equation is the confluence of associativity with phases *)
MacLaneCoherenceQ[Semion[], 5]

(* a 4d weight on a 't Hooft flux background = mutual braiding of the fluxes *)
PontryaginFluxPhase[4, 1, z, {2, 2, 2, 2}] == FluxBraidingPhase[ZNAnyons[4, 1], z]

(* the homology of the little cubes is P_n: three little squares have Betti
   numbers 1, 3, 2, the Gerstenhaber operad in arity 3 *)
SimplicialBetti[FacetNerve[SeparationNerve[2, 3]]]    (* {1, 3, 2, 0, 0, 0} *)
LittleCubesHomologyQ[2, 3]                            (* True *)
```

`SeparationNerve[n, k]` is the nerve of a cover of the space of `k` little
`n`-cubes by convex sets (for each pair of cubes, an axis along which one lies
before the other), so it has the homotopy type of that space. The nerve grows
quickly: `k = 2` for any `n`, and `(n, k) = (1, 3), (1, 4), (2, 3)` are feasible.
The stages of the Barratt-Eccles operad reach further:
`BarrattEcclesHomologyQ[3, 3]` compares `1, 0, 3, 0, 2` with `PoissonOperad[3]`.

### E_n structures are cocycles on the n-fold delooping

The associator and the braiding of a pointed category on `A` are a cochain on
the iterated bar construction: `w(a, b, c)` on `[a|b|c]` and `c(a, b)` on
`[a || b]`. Its coboundary consists of the pentagon and hexagon expressions,
and in the third bar construction of the double braiding as well. So a
monoidal, braided or symmetric structure is a cocycle of degree `n + 2` on
`K(A, n)` for `n = 1, 2, 3`.

```wolfram
BarCocycleQ[Semion[], 2]                       (* True: braided *)
BarCocycleQ[Semion[], 3]                       (* False: not symmetric *)
BarCoboundaryTable[ZNAnyons[3, 1], 2]          (* which pentagons and hexagons fail, generator by generator *)
DeloopingClassificationQ[ToricCode[]]          (* True: cocycle on B^n <=> E_n-monoidal, n = 1, 2, 3 *)

(* the number of structures is the order of H_(n+2)(K(A, n)) *)
Table[EnStructureCount[{4}, n], {n, 1, 4}]     (* {4, 8, 2, 2} *)

(* the spin is the value of the cocycle on the cycle [a || a] *)
BarCochainValue[Semion[], BarWord[BarWord[{1}], BarWord[{1}]]]     (* 1/4 *)
```

In the third bar construction `[a || a]` taken twice is a boundary, which is
why a symmetric structure only has bosons and fermions.

### The approximation theorem

For connected `X`, the little cubes with labels in `X` approximate the
iterated loop space: `C_n X ~ Omega^n Sigma^n X`. Rationally the left side is
the free algebra over `P_n = H_*(E_n)` on the homology of `X`, computed from
the characters above, and for a wedge of spheres the right side is known from
the free graded Lie algebra of Hilton and Milnor. The two computations are
independent, and they agree:

```wolfram
LoopSuspensionDimensions[2, {2}, 2]        (* Omega^2 S^4: <|1 -> <|2 -> 1|>, 2 -> <|4 -> 1, 5 -> 1|>|> *)
ApproximationTheoremQ[2, {2}, 4]           (* True *)
ApproximationTheoremQ[3, {1, 2}, 4]        (* True: Omega^3 Sigma^3 (S^1 v S^2), up to arity 4 *)
```

The bracket `[x, x]` of a class of degree `d` is non-zero exactly when `n + d`
is even: it is the Whitehead square of the sphere of dimension `n + d`.

For a point (`X = S^0`) the left side is the space of unordered little
squares, and its homology is the homology of the braid groups. The complex of
Fuks and Vainshtein computes it from the `2^(k-1)` compositions of `k`:

```wolfram
BraidGroupHomology[6]                      (* {{0}, {0}, {2}, {2}, {3}, {}}: Z, Z, Z_2, Z_2, Z_3, 0 *)
BarrattEcclesOrbitHomology[2, 3]           (* {{0}, {0}, {}, {}}: the same for Br_3, from the E_2 stage *)
ModularBetti[BraidGroupHomology[8], 2]     (* {1, 1, 1, 2, 2, 1, 1, 1} *)
KudoArakiDimensions[1, 4]                  (* Omega^2 S^3 modulo 2: generators in the degrees 1, 3, 7 *)
ApproximationTheoremModTwoQ[1, 8]          (* True *)
```

Rationally only `x^k` and `x^(k-2) [x, x]` survive (the free Gerstenhaber
algebra on a class of degree 0). Modulo 2 the Betti numbers count the ways to
write `k` as a sum of powers of 2: the polynomial algebra on `x, Q x, Q Q x,
...`, with the Kudo-Araki (Dyer-Lashof) operation `Q` where the bracket was.
For a sphere of dimension `d >= 1` this is the homology modulo 2 of
`Omega^2 S^(d+2)`.

`H_1` of the braid group is `Z`: `k` equal objects of a braided category see a
braid only through its exponent sum, with one angle, the spin. For little
3-cubes and for the symmetric groups `H_1` is `Z_2`
(`BarrattEcclesOrbitHomology[Infinity, 4, 1]`): bosons and fermions.

### Braiding from paths of little squares

A braided category gives a phase to a path of configurations of little squares
with an object in every square. `PathBraid` reads the braid of the path from
samples, and the counterclockwise exchange of `a` (left) and `b` (right) has
the phase `c(a, b)`; choosing counterclockwise fixes the orientation of the
plane.

```wolfram
(* the exchange of two semions is their spin; e around m in the toric code *)
PathBraidingPhase[Semion[], {{1}, {1}}, SwapPath[2], {0, 1}, 8]                (* 1/4 *)
PathBraidingPhase[ToricCode[], {{1, 0}, {0, 1}}, SwapPath[2], {0, 2}, 16]      (* 1/2 *)

(* composition of the operad: a row of two squares inside the second square *)
row = {{{0, 1/2}, {0, 1}}, {{1/2, 1}, {0, 1}}};
PathBraid[Function[s, LittleCubesCompose[SwapPath[2][s], 2, row]], {0, 1}, 32] (* {1, 2} *)
HexagonFromPathsQ[ZNAnyons[4, 1]]                                              (* True *)
BlockBraidingQ[ToricCode[], {2, 2}]                                            (* True *)

(* in three dimensions the two half turns are the ends of a homotopy *)
PathBraid[SwapHomotopy[0], {0, 1}, 8]                                          (* {1} *)
PathBraid[SwapHomotopy[1], {0, 1}, 8]                                          (* {-1} *)
SymmetricFromPathsQ /@ {Semion[], SuperVec[]}                                  (* {False, True} *)
```

Moving one square past a pair has the phase of the braiding with the product
of the pair, up to associators: written out, this is the first hexagon
equation, and a pair moving past one square is the second. Longer rows
(`BlockBraidingQ`) follow from the hexagons together with the pentagon. In
three dimensions `SwapHomotopy` joins the counterclockwise exchange to the
clockwise one, so the phase can depend only on the homotopy class of the path
if `c(a, b) = -c(b, a)`: E_3 means symmetric, and two equal objects are
exchanged with a sign, as bosons or fermions.

What is computed is the braid read from samples of a path and its phase. That
braids classify paths of configurations in the plane up to homotopy is a
classical fact used here, not something the computation proves.

### Lattice actions are cocycles on K(Z_N, n)

A simplex of `K(Z_N, n)` is a flat field on a simplex, so a lattice action can
be evaluated on it. Its value modulo 1 is a cocycle on `K(Z_N, n)`, and that
cocycle is the data of a category.

```wolfram
x = EMSimplex[3, {{3}, {1}, {0}, {2}, {1}, {3}}];   (* a flat Z_4 field on a tetrahedron *)
DijkgraafWittenWeight[4, 1][x]                 (* 3/4 = (1/16) (A cup dA)(0123) *)
VecZN[4, 1]["Associator"][{3}, {2}, {3}]       (* 3/4: the same number *)
DijkgraafWittenAssociatorQ[4, 1]               (* True: for every flat field *)

(* the Pontryagin square (p / 2N) P(B) on K(Z_2, 2), and the spins p / 4 *)
Table[CharacteristicClassOrder[{2}, 2, 4, PontryaginWeight[2, p]], {p, 0, 3}]   (* {1, 4, 2, 4} *)
PontryaginSpinQ[2, 1]                          (* True: the semion generates H^4 = Z_4 *)
```

The cup-1 term of the Pontryagin square is needed here: `B cup B / 4` alone
is not a cocycle on `K(Z_2, 2)`.

For n = 3 the action is a Steenrod square. On a flat Z_2 3-form field `C`,
`(1/2) Sq^2 C = (1/2) C cup_1 C` is a cocycle on `K(Z_2, 3)` whose class has
order 2: the generator of `H^5(K(Z_2, 3); U(1)) = Z_2`, the fermion as a
symmetric structure (the anomaly of a 2-form Z_2 symmetry in 3+1 dimensions
whose line is the worldline of a fermion).

```wolfram
SteenrodBocksteinQ[2]                          (* True: Sq^1 B = dB / 2 modulo 2, as cochains *)
CharacteristicClassOrder[{2}, 3, 5, SteenrodWeight[3, 2]]     (* 2 *)
SteenrodFermionQ /@ {2, 3}                     (* {True, True}: (1/2) B cup B and (1/2) C cup_1 C *)
```

So the three lattice actions `A cup dA`, `P(B)` and `Sq^2 C` are the monoidal,
the braided and the symmetric structures: E_1, E_2 and E_3.

A flat Z_N field is a flat U(1) field in the Villain form, `(2 Pi At / N,
d At / N)`. On such fields the U(1) Chern-Simons Lagrangian at an even level
`k` is the Dijkgraaf-Witten cocycle of level `-k / 2`: differential cohomology
restricts to group cohomology.

```wolfram
ChernSimonsWeight[4, 2][x]                     (* 1/4, for the flat Z_4 field x above *)
ChernSimonsDijkgraafWittenQ[4, 2]              (* True: the class of DijkgraafWittenWeight[4, -1] *)
ChernSimonsDijkgraafWittenQ[4, 1]              (* False: at an odd level it is not a cocycle *)
```

This is the recognition principle in its discrete form: an invertible E_n
structure on a group is a cocycle on its n-fold delooping, and a map from a
lattice to that delooping is a flat higher-form gauge field. The 't Hooft flux
line above is the same statement on a torus. (For n = 2 and n = 3 the cocycle on
K(Z_N, n) and the cocycle on the bar construction are compared through the
order of their classes; the comparison at the level of cochains is not
implemented yet.)

## Tests

```
wolframscript -file Scripts/RunTests.wls            # everything
wolframscript -file Scripts/RunTests.wls Gauge      # one test file
```

The runner first checks that a single layer loads on its own, then runs
`Tests/*.wlt` and prints the failing test IDs with actual and expected output.

Formulas that involve signs or conventions are fixed first by independent
pure-Python references, which use exact integer and rational arithmetic:

```
python3 reference/cubical_reference.py      # d, cup, higher cup products
python3 reference/gauge_reference.py        # gauge-variation identities
python3 reference/correction_reference.py   # the search for correction terms as linear algebra
python3 reference/encategory_reference.py   # pentagon, hexagons, coherence
python3 reference/operad_reference.py       # symmetric groups, little cubes
python3 reference/ainfinity_reference.py    # Koszul signs, A-infinity, associahedra
python3 reference/presented_reference.py    # Lie, Poisson, Gerstenhaber; little-cubes homology
python3 reference/einfinity_reference.py    # Barratt-Eccles operad and its action on cochains
python3 reference/bar_reference.py          # bar construction, K(A, n), E_n structures as cocycles
python3 reference/simplicial_reference.py   # cochains on simplices, characteristic classes (30 s)
python3 reference/approximation_reference.py   # characters, free algebras, loop spaces of suspensions
python3 reference/loops_reference.py        # the little cubes act on loop spaces
python3 reference/braiding_reference.py     # braids of paths of little squares, braiding phases
python3 reference/steenrod_reference.py     # Steenrod squares of cochains, the fermion on K(Z_2, 3)
python3 reference/braidgroup_reference.py   # homology of braid groups, unordered configurations
python3 reference/villain_reference.py      # Villain fields, differential cochains, Chern-Simons, the theta term
python3 reference/oddlevel_reference.py     # Chern-Simons at odd level: the anomaly and the signs that cancel it
python3 reference/cech_reference.py         # a flat Villain field as a Cech-de Rham cocycle; background fields
python3 reference/star_reference.py         # the star product and its integral on the Cech-de Rham cocycle
python3 reference/grassmann_reference.py    # the sign at odd level as a Grassmann integral
python3 reference/wilson_reference.py       # framed Wilson loops: spin and linking
python3 reference/kuhn_reference.py         # the triangulation of the dual lattice and the sign on its cocycles
python3 reference/latticedb_reference.py    # the formulas of arXiv:2601.15939 as they stand, against the construction here
python3 reference/links_reference.py        # from compact U(1) link variables to Villain fields
python3 reference/array_reference.py        # cochain operations on arrays against the cell-by-cell formulas
python3 reference/observables_reference.py  # Wilson loops, Polyakov loops and paths of link variables
python3 reference/duality_reference.py      # the Villain weight and the exact duality of Z_N cochain models
python3 reference/expectation_reference.py  # exact expectation values of the modified Villain theory
python3 reference/monopole_reference.py     # the partition function, its duality, the monopole sectors (about one minute)
python3 reference/gas_reference.py          # expectation values as sums over monopole sectors (about 90 seconds)
python3 reference/fourier_reference.py      # the same quantities by Fourier transformation, on large lattices
python3 reference/translations_reference.py # the sum over all translates of monopole sectors
python3 reference/pairs_reference.py        # all pairs of a monopole and an antimonopole, and how dilute they are
python3 reference/thooft_reference.py       # 't Hooft operators and the duality that exchanges them with Wilson operators
python3 reference/theta_reference.py        # the theta term on the four-dimensional torus and SL(2, Z) (about one minute)
python3 reference/dyon_reference.py         # 't Hooft operators with the theta term: the Witten effect
python3 reference/xuchen_reference.py       # first comparison with Xu-Chen: the Reidemeister torsion, the Gauss-Milgram sum
python3 reference/chentata_reference.py     # the Grassmann integral of Chen-Tata against GuWenGrassmannSign
python3 reference/csmaxwell_reference.py    # the Chern-Simons-Maxwell theory on the three-torus: the degeneracy Abs[k]
python3 reference/csbulk_reference.py       # the bulk in momentum space: the partition function in closed form, the decay factor
python3 reference/csedge_reference.py       # the chiral edge mode on the half space
python3 reference/csanomaly_reference.py    # the gravitational anomaly 2 Pi Sign[k] / (24 L) from the edge mode
python3 reference/csbulkphase_reference.py  # the bulk zeros come in pairs z1, 1 / Conjugate[z1] and do not contribute
python3 reference/so3flux_reference.py      # SO(3) lattice gauge fields: the Z_2 2-cochain of Shiozaki and Chen
python3 reference/sunflux_reference.py      # PSU(N) lattice gauge fields: the Z_N 2-cochain
python3 reference/pinflux_reference.py      # O(r) -> Pin+(r) and the Stiefel-Whitney cochains; the Whitney sum formula
python3 reference/swmonopole_reference.py   # Z_2 monopoles, the bound on the plaquettes under which there are none, the cochain of W_3 (20 s)
python3 reference/whitney_reference.py      # the lift of a direct sum and the Whitney sum formula for the cochains; the order of the summands and cup-1
python3 reference/simplexflux_reference.py  # the same cochains on simplices: Eq. (23), the order of the vertices, a plaquette as two triangles (10 s)
python3 reference/band_reference.py         # the second Stiefel-Whitney number of band models: Eqs. (27)-(31) of the paper, the Chern number mod 2, the size of the mesh (20 s)
python3 reference/surface_reference.py      # w1 and w2 on triangulated closed surfaces: sums of line bundles on RP^2 and T^2, SO(2) fields and the Chern number (20 s)
python3 reference/fhs_reference.py          # comparison with the lattice Chern number of Fukui, Hatsugai and Suzuki: their numbers, shifted meshes, VillainFromLinks
python3 reference/su2interpolation_reference.py  # SU(2): the interpolation into the plaquettes and the cubes of Zhang and Chen (arXiv:2411.07195), the lines R and T
python3 reference/su2saddle_reference.py  # SU(2): the saddle point of the Chern-Simons phase around a hypercube (Eq. (49) of Zhang and Chen), its sum over a closed lattice, the continuum limit
python3 reference/su2grid_reference.py  # SU(2): the same on grids that follow the field and extrapolated; the sum over a closed lattice with plaquettes interpolated in the second way
python3 reference/su2charge_reference.py  # SU(2): the charge at the saddle point for constant abelian flux and for an instanton cut to the lattice
python3 reference/su2instanton_reference.py  # SU(2): the instanton with its centre anywhere, and the size at which its charge at the saddle point jumps
python3 reference/su2secondway_reference.py  # SU(2): the second way of interpolating the plaquette around the centre of an instanton, with the two values of the charge; the phase around the place where the loop of a cube is -1
python3 reference/su2singular_reference.py  # SU(2): the places where the interpolation into a cube is not defined (Eqs. (54)-(57)), and how often the phases of the two hypercubes turn around them
python3 reference/su2axes_reference.py  # SU(2): Eq. (49) with the axes relabelled and reflected, the closed form for abelian links, and the sum of terms of the boundary cubes (Eq. (73))
python3 reference/su2abelian_reference.py  # SU(2): Eq. (49) for abelian links against the cup products (the mean over the 16 conventions minus the coboundary of a term of the cubes), and Eqs. (24)-(26) of arXiv:2406.06673 in the Villain layer
python3 reference/meshcondition_reference.py  # when the mesh of a band model is fine enough: where the Chern number of the mesh changes, and a sufficient condition (7 s)
python3 reference/geodesic_reference.py     # the links as parallel transport and the angle of a triangle as its solid angle; when a triangulation of the sphere is fine enough
python3 reference/tangent_reference.py      # bundles that are not sums of line bundles: the tangent bundle and the spin-1/2 bundle on the sphere, the planes orthogonal to the lines of RP^2
python3 reference/cswilson_reference.py     # Wilson loops in that theory: the phase of the linking number
python3 reference/csspin_reference.py       # one Wilson loop: the spin 1 / (2 k) and the framing
python3 reference/csframing_reference.py    # the weights of the displaced copies in the phase of one loop (Eq. (7.7) of arXiv:2410.11034 with the weights in closed form)
python3 reference/cslayer_reference.py      # Chern-Simons-Maxwell with a cup product that changes with tau: the flux and Wilson loops across the layer (Fig. 22 of arXiv:2410.11034)
python3 reference/cstwist_reference.py      # the phases across the layer in the terms of Eq. (7.7): a quarter turn of every flux tube, and the two rules down to beta / k = 1 / 80 (1 min)
python3 reference/csflow_reference.py       # where the flux of a static line goes across the layer: the phases as the flux through half planes, the arms of the flux in time, rigid tubes for comparison (1 min)
python3 reference/csramp_reference.py       # a slow change of the cup product over T layers: the two rules of the layer approach a common value (40 s)
python3 reference/csadiabatic_reference.py  # the phase of a slow change of the cup product as a formula, from the theories with a constant chi, against the ramps (45 s)
python3 reference/csslow_reference.py       # that formula in closed form: the overlap of the static flux with itself, the limits m^2 / (4 Pi) and m / (2 Sqrt[2]), four slow changes (6 s)
python3 reference/cschain_reference.py      # a change on one layer solved as a chain for the flux: the two rules of the layer, x and y against the Gaussian integral, the limits (7 s)
python3 reference/csprofile_reference.py    # a profile over several layers as a tridiagonal system: ramps against the Gaussian integral, the approach to the slow change, large m (6 s)
python3 reference/cscycle_reference.py      # the cycle of four changes as one chain: the flux and the phases against the Gaussian integral, the limits m^2 / Pi and m / 5 (6 s)
python3 reference/cssense_reference.py      # the sense of the turn: the reversed cycle, and the net flux of a static line across the four half planes during the cycle (11 s)
python3 reference/csconstant_reference.py   # the slow change for large m: the integral over chi in closed form, the constant -1 from the momenta (0, Pi) and (Pi, 0), the flux across the half planes for ramps (20 s)
python3 reference/cscrossing_reference.py   # the flux across the half planes by the distance from the line, from the chain; its limit for a slow change in closed form (15 s)
python3 reference/csposition_reference.py   # Chern-Simons-Maxwell in position space with a cup product that changes from place to place in any way, against the references in momentum space (5 s)
python3 reference/csquadrant_reference.py   # what is fixed when the cup product changes with the place: the term of the field strength, the flux of a static line by quadrants, the framing weights (15 s)
python3 reference/cupconvention_reference.py  # cup products with other conventions, the homotopies between them, a cup product that changes from place to place; Fig. 21b of arXiv:2410.11034
python3 reference/cscup_reference.py        # the same with the cup product displaced along another diagonal
```

Comparisons with formulas in papers are recorded in Section 4 of
[docs/DESIGN.ja.md](docs/DESIGN.ja.md) with two labels: the strength of the
check, and how independent it is of the paper (A: from another principle, such
as gauge invariance or a quantity on the category side; B: the formula of the
paper is implemented and its numbers are reproduced; C: read from numerical
values). Places where a paper and the computation here do not agree, or where
a paper does not agree with itself, are recorded in
[docs/DISCREPANCIES.md](docs/DISCREPANCIES.md).

## Layout

```
PacletInfo.wl
Kernel/Operadica.wl       loads all layers
Kernel/Trees.wl           operad layer
Kernel/Operads.wl
Kernel/Rewriting.wl
Kernel/LittleCubes.wl
Kernel/Loops.wl
Kernel/Graded.wl
Kernel/AInfinity.wl
Kernel/Presented.wl
Kernel/BarrattEccles.wl
Kernel/BarConstruction.wl
Kernel/EnCategories.wl    category layer
Kernel/Lattice.wl         lattice gauge theory layer
Kernel/Gauge.wl
Kernel/Simplicial.wl
Kernel/Villain.wl
Kernel/NonAbelian.wl
Kernel/EInfinity.wl       bridge
Kernel/Bridge.wl
Tests/*.wlt               one VerificationTest file per layer file
Scripts/RunTests.wls      test runner
Scripts/RunExamples.wls   evaluates the input cells of Examples/*.nb and Templates/*.nb in a plain kernel
Scripts/Benchmark.wls     timings of the evaluation on arrays
Scripts/ExtractTemplates.wls   writes the .wl copies of Templates/*.nb
Examples/*.nb             notebooks: start with Operadica-Tour.nb
Templates/*.nb            notebooks to start from, with .wl copies
reference/*.py            Python references for the conventions
docs/DESIGN.ja.md         design and roadmap
docs/DISCREPANCIES.md     differences between papers and the computations here
```

## How this is developed

The aims and the direction are set by the author. The code in `Kernel/` and
`Scripts/`, the tests, the Python reference implementations and the
documentation are written by Claude (Anthropic) in conversation with the
author. Formulas with signs and conventions are checked first in the Python
references, in exact arithmetic. The tests are run in the Wolfram Language on
the author's machine with Claude Code, which also makes the commits; a version
is committed after all tests have passed there. The author checks the results
with the notebooks in `Examples/`.
