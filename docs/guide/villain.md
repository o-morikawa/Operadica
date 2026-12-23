# U(1) gauge fields: the Villain form and the Deligne-Beilinson product

The layer ``Operadica`Villain` `` of [Operadica](../../README.md). This text was
part of the README up to version 0.89.0 and was moved here unchanged. The
lattice Chern-Simons-Maxwell theory, part of this layer up to version 0.90.0, is
the layer ``Operadica`ChernSimonsMaxwell` `` and has its own guide,
[chern-simons.md](chern-simons.md).

## Villain fields and the Deligne-Beilinson product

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

### Differential cochains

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

## Towards the quantum Chern-Simons theory: staggered modes and odd level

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
tube = THooftFluxCochain[{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, dims];
AllTrue[Tuples[{1, -1}, 3], Function[s,
  GuWenGrassmannSign[dims, SpinStructureHolonomy[s]][tube] === SpinStructureSign[dims, s][tube]]]    (* True *)
```

Among the 720 orders of the six faces of a cube, only this cyclic order gives
a quadratic refinement of the cup-1 pairing. The formula has not been compared
term by term with the Grassmann and Majorana weights of the literature.

## Compact link variables as Villain fields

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

### Wilson loops and Polyakov loops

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
LinkPathAngle[Cochain[1, fa], {x1, x2}, {1, 2, -1, -2}]          (* around a plaquette: the value of Coboundary *)
```

These are values on one configuration; averages over an ensemble are left to
the user.

## The Villain weight and an exact duality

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

## Exact expectation values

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

## The partition function, duality and monopoles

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

## Wilson loops with monopoles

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

## Large lattices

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

## 't Hooft operators and the duality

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

## The theta term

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

### 't Hooft operators with the theta term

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

## Grassmann integral of Chen and Tata, framed Wilson loops, background fields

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
dims = {3, 3, 3};                                                    (* the lattice of two and zero above *)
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

## Cocycles of Cech-de Rham type and the lattice Deligne-Beilinson cohomology

A flat Villain field is also a cocycle of Cech-de Rham type for the cover of
the three-torus by the unit cubes, the form of the lattice Deligne-Beilinson
cohomology of Y. Ikeda (arXiv:2601.15939, published as JHEP 09 (2026) 059): a
local connection `A_p` on each cube, integer transition functions `Lambda_pq`
on intersections and integers `N_pqr` on triple intersections. They are built
from `(a, n)` by descent, and the Chern numbers of the Cech cocycle `N` are the
fluxes of `n`:

```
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

```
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

### The formulas of the paper as they stand

The formulas of that paper are also implemented as they stand, for comparison.
There the patches of every simplex are sorted by a total order, and the cycle
of the three-torus is a different chain: its tetrahedra triangulate a dual cube
with four tetrahedra around a body diagonal and two at corners
(`LatticeDBCycle`). The integral computed that way agrees with the one above
modulo 1 (`LatticeDBStarIntegral`); the integer by which they differ depends
on the order and can be odd. The half-integer integral of the paper,

```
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
