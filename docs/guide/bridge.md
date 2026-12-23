# The E-infinity structure of lattice cochains, and the bridge between the layers

The layers ``Operadica`EInfinity` `` and ``Operadica`Bridge` `` of
[Operadica](../../README.md). This text was part of the README up to version
0.89.0 and was moved here unchanged.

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
z = {{0, 1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, -1, 0}};      (* one unit of flux in the planes 12 and 34 *)
PontryaginFluxPhase[4, 1, z, {2, 2, 2, 2}] == FluxBraidingPhase[ZNAnyons[4, 1], z]      (* True: both are 1/4 *)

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
