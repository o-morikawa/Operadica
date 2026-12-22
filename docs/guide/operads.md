# Operad layer

The layers ``Operadica`Trees` ``, ``Operadica`Operads` ``,
``Operadica`Rewriting` ``, ``Operadica`LittleCubes` ``, ``Operadica`Loops` ``,
``Operadica`Graded` ``, ``Operadica`AInfinity` ``, ``Operadica`Presented` ``,
``Operadica`BarrattEccles` `` and ``Operadica`BarConstruction` `` of
[Operadica](../../README.md). This text was part of the README up to version
0.89.0 and was moved here unchanged.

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

## Operads by generators and relations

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

## Loop spaces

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

## The Barratt-Eccles operad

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

## Delooping: the bar construction and Eilenberg-MacLane spaces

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
