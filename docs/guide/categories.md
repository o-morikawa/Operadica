# Category layer

The layer ``Operadica`EnCategories` `` of [Operadica](../../README.md). This
text was part of the README up to version 0.89.0 and was moved here unchanged.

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
