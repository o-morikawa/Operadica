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
This part is work in progress. So far it reproduces known constructions
(Pontryagin square, modified Villain Chern-Simons, Dijkgraaf-Witten) and
published results on U(1) gauge fields in the modified Villain form, on the
lattice Chern-Simons-Maxwell theory, on the lift of SO(3), PSU(N) and O(r)
lattice gauge fields to SU(2), SU(N) and Pin+(r), and on the interpolation of
SU(2) lattice fields; what was compared, and how far, is written in the guides.

The package is described in the tutorial *Operadica: operads, E_n-monoidal
categories and lattice cochains in the Wolfram Language*,
[doi:10.5281/zenodo.25563844](https://doi.org/10.5281/zenodo.25563844). To cite
the package, cite the tutorial; the metadata are in
[CITATION.cff](CITATION.cff).

A short overview of the design is in [docs/DESIGN.md](docs/DESIGN.md). The full
design document and the roadmap are in [docs/DESIGN.ja.md](docs/DESIGN.ja.md)
(Japanese).

## Start here

Open [Examples/Operadica-Tour.nb](Examples/Operadica-Tour.nb) in Mathematica and
evaluate it from the top. It loads the package from the folder above it and
walks through the three parts with pictures: operads by computation (trees,
associahedra, rewriting, little squares), categories by running them (the
pentagon with phases, braiding tables), and lattice computations (the terms of
the cup and higher cup products as cell pictures, gauge variations, 't Hooft
flux). [Examples/ZnAnyons.nb](Examples/ZnAnyons.nb) is a minimal example: for
which `n` and `p` the anyons `Z_n^(p)` satisfy the hexagon equations.

[Examples/NonAbelian.nb](Examples/NonAbelian.nb) and
[Examples/ChernSimonsMaxwell.nb](Examples/ChernSimonsMaxwell.nb) are examples
for the two layers of those names. The first has the Z_2 monopoles of an SO(3)
field, the Whitney sum formula for two O(2) fields, the second Stiefel-Whitney
number of a band model, and the saddle point and the charge of SU(2) fields. The
second has the ground state degeneracy, the phase of two linked Wilson loops,
the spin of a line, the weights of the framing, and the edge mode. The text
after a cell says what the cell gives; the numbers are those of the tests.

[Examples/Villain.nb](Examples/Villain.nb) has examples for the layer
``Operadica`Villain` ``: the Deligne-Beilinson product and its identities, the
theta term and the topological charge, the signs of the odd levels, Z_n duality,
exact expectation values and the duality of the partition function, monopoles.

[Examples/Operads.nb](Examples/Operads.nb) has examples for the operad side: the
axioms of an operad checked by the same functions for words and for little
cubes, relations as rewriting rules, the A-infinity operad and the associahedra,
the Lie, Poisson and Gerstenhaber operads, little cubes acting on loops and
paths of two squares as braids, the Barratt-Eccles operad, and the bar
construction with the homology of Eilenberg-MacLane spaces.

[Examples/Bridge.nb](Examples/Bridge.nb) has examples for the two bridge layers:
the E-infinity operad acting on lattice cochains and the Hirsch formula, E_n
structures as cocycles on the iterated bar construction, the approximation
theorem and the homology of braid groups, braiding from paths of little squares,
and cocycles on K(Z_N, n) from the lattice actions `A cup dA`, `P(B)` and
`Sq^2 C`.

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
| lattice gauge theory | ``Operadica`ChernSimonsMaxwell` `` | Lattice | the lattice Chern-Simons-Maxwell theory of Xu and Chen as a Gaussian integral: the partition function on the three-torus, the propagator and the edge mode, Wilson loops and the weights of the framing, a cup product that changes from layer to layer |
| lattice gauge theory | ``Operadica`NonAbelian` `` | Lattice | lattice gauge fields with the gauge groups SO(3), PSU(N) and O(r): the lifts to SU(2), SU(N) and Pin+(r), and the cochains with values in the center (the 't Hooft flux, the discrete Stiefel-Whitney classes); the Z_n monopoles and a bound under which there are none; for SU(2), the interpolation of a field into the plaquettes and the cubes of Zhang and Chen, and the saddle point of the Chern-Simons phase around a hypercube by numerical integration, on equal intervals, on grids that follow the field, and extrapolated; the charge at the saddle point; the links of an instanton cut to the lattice |
| bridge | ``Operadica`EInfinity` `` | Graded, BarrattEccles, Lattice | the E-infinity operad acts on lattice cochains: higher cup products and the homotopies between them |
| bridge | ``Operadica`Bridge` `` | Trees, Operads, LittleCubes, Loops, Graded, Presented, BarrattEccles, BarConstruction, Lattice, Simplicial, Villain, EnCategories | statements connecting the layers |

```wolfram
PacletDirectoryLoad["/path/to/Operadica"];

Needs["Operadica`"]            (* everything *)
Needs["Operadica`Gauge`"]      (* only the lattice gauge theory layer *)
```

Requires Wolfram Language 12.1 or later. The test runs on record used version
15.0.1. No built-in symbol in `Kernel/`, `Tests/` or `Scripts/` was introduced
after 12.1 (looked up at version 0.90.0); whether an argument form or an option
of an older symbol is newer was not looked at, and the package was not run on
12.1.

## Which layer do I need?

- **I work with lattice gauge fields and want to check an identity or a gauge
  variation.** Load ``Operadica`Gauge` ``. You never have to touch an operad.
- **My lattice is a triangulation, not a hypercubic lattice.** Load
  ``Operadica`Simplicial` `` and evaluate the same expressions with
  `SimplexValue` and `SimplexCochainEqualQ`.
- **I want to build a lattice action for U(1) gauge fields from cochains (BF,
  Chern-Simons) and see how it transforms.** Load ``Operadica`Villain` ``.
- **I want numbers of the lattice Chern-Simons-Maxwell theory: the partition
  function, Wilson loops and their framing.** Load
  ``Operadica`ChernSimonsMaxwell` ``.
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

## Guides

What the functions of each layer do, with examples, the results and their
limits, is described in `docs/guide/`. That text was part of this README up to
version 0.89.0 and was moved there unchanged. The conventions (for example the
curvature `da - 2 Pi n` of a Villain field, and the direction of a link) are
stated where the functions are introduced.

| Guide | Layers | Contents |
|---|---|---|
| [lattice.md](docs/guide/lattice.md) | Lattice, Gauge, Simplicial | cochains, the coboundary, cup and higher cup products; identities proved at a symbolic base point; evaluation on arrays; gauge variations and the search for correction terms; cochains on simplices |
| [villain.md](docs/guide/villain.md) | Villain | U(1) gauge fields in the modified Villain form and the Deligne-Beilinson product; BF and Chern-Simons actions, the anomaly at odd level and spin structures; from link variables to Villain fields; exact expectation values, duality, monopoles, 't Hooft operators and the theta term; the comparison with the lattice Deligne-Beilinson cohomology of arXiv:2601.15939 |
| [chern-simons.md](docs/guide/chern-simons.md) | ChernSimonsMaxwell, Villain, Lattice | the lattice Chern-Simons-Maxwell theory of Xu and Chen (arXiv:2410.11034): partition function, propagator, edge mode, Wilson loops and framing; cup products with other conventions and a cup product that changes from place to place |
| [nonabelian.md](docs/guide/nonabelian.md) | NonAbelian | SO(3), PSU(N) and O(r) lattice gauge fields: lifts, the cochains with values in the center, monopoles, bundles on surfaces and band models; SU(2) lattice fields: the interpolation and the saddle point of the Chern-Simons phase of Zhang and Chen (arXiv:2411.07195), the charge at the saddle point, instantons |
| [categories.md](docs/guide/categories.md) | EnCategories | pointed E_n-monoidal categories: pentagon and hexagon equations, spins and braiding, examples |
| [operads.md](docs/guide/operads.md) | Trees, Operads, Rewriting, LittleCubes, Loops, Graded, AInfinity, Presented, BarrattEccles, BarConstruction | trees and operad axioms, rewriting, little cubes, operads by generators and relations, loop spaces, the Barratt-Eccles operad, delooping and Eilenberg-MacLane spaces |
| [bridge.md](docs/guide/bridge.md) | EInfinity, Bridge | the E-infinity operad acting on lattice cochains; E_n structures as cocycles on the n-fold delooping, the approximation theorem, braiding from paths of little squares, lattice actions as cocycles on K(Z_N, n) |

## Tests

```
wolframscript -file Scripts/RunTests.wls            # everything
wolframscript -file Scripts/RunTests.wls Gauge      # one test file
```

The runner first checks that a single layer loads on its own, then runs
`Tests/*.wlt` and prints the failing test IDs with actual and expected output.

`wolframscript -file Scripts/RunExamples.wls` evaluates the input cells of the
notebooks in `Examples/` and `Templates/`, and
`wolframscript -file Scripts/RunGuides.wls` the code blocks of the guides in
`docs/guide/`, in a plain kernel. Both report the cells or blocks that produce
messages, and they compare the values that the text gives with the results: in a
guide the first comment after an expression, in a notebook the text cell after
an input cell, when it begins with a value.

Formulas that involve signs or conventions are fixed first by independent
pure-Python references in `reference/` (exact integer and rational arithmetic
for identities, floating point for numerical values);
[reference/README.md](reference/README.md) lists them.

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
Kernel/ChernSimonsMaxwell.wl
Kernel/NonAbelian.wl
Kernel/EInfinity.wl       bridge
Kernel/Bridge.wl
Tests/*.wlt               one VerificationTest file per file of Kernel/
Scripts/RunTests.wls      test runner
Scripts/RunExamples.wls   evaluates the input cells of Examples/*.nb and Templates/*.nb in a plain kernel
Scripts/RunGuides.wls     evaluates the code blocks of docs/guide/*.md in a plain kernel
Scripts/Benchmark.wls     timings of the evaluation on arrays
Scripts/ExtractTemplates.wls   writes the .wl copies of Templates/*.nb
Examples/*.nb             notebooks: start with Operadica-Tour.nb
Templates/*.nb            notebooks to start from, with .wl copies
reference/*.py            Python references for the conventions
reference/README.md       the list of the Python references
docs/guide/*.md           what the functions of each layer do, with examples and limits
docs/DESIGN.md            overview of the design
docs/DESIGN.ja.md         design and roadmap (Japanese)
docs/DISCREPANCIES.md     differences between papers and the computations here
CHANGELOG.md              one entry for each version
CITATION.cff              how to cite the package
```

## Versions

From version 1.0.0 on, the names of the public functions, their arguments, and
the conventions stated in their usage messages are not changed within a major
version. A change that breaks them raises the first number of the version; new
functions raise the second, and corrections the third. This is a statement about
the interface. It does not say that the research is finished; the results and
their limits are in the guides, and the changes of each version are in
[CHANGELOG.md](CHANGELOG.md).

## How this is developed

The aims and the direction are set by the author. The code in `Kernel/` and
`Scripts/`, the tests, the Python reference implementations and the
documentation are written by Claude (Anthropic) in conversation with the
author. Formulas with signs and conventions are checked first in the Python
references, in exact arithmetic. The tests are run in the Wolfram Language on
the author's machine with Claude Code, which also makes the commits; a version
is committed after all tests have passed there. The author checks the results
with the notebooks in `Examples/`.
