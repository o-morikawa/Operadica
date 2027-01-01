# Operadica: an overview of the design

This is a short overview: the layers and their dependencies, the principles of
the design, how results are checked, and the known limits. The full design
document is [DESIGN.ja.md](DESIGN.ja.md) (Japanese); it has the conventions, the
record of each comparison with a paper, the roadmap and the record of the test
runs. What the functions of each layer do is described in the guides in
[guide/](guide/).

State at version 1.0.14: 19 layers, 387 public symbols, 473 tests in 20 files,
93 Python references. From version 1.0.0 on the names, the arguments and the
conventions of the public functions are not changed within a major version.

## 1. Aim

The first aim is to make the standard theory of operads something that can be
computed in Mathematica, on a path that leads to May's recognition theorem. The
package does not prove the theorems: it makes their statements, and the parts
from which their proofs are built, executable. A general statement of weak
equivalence stays outside (a proof by hand, or a proof assistant).

The second aim is to look for a constructive way to write lattice gauge theories
on cochains. A lattice action is written with the coboundary, the cup product,
the higher cup products and the homotopies between them that an E-infinity
operad gives. Abelian gauge fields are taken in the modified Villain form (a
real connection and an integer flux), and their actions are built from the
Deligne-Beilinson product. Gauge variations and discrete invariances are checked
symbolically, and an action is read as a cocycle on K(A, n) and compared with
the quantities on the side of categories (associator, braiding, spin).

This is not a replacement for lattice gauge theory in the form of Wilson: the
dynamics of nonabelian gauge fields is not carried by cochains. What cochains
reach is abelian fields, background fields of higher-form symmetries, anomalies,
and topological terms such as the theta term. So far this part reproduces known
constructions and published results; what was compared, and how far, is written
in the guides.

## 2. Layers and dependencies

There are 19 layers in four groups. A layer is one context
(``Operadica`Trees` `` and so on) and one file of `Kernel/`. What each layer
gives is in the table of the [README](../README.md).

| Group | Layer | Depends on |
|---|---|---|
| operad | Trees |  |
|  | Operads | Trees |
|  | Rewriting | Trees |
|  | LittleCubes |  |
|  | Loops | LittleCubes |
|  | Graded | Trees |
|  | AInfinity | Trees, Graded, Rewriting |
|  | Presented | Graded |
|  | BarrattEccles | Graded |
|  | BarConstruction | Graded |
| category | EnCategories |  |
| lattice gauge theory | Lattice |  |
|  | Gauge | Lattice |
|  | Simplicial | Lattice |
|  | Villain | Lattice |
|  | ChernSimonsMaxwell | Lattice |
|  | NonAbelian | Lattice |
| bridge | EInfinity | Graded, BarrattEccles, Lattice |
|  | Bridge | Trees, Operads, LittleCubes, Loops, Graded, Presented, BarrattEccles, BarConstruction, Lattice, Simplicial, Villain, EnCategories |

- A layer can be loaded alone; the layers it depends on are loaded with it, and
  the dependencies go one way. ``Needs["Operadica`"]`` loads everything.
- The category group and the lattice group do not depend on the operad group. To
  compute a gauge variation on the lattice one loads ``Operadica`Gauge` `` and
  does not meet an operad.
- That the three groups are about the same thing is stated only in the bridge:
  the E-infinity operad acts on lattice cochains (EInfinity), and E_n
  structures, braided categories and lattice actions are compared as cocycles on
  K(A, n) (Bridge).
- In the lattice group, the layers above Lattice do not depend on each other.
  Three short internal functions are copied from Villain to ChernSimonsMaxwell
  to keep it so.

## 3. Principles

- Cochains come first. Lattice cochains with the coboundary, the cup product and
  the higher cup products are the first example of an algebra in the package,
  not an application that is added later. The operations that lattice gauge
  theory uses for higher-form symmetries, anomalies and the Pontryagin square
  are then examples of the operad itself.
- Expressions stay symbolic. A cochain expression such as
  `Cup[a, Coboundary[b]]` is not evaluated until it is put on a cell. It can be
  compared with the formula of a paper, and a replacement such as
  `a -> a + Coboundary[lam]` acts on it as it stands. Values come out in the
  index notation of the lattice: `f[x, {mu, nu}]` is the value on the plaquette
  at `x` in the directions `mu` and `nu`.
- Exact where it is possible. A phase is a rational number modulo 1, so that the
  pentagon and hexagon equations are checked exactly, and identities of cochains
  are checked with symbols or with integers and rationals. Floating point is
  used where a quantity needs it (Gaussian integrals on a lattice, numerical
  integration); the test then compares within a tolerance or after rounding.
- Conventions follow the literature. Where a sign or an orientation is a choice,
  the code and the test say which formula of which paper it follows, and the
  guide states the convention where the function is introduced.
- One interface for one kind of object. An operad is an association with the
  keys `"Elements"`, `"Compose"` and `"Unit"`, and `"Action"` or
  `"Differential"` where it has them, so that the same functions check the
  axioms of all operads. A check returns whether it passed, how many cases were
  checked, the counterexamples, and its strength (Section 4).
- The usage message carries the definition: the forms of the call, what is
  returned, the formula and the conventions that define it, and when the result
  is `$Failed`. Results that were obtained with a function, and methods, are in
  the guide of its layer. The public names are fixed by a test: the names in the
  context of each layer must be the list that is written in
  `Tests/Operadica.wlt`.

## 4. How results are checked

**Tests.** Every file of `Kernel/` has a file of `VerificationTest`s in
`Tests/`. A message that a test does not expect is a failure. A version is
committed after all tests have passed in the Wolfram Language; the record of the
runs is Section 9 of DESIGN.ja.md.

**References first.** A formula with signs or conventions is first written as a
small program in Python (`reference/`, standard library only; exact integers and
rationals for identities, floating point for numerical values). The expected
values of the tests are taken from it, or derived from the definitions. For a
comparison with a paper, the value that is expected from the paper is written
down, with the number of the equation, before the comparison is run.

**Strength.** A check is recorded with how strong it is.

1. By construction. A free operad satisfies the axioms because its composition
   is grafting; the tests look for errors of the implementation.
2. Exhaustive over a finite set: finite operads, algebras and categories. Within
   that range it is a proof. For an operad given by generators and relations,
   `OperadZeroQ` returning `True` proves the identity in that arity.
3. Symbolic identity. The values of a cochain, and the endpoints of little
   cubes, are independent symbols. Cochain operations are local and invariant
   under translations, so that the check at one symbolic base point is a proof
   for all hypercubic lattices of that dimension and all commutative rings of
   coefficients.
4. Confluence. For a finitely presented operad whose rewriting rules terminate,
   local confluence up to the arity of the critical pairs fixes the normal forms
   in all arities.
5. A given lattice and a given configuration. The lattice, the configuration,
   and whether the arithmetic is exact or in floating point with a tolerance,
   are recorded. It says nothing about other lattices, the continuum limit or
   the thermodynamic limit.
6. Statistics over an ensemble of configurations. There is none so far, because
   the package does not generate configurations.

**Independence.** The Wolfram Language code and the Python reference are written
by the same reader of the same paper, so their agreement does not check how the
paper was read. A comparison with a paper therefore has a second label.

- A: a check from a principle other than the formula of the paper, such as gauge
  invariance, integrality, a duality, a quantity on the side of categories, or
  an identity that was derived here before the paper was read.
- B: the formula of the paper is implemented, and its formulas, numbers or
  figures are reproduced. A misreading is not detected.
- C: read from numerical values (a fit, the form of a weighted average). There
  is no derivation.

The aim is at least one check of class A for each main claim; a claim that has
only B and C is said to be so. The comparisons are listed in Sections 4.4 to 4.6
of DESIGN.ja.md, one line for each: the claim, the equation, the test, the two
labels, and the conditions.

**Discrepancies.** A place where a paper and the computation here do not agree,
or where a paper does not agree with itself, is recorded in
[DISCREPANCIES.md](DISCREPANCIES.md) and put in a class: misprint, implicit
condition, convention, our misreading, or error. The class "error" is used only
after the authors of the paper have confirmed it. The documents say which
property was checked, on which lattice and configuration, with which strength
and independence; they do not say that a formulation was shown to be correct.

**Examples.** `Scripts/RunGuides.wls` evaluates the code blocks of the guides,
and `Scripts/RunExamples.wls` the input cells of the notebooks. A block or a
cell with a message fails. Where the text after an expression begins with a
value, the result must be that value, within the digits that are written. Of an
example without a value in the text, only the absence of messages is known.

## 5. Known limits

- What a check does not show. A statement for all arities or all degrees needs
  induction, and a weak equivalence is not checked at all; such statements are
  checked in the arities and degrees that were computed. A check of strength 5
  holds for the lattices and the configurations that were used.
- No ensembles. Generating configurations (Monte Carlo) is not part of the
  package. Expectation values are those that have exact formulas or are sums
  over sectors (the modified Villain theory as a free field, the Gaussian
  integrals of the Chern-Simons-Maxwell theory). A sum over monopoles with at
  most one pair is usable only when the monopoles are dilute.
- One reader. The code, the tests, the Python references and the documents are
  written by Claude in conversation with the author (see the README). The
  agreement of the two implementations is not an independent check of how a
  paper was read; the checks of class A are. Some formulas were derived here and
  are not taken from a paper, for example the weights of the framing, the bound
  for the monopoles, and the condition on the mesh of a band model.
- Lattices. The lattice layers are written for hypercubic lattices, periodic
  ones where fields are evaluated on arrays. Cochain expressions can also be
  evaluated on simplices, and the NonAbelian layer has functions for simplicial
  complexes, but general triangulations are not treated in the Villain layer.
- Nonabelian fields. For SO(3), PSU(N) and O(r) the package has the lifts and
  the cochains with values in the center, away from the places where the lift is
  not determined. For SU(2) it has the interpolation of Zhang and Chen and the
  saddle point of the Chern-Simons phase, by numerical integration. Python
  references compare that saddle point with the construction of Luescher,
  compute the Wilson action of an instanton where its charge there jumps,
  explore how `|nu_c|` has to vanish (with a product of factors for it) and
  what the sums over the variables beyond the links do, with weights chosen
  there, and write the phases away from 't Hooft loops with the cup products
  when the links commute. For links that do not commute a reference tries a
  sum that includes the hypercubes of a loop, with two choices made there (a
  mean over the versions of the saddle point, and a term of the plaquettes).
  Not done: functions for `|nu_c|`, the weights and the integers on the
  hypercubes, the generation of configurations, a function or a proof for a
  theta term with 't Hooft lines, and SU(N) for `N >= 3`.
- Operads. The composition of the surjection operad, the two-sided bar
  construction as a simplicial object, and the operad of parenthesized braids
  are not implemented. The approximation theorem is checked through the equality
  of Poincare series: rationally up to arity 4 for wedges of spheres, and with
  Z_2 coefficients for `n = 2` up to weight 8 for one sphere.
- Versions. The package states Wolfram Language 12.1 or later; the runs on
  record are all on 15.0.1.
- Notebooks. The scripts evaluate the cells in a kernel and do not draw. How a
  notebook looks is checked by opening it.
