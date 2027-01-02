# Non-abelian gauge groups: extensions by a finite center, and SU(2)

The layer ``Operadica`NonAbelian` `` of [Operadica](../../README.md). This text
was part of the README up to version 0.89.0 and was moved here unchanged. First
the gauge groups SO(3), PSU(N) and O(r), with the lifts of the links and the
cochains with values in the center, on cubic lattices, on simplices and for band
models; then SU(2) lattice fields, with the interpolation and the saddle point
of the Chern-Simons phase of Zhang and Chen (arXiv:2411.07195).

## SO(3), PSU(N) and O(r): the lifts and the cochains with values in the center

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

### Plaquette angles, monopoles and the Bockstein cochain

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

```
(* a U(1) field around one cube of a 3 x 3 x 3 lattice, as rotations in SO(3) after a gauge transformation *)
CenterMonopoles[SO3CenterFlux[links, {3, 3, 3}], 2, {3, 3, 3}]
(* {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1}: the six angles of the cube at {1, 1, 1} add up to 2 Pi *)
```

Such a field is built in [Examples/NonAbelian.nb](../../Examples/NonAbelian.nb),
section 1: `links` is `so3Links[0.22 Pi]` there.

`CenterMonopoles[z, n, dims]` lists the cubes where the coboundary of `z` is not
0 mod `n`, and `BocksteinCochain[z, n, dims]` is `(coboundary of Z) / n` for the
lift `Z` of `z` with the values 0, ..., n - 1. For `n = 2` and no monopoles it
is the cochain of the third integral Stiefel-Whitney class of the paper
(Sec. II D). On the periodic lattice this cochain is always the coboundary of
an integer cochain, so it gives no new invariant there. The bound is checked on
random fields and by a search on one cube in the Python reference. The
derivation has not been compared with the literature, and the bound is
sufficient, not necessary.

### Whitney sums

`WhitneySumLift[w, wp]` is the lift `u(w) u'(wp)` in Pin+(r + rp) of a direct
sum (Sec. II C of the paper), and `LiftedFlux[lifts, dims]` is the 2-cochain of
link variables that are already lifted. With these lifts the Whitney sum
formula holds for the cochains themselves, mod 2 and on every plaquette of the
cubic lattice (Eq. (23) of the paper, there on triangles):

```
{s1, z1} = StiefelWhitneyFlux[links1, dims];
{s2, z2} = StiefelWhitneyFlux[links2, dims];
lifts = Association[KeyValueMap[Function[{key, w}, key -> WhitneySumLift[w, Lookup[links2, Key[key]]]], links1]];
CochainEqualQ[LiftedFlux[lifts, dims], z1 + z2 + Cup[s2, s1], dims, Modulus -> 2]     (* True *)
```

Two fields for this check, on a 4 x 4 lattice, are `e1` and `e2` in section 2 of
[Examples/NonAbelian.nb](../../Examples/NonAbelian.nb).

With the two fields in the other order the cochain is `z1 + z2 + Cup[s1, s2]`.
The two lifts differ by the sign `(-1)^(s1 s2)` on each link (Eq. (21)), and
this product on the links is the cup-1 product of `s1` and `s2`, so the two
cochains differ by the coboundary of `HigherCup[1][s1, s2]`. The paper notes
that this lift depends on the branching structure (footnote 7); for cochains
this is the statement that the cup product is commutative only up to the cup-1
product. The equalities need closed `s1` and `s2`, and no condition on the
size of the plaquettes.

### Simplicial complexes and closed surfaces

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

### Band models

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

### Bundles given by a projector on a triangulated surface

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

### The condition on the mesh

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

## SU(2): the interpolation into the plaquettes and the cubes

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

## SU(2): the saddle point of the Chern-Simons phase around a hypercube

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

How the two terms are computed: the first as a sum over two triangles in every
cell of the grid on the six faces, from the angle and the axis of `T` times the
inverse of the normalized sum of `T` over the grid (the base point of the
volume); the second from the means and the differences over the cells of the
grid.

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

### Grids that follow the field, and the extrapolation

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
authors. Not done: functions for `|nu_c|` (Eqs. (54)-(57)), for the weights and
for the integers on the hypercubes, and SU(N) for `N >= 3`. The comparison with
the construction of Luescher, how fast `|nu_c|` has to vanish and a product of
factors for it, weights chosen here with the sums over the other variables, and
't Hooft lines for abelian links are in subsections and a section below (Python
references only).

## SU(2): the charge at the saddle point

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
to the size 0.90 (0.00002 and 0.002 at the sizes 0.3 and 0.7) and within 0.004
of 1 for the sizes 0.95, 1.00 and 1.2, because for the smaller sizes the
hypercube around the centre has `|q| > 1/2` before `s` is chosen (the guess was
a jump between 0.5 and 0.8). The result does not change under a gauge
transformation, and it stays at 1.004 when every link of the instanton is
multiplied by an element with an angle up to 0.1. This checks the sign and the
normalization of Eq. (49) by a quantity of the whole lattice.
Limits: the instanton is cut at the boundary of the lattice, without images; all
plaquettes were interpolated in the first way; other positions of the centre are
in the next paragraphs; the paper says that the construction of Luescher is this
saddle point for fields with plaquettes near 1, and the comparison is in a
subsection below; the test of `SU2SaddleCharge` in the Wolfram Language is on
2^4 with the abelian flux.

### An instanton on the lattice, and where its charge jumps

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
the eight links there as 1; the sizes at which the construction of Luescher is
not defined, for two of these positions, and the Wilson action of the field at
the sizes of the jumps are in subsections below.

### The two values of the charge on the two branches of the second way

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
the second way matter near the size 0.558. No weights were put in here; the
section on the weights below sums the two ways with a weight chosen there.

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
looked at around one point in one plane. The reading is tried with numbers in
the subsection on `|nu_c|` below.

### The comparison with the construction of Luescher

**SU(2) lattice gauge fields: Eq. (49) against the construction of Luescher** (a
Python reference only, `reference/su2luescher_reference.py`; no function was
added; the predictions were written first, and two of them failed). The paper
says that the geometric construction of Luescher is the saddle point for fields
with plaquettes near 1. Its Appendix A writes the density of Luescher around a
hypercube as a sum of terms of the eight cubes of the boundary (Eq. (64)), which
is equal to Eq. (49) up to a multiple of `2 Pi` that depends on a choice of
gauge. The reference takes the construction as it is written out by Abe,
Morikawa, Onoda, Suzuki and Tanizaki (arXiv:2303.10977, Secs. 3 and 4, here with
`B_p = 0`): the links in the complete axial gauge of a cell, the interpolation
`S` of their Eq. (3.17), which uses powers `u^y` that are not defined at
`u = -1`, the transition functions, and the density `q(n)` at a site of their
Eq. (4.2). The paper of Luescher itself was not opened.

For fields that stay away from the places where a power is not defined, Eq. (64)
computed with these functions agrees with Eq. (49) on each hypercube. For the
field of the tests on 2^4 with link angles up to 0.1 the largest difference over
the 16 hypercubes is 8.7e-5, 1.6e-5 and 2.7e-6 with 4, 8 and 16 intervals; with
angles up to 0.3 it is 5.0e-3, 7.0e-4 and 1.7e-4. The result does not depend on
the order of the directions in the standard transporter of the axial gauge: Abe
et al. take 4, 3, 2, 1, and the order 1, 2, 3, 4 gives the same limit. The
density `q(n)` of Eq. (4.2) is another distribution of the same charge. It uses
the four cubes through a site, each in the gauges of its two cells; Eq. (64)
uses the eight cubes of one cell, all in the gauge of that cell. With angles up
to 0.3 the density `q(n)` differs from Eq. (64) by up to 7.3e-3 and changes by
up to 1.1e-2 with the order of the directions in the transporter, where its
largest value is 6.2e-3. The sums over a closed lattice agree. For the constant
abelian flux (1, 1) on 4^4 the sums of `q`, of Eq. (64) and of Eq. (49), over
`2 Pi`, are 1.99997, 1.99989 and 1.99998 (extrapolated from 2 and 4 intervals);
for the instanton of the size 1.2 at the centre of a hypercube of 4^4 they
are 0.996, 1.001 and 1.003 (8 intervals); for the field of the tests they go
to 0.

The multiple of `2 Pi` changes where an element that is raised to a power
passes -1. For the instanton this happens for one element, the `l` of Eq. (3.17)
on the cube of Eq. (49), in the gauge of the cell that holds the centre: at the
size 0.907698 when the centre is the centre of a hypercube, and at the
size 0.827559 for the centre (1.7, 1.6, 1.55, 1.8). For the second centre the
volume that `S` sweeps on that cube was computed as an integral over the cube:
it drops by `2 Pi^2` at that size, which lowers the density of the hypercube
by 1, while Eq. (49) is continuous there. The phase of Eq. (49) passes Pi, where
the charge at the saddle point jumps, at the size 0.82495. The two sizes differ
by 0.0026, and between them the sum of Eq. (64) should be 0 where the charge at
the saddle point is 1. For the centre of a hypercube the phase of Eq. (49) at
the size 0.907698 is Pi to the accuracy reached (it passes Pi between 0.90771
and 0.90781); no reason is known here why the two sizes should agree in that
position.

Limits: all plaquettes were interpolated in the first way (the construction of
Luescher has no second way). The volumes in the sums above are computed from the
faces of the cubes, which gives them up to a multiple of `2 Pi^2`, so these sums
do not show the integer of the construction of Luescher near the sizes of the
last paragraph; the sum of `q(n)` between the two sizes was not computed with
integrals over the cubes. The weakest field has link angles up to 0.1, far
rougher than the bound on the plaquettes that Abe et al. give for the
construction to be defined; with link angles up to 1.0, Eq. (64) and Eq. (49) on
the one hypercube looked at still differ by 0.013 times `2 Pi`, modulo `2 Pi`,
with 16 intervals. The two predictions that failed: that `q(n)` is a regrouping
of the terms of Eq. (64) (terms on the plaquettes that mix the gauges of two
cells were left out), and that the multiple of `2 Pi` is not 0 near the centre
of the instanton of the size 1.2. The sizes at which an instanton falls through
the lattice in the literature were not compared, and the authors were not asked.

### The Wilson action of the instanton where its charge jumps

**SU(2) lattice gauge fields: the Wilson action of the instanton where its
charge at the saddle point jumps** (a Python reference only,
`reference/su2action_reference.py`; no function was added; the predictions were
written first; three of thirteen failed and one held in part). The field is the
one of `SU2InstantonLinks` above, with its centre kept at the middle of a
periodic lattice `L^4`. Its Wilson action over the action of the instanton in
the continuum is `S / (8 Pi^2)`, that is, `1 / (2 Pi^2)` times the sum of
`1 - Tr[u_p] / 2` over the plaquettes. The plaquettes that go round the lattice
see the cut of the field at the boundary; their part of the sum (the seam) falls
with `L`. At the sizes at which the charge at the saddle point jumps from 1
to 0:

| centre at the centre of | size | `4^4` | `8^4` | `12^4` | `16^4` | on the seam, `4^4` and `16^4` |
|---|---|---|---|---|---|---|
| a hypercube | 0.9078 | 0.7741 | 0.6957 | 0.6864 | 0.6841 | 0.1479, 0.0019 |
| a cube | 0.7551 | 0.6470 | 0.6027 | 0.5981 | 0.5969 | 0.0878, 0.0009 |
| a plaquette | 0.5580 | 0.5034 | 0.4874 | 0.4859 | 0.4856 | 0.0339, 0.0003 |

The number to compare with is 6/11 = 0.5455. With the one-loop lattice spacing
of SU(2), `a` proportional to `Exp[-3 Pi^2 beta / 11]` with `beta = 4 / g^2`,
fields of the size of the lattice spacing with the action `s 8 Pi^2 / g^2` have
a density per physical volume proportional to `Exp[(6/11 - s) 8 Pi^2 / g^2]`,
which grows in the continuum limit when `s` is below 6/11. DeGrand, Hasenfratz
and Zhu (Nucl. Phys. B 475 (1996) 321) state this condition for the smallest
action of the small fields that carry a charge, the dislocations, and cite Pugh
and Teper (Phys. Lett. B 224 (1989) 159) and Goeckeler, Kronfeld, Laursen,
Schierholz and Wiese (Phys. Lett. B 233 (1989) 192) for it; these two papers
were not opened. The action at the jump is above 6/11 for the centre of the
hypercube and of the cube and below it for the centre of the plaquette, on every
lattice (on `24^4`, with the argument `long` of the reference: 0.6830, 0.5964
and 0.4854).

The action grows with the size at each of the five positions of the subsection
on the jumps (the sizes 0.3, 0.6, 0.9 and 1.2 on `12^4`; with `long`, also
from 0.1 to 1.2 in steps of 0.05 on `8^4`), and it is 6/11 at the
sizes 0.757, 0.704 and 0.609 for the three positions of the table (`long`). So
where the charge is 1, the action is above 6/11 for the first two positions; for
the third, the sizes between 0.558 and 0.609 have the charge 1 and an action
below 6/11 of that of the instanton. With the centre at the centre of a link,
where the charge is 1 for every size that was tried, the action goes to
`6 / Pi^2`, 0.6079, as the size goes to 0 (one link equal to -1, six plaquettes
equal to -1; it is 0.607928 at the size 0.02) and grows from there. On the lines
from the centre of the hypercube, 7/8 of the way to the centre of a cube, of a
plaquette, of a link and to a site, the action at the jump
is 0.632, 0.588, 0.648 and 0.904 (`12^4`; 0.686 at the centre of the hypercube):
of the positions that were looked at, only the centre of the plaquette is
below 6/11. At the sizes 2, 5 and 10 the action is larger still, but what grows
there is its part on the seam: for the centre of the hypercube on `12^4` it
is 1.031, 2.649 and 7.956, of which 0.096, 1.894 and 7.660 on the seam, and
without the seam it falls (0.935, 0.756, 0.296). Version 1.0.10 said without
this that the action is above 6/11 where the charge is 1; for these larger sizes
that holds with the seam, on the periodic lattice.

What this says, and what it does not. It is one family of fields and nothing was
minimised, so that 0.486 is an upper bound on the smallest action of a field
with the charge 1 at the saddle point. That bound is below 6/11: by the count
above, the Wilson action does not make such fields rare in the continuum limit.
These fields have the plaquette at the centre near -1, next to the place where
the first way of interpolating is not defined, and the charge here is the one
with all plaquettes interpolated in the first way. The sums over the two ways
and over the other variables of the paper, with weights, are not in it (the
section on weights below has them for weights chosen there; its last subsection
has the charge of these fields with those weights). The count is of one loop and
leaves out the factors in front; the actions of dislocations in the literature,
for other definitions of the charge, were not compared; whether the paper speaks
of dislocations was not checked. The two predictions that failed on the main
question: an action at the jump below 6/11 for the centre of the hypercube and
for the centre of the cube.

## SU(2): the places where the interpolation into a cube is not defined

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

### How fast `|nu_c|` has to vanish

**SU(2) lattice gauge fields: how fast `|nu_c|` has to vanish** (a Python
reference only, `reference/su2nuc_reference.py`; no function was added; the
predictions were written first, and three of them failed, wholly or in part).
The paper asks the factor `|nu_c|` of a cube to go to zero at the places of the
list above and gives no form for it. The reading above, that a smooth `nu_c`
vanishes in proportion to the distance from a place around which the phase
winds, is tried here with numbers. Three factors are used, which are a choice
made here and not the paper's: `m- = Sqrt[(2 + min tr u_c)/4]`, with the
smallest trace of the loop of the cube over a range of heights, which is 0 where
the loop is -1; `m+ = Sqrt[(2 - max tr u_c)/4]`, which is 0 where the loop is 1;
and `d = Sqrt[(1 + Cos[theta])/2]` for the angle `theta` between two directions,
which is 0 where they are opposite. On a closed curve around a place, the
product `G` of the power `2 p` of a factor and `Exp[I phase]`, with the phase of
Eq. (49) of a hypercube next to the cube, is expanded in harmonics of the
parameter of the curve, and `R` is the size of the harmonics other than 1 and -1
over the size of the harmonics 1 and -1. If `G` is a linear function of the two
variables of the plane, with a simple zero, `R` falls in proportion to the size
of the curve. The curves are ellipses with radii in the ratio 2, because on a
circle the factor can be constant, and then the power does not show.

Both faces in the first way: the instanton, the cube and the plane (the size and
`c1`) of the subsection on the two branches above. The loop of the cube is -1 at
the size 0.7551001 and `c1 = 2`, and `m-` is 2.80 to 2.83 times the distance
from that point, in every direction. `R` on ellipses with the radii `2 r` in the
size and `r` in `c1` (32 points):

| `r` | `p = 1/4` | `p = 1/2` | `p = 1` |
|---|---|---|---|
| 0.04 | 0.233 | 0.227 | 0.285 |
| 0.02 | 0.135 | 0.113 | 0.186 |
| 0.01 | 0.097 | 0.056 | 0.151 |

`R` falls in proportion to `r` for `p = 1/2` only, that is, for the factor
itself. The two hypercubes next to the cube give the same `R`, and their phases
turn by `-2 Pi` and `2 Pi`. On the smallest ellipse `m- Exp[I phase]` is fitted
by `alpha ((size - 0.7551001) -+ I kappa (c1 - 2))` with `kappa = 1.006`, the
two signs for the two hypercubes, up to a rest of 0.056 of its size. The same is
found with the ellipse turned by a quarter (at `r = 0.01`: 0.087, 0.033
and 0.143 for the three powers) and with the centre of the instanton in a
general position, `{c1, 1.56, 1.47, 1.62}` (0.096, 0.057 and 0.149). On circles
the three powers give nearly the same `R` (0.026, 0.027 and 0.028 at
`r = 0.01`), because `m-` is nearly constant on them.

A face in the second way: the field and the cube of the table above. In that
field the numerical integral of the phase converges slowly near the places, and
the range in which `G` is linear is small. So the curves are drawn in
coordinates in which the factor is the distance, their size is the value `m0` of
the factor (ellipses with the radii `2 m0` and `m0`, 24 points), and the phases
are extrapolated from 32 intervals. `R` with `p = 1/2` at the six places where
the phase turns (bottom, top; the loop; `m0`):

| bottom, top; the loop | `m0 = 0.05` | 0.025 | 0.0125 | 0.00625 |
|---|---|---|---|---|
| second, second; 1 at 1/4 | 0.563 | 0.299 | 0.147 | 0.070 |
| second, second; 1 at 3/4 | 0.138 | 0.065 | 0.031 | 0.015 |
| second, first; -1 at 3/4 | 0.430 | 0.203 | 0.088 | 0.037 |
| second, first; 1 at 1/4 | 1.466 | 0.644 | 0.301 | 0.145 |
| first, second; -1 at 1/4 | 0.419 | 0.165 | 0.078 | 0.038 |
| first, second; 1 at 3/4 | 0.072 | 0.032 | 0.014 | 0.006 |

At every place `R` with `p = 1/2` falls in proportion to the size once the curve
is small enough (at four of the places, from `m0 = 0.0125` on). At five of the
places, on the smallest curves, `R` is 0.006 to 0.070 with `p = 1/2`,
against 0.08 to 0.10 with `p = 1/4` and 0.14 to 0.16 with `p = 1`, the values at
which these two stay for the cube above. At the sixth (second, first; the loop 1
at 1/4) the three powers separate only on a smaller curve: for
`m0 = 0.003125`, 0.070 with `p = 1/2` against 0.104 and 0.159. Around the three
opposite directions of the list, on ellipses with the radii `2 e0` and `e0` in
the tangent plane of the sphere of directions and with the factor `d`, `R` with
`p = 1/2` goes to zero more slowly than in proportion: for `e0` equal
to 0.1, 0.05, 0.025 and 0.0125 it is 0.136, 0.105, 0.073 and 0.047 for the top
face when both faces are in the second way, 0.137, 0.087, 0.053 and 0.032 for
the bottom face of the kind second, first, and 0.130, 0.083, 0.051 and 0.031 for
the top face of the kind first, second, a factor 1.3 to 1.7 for each halving.
The other two powers do not go to zero there either (0.08 to 0.09 with `p = 1/4`
and 0.14 to 0.15 with `p = 1` on the smallest ellipses).

The item of the list around which the phase does not turn (in a mixed cube, the
loop equal to 1 on the half next to the face in the first way). On curves on
which `m+` is constant, of the values 0.05, 0.025 and 0.0125, the first harmonic
of the phase is 0.159, 0.079 and 0.040 and the second 0.0179, 0.0044 and 0.0013
in the kind second, first (the loop 1 at 3/4), and 0.462, 0.245 and 0.124
with 0.0513, 0.0133 and 0.0034 in the kind first, second (the loop 1 at 1/4).
The first harmonic falls in proportion to the size and the second with its
square, as they do at the same places when both faces are in the first way,
where the places are not in the list (0.056, 0.028 and 0.014
with 0.00100, 0.00025 and 0.00006 at the first place). So the phase is
differentiable there, to the accuracy reached. A reading, not a check: a factor
proportional to the distance would give `nu_c` a cone at such a place and its
square would not, so a `|nu_c|` that is zero at every place of the list and
differentiable would take the factor itself at the items around which the phase
turns and its square at this one. The product is tried in the next subsection.

Limits: planes of two variables in the space of the fields (two for the first
cube, one at each place of the second), one cube of one instanton and one cube
of one field of the tests; the factors are a choice, and the paper has nothing
to compare them with; products of factors, the heights 0, 1/2 and 1 where the
pieces of the interpolation meet, and the places where the height of the
smallest trace jumps were not looked at (the next subsection looks at some of
them); the second hypercube was followed for
the instanton only; with a face in the second way, 16 intervals are not enough
on the smallest curves, and the values from 32 intervals were compared with 64
intervals on three curves only, when this was explored (one of them, on a
smaller ellipse of directions than those above, was wrong with 32). The
predictions that failed: that the six places show the proportionality for `m0`
from 0.1 to 0.025 (two do; all six on smaller curves), that the opposite
directions show it in the same way, and a guess that the phase has a cone at the
item without a turn. The authors were not asked.

### A product of the factors for `|nu_c|`

**SU(2) lattice gauge fields: a product of the factors for `|nu_c|`** (a Python
reference only, `reference/su2nucproduct_reference.py`; no function was added;
the predictions were written first, and two of them failed in part). The
subsection above ends with a reading: a `|nu_c|` that is zero at every place of
the list and differentiable would take a factor proportional to the distance at
the items around which the phase turns and its square at the item without a
turn. Written out for the four kinds of a cube, with `m-(a, b)` and `m+(a, b)`
the factors of the subsection above for the heights from `a` to `b`, `k1` the
direction of the bottom face, `k2'` that of the top face carried to the bottom,
`t` the axis of the loop at the height 1/2, and `d(x, y) = Sqrt[(1 + x . y)/2]`:

| bottom, top | the product |
|---|---|
| first, first | `m-(0, 1)` |
| second, second | `m+(0, 1) d(k1, k2')` |
| second, first | `m+(0, 1/2) m+(1/2, 1)^2 m-(1/2, 1) d(k1, t)` |
| first, second | `m+(1/2, 1) m+(0, 1/2)^2 m-(0, 1/2) d(k2', t)` |

This product is an inference made here, not the paper's, and it is not a
function of the package. It is tried on the field and the cube of the table of
the places above, on curves drawn as in the subsection above: in the coordinates
in which the factor that vanishes at the place (the single factor, below) is the
distance, ellipses with the radii `2 m0` and `m0`, 24 points, phases
extrapolated from 32 intervals, the first of the two hypercubes. `R` of the
single factor and of the product, each with the phase, at the eight places where
the phase turns:

| bottom, top; the loop | single, `m0 = 0.0125` | product | single, 0.00625 | product | the other factors |
|---|---|---|---|---|---|
| first, first; -1 at 1/4 | 0.0676 | 0.0676 | 0.0334 | 0.0334 | 1 |
| first, first; -1 at 3/4 | 0.0454 | 0.0454 | 0.0210 | 0.0210 | 1 |
| second, second; 1 at 1/4 | 0.1472 | 0.1472 | 0.0704 | 0.0704 | 0.7480 |
| second, second; 1 at 3/4 | 0.0310 | 0.0310 | 0.0148 | 0.0148 | 0.7480 |
| second, first; -1 at 3/4 | 0.0882 | 0.0885 | 0.0366 | 0.0368 | 0.3945 to 0.4000 |
| second, first; 1 at 1/4 | 0.3007 | 0.4245 | 0.1447 | 0.2130 | 0.0153 to 0.0227 |
| first, second; -1 at 1/4 | 0.0784 | 0.0788 | 0.0383 | 0.0385 | 0.2449 to 0.2469 |
| first, second; 1 at 3/4 | 0.0137 | 0.0329 | 0.0062 | 0.0162 | 0.1017 to 0.1056 |

The last column is the product over the single factor on the smaller curve. At
every place `R` of the product falls in proportion to the size (by 1.99 to 2.40
for each halving), and the phase turns by `-2 Pi`. At six places it is `R` of
the single factor, to 0.5 percent. At the other two the other factors are small
and change along the curve, which adds harmonics; the change halves with the
curve (at the sixth place of the table a third size, `m0 = 0.003125`,
gives 0.0695 and 0.1051, with the other factors from 0.0168 to 0.0205), so the
zero of the product stays a simple one.

At the two places of the list without a turn, on curves on which `m+` is
constant and equal to `m0`, with `m0` equal to 0.05, 0.025 and 0.0125: the
harmonic 0 of `G` over `m0^2` is 0.09654, 0.09655 and 0.09656 in the kind
second, first (the loop 1 at 3/4) and 0.0879, 0.0800 and 0.0782 in the kind
first, second (the loop 1 at 1/4), and the other harmonics over the harmonic 0
are 0.1733, 0.0868 and 0.0435, and 0.4602, 0.2423 and 0.1228. So the product
vanishes with the square of the distance there and is differentiable, to the
accuracy reached. With the factor not squared the harmonic 0 is proportional to
`m0` (0.0966 times `m0` at the first place, 0.0832, 0.0789 and 0.0780 times `m0`
at the second): a cone.

The height 1/2 of a mixed cube, where the two pieces of the interpolation meet.
In the kind second, first, following the places with the loop 1 from the
height 1/4 to larger heights with the same link, the loop at the height 1/2 is 1
at one point, and its axis `t` is not defined there. Three sets of zeros of the
product meet at this point: the curve of the places with the loop 1 at a height
below 1/2, around which the phase turns; the same curve at the heights
above 1/2, around which it does not; and a ray on which `t` is opposite to `k1`,
around which it turns. On circles of the radii 0.02 and 0.01 the phases of the
two hypercubes turn by `-2 Pi` and `2 Pi` around the curve at the height 0.45,
not at all around it at the height 0.55, and by `-2 Pi` and `2 Pi` around the
ray (at the point where the loop at the height 1/2 has the angle 0.1); with both
faces in the first way they do not turn on any of these circles. So the turn
goes from the curve into the ray, and the powers in the product agree with that.
On the ray, 0.36 from the meeting point, `R` of the product is 0.107, 0.055
and 0.028 on ellipses of the sizes 0.02, 0.01 and 0.005 of `d` (0.069, 0.036
and 0.019 for `d` alone). On the curve at the height 0.45, 0.14 from the meeting
point, it is 1.109, 0.914 and 0.601 for `m0` equal to 0.0125, 0.00625
and 0.003125 (1.251, 0.437 and 0.180 for the single factor): the product is not
yet linear on these curves. The other factors change by a factor 6 around the
smallest of them (from 0.0003 to 0.0018), because `m+(1/2, 1)`, which enters
squared, is zero at the meeting point. On the curve at the height 0.55, with
`m0` equal to 0.02, 0.01 and 0.005, the harmonic 0 over `m0^2` is 0.0403, 0.0372
and 0.0367, and the other harmonics over it are 0.499, 0.292 and 0.150.

Kinks. The product is continuous, and it is not differentiable where the height
of a smallest or largest trace jumps. On the straight segment of `v` from 0 to
the place with the loop -1 at 1/4, the height of `m+(0, 1/2)` jumps from 1/2
to 0 at 0.771 of the way, where the factor is 0.854, and its slope along the
segment goes from 0.124 to 0.069. On the segment to the place with the loop 1
at 3/4, the height of `m-(1/2, 1)` jumps from 1/2 to 1 at 0.876 of the way (the
factor is 0.879), and the slope goes from 0.119 to -0.164. On both segments the
extrema of these two factors are at an end of their range of heights at every
point.

Limits: one cube of one field of the tests, planes of two variables, the first
hypercube (the second for the turns only); phases from 32 intervals, not
compared with 64; one meeting point of one mixed kind, and neither that point
itself nor smaller curves near it; a meeting point with the loop -1 at the
height 1/2 was not found (Newton's method with the link of the top face did not
converge to it); the three opposite directions were not computed (with the links
fixed the other factors are constants there); two segments for the kinks, and
neither what a kink does to a weight nor a smooth replacement of the smallest
and the largest trace. The predictions that failed: that `R` of the product is
within 20 percent of `R` of the single factor at all eight places (at six), and
that the product is linear on the curves near the meeting point at these sizes.
The authors were not asked.

## SU(2): weights, and the variables beyond the links

**SU(2) lattice gauge fields: weights, and the sums over the variables beyond
the links** (a Python reference only, `reference/su2weights_reference.py`; no
function was added; the predictions were written first, and seven of them
failed, wholly or in part). In the paper the links come with further variables:
for each plaquette the way `xi` of interpolating it and, for the second way, a
direction `k`; for each cube an angle `beta_c`, the deviation of its
Chern-Simons phase from the saddle point; for each hypercube an integer `s_h`.
The weight is a product of `W2(tr u_p, xi_p)` over the plaquettes,
`W3(2 |nu_c| Cos[beta_c])` over the cubes and `W4(q_h)` over the hypercubes,
with `q_h = ((d beta)_h + phase_h)/(2 Pi) + s_h`, where the phase is that of
Eq. (49) (this is the path integral of the paper, Eqs. (4) and (16)). The charge
is the sum of the `q_h`, which is the sum of the `s_h`. The paper asks `W2` to
vanish for the first way at `u_p = -1` and for the second way at `u_p = 1` and
to add up to about the Wilson weight, `W3` to be positive and increasing, `W4`
to be positive and decreasing in `|q_h|`, and `|nu_c|` to vanish where the
interpolation into the cube is not defined. It gives no forms and no numbers,
and says that the forms are to be optimized numerically.

The forms used here are a choice and were not optimized: `W4 = Exp[-kappa q^2]`;
`W3 = Exp[2 lambda |nu_c| Cos[beta_c]]` with `|nu_c| = (m-)^(2 p)` and the
factor `m-` of the subsection on `|nu_c|` above; `W2` the Wilson weight times
`(2 + tr u_p)/4` for the first way and times `c (2 - tr u_p)/4` for the second,
which add up to the Wilson weight for `c = 1`; `kappa = lambda = 20` unless said
otherwise. The links are fixed, an instanton on 4^4, and what is computed is the
probability `P(Q = 1)` of the charge 1 when the other variables are summed. The
centre is put in three positions. In each of them the charge at the saddle point
jumps from 1 to 0 at one size (the subsections on the instanton above): at the
centre of a hypercube, whose phase passes `Pi` there; at the centre of a cube,
whose loop passes -1; at the centre of a plaquette, which passes -1.

The sums. Around a minimum (integers `s`, angles near 0) `W3` is replaced by a
Gaussian; the integral over the angles of the 1024 cubes then gives
`Exp[-kappa a.M.a]` with `a = phase/(2 Pi) + s` and `M` the inverse of
`1 + (kappa/(4 Pi^2)) D.Inverse[Lambda].Transpose[D]`, where `Lambda` is
diagonal with the entries `lambda |nu_c|` and `D` is the divergence from the
cubes to the hypercubes. The saddle point and the changes of one integer by 1
or -1 are added. The angle of a cube with `|nu_c|` near 0 is not Gaussian and is
integrated on a grid. For the plaquette the direction is summed on a grid of the
sphere, with the angles of the cubes kept at the saddle point.

Centre of a hypercube (the jump is at the size 0.9078; `p = 1/2`). `P(Q = 1)`
rises through that size without a jump:

| size | charge at the saddle point | `P(Q = 1)` for `(kappa, lambda) = (20, 20)` | `(80, 20)` | `(20, 5)` |
|---|---|---|---|---|
| 0.82 | 0 | 0.027 | 0.0000 | 0.077 |
| 0.875 | 0 | 0.195 | 0.011 | 0.246 |
| 0.9025 | 0 | 0.411 | 0.144 | 0.391 |
| 0.9125 | 1 | 0.503 | 0.306 | 0.448 |
| 0.94 | 1 | 0.736 | 0.857 | 0.608 |
| 0.99 | 1 | 0.941 | 0.9982 | 0.824 |
| 1.08 | 1 | 0.9960 | 1.0000 | 0.961 |

It is 1/2 a little above the size of the jump. The form of `|nu_c|` hardly
enters in this position: `m-` is at least 0.866 on every cube.

Centre of a cube (its loop is -1 at the size 0.7551, where `m- = 0`, and the
phases of the two hypercubes next to it jump by `Pi`). Close to that zero, the
weight of the two hypercubes with the angle of their cube integrated has no
limit at the zero when `|nu_c|` stays 1: on ellipses around it, of the
sizes 0.02 and 0.01, its spread (the largest minus the smallest value, over the
mean) stays at 2.16 and 2.08, while it is 0.81 and 0.41 for `p = 1/2`
(`lambda = 1` in this one check). `P(Q = 1)` on the whole lattice:

| size | `\|nu_c\| = 1` | `p = 1/4` | `p = 1/2` | `p = 1` |
|---|---|---|---|---|
| 0.735 | 0.00003 | 0.00004 | 0.0011 | 0.0220 |
| 0.75 | 0.00003 | 0.00019 | 0.0146 | 0.0341 |
| 0.753 | 0.00003 | 0.00065 | 0.0253 | 0.0364 |
| 0.757 | 0.9855 | 0.653 | 0.0517 | 0.0391 |
| 0.76 | 0.9863 | 0.878 | 0.0865 | 0.0415 |
| 0.775 | 0.9895 | 0.9701 | 0.545 | 0.0630 |
| 0.81 | 0.9944 | 0.9903 | 0.9669 | 0.277 |

With `|nu_c| = 1` the probability jumps from 0.00003 to 0.986, so the weight is
not continuous in the links. With a `|nu_c|` that vanishes at the zero it does
not jump, and the power shows in the slope of `Log[P(1)/P(0)]` against the size.
In the three intervals around the zero (0.750 to 0.753, 0.753 to 0.757, 0.757
to 0.760) the slope is 186, 186 and 184 for `p = 1/2`, a straight line through
the zero; 417, 1991 and 448 for `p = 1/4`, where it grows without bound at the
zero; and 22, 19 and 21 for `p = 1`, where it is smallest at the zero.

Centre of a plaquette (it is -1 at the size 0.5580; the setting of the
subsection on the two branches above). With the first way alone `P(Q = 1)` jumps
from 0 to 1 at that size. With the two ways of that plaquette and the direction
of the second way summed (104 directions) it does not: it is 0.0024 just below
and 0.0027 just above. How large it is depends on choices that the paper leaves
open. At the size 0.70 it is 0.035 for `c = 1` and 0.18, 0.67 and 0.95 for `c`
equal to 0.1, 0.01 and 0.001: with a second way as heavy as the first, this
instanton has the charge 0 with the probability 0.965 well above the jump, and
with a light second way it has the charge 1 again. The factors `m-` of the four
cubes that hold the plaquette are not continuous at the jump in the first way:
their sum drops from 3.68 to 1.60 (the weight of the first way is zero there, so
the total weight stays continuous). With the value of `W3` at the saddle point
included, these factors take part in deciding which way has the larger weight;
`P(Q = 1)` is then at most 0.012 for `lambda = 1` and below 0.00005 for
`lambda = 5`, at the sizes tried. All the values of this paragraph have the
angles of the cubes at the saddle point and the integers of only the four
hypercubes that hold the plaquette summed (said here since version 1.0.14); with
the angles integrated and the other integers summed as well, `P(Q = 1)` at the
size 0.59 is 3.18e-03 for `c = 1` and `lambda = 5` (the subsection on the fields
with an action below 6/11, below). For `lambda = 1` that sum was not computed,
and a sum with the change of one integer only does not apply: on the trivial
field, 256 times the weight of one integer is 3.17 for `kappa = 20` and
`lambda = 1` (the Gaussian form), above 1 (version 1.0.15).

A reading: at the three kinds of sizes where the charge at the saddle point
jumps (for smooth fields that charge is the one of the construction of
Luescher), the distribution with the other variables summed is continuous, and
what makes it so is, in turn, the integer of the hypercube, `|nu_c|` going to
zero, and the zero of `W2`: three of the conditions of the paper. Everything
beyond the continuity is set by choices made here. Limits: one instanton on 4^4
(no images) in three positions; three pairs `(kappa, lambda)` in the first
position and one in the others; the Gaussian in place of `W3` was compared with
the exact `W3`, by sampling the angles, only when this was explored (the
logarithm of the ratio of the two main weights changed by at most 0.01 for
`lambda = 20` and 0.04 for `lambda = 5`), and that check is not in the
reference; changes of two or more integers are not added; for the plaquette the
angles of the cubes are not integrated, only that one plaquette is summed, and
for directions near which the loop of a cube is close to -1 the phases are poor
(up to 3 percent of the sphere); the phases of the hypercubes far from the
centre are taken with 8 equal intervals. No configurations were generated. The
predictions that failed: in the first position, that `P(Q = 1)` is 1/2 below the
jump (it is above), how soon it is near 1 above the jump, and how the width
changes with `kappa`; in the second, how close to the zero it is 1/2, and the
slopes for `p = 1`; in the third, its values at the jump and at the size 0.70.
The authors were not asked.

### The fields with an action below 6/11, with the weights

**SU(2) lattice gauge fields: the charge of the fields with an action
below 6/11, with the other variables summed** (a Python reference only,
`reference/su2window_reference.py`; no function was added; the predictions were
written first; of twelve, two failed and one held in part; what the numbers say
was rewritten in versions 1.0.12 and 1.0.13; the whole sum at one size is of
version 1.0.14). The fields are those of the subsection on the Wilson action
above: the instanton with its centre at the centre of the plaquette `p0` and a
size between 0.558 and 0.609. It has the charge 1 at the saddle point (all
plaquettes interpolated in the first way, the integers of the hypercubes 0) and,
on `12^4`, a Wilson action below 6/11 of that of the instanton. The weights are
those of this section, a choice made here: `W4 = Exp[-kappa q^2]` with
`kappa = 20`, the first way of `p0` with the factor `f+ = (2 + tr u_p)/4` and
the second way with `c (2 - tr u_p)/4`, and, where `lambda` is given, the factor
`Exp[2 lambda m-]` of each of the four cubes that hold `p0` (`W3` with the angle
of the cube at its saddle point and `|nu_c| = m-`). The numbers `kappa`,
`lambda` and `c` are fixed: they do not depend on the coupling. The table has
the probability of the total charge 1 with the two ways of `p0`, the 104
directions of the second way and the integers of the four hypercubes that hold
`p0` summed, the angles of the cubes at the saddle point and the other
integers 0. It is computed on `4^4`; the two columns of the action are the
Wilson action over that of the instanton on `12^4` and on `4^4`; the size 0.590
is in the usual run of the reference, the others need the argument `long`. The
first row is below the jump of the charge at the saddle point, which is then 0;
in the last row the action is above 6/11 on `12^4` as well.

| size | action, `12^4` | action, `4^4` | `f+` | `c = 1` | `c = 0.1` | `c = 0.01` | `c = 0.001` | `c = 1`, `lambda = 5` |
|---|---|---|---|---|---|---|---|---|
| 0.554 | 0.4810 | 0.4980 | 0.00013 | 0.00236 | 0.00235 | 0.00231 | 0.00193 | 3.6e-08 |
| 0.562 | 0.4908 | 0.5088 | 0.00012 | 0.00269 | 0.00273 | 0.00317 | 0.00755 | 8.7e-08 |
| 0.570 | 0.5005 | 0.5194 | 0.00109 | 0.00296 | 0.00338 | 0.00757 | 0.04759 | 9.8e-08 |
| 0.580 | 0.5123 | 0.5325 | 0.00360 | 0.00347 | 0.00498 | 0.01992 | 0.14785 | 1.2e-07 |
| 0.590 | 0.5239 | 0.5454 | 0.00748 | 0.00417 | 0.00762 | 0.04091 | 0.28179 | 1.5e-07 |
| 0.600 | 0.5352 | 0.5580 | 0.01263 | 0.00498 | 0.01139 | 0.07123 | 0.42140 | 2.0e-07 |
| 0.609 | 0.5451 | 0.5692 | 0.01828 | 0.00593 | 0.01603 | 0.10683 | 0.53546 | 2.7e-07 |
| 0.620 | 0.5569 | 0.5827 | 0.02639 | 0.00737 | 0.02358 | 0.16063 | 0.65078 | 4.3e-07 |

The upper end of these sizes depends on the lattice: the action is 6/11 at the
size 0.5901 on `4^4`, 0.6075 on `8^4` and 0.6093 on `12^4`. On `4^4`, where the
probability is computed, the sizes 0.600 and 0.609 have an action above 6/11
(version 1.0.11 did not say this).

What the columns are (version 1.0.13). In all of them the angles of the cubes
are at the saddle point, and the integers of the four hypercubes that hold `p0`
are summed; the other integers are 0. In the four columns for `c` the two ways
of `p0` are weighted with the factors of the plaquette alone: the value of `W3`
at the saddle point, `Exp[2 lambda m-]` for each cube, does not enter, which is
another choice than `W3` of this section (version 1.0.14 says so). The last
column has that value for the four cubes, with `lambda = 5`. No column is the
probability with the other variables (the other integers, the angles of the
cubes) summed. At the six sizes with the charge 1 at the saddle point and an
action below 6/11 on `12^4`, the columns for `c` go from 0.0027 (`c = 1`,
size 0.562) to 0.54 (`c = 0.001`, size 0.609), and the last column from 8.7e-08
to 2.7e-07.

With the first way alone the value is 0.99995 to 0.99996 at the sizes above the
jump; at the size 0.554, below it, it is 2.6e-08, through the integers (`long`).
With the second way alone it is 0.0024 to 0.0055. In the column `c = 1` the part
of the second way is 100 % at the sizes 0.554 and 0.562, 98 %, 95 % and 91 %
at 0.570, 0.580 and 0.590, 86 % and 81 % at 0.600 and 0.609 (`long`). The column
is 0.0024 at the size 0.554, where the charge at the saddle point is 0: it is
not particular to the fields with the charge 1 there.

The whole sum (version 1.0.14; first computed outside the repository when
version 1.0.13 was checked). At the size 0.590, with the angles of all cubes
integrated in the Gaussian form of this section, and with the two ways of `p0`,
the 104 directions and the change of one integer on any of the 256 hypercubes
summed, `P(Q = 1)` is, with `W3` as in this section (`kappa = 20`):

| `lambda` | `c = 1` | `c = 0.1` | `c = 0.01` | `c = 0.001` |
|---|---|---|---|---|
| 5 | 3.18e-03 | 3.18e-03 | 3.19e-03 | 3.27e-03 |
| 20 | 1.52e-05 | 1.52e-05 | 1.52e-05 | 1.52e-05 |

With `W3` as in this section its value at the saddle point, `Exp[2 lambda m-]`
for each cube, enters the weights of the ways. The sum comes from the integers:
for `c = 1` the first way gives 8.6e-08 of it and the directions whose charge
is 1 with the integers 0 give 9.2e-07, for `lambda = 5` (3.6e-23 and 2.2e-22 for
`lambda = 20`). For `c = 1` it is 1.05 times the value of the trivial field, 256
times the weight of one integer there, for both values of `lambda`; for
`c = 0.001` and `lambda = 5` it is 1.08 times that value, the first way then
giving 8.6e-05 of the sum (version 1.0.15; version 1.0.14 gave 1.05 with no
`c`). At the eight sizes of the table it is 3.09e-03 to 3.21e-03 for
`lambda = 5` and 1.47e-05 to 1.54e-05 for `lambda = 20` (`c = 1`; `long`). For
one of the directions alone, the weight of one more integer over that of no
change is 3.2e-03 (`lambda = 5`) and 1.6e-05 (`lambda = 20`). `P(Q = -1)` of the
whole sum is 3.07e-03 for `lambda = 5` and 1.47e-05 for `lambda = 20` (`c = 1`;
version 1.0.15), beside 3.18e-03 and 1.52e-05 for `P(Q = 1)`: this fits the
charge coming from the integers.

Version 1.0.13 compared the weight of one more integer with the column `c = 1`
of the first table; that column has another choice of `W3`, and the comparison
is withdrawn. The whole sum with the choice of the columns for `c` (`W3` over
its value at the saddle point) is in the output of the reference with the
argument `long` and in `docs/DESIGN.ja.md`, as a guide only: for `c = 1`, 79 %
and 78 % of it (`lambda = 5` and 20) come from directions with a cube whose `m-`
is below 0.3, where the Gaussian form was not checked. With 416 directions the
values of the table for `c = 1` are again 3.18e-03 and 1.52e-05 (`long`). Limits
of the whole sum: the Gaussian form, which was not compared with the exact `W3`
on these fields; changes of one integer only; `4^4`.

The directions of the second way are a grid: with 416 directions in place
of 104, at the size 0.590, the column `c = 1` changes from 0.00417 to 0.00404,
and the columns `c = 0.1`, `c = 0.01` and `c = 0.001` by 1.3 %, 0.1 % and 0.3 %
(`long`), so that the last digits of the first table are not converged.

What this says, and what it does not (rewritten in version 1.0.12). With these
weights the probability does not depend on the coupling; for these fields it is
a factor in front in the count of the subsection on the Wilson action.
Version 1.0.11 went on to say that the comparison with 6/11 stays as it is. That
does not follow. With the other variables summed, fields of a smaller action
have a probability of the charge 1 that is not 0 and does not depend on the
coupling either: the size 0.554 of the table, through the second way of the
plaquette; and the trivial field, whose action is 0 and where the second way has
the weight 0, where one integer 1 on one hypercube has the weight
`Exp[-kappa M]` with `M` = 0.834 (the angles of the cubes integrated), which
is 5.6e-08 for `kappa = lambda = 20` (with `M` = 0.567, 1.2e-05 for
`lambda = 5`). At the size 0.590 itself the whole sum is, with `W3` as in this
section and `c = 1`, 1.05 times 256 times that weight (version 1.0.14; 1.08
times for `c = 0.001` and `lambda = 5`, version 1.0.15). So for the weights
chosen here, whose parameters are fixed numbers, the smallest action of a field
that can have the charge 1 is 0, and the count with 6/11 does not apply to the
summed charge as it stands: what it says depends on how the weights depend on
the coupling. The paper gives no form of the weights, and the authors were not
asked.

What the charge 1 costs in `W4`: with the first way and the integers 0, the
exponent of `W4` over `kappa` is the sum of `a^2`, with `a` the phase of a
hypercube over `2 Pi`, when the angles of the cubes are at the saddle point.
With those angles integrated as in this section (`kappa = lambda`) it
is 0.1667, 0.1614 and 0.1563 for the sizes 0.57, 0.59 and 0.609, 0.2022 for the
centre of a hypercube at the size 0.92 and 0.0584 at the size 1.2; for one
integer 1 on the trivial field it is 0.83448. Limits: in the first table the
ways of one plaquette and four integers were summed, with the angles of the
cubes at the saddle point; the exponent is that of one way of carrying the
charge (the first way, the integers 0); one family of fields, and the
probability on `4^4` only; other forms of the weights, and weights that depend
on the coupling, were not tried.

## SU(2): Eq. (49) for another orientation of the axes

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

## SU(2): abelian links and the cup product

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

### The U(1) formulas of Chen in the functions of the Villain layer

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

### 't Hooft lines, for abelian links

**SU(2) lattice gauge fields: 't Hooft lines, for abelian links** (a Python
reference only, `reference/su2thooft_reference.py`; no function was added; the
predictions were written first, and one of them failed in part). A setting
chosen here, which is not in the paper: let `B` be a cochain with the values 0
and 1 on the plaquettes. A cube where its coboundary is odd is a Z_2 monopole,
as in the first section, and a line of such cubes is a 't Hooft line, with
`q = dB` on its cubes. Call a hypercube flat when `dB` is even on its eight
cubes. There `B` is the coboundary mod 2 of signs on the 32 links, the links are
multiplied by these signs, and the phase of Eq. (49) is computed as before
(other signs differ by a gauge transformation). Let `F` be the sum of these
phases over the flat hypercubes, mod `2 Pi`. A weight `Exp[I theta F / (2 Pi)]`
is a theta term away from the lines. The hypercubes that are not flat have no
phase in this setting.

For links `Exp[I a sigma_3]` the multiplied links have the plaquette angles
`f = da + Pi B` (with no folding while `|f| < Pi`), and the phase of a flat
hypercube `h` is the formula of this section: `Phi_h(f)`, which is `1 / (2 Pi)`
times the mean over the 16 conventions of `f cup f`, minus the coboundary of
`M`. On a periodic lattice the coboundary of `M` adds up to zero. By the Leibniz
rule, for each convention, `1 / (2 Pi)` times the sum of `f cup f` over all
hypercubes is `1/2` times the sum of `a cup dB - dB cup a` plus `Pi / 2` times
the sum of `B cup B`. Now `a cup dB` and `dB cup a` are the links of `a` across
a cube of a line, at two opposite corners of the cube. For straight lines in the
direction 4 they add up to the holonomies `H` (the sum of `a_4` along the
direction 4) at these two corners, and the first term is minus the sum over the
lines of `q` times the mean of the two `H`. The mean over the conventions is the
mean over the 8 corners of the cube. So `F` is `W` minus the sum of `Phi_h(f)`
over the hypercubes that are not flat, where `W` is minus the sum over the lines
of `q` times the mean of `H` over the 8 corners, plus `Pi / 2` times the mean of
the sums of `B cup B`; and the sum that is taken off depends on the plaquette
angles of those hypercubes only. This was derived here, by hand, before the
numbers; it is not in the paper. The Villain layer has the same statement for
the theta term of the U(1) theory with one cup product (`VillainWittenSurface`:
half of the charge on each of two copies of the line).

The field: 4^4, with `B = 1` on the plaquettes in the directions 2, 3 at
`x1 = 1` and `x1 = 2`, `x2 = x3 = 1` and every `x4`. Then `dB` is 1 on the cubes
in the directions 1, 2, 3 at `{0, 1, 1, t}` (line 1) and -1 at `{2, 1, 1, t}`
(line 2), and 8 of the 256 hypercubes are not flat. `a` is the minimum of the
sum of `(da + Pi B)^2` plus a noise of the size 0.15; the largest `|f|` is 0.95,
and `B cup B` is zero in every convention. On the 248 flat hypercubes the
phases, computed with the grids that follow the field and extrapolated from 8
intervals, agree with `Phi_h(f)` to 5.9e-8. The sum of `Phi_h(f)` over them
is -0.084004529, and `W` minus the sum over the 8 others is -0.080861822
minus 0.003142707. Among the 16 conventions, `1 / (2 Pi)` times the sum of
`f cup f` over all hypercubes takes four values, -0.217044, -0.159008, -0.047594
and 0.100198, each of them equal to minus the sum over the lines of `q` times
the mean of `H` at two opposite corners (to 1e-15): the conventions differ in
the corners through which the Wilson line goes, and not in its charge.

Holonomies. Adding `phi1 / 4` to `a_4` for `x1 = 0, 1` and `phi2 / 4` for
`x1 = 2, 3` changes `F` by `-(phi1 - phi2)`: exactly in the formula, where the
terms of the 8 hypercubes do not change, and to six digits in the phases (for
`{phi1, phi2}` equal to `{0.6, 0}`, `{1, 0}` and `{0.4, -0.4}`). With the weight
above, a line with `q` carries the charge `-q theta / (2 Pi)` of the U(1) of the
links, one unit at `theta = 2 Pi`: the Witten effect.

Links that do not commute were tried in two ways. First, the links in the
direction 4 on the 8 columns through the corners of the cubes of line 1 are
multiplied by `Exp[I (phi / 4) n . sigma]` with
`n = {Sin[gamma], 0, Cos[gamma]}`. The change of `F`:

| `gamma` | `phi = 0.2` | 0.4 | 0.8 |
|---|---|---|---|
| 0 | -0.200000 | -0.400000 | -0.800000 |
| `Pi / 3` | -0.100018 | -0.200596 | -0.404730 |
| `Pi / 2` | -0.000063 | -0.000255 | -0.000996 |
| `2 Pi / 3` | 0.100002 | 0.200321 | 0.403263 |

It stays within 0.005 of `-phi Cos[gamma]`, as if the charge were coupled to the
part of the holonomy along `sigma_3`, the direction of the flux around the line.
At `gamma = Pi / 2` it is even in `phi` (-0.000242 for `phi = -0.4` and for 0.4,
from 16 intervals). Second, with an SU(2) noise of an angle up to 0.3 on every
link, multiplying one link far from the lines by a rotation of the angle 0.5
changes `F` by 3.3e-5 from 8 intervals and by 2e-6 from 16, and one link of a
cube of line 1 by 0.00222 and 0.00225: as far as these two links show, `F`
depends on the links at the lines only.

Limits: abelian links, but for the last paragraph; one lattice, one `B` with two
straight lines, one field, and one way of turning the holonomy. For links that
do not commute no term is defined on the hypercubes that are not flat, so this
is not a construction of a theta term with 't Hooft lines (a sum that includes
those hypercubes is tried in the subsection on links that do not commute). For
this `B` the terms through which a framing of the lines could enter, `B cup B`
and the cup-1 product of `B` and `dB`, are zero, and nothing is said about them
there; loops of other shapes are in the next subsection, and crossing lines were
not tried. That the formula does not change when `a` is changed by multiples of
`2 Pi` and the folding is put back was checked by hand only. The prediction that
failed in part: that a link of a cube of a line changes `F` by more than 0.01.
The authors were not asked.

### 't Hooft loops of other shapes

**SU(2) lattice gauge fields: 't Hooft loops of other shapes, for abelian
links** (a Python reference only, `reference/su2thooftloops_reference.py`; no
function was added; the predictions were written first, three of them failed,
and the second statement below was not among them). The setting is that of the
previous subsection. `B` is now built from a closed word of steps of the dual
lattice: the dual plaquettes that the word sweeps while it is reduced to nothing
form a sheet, and `B` is 1 or -1 on the plaquettes that they cross, with the
signs for which `dB` is 1 or -1 on the cubes of the loop and 0 elsewhere. The
links are `Exp[I a sigma_3]` with `a` the minimum of the sum of `f^2`,
`f = da + Pi B`: the field of the loop itself. The lattice is `4^4`, and `6^4`
for one loop.

Write `W_eps` for `1 / (2 Pi)` times the sum over all hypercubes of `f cup f` in
the convention `eps` (16 conventions, a sign for each direction), and `n` for
the six sums of `B` over the lattice, one for each plane, with
`Pf = n12 n34 - n13 n24 + n14 n23`. Three statements hold for the 26
configurations of the reference, to rounding.

First, the Leibniz rule gives `W_eps` as a term with `a` and `dB` plus `Pi / 2`
times the sum of `B cup B`, and the term with `a` is half the sum of the
holonomies of `a` along the loop moved by `-eps / 2` and by `eps / 2`. So for
each convention the Wilson line of the previous subsection lies on two
translates of the loop, by half the diagonal of a hypercube, with half the
charge on each.

Second, `W_eps = Pi Pf / L^4` for every `eps`. The field of the loop itself
gives no term that depends on the shape of the loop or on the convention; what
is left comes from the constant part of `f` and falls with the volume. The
reason, found after the numbers: the sum of `f cup g` in the convention `eps` is
the inner product of `f` with the dual of `g` moved by `eps / 2`; a minimum is a
co-exact cochain plus a constant; the dual of a co-exact cochain is exact, and
exact and co-exact cochains are orthogonal. For the octagon below, the sum of
`B cup B` is 1 for two conventions and 0 for the other 14, and half the sum of
the holonomies along the two moved loops is smaller by `Pi / 2` for these two.

Third, with a smooth `alpha` added to `a`, `W_eps` is `Pi Pf / L^4` plus half
the sum of the holonomies of `alpha` along the two moved loops, and the 16
conventions take 8 values (from -0.531824 to 0.561878 for the octagon). So the
conventions differ in where the charge of the Witten effect sits, by half a
diagonal, and not by a term of the loop with itself: no framing of the loop
enters.

The sum `F` of the phases over the flat hypercubes leaves out the hypercubes at
the loop: `F = Pi Pf / L^4 - Cnf + Mnf`, where `Cnf` and `Mnf` are `1 / (2 Pi)`
times the mean cup product and the coboundary of `M`, summed over the hypercubes
that are not flat. For the field of the loop itself:

| loop (steps of the dual lattice) | `Pf` | `Cnf` | `Mnf` | `F` |
|---|---|---|---|---|
| rectangle, 1 1 4 4 -1 -1 -4 -4 | 0 | 0 | 0 | 0 |
| octagon, 1 2 3 4 -1 -2 -3 -4 | 1 | 0.056527 | 0 | -0.044255 |
| A, 1 2 3 -1 4 -2 -3 -4 | 0 | 0 | 0 | 0 |
| B, 1 1 2 3 3 4 -1 -2 -1 -3 -4 -3 | 1 | 0.009660 | 0.022194 | 0.024806 |
| C, 1 2 -1 3 4 -2 -3 -4 | 1 | 0.051208 | -0.006302 | -0.045239 |
| octagon of twice the size, `6^4` | 16 | 0.029154 | 0 | 0.009631 |

No reflection maps the octagon to itself. Under the reflections of the
directions 1 and 4, `Cnf` and `Mnf` change sign. Under the exchange of the
directions 1 and 2 `Cnf` changes sign, and under the rotations (1 2)(3 4) and
(1 2 3) it stays. `Mnf` does neither: for loop C it is 0.005615 after the
exchange, and -0.005615 and -0.025511 after the two rotations (for loop
B 0.022245, 0.020220 and 0.002347; for the octagon 0 in every case). This is the
dependence of Eq. (49) on the order of the axes, now in a sum: the phases of
the 248 flat hypercubes around loop C add to -0.045239, and around its copy
rotated by (1 2 3) to -0.064448, also in the functions of the SU(2) references
(8 intervals; they agree with the formula to 2e-8).

A closed sheet and a strip. `B = 1` on the (1, 2) plaquettes at `x1 = x2 = 1` (a
twist of the boundary conditions) and on the (3, 4) plaquettes at `x3 = x4 = 1`
for `x1` in a set `S`, with two straight lines when `S` is neither empty nor
everything. Then `W_eps = Pi |S| / 4` for every `eps`, and `F`
is 0, 0.608684, 1.521709, 2.434734 and `Pi` for `|S|` from 0 to 4:
`Pi / 2 - Pi / 64` at `|S| = 2`, and the half-integer charge of the two closed
sheets at `|S| = 4`.

Limits: abelian links; the field of the loop itself, and one smooth `alpha`;
`4^4` but for one loop; 8 intervals. `Cnf` and `Mnf` are sums over the
hypercubes that have no phase in this setting, so they are the freedom that a
definition on those hypercubes has; if the formula is used there too, the whole
sum is `Pi Pf / L^4`. For links that do not commute nothing is defined there in
this subsection; the next one tries a definition. What `Cnf` is for large loops,
why `Mnf` vanishes for the octagon and for loop A, and crossing lines were not
looked at. The framing anomaly of Chern-Simons theory is another object and was
not looked at. The predictions that failed: a size for the rectangle (every
`W_eps` is zero there), that the `W_eps` of the octagon differ, and that the
sums of `B cup B` of the strip depend on the convention. The authors were not
asked.

### 't Hooft loops, for links that do not commute

**SU(2) lattice gauge fields: 't Hooft loops when the links do not commute** (a
Python reference only, `reference/su2thooftversions_reference.py`; no function
was added; the predictions were written first, and two of them failed). The
setting is that of the two previous subsections. The links are now the field of
the loop itself with every link multiplied from the left by
`Exp[I s r n.sigma]`, with `r` uniform between -1 and 1 and `n` a random
direction ("the noise `s`"). The lattice is `4^4`.

The sum `F` of the phases over the flat hypercubes depends on how the loop lies
with respect to the axes, and with a noise more so: around loop C with the
noise 0.1 it is 0.000182, and around the copy rotated by (1 2 3) it
is -0.054946. And for links that do not commute the previous subsections have
nothing for the hypercubes of the loop.

Eq. (49) cannot simply be used there. In a hypercube where the loop turns, its
two cubes share a plaquette, the six other cubes form a ball, and signs exist
whose coboundary is `B` off that plaquette. Where the loop goes straight
through, the six other cubes form a ring and no single plaquette will do (loop B
has two such hypercubes, the rectangle four). The term `P` of Eq. (49) is made
of lines in five cubes, but the term `W` uses all eight. With those signs `W`
is 0 for commuting links; with the noise 0.1 it changes by -0.197159 when the
shared plaquette is interpolated in the second way, while `P` does not change.
So Eq. (49) on a hypercube of the loop would be a number that depends on one
more choice. This way was not taken.

For commuting links two statements are exact. The mean, over the 24 lists of the
axes, of the sign of the list times the limit of Eq. (49) is `1 / (2 Pi)` times
the mean of the cup product over its 16 conventions: the terms `dM` cancel (as
quadratic forms in the 32 links, with fractions; no reflection is needed). So
the sum of this mean over the flat hypercubes is `Pi Pf / L^4 - Cnf`, the same
for a loop and for its rotated copy: -0.038936 for loop C, where the
list 1 2 3 4 alone gives -0.045239 and -0.064448. And the formula of a hypercube
is affine in each plaquette angle.

Two choices are made here; neither is in the paper. For a flat hypercube, take
the mean of the sign times Eq. (49) over 96 versions: the 24 lists, with the
roles 2 and 3 reflected or not (the reflections of the roles 1 and 4 change
nothing). The sum of this mean over the flat hypercubes is covariant under the
rotations and reflections of the lattice by construction; that is not a result.
For a hypercube of the loop, take `K`: `1 / (16 Pi)` times the sum, over the
three pairs of complementary planes (with the signs plus, minus, plus) and over
the 16 pairs of plaquettes `p`, `p'` of the two planes, of `v_p . v_p'` at the
corner that `p` and `p'` share, where `v_p` is the logarithm there of the
holonomy of `p` times `(-1)^B`. Two such plaquettes share exactly one corner,
and a holonomy carried around its own plaquette does not change, so no path is
chosen. `S` is the sum of the mean over the flat hypercubes plus the sum of `K`
over the hypercubes of the loop.

`K` does not change under an SU(2) gauge transformation or under the rotation
(1 2 3), and it changes sign under the exchange of the directions 1 and 2 (to
rounding). For commuting links it is the mean cup product over `2 Pi` on every
hypercube, so `S` is then the sum of the formula over all hypercubes:
`Pi Pf / L^4` for the field of the loop itself.

With the noise 0.1 around loop C, the sums of the 96 versions over the flat
hypercubes run from -0.092116 to 0.038526; their mean is -0.026818, the sum of
`K` is 0.056191, and `S = 0.029372` (`Pi / 256`, which is 0.012272, without the
noise). When every link that is not a link of one of the 8 hypercubes of the
loop is set to 1 (871 of the 1024 links), each of the 96 sums changes by less
than 1e-4. So `S` is `F` plus a function of the links of the hypercubes of the
loop alone.

To first order in the noise, `S` should be the formula of the previous
subsection with the component of the noise along `sigma_3`, the direction of the
flux of the loop. Write `S1` for `Pi Pf / L^4` plus the mean over the 16
conventions of half the sum of the holonomies of that component along the two
moved loops:

| configuration | `S` | `S1` | `S - S1` |
|---|---|---|---|
| loop C, noise 0.1 | 0.029372 | 0.026382 | 0.002990 |
| loop C, noise 0.05 | 0.020113 | 0.019327 | 0.000786 |
| loop C, noise 0.1, a second seed | 0.055451 | 0.056216 | -0.000765 |
| loop C, noise 0.1, a third seed | 0.006479 | 0.007005 | -0.000526 |
| loop B, noise 0.1 | -0.041535 | -0.037278 | -0.004257 |

Halving the noise divides `S - S1` by 3.80; a term of second order would give 4.

Turning the holonomy along a line. Take the two straight lines of the subsection
on 't Hooft lines, with the field of the lines themselves (no phase and no `K`
anywhere), and multiply the links in the direction 4 on the 8 columns through
the corners of the cubes of one line by `Exp[I (phi / 4) n.sigma]`, with `n` at
the angle `gamma` from `sigma_3`. Version 1.0.6 computed this turn with 8
intervals of the integration only, and that was not enough. The table gives the
change of the sum of the list 1 2 3 4 minus the link-by-link formula
`-4 ArcTan[Cos[phi / 4], Sin[phi / 4] Cos[gamma]]`, with 8, 16 and 32 intervals:

| `gamma`, `phi` | link by link | 8 | 16 | 32 |
|---|---|---|---|---|
| `Pi / 3`, 0.4 | -0.200501 | 1.58e-4 | 2.06e-5 | 1.85e-6 |
| `Pi / 3`, 0.8 | -0.404040 | 1.71e-4 | 2.26e-5 | 2.19e-6 |
| `Pi / 6`, 0.4 | -0.346699 | 1.57e-4 | 2.00e-5 |  |
| `Pi / 4`, 0.4 | -0.283315 | 1.58e-4 | 2.02e-5 |  |
| `5 Pi / 12`, 0.4 | -0.103851 | 1.59e-4 | 2.12e-5 |  |
| `Pi / 3`, 0.1 | -0.050008 | 9.88e-5 | 1.28e-5 |  |
| `Pi / 3`, 1.6 | -0.833318 | 3.08e-4 | 3.80e-5 |  |
| `Pi / 3`, 3.2 | -1.901730 | 1.40e-3 | 1.59e-4 | 1.85e-5 |
| `Pi / 3`, 4.8 | -3.639558 | 4.20e-3 | 4.99e-4 | 6.05e-5 |

The change goes to the formula as the intervals grow. The formula is minus the
sum, over the four turned links of a column, of the phase of
`Cos[phi / 4] + I Sin[phi / 4] Cos[gamma]`: the diagonal element of the turned
link in the basis in which `sigma_3`, the direction of the flux of the line, is
diagonal. To first order it is `-phi Cos[gamma]` (-0.2 and -0.4 in the first two
rows). The formula for the whole holonomy,
`-ArcTan[Cos[phi], Sin[phi] Cos[gamma]]` (-0.208329 and -0.475433 there), is not
met. A hypercube holds links of the direction 4 of one time only, so the change
is a sum over the four times of one function of the turn of the links of that
time; the table says what that function is, for this kind of turn.

`S`, with all 96 versions, changes by -0.200314 and -0.403833 at 8 intervals
(the numbers of version 1.0.6) and by -0.200479 and -0.404017 at 16 intervals,
for `phi` = 0.4 and 0.8 at `gamma = Pi / 3`: 1.9e-4 and 2.1e-4 from the formula
at 8 intervals, 2.2e-5 and 2.3e-5 at 16. After the turn the versions differ from
one another only by such errors: for `phi` = 0.4 the standard deviation of
the 96 sums is 1.5e-4 at 8 intervals and 1.7e-5 at 16. For `gamma` = 0 the
change is `-phi`, and for `gamma = Pi / 2` it is 0 (-0.400000 and 0.000000 at 8
intervals, for `phi` = 0.4). Version 1.0.6 said here that what is left after
`-phi Cos[gamma]` is neither of the two closed formulas. That was the error of
the integration. At 8 intervals the mean over the versions and the list 1 2 3 4
agree to 3e-5, and the four means over the 24 lists to 2e-5 (`phi` = 0.4). That
did not show the error: the sums of the 96 versions scatter by 1.5e-4 around a
mean that is itself 1.9e-4 off. Version 1.0.7 said here that the versions agree
with one another to 4e-5, which they do not.

More intervals with the noise 0.1 on loop C. The four means over the 24 lists
(the roles 2 and 3 reflected or not) differ by 1.1e-4, 4.0e-5 and 4.9e-5 at 4, 8
and 16 intervals, and from 8 to 16 intervals each of them moves by less
than 5e-6. So the 24 lists alone do not do, which version 1.0.6 left open: at 16
intervals the reflection of the role 2 moves the mean over the 24 lists
by -2.5e-5 and that of the role 3 by -2.4e-5, and the reflections are needed in
the mean. `S` moves by 4e-7 from 8 to 16 intervals, and `S - S1` stays 0.002990.

Two closed formulas, for comparison. Both are `S1` to first order in the noise.
`D` is `S1` with the phase of the diagonal element of the noise factor of each
link, in the basis of `sigma_3`, in place of the `sigma_3` component of its
exponent; it differs from `S1` at third order only (4e-5 at most for the five
configurations of the table of `S1`). `KA` is the sum of `K` over all
hypercubes, flat or not: the cup product of the flux vectors everywhere.

| configuration | `S - S1` | `S - KA` |
|---|---|---|
| loop C, noise 0.1 | 0.002990 | 0.002646 |
| loop C, noise 0.05 | 0.000786 | 0.000533 |
| loop C, noise 0.1, a second seed | -0.000765 | 0.001398 |
| loop C, noise 0.1, a third seed | -0.000526 | -0.001467 |
| loop B, noise 0.1 | -0.004257 | 0.001167 |

Halving the noise divides `S - KA` by 4.96 for the one pair of noises in this
table. Version 1.0.8 concluded from that number that `KA` is not `S` beyond
first order; one pair of noises does not show an order. With the noise halved
four times, from 0.1 to 0.00625 (loop C with three seeds, loop B), `D - S1`
falls by 8.0 each time (third order). `KA - S1` falls by 3.78, 4.13, 5.80
and 4.05 at the last halving (second order; the third of these is still on its
way), but by 1.36, 4.84, 8.10 and 4.34 at the first. Over the square of the
noise, `KA - S1` is 0.0344, -0.2163, 0.0942 and -0.5424 at the noise 0.1
and 0.1623, -0.1452, 0.0107 and -0.4596 at 0.00625, so that at the noise 0.1 it
is 0.21, 1.49, 8.8 and 1.18 times as much. Version 1.0.9 said here of all four
that `KA - S1` is not yet dominated by its second order at the noise 0.1; these
numbers bear that out for the first and the third only, and for loop B the two
values differ by less than a fifth. For `S` itself, loop C with the first seed
at two smaller noises, with the differences over the square of the noise `s`
(the argument `long` of the reference; at 8 intervals, and at 16 where it was
computed):

| noise | `(S - S1) / s^2` | 16 intervals | `(S - KA) / s^2` | 16 intervals | `(KA - S1) / s^2` |
|---|---|---|---|---|---|
| 0.1 | 0.2990 | 0.2990 | 0.2646 | 0.2646 | 0.0344 |
| 0.05 | 0.3145 |  | 0.2132 |  | 0.1013 |
| 0.025 | 0.3194 | 0.3212 | 0.1835 | 0.1853 | 0.1359 |
| 0.0125 | 0.3133 | 0.3237 | 0.1599 | 0.1703 | 0.1534 |

`(KA - S1) / s^2` rises by steps that halve, to about 0.17. `(S - S1) / s^2`
is 0.299 to 0.324 at 16 intervals: `S - S1` is of second order, and `KA` has
about half of it (0.47 at the noise 0.0125). That share is the number of this
loop and seed and not a general ratio: at the noise 0.1, `(KA - S1) / (S - S1)`
is 0.115 for it and 2.83, -1.79 and 1.27 for the second seed, the third seed and
loop B (from the differences of the table of `S - S1` and `S - KA` above; higher
orders are in these numbers). So the statement of version 1.0.8 holds for this
loop and seed: `KA` is not `S` beyond first order, and neither is `D`. At the
noise 0.0125 `S` moves by 1.6e-6 from 8 to 16 intervals, and by 1.15e-6
at 0.025; the first is 0.010 in these ratios, so the 8-interval ratios of the
last row are not good to better than that. Other seeds and loop B were not
computed at the smaller noises.

Under the turn of the holonomy above (`gamma = Pi / 3`, `phi` = 0.4) `KA`
changes by `-phi Cos[gamma]`, -0.200000 (to 1e-9), without the third order of
the link-by-link formula; `D` changes by the link-by-link formula, by its
construction. So the third order comes from Eq. (49) on the flat hypercubes, and
not from the cup product of the flux vectors. No closed formula for `S` beyond
first order is known. Formulas that project the links on a direction of the flux
taken site by site from the plaquettes were worse than `S1` in an exploration
(not in the reference): at corners of the hypercubes of the loop where the flux
of the loop is weaker than the noise, that direction came out 1.3 to 1.6 rad
from `sigma_3`.

Limits: one lattice, `4^4`; 8 intervals where nothing else is said; three seeds,
and two loops with a noise; nothing is proven. That every version of Eq. (49) is
a sum of terms of the cubes is a numerical statement (the section on another
orientation of the axes). The mean over the versions and `K` are choices; `K` is
one covariant term, and others agree with it for commuting links. The covariance
of `S` holds by construction and was not tested. That the 24 lists alone do not
do was seen at 16 intervals for one configuration. The link-by-link formula was
met for one kind of turn: the same on eight columns, with the flux of the line
along one direction everywhere. In the last two rows of the table the difference
is still falling at 32 intervals, and that the limit is the formula is an
extrapolation there. What takes the place of the diagonal element when the
direction of the flux changes from site to site was not looked at. For rough
fields a phase near `Pi` makes the mean over the versions ambiguous. The cost
is 96 times that of one version. The predictions that failed: that the four
means differ by more than 1e-4 at 8 intervals, that their difference is an error
of the integration, and that what is left of the turn after `-phi Cos[gamma]`
at 8 intervals stays at 16. The first `S1` of the table was computed after its
`S`. The authors were not asked.
