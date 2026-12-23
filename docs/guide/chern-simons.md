# Lattice Chern-Simons-Maxwell theory: the comparison with Xu and Chen

The layer ``Operadica`ChernSimonsMaxwell` `` of [Operadica](../../README.md):
the functions `ChernSimonsMaxwell...` and `DisplacedLinkingNumber`, which were
part of ``Operadica`Villain` `` up to version 0.90.0. The text also uses
functions of ``Operadica`Villain` `` and ``Operadica`EnCategories` `` for the
comparison with the papers, and the cup products with other conventions of
``Operadica`Lattice` ``. It was part of the README up to version 0.89.0 and was
moved here unchanged. The Villain form itself is in [villain.md](villain.md).

**Comparison with Xu and Chen.** As a first step towards the non-abelian
constructions of J.-Y. Chen, formulas of the lattice Chern-Simons-Maxwell
theory of Xu and Chen (arXiv:2410.11034, published as JHEP 08 (2025) 062, and
arXiv:2601.04318) are turned into tests.
`TorusReidemeisterTorsion[{2, 2, 3}]` is 1 (their Eq. (5.12)), from
`CoboundaryPseudoDeterminant[k, dims]`, which is `(V tau)^Binomial[d - 1, k]`.
`GaussMilgramSum[ChernSimonsAnyons[k]]` is `Sqrt[k] Exp[2 Pi I / 8]` at even
levels and 0 at odd levels.

## Partition function and degeneracy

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

## Propagator, edge mode and gravitational anomaly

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

## Wilson loops: linking number, spin and framing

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

## Cup products with other conventions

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

## A convention that changes across a layer (Section 7.2 of Xu and Chen)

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

### Where the flux goes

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

### A slow change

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

### One layer, solved exactly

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

### A profile over several layers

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

### The flux across the two half planes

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

### A full cycle of the convention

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

### The change as a term of the field strength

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

### The kernel in position space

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
