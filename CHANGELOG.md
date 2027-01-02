# Changelog

One entry for each version, newest first: the date of the commit and its
message. A version is committed after all tests have passed in the Wolfram
Language; the record of the runs, with the number of tests, is in Section 9 of
docs/DESIGN.ja.md (Japanese). Commits that are not versions are left out.

## 1.0.15 (2027-01-02)

Corrections to version 1.0.14; a Python reference and documents only, no
function and no test was added. Version 1.0.14 said that the whole sum at the
size 0.59 is 1.05 times the value of the trivial field. That is its value for
c = 1, for lambda = 5 and for lambda = 20; for c = 0.001 and lambda = 5 it
is 1.08 times that value, the first way then giving 8.6e-05 of the sum. The
documents now name c where they give the ratio (the entry of version 1.0.14 in
CHANGELOG.md gave it after the values for c from 1 to 0.001). P(Q = -1) of the
same sum is 3.07e-03 for lambda = 5 and 1.47e-05 for lambda = 20 (c = 1),
beside 3.18e-03 and 1.52e-05 for P(Q = 1), which fits the charge coming from the
integers. The note that version 1.0.14 added to the subsection of version 1.0.3
on the weights gave a number for lambda = 5 only. For lambda = 1 the whole sum
was not computed, and a sum with the change of one integer only does not apply:
on the trivial field, 256 times the weight of one integer is 3.17 for kappa = 20
and lambda = 1 (the Gaussian form), above 1. The comparison that version 1.0.14
withdrew stood also in the description at the head of
reference/su2window_reference.py of version 1.0.13, which the entry of
version 1.0.14 did not name. In that file the description of the function
whole_way called the logarithm of a weight a ratio to the first way; only its
determinant and its factors m- are taken over those of the first way, and the
constant that is left is the same for all ways, so that no value changes.
reference/su2window_reference.py has two more lines in the usual run. The four
points were found when version 1.0.14 was checked.

## 1.0.14 (2027-01-02)

The whole sum for a field with an action below 6/11, and corrections to
version 1.0.13; a Python reference and documents only, no function and no test
was added. Version 1.0.13 said that no column of the table of version 1.0.11 is
the probability of the charge 1 with the other variables summed. That sum is now
computed at the size 0.59: the angles of all cubes integrated in the Gaussian
form of version 1.0.3, and the two ways of the plaquette, the 104 directions of
the second way and the change of one integer on any of the 256 hypercubes of 4^4
summed. With W3 as in version 1.0.3, whose value at the saddle point enters the
weights of the two ways, P(Q = 1) is 3.18e-03 to 3.27e-03 for lambda = 5
and 1.52e-05 for lambda = 20, for c from 1 to 0.001 (kappa = 20). It comes from
the integers: for c = 1 and lambda = 5 the first way gives 8.6e-08 of it and the
directions whose charge is 1 with the integers 0 give 9.2e-07. It is 1.05 times
the value of the trivial field, 256 times the weight of one integer there, for
both values of lambda. Limits: the Gaussian form, which was not compared with
the exact W3 on these fields; changes of one integer only; 4^4. The sum was
first computed outside the repository when version 1.0.13 was checked;
reference/su2window_reference.py has it now (two more lines in the usual run,
three more with the argument long).

Corrections to version 1.0.13. Its entry in CHANGELOG.md,
docs/guide/nonabelian.md and docs/DESIGN.ja.md compared the weight of one more
integer with the column c = 1 of that table ("of the size of" it for lambda = 5,
"less than a hundredth of" it for lambda = 20). The columns for c have another
choice of W3, in which its value at the saddle point does not enter the weights
of the two ways, so that the comparison says nothing about the whole sum; it is
withdrawn, and the documents now name that choice. The whole sum with that
choice is in the output of the reference with the argument long and in
docs/DESIGN.ja.md, as a guide only: for c = 1, 79 % and 78 % of it (lambda = 5
and 20) come from directions of the second way with a cube whose m- is
below 0.3, where the Gaussian form was not checked. The subsection of
version 1.0.3 on the weights says that P(Q = 1) is below 0.00005 for lambda = 5
when the value of W3 at the saddle point is included; that value, too, has the
angles of the cubes at the saddle point and the integers of only four hypercubes
summed, and the documents now say so. Both points were found when version 1.0.13
was checked.

## 1.0.13 (2027-01-01)

Corrections to version 1.0.12; a Python reference and documents only, no
function and no test was added. The table of version 1.0.11, for the fields with
an action below 6/11, was read as the probability of the charge 1 with the other
variables summed: the guide and the reference of versions 1.0.11 and 1.0.12 said
that the choices c and lambda move that probability between about 1e-7 and
about 0.5, and the entry of version 1.0.11 in CHANGELOG.md gives 1e-7 to 3e-7 as
the probability when the factor of the cubes enters the choice between the ways.
No column of the table is that probability: in all of them the angles of the
cubes are at the saddle point, and only the integers of the four hypercubes that
hold the plaquette are summed. With the angles of the cubes integrated (the
Gaussian form of version 1.0.3) and one more integer on any of the 256
hypercubes of 4^4, the weight of the charge 1 over that of no change is 3.2e-03
for kappa = 20 and lambda = 5, and 1.6e-05 for lambda = 20 (at the size 0.59,
for the second way in one direction; 3.0e-03 and 1.4e-05 on the trivial field).
For lambda = 5 that is more than ten thousand times the column with lambda = 5
(1.5e-07 at that size) and of the size of the column c = 1 (0.00417); for
lambda = 20 it is less than a hundredth of the column c = 1. The numbers of the
table are unchanged: at the six sizes with the charge 1 at the saddle point and
an action below 6/11 on 12^4, the columns for c go from 0.0027 (c = 1) to 0.54
(c = 0.001).

Two wordings of version 1.0.12 are replaced by numbers. It said that nearly all
of the column c = 1 is that of the second way of the plaquette: the part of the
second way is 100 % at the size 0.554, 91 % at 0.59 and 81 % at 0.609. It said
that with the first way alone the probability is 0 below the jump of the charge
at the saddle point: at the size 0.554 it is 2.6e-08, through the integers.
docs/guide/nonabelian.md and docs/DESIGN.ja.md are corrected and now say what
each column of the table is; the entry of version 1.0.12 in CHANGELOG.md has the
first of the two wordings. reference/su2window_reference.py has the numbers (two
more lines in the usual run, two more with the argument long). The three points
were found when version 1.0.12 was checked.

## 1.0.12 (2027-01-01)

Corrections to version 1.0.11; a Python reference and documents only, no
function and no test was added. Version 1.0.11 said that the probability of the
charge 1 on the fields with an action below 6/11 does not depend on the
coupling, and that the comparison with 6/11 of version 1.0.10 therefore stays as
it is. The first part holds, for those fields; the second does not follow. With
the other variables summed, and with the weights chosen in version 1.0.3, whose
parameters are fixed numbers, fields of a smaller action have a probability of
the charge 1 that is not 0 and does not depend on the coupling either: 0.0024
for c = 1 at the size 0.554, just below the jump of the charge at the saddle
point (through the second way of the plaquette), and, on the trivial field,
whose action is 0, the weight exp(-kappa M) = 5.6e-08 of one integer on one
hypercube (kappa = lambda = 20, M = 0.834). So for these weights the smallest
action of a field that can have the charge 1 is 0, and the count with 6/11 does
not apply to the summed charge as it stands: what it says depends on how the
weights depend on the coupling. The paper gives no form of the weights, and the
authors were not asked. The sentence was in the entry of version 1.0.11 in
CHANGELOG.md, in docs/guide/nonabelian.md and in docs/DESIGN.ja.md; the last two
are corrected.

Three notes are added to the same subsections. For c = 1 the probability 0.003
to 0.006 of version 1.0.11 is not particular to the fields with an action
below 6/11: nearly all of it is that of the second way of the plaquette (0.00378
of the 0.00417 at the size 0.59), and it is 0.0024 just below the jump. The
action is 6/11 at the size 0.609 on 12^4 but at 0.590 on 4^4, where the
probability is computed, so that on 4^4 the sizes 0.600 and 0.609 of the table
of version 1.0.11 have an action above 6/11. With 416 directions of the second
way in place of 104 the column c = 1 changes by 3.1 % (0.00417 to 0.00404 at the
size 0.59) and the columns c = 0.1, 0.01 and 0.001 by 1.3 % at most.
reference/su2window_reference.py has these numbers (three more lines in the
usual run, three more with the argument long). All four points were found when
version 1.0.11 was checked.

## 1.0.11 (2027-01-01)

The charge of the fields of version 1.0.10 that have an action below 6/11 of
that of the instanton, once the two ways of the plaquette at the centre and the
integers of its hypercubes are summed with the weights of version 1.0.3 (a
choice; the paper gives no form of the weights): a new Python reference
(reference/su2window_reference.py) and a subsection of docs/guide/nonabelian.md;
no function and no test was added. These fields keep the charge 1 with a
probability that is not 0: 0.003 to 0.006 for c = 1 and 0.05 to 0.54 for c
= 0.001 (c is the factor in front of the second way), and 1e-7 to 3e-7 for c = 1
when the factor of the cubes enters the choice between the ways. The parameters
of these weights are fixed numbers; with them the probability does not depend on
the coupling, and the comparison with 6/11 of version 1.0.10 stays as it is. How
the weights of the paper depend on the coupling was not looked at. The exponent
of W4 over kappa for the charge 1 is 0.16 to 0.17 on these fields, and 0.83 for
one integer on the trivial field. The predictions were written first; of twelve,
two failed and one held in part.

Corrections to version 1.0.10. Its guide says that the action grows with the
size, so that it is above 6/11 where the charge is 1 for the centre of a
hypercube and of a cube. The sizes looked at went up to 1.2. At the sizes 2, 5
and 10 the action is larger still, but what grows there is its part on the seam
(the plaquettes that go round the lattice): for the centre of a hypercube
on 12^4 it is 7.956 at the size 10, of which 7.660 on the seam.
reference/su2action_reference.py now has these sizes, and the documents say so.
Of the thirteen predictions of version 1.0.10, three failed and one held in
part; the entry of version 1.0.10 in CHANGELOG.md and the guide named only the
three.

## 1.0.10 (2027-01-01)

The Wilson action of the lattice instanton at the sizes at which its charge at
the saddle point jumps, in a new Python reference
(reference/su2action_reference.py) and a subsection of docs/guide/nonabelian.md;
no function and no test was added. The field is that of SU2InstantonLinks (the
instanton in the singular gauge, cut to the periodic lattice). Over the action
of the instanton in the continuum, its Wilson action at the jump of the charge
is 0.684 with the centre at the centre of a hypercube, 0.597 at the centre of a
cube and 0.486 at the centre of a plaquette, on 16^4
(on 4^4: 0.774, 0.647, 0.503; the cut of the field at the boundary adds to it).
The number 6/11 = 0.545 of the one-loop count for fields of the size of the
lattice spacing (dislocations) lies between the second and the third. So this
family has fields with the charge 1 at the saddle point and an action below 6/11
of that of the instanton: the centre at the centre of a plaquette, the sizes
from 0.558 to 0.609. With the centre at the centre of a link the charge stays 1
and the action does not fall below 6 / pi^2 = 0.608. This is one family of
fields, with all plaquettes interpolated in the first way and no minimisation of
the action; the weights and the sums over the other variables of the paper are
not in it. The predictions were written first; three of thirteen failed, among
them that the action at the jump is below 6/11 for the first two positions.

Corrections to version 1.0.9, in the subsection on 't Hooft loops for links that
do not commute. The entry of version 1.0.9 in CHANGELOG.md says that at the
noise 0.1 the difference of KA and the first-order formula is not yet dominated
by its second order. That holds for two of the four configurations only: over
the square of the noise, the difference at the noise 0.1 is 0.21, 1.49, 8.8
and 1.18 times its value at the noise 0.00625, and for the last of these (loop
B) the two differ by less than a fifth. reference/su2thooftversions_reference.py
now prints these values. The share of KA in the second order of the sum, about
half, is the number of one loop and one seed and not a general ratio; the
documents now say so.

## 1.0.9 (2027-01-01)

The ground of a statement of version 1.0.8, and corrections, in
reference/su2thooftversions_reference.py and in the subsection on 't Hooft loops
for links that do not commute of docs/guide/nonabelian.md. Version 1.0.8 said
that the sum KA of the covariant term over all hypercubes agrees with the sum of
version 1.0.6 to first order in the noise and not to second order. It had two
sizes of the noise for one seed (the difference fell by 4.96 when the noise was
halved), and two sizes do not show an order: with the noise halved four times,
the difference of KA and the first-order formula falls by 3.78 to 5.80 at the
last halving and by 1.36 to 8.10 at the first, where it is not yet dominated by
its second order. The reference now prints these ratios, and with the argument
long it computes the sum at the noises 0.025 and 0.0125 for one loop and one
seed, at 8 and at 16 intervals of the integration. Over the square of the noise,
the sum minus the first-order formula is 0.299 to 0.324 at 16 intervals (second
order), and KA has about half of that second order. So the statement of
version 1.0.8 holds for this loop and seed. At the noise 0.0125 the sum moves
by 1.6e-6 from 8 to 16 intervals, which is 0.010 in these ratios. Also
corrected: in the list of references of docs/DESIGN.ja.md, the run times and the
description of the argument long, which were those of version 1.0.6; in the
reference, a sentence that gave the ratios 3.80 and 4.96 as 4 to 5. No change in
the functions or the tests.

## 1.0.8 (2027-01-01)

A correction of one sentence of version 1.0.7, and a comparison of the sum with
two closed formulas, in reference/su2thooftversions_reference.py and in the
subsection on 't Hooft loops for links that do not commute of
docs/guide/nonabelian.md. Version 1.0.7 said that at 8 intervals of the
integration the versions of Eq. (49) agree with one another to 4e-5 after the
turn of the holonomy. They do not: the sums of the 96 versions scatter by 1.5e-4
there. What agrees is the mean over the versions with the list 1 2 3 4 of the
axes (3e-5), and the four means over the 24 lists with one another (2e-5). The
paragraph of version 1.0.7 below has the same loose wording. Its conclusion
stands: at 8 intervals the numbers of the turn are 2e-4 off, and that agreement
did not show it. The comparison: the sum over all hypercubes, flat or not, of
the covariant term of the hypercubes of the loop (the cup product of the flux
vectors) agrees with the sum of version 1.0.6 to first order in the noise and
not to second order, and under the turn it changes by -phi cos(gamma) to 1e-9,
without the third order of the link-by-link formula. So that part comes from
Eq. (49) on the flat hypercubes. Putting the phase of the diagonal element of
each link in place of the component of its exponent changes the first-order
formula at third order only. No closed formula for the sum beyond first order is
known. No change in the functions or the tests.

## 1.0.7 (2026-12-31)

A correction of the subsection on 't Hooft loops for links that do not commute
in docs/guide/nonabelian.md, and more checks in
reference/su2thooftversions_reference.py. Version 1.0.6 computed the turn of the
holonomy with 8 intervals of the integration and said that what is left
after -phi cos(gamma) is neither of two closed formulas. That was the error of
the integration, 2e-4, which the agreement of the versions with one another did
not show. With 16 and 32 intervals the change goes to the link-by-link formula:
minus the sum, over the turned links of a column, of the phase of the diagonal
element of the link in the basis in which the flux of the line is diagonal (2e-6
from it at 32 intervals for the list 1 2 3 4 of the axes, 2e-5 at 16 intervals
for the sum over the versions). Version 1.0.6 also left open whether the mean
over the 24 lists of the axes alone would do. It does not: with a noise the four
means over the 24 lists differ by 4.9e-5 at 16 intervals and move by less
than 5e-6 from 8 to 16 intervals, so the reflections are needed in the mean. The
sum itself and its agreement with the first-order formula do not change. The
reference now computes the turn at 4, 8 and 16 intervals, and more with the
argument long. No change in the functions or the tests.

## 1.0.6 (2026-12-31)

A Python reference, reference/su2thooftversions_reference.py, with a subsection
on it in docs/guide/nonabelian.md. It continues versions 1.0.4 and 1.0.5 with
't Hooft loops for links that do not commute. There the sum of the phases of
Eq. (49) over the flat hypercubes depends on how the loop lies with respect to
the axes, and nothing was defined on the hypercubes of the loop. Two choices are
tried: on the flat hypercubes the mean of Eq. (49) over 96 of its versions (the
lists of the axes, and reflections), and on the hypercubes of the loop a
covariant term made of the plaquettes of complementary planes at the corner that
they share. For commuting links the mean over the 24 lists removes the term that
depends on the order of the axes (exactly, as quadratic forms), and the sum of
the two parts is the formula of version 1.0.5 on all hypercubes. With a noise
that does not commute with the field of the loop, this sum agrees to first order
in the noise with that formula for the component of the noise along the flux of
the loop, and it is the sum over the flat hypercubes plus a function of the
links of the hypercubes of the loop. When the holonomy along a line is turned by
an angle phi about an axis at the angle gamma from the flux, it changes
by -phi cos(gamma) to first order. The covariance of the sum holds by
construction and is not a result; nothing is proven, and both choices are made
here. One superfluous word is removed from the subsection on 't Hooft loops of
other shapes. No change in the functions or the tests.

## 1.0.5 (2026-12-30)

A Python reference, reference/su2thooftloops_reference.py, with a subsection on
it in docs/guide/nonabelian.md. It continues version 1.0.4 with 't Hooft loops
that are not straight lines, for commuting links: a planar rectangle, loops that
no reflection maps to themselves, and a closed sheet with a strip between two
lines. In each of the 16 conventions of the cup product the Wilson line of the
Witten effect lies on two translates of the loop, by plus and minus half the
diagonal of a hypercube, with half the charge on each. For the field of the loop
itself (the minimum of the sum of the squares of the plaquette angles) the sum
of the cup products over the lattice is pi Pf(n) / L^4 in every convention, with
n the sums of B over the six planes: no term depends on the shape of the loop or
on the convention, so no framing of the loop enters there. What depends on the
shape is the part of the hypercubes at the loop, which the sum of the phases of
Eq. (49) leaves out; a piece of it depends on the order of the axes, so that two
copies of one loop that differ by a rotation give different sums. With a twist
of the boundary conditions the sum grows with the width of the strip, up to the
half-integer charge. The setting is a choice made here. No change in the
functions or the tests.

## 1.0.4 (2026-12-29)

Two Python references, reference/su2nucproduct_reference.py and
reference/su2thooft_reference.py, with two subsections on them in
docs/guide/nonabelian.md. The first tries the product of factors that
version 1.0.3 suggested for |nu_c| of Zhang and Chen (arXiv:2411.07195): at the
places where the interpolation into a cube is not defined and the phase of
Eq. (49) turns, the product with that phase is a linear function; at the item of
the list without a turn it vanishes with the square of the distance; near the
height 1/2 of a mixed cube, where three sets of its zeros meet, the range in
which it is linear shrinks; away from its zeros it has kinks. The second puts a
cochain with the values 0 and 1 on the plaquettes, with 't Hooft lines, on the
lattice (a setting chosen here) and, for commuting links, writes the sum of the
phases of Eq. (49) over the hypercubes away from the lines with the cup
products: minus the holonomies along the lines, averaged over the corners of
their cubes, minus a term of the hypercubes at the lines. So a line with dB = q
carries the charge -q theta/(2 pi) of the U(1) of the links (the Witten effect),
in every convention of the cup product. The product and the setting are choices
made here. No change in the functions or the tests.

## 1.0.3 (2026-12-27)

Two Python references on the weights of Zhang and Chen (arXiv:2411.07195),
reference/su2nuc_reference.py and reference/su2weights_reference.py, with a
subsection and a section on them in docs/guide/nonabelian.md. The paper states
conditions on the weights and on the factor |nu_c| and gives no forms; the forms
used are a choice made here. Around the places where the interpolation into a
cube is not defined and the phase of Eq. (49) turns, a factor proportional to
the distance, times that phase, is a linear function, and other powers of the
factor are not. For fixed links (an instanton on 4^4), with the angles of the
cubes, the integers of the hypercubes and the two ways of a plaquette summed,
the probability of the charge 1 is continuous through the three kinds of sizes
at which the charge at the saddle point jumps. No change in the functions or the
tests.

## 1.0.2 (2026-12-24)

A Python reference for the comparison with the geometric construction of
Luescher, reference/su2luescher_reference.py, and a subsection on it in
docs/guide/nonabelian.md. The construction is taken as it is written out by Abe
et al. (arXiv:2303.10977). Eq. (64) of Zhang and Chen (arXiv:2411.07195),
computed with it, agrees with Eq. (49) on each hypercube for smooth fields, and
the sums over a closed lattice agree with the charge of Luescher; the multiple
of 2 Pi between the two changes where a power in the construction of Luescher is
not defined. No change in the functions or the tests.

## 1.0.1 (2026-12-23)

The tutorial is public: Operadica: operads, E_n-monoidal categories and lattice
cochains in the Wolfram Language, https://doi.org/10.5281/zenodo.25563844.
CITATION.cff gives it as the preferred citation and the README links to it. No
change in the functions or the tests.

## 1.0.0 (2026-12-23)

The first version with a stable interface. From here on, the names of the public
functions (387 symbols, fixed by the test Operadica-public-symbols), their
arguments and the conventions of their usage messages are not changed within a
major version; this is stated in the README. No change in the functions or the
tests since 0.93.11. CITATION.cff has the version and its date. Two sentences on
formulas that were derived here are reworded, in docs/guide/chern-simons.md and
docs/DESIGN.md.

## 0.93.11 (2026-12-23)

A new example notebook, Examples/Bridge.nb, for the layers EInfinity and Bridge:
operations of the E-infinity operad on lattice cochains, E_n structures as
cocycles on the bar construction, the approximation theorem, braiding from paths
of little squares, and lattice actions as cocycles on K(Z_N, n). It is built
from the examples of docs/guide/bridge.md and from tests, with the values in the
text. No change in the functions or the tests.

## 0.93.10 (2026-12-23)

A short overview of the design in English, docs/DESIGN.md: the aim, the layers
and their dependencies, the principles, how results are checked (tests, Python
references, the strength and the independence of a check, examples), and the
known limits. The full design document is still docs/DESIGN.ja.md. No change in
the functions or the tests.

## 0.93.9 (2026-12-23)

A new example notebook, Examples/Operads.nb, for the operad side of the package:
the axioms of an operad, rewriting, little cubes and loop spaces, the
A-infinity, Lie, Poisson, Gerstenhaber and Barratt-Eccles operads, and the bar
construction. It is built from the examples of docs/guide/operads.md and from
tests, with the values in the text. No change in the functions or the tests.

## 0.93.8 (2026-12-23)

A new example notebook, Examples/Villain.nb, built from the examples of
docs/guide/villain.md, with the values in the text. In the comparison of values
of Scripts/RunGuides.wls and Scripts/RunExamples.wls the tolerance follows the
digits that are written up to the ninth significant digit (before, differences
below 10^-9 were not seen), and the real and the imaginary part are compared
separately. No change in the functions or the tests.

## 0.93.7 (2026-12-23)

Scripts/RunGuides.wls and Scripts/RunExamples.wls compare the values that the
text gives with the results: in a guide the first comment after an expression,
in a notebook the text cell after an input cell, when it begins with a value
(numbers, True, False, lists and associations of them), within the digits that
are written. In the five notebooks of Templates/, six sentences that pointed to
the README point to the files of docs/guide/ where the text is now. One sentence
of Examples/NonAbelian.nb begins with its value. No change in the functions or
the tests.

## 0.93.6 (2026-12-23)

Two new example notebooks, Examples/NonAbelian.nb and
Examples/ChernSimonsMaxwell.nb, built from computations that the tests check,
with the values in the text. In the guides, five code blocks that use fields the
guide does not define are no longer marked as input for Scripts/RunGuides.wls
(two in nonabelian.md, three in villain.md; 66 blocks are evaluated now), and
four examples that used a name before defining it, or a variable left by an
earlier example, now define what they use (three in villain.md, one in
bridge.md). No change in the functions or the tests.

## 0.93.5 (2026-12-23)

Scripts/RunGuides.wls evaluates the 71 code blocks of the guides in a plain
kernel, each guide in a context of its own, and reports the blocks that produce
messages (the values in the comments of the guides are not compared).
CITATION.cff. No change in the functions or the tests.

## 0.93.4 (2026-12-23)

Section headings in the three long guides (docs/guide/chern-simons.md,
nonabelian.md, villain.md), which had none below their titles: 46 headings, each
in front of an existing paragraph. The text of the guides is not changed. No
change in the functions or the tests.

## 0.93.3 (2026-12-23)

The 61 usage messages of 600 to 1000 characters, read by the same rule. Three
are shorter (ChernSimonsMaxwellSlowChangePhases, ChernSimonsMaxwellEdgePhase,
ChernSimonsMaxwellBulkRoot); the other 58 stay as they were. Two values that
0.93.2 took out of the usage of SU2SaddleCharge, and that the guide gave only in
a summarized form, are added to docs/guide/nonabelian.md. No change in the
functions or the tests.

## 0.93.2 (2026-12-23)

The other usage messages of more than 1000 characters, read by the same rule: a
usage keeps the calling forms, the result, the formulas and conventions that
define it, notes on accuracy and the conditions for $Failed; sentences on
results found with the function and on how it is computed are taken out where
the guides have them. Eight usages are shorter (ChernSimonsMaxwellLayerPhases,
ChernSimonsMaxwellWilsonLoop, ChernSimonsMaxwellKernel, DisplacedLinkingNumber,
SU2SaddleCharge, SU2SaddleExtrapolation, SU2SaddlePhase,
StiefelWhitneyAdmissibleQ); the other seventeen stay as they were. No change in
the functions, the tests or the guides.

## 0.93.1 (2026-12-22)

The usage messages of ChernSimonsMaxwellCyclePhases, SU2SaddleTerms and
SU2InstantonLinks describe the function only: the sentences on the results found
with them, and on how the two terms of SU2SaddleTerms are computed, are taken
out. They are in the guides (one paragraph is added to
docs/guide/nonabelian.md). No change in the functions or the tests.

## 0.93.0 (2026-12-22)

A test that fixes the public names: the symbols in the context of each layer are
the 387 names listed in Tests/Operadica.wlt. The sentence of the README on the
state of the lattice part is brought up to date.

## 0.92.0 (2026-12-22)

Tests for the five public symbols that no test named: `$OperadicaLayers` (the
new file Tests/Operadica.wlt), AssociahedronFaces, GenericLittleCubes,
LittleCubesEqualQ and OpTreePlot. The copy of docs/DESIGN.ja.md at the root of
the repository (Operadica-design.md) is removed. The test runner prints long
file names in full. The docstrings of twelve Python references name the layers
in which their functions now are.

## 0.91.0 (2026-12-22)

The layer ``Operadica`ChernSimonsMaxwell` ``: the 15 functions
ChernSimonsMaxwell... and DisplacedLinkingNumber, with their 26 tests, moved out
of the Villain layer; no change in the functions or the tests. With Needs on the
whole package nothing changes; a session that loads only the Villain layer has
to load the new layer for these functions. README: what is known about the
versions of the Wolfram Language.

## 0.90.0 (2026-12-22)

No change of the code or the tests. The text of the README on the single layers
moved, unchanged, to docs/guide/, and the list of the Python references to
reference/README.md; this file.

## 0.89.0 (2026-12-22)

The abelian limit of Eq. (49) with the cup products, and Eqs. (24)-(26) of
arXiv:2406.06673 in the Villain layer (item 3.1).

## 0.88.0 (2026-12-22)

Eq. (49) of Zhang and Chen (arXiv:2411.07195) with the axes relabelled and
reflected: the value on a hypercube depends on the orientation, also for abelian
links (closed form), and the sums over a closed lattice do not; Eq. (73) by
changing two links.

## 0.87.0 (2026-12-21)

The places where the interpolation into a cube is not defined (Eqs. (54)-(57) of
Zhang and Chen, arXiv:2411.07195); the phase of the two hypercubes turns once
around every item but one.

## 0.86.0 (2026-12-20)

The second way of interpolating the plaquette around the centre of an instanton
gives both values of the charge at the saddle point of Zhang and Chen
(arXiv:2411.07195) at every size; the phase winds once around the place where
the loop of a cube is -1.

## 0.85.0 (2026-12-20)

The instanton in the singular gauge with its centre anywhere on the lattice, and
the size at which its charge at the saddle point of Zhang and Chen
(arXiv:2411.07195) jumps; SU2InstantonLinks.

## 0.84.0 (2026-12-20)

The charge at the saddle point of Zhang and Chen (arXiv:2411.07195) for constant
abelian flux and for an instanton cut to the lattice; SU2SaddleCharge.

## 0.83.0 (2026-12-13)

The saddle point of the Chern-Simons phase of Zhang and Chen (arXiv:2411.07195,
Eq. (49)) on grids that follow the field and extrapolated; its sum over a closed
lattice with plaquettes interpolated in the second way (Eq. (53));
SU2SaddleGrid, SU2SaddleExtrapolation.

## 0.82.0 (2026-12-13)

The saddle point of the Chern-Simons phase around a hypercube of Zhang and Chen
(arXiv:2411.07195, Eq. (49)) by numerical integration, its sum over a closed
lattice and its continuum limit; SU2SaddleTerms, SU2SaddlePhase.

## 0.81.0 (2026-12-12)

The interpolation of an SU(2) lattice gauge field into the plaquettes and the
cubes of Zhang and Chen (arXiv:2411.07195), the lines R and T;
SU2PlaquetteInterpolation, SU2DirectionInterpolation, SU2CubeHolonomy,
SU2CubeInterpolation, SU2CubeLine, SU2HypercubeLine.

## 0.80.0 (2026-12-12)

The flux of a static line across the half planes by the distance from the line,
from the chain; its limit for a slow change in closed form;
ChernSimonsMaxwellHalfPlaneFlux.

## 0.79.0 (2026-12-12)

The constant -1 of the slow change of the cup product for large m (from the
momenta (0, Pi) and (Pi, 0)), the flux across the half planes for ramps,
ChernSimonsMaxwellSlowChangePhases.

## 0.78.0 (2026-12-12)

The sense of the turn of the cup product (the reversed cycle, the net flux of a
static line around the line), ChernSimonsMaxwellCyclePhases with {T, n, -1}.

## 0.77.0 (2026-12-12)

The cycle of four changes of the cup product solved as one chain for the flux
(the phases through the whole cycle, the limits m^2 / Pi and m / 5),
ChernSimonsMaxwellCyclePhases.

## 0.76.0 (2026-12-12)

A profile of the cup product over several layers solved as a tridiagonal chain
for the flux (ramps between one layer and a slow change), five-argument
ChernSimonsMaxwellLayerPhases.

## 0.75.0 (2026-12-12)

A change of the cup product on one layer solved as a chain for the flux (the two
rules of the layer, the limits), ChernSimonsMaxwellLayerPhases.

## 0.74.0 (2026-12-07)

ChernSimonsMaxwellSlowChangeRate: the phase of a slow change of the cup product
in closed form, as the overlap of the static flux of a line with itself; the
limits m^2 / (4 Pi) and m / (2 Sqrt[2]), and four slow changes in a row (Xu and
Chen, arXiv:2410.11034, Sec. 7.2).

## 0.73.0 (2026-12-07)

The phase of a slow change of the cup product as a formula, from the theories
with a constant chi; it does not depend on the rule of the layer or on the shape
of the ramp, and it is not quantized (reference and documents; Xu and Chen,
arXiv:2410.11034, Sec. 7.2).

## 0.72.0 (2026-12-06)

ChernSimonsMaxwellKernel and ChernSimonsMaxwellWilsonLoop in position space for
any product: the matrix of the action is found from the product itself, so that
the cup product may change from place to place in any way (Xu and Chen,
arXiv:2410.11034, Sec. 7.2); the journal versions of two papers in the citations
and in DISCREPANCIES.

## 0.71.0 (2026-12-06)

Where the flux of a static line goes when the cup product changes on a layer
(the phases as the flux through half planes, compared with rigid flux tubes),
the phases below beta / k = 1 / 64, and a slow change of the cup product over T
layers (Xu and Chen, arXiv:2410.11034, Sec. 7.2); reference files and documents
only.

## 0.70.0 (2026-12-04)

ChernSimonsMaxwellFramingWeights: the weights of the flux tubes in the phase of
one Wilson loop of the lattice Chern-Simons-Maxwell theory in closed form (Xu
and Chen, arXiv:2410.11034, Eqs. (7.6), (7.7)), with the phase as an identity on
finite lattices; the phases across a layer where the cup product changes,
compared with one turn of every flux tube (Sec. 7.2).

## 0.69.0 (2026-12-03)

The lattice Chern-Simons-Maxwell theory with a cup product that changes with the
place (Xu and Chen, arXiv:2410.11034, Sec. 7): the action is the action with one
product plus chi H(dA, dA), a term of the field strength, with the homotopy H of
CupHomotopy; the flux of a static line by quadrants, and e = (diagonal) -
(antidiagonal) as the number x - y across the layer (tests and reference only).

## 0.68.0 (2026-12-03)

The lattice Chern-Simons-Maxwell theory with a cup product that changes with tau
(Xu and Chen, arXiv:2410.11034, Sec. 7.2 and Fig. 22): the flux of a static line
and the Wilson loops across the layer, for the rule from CupHomotopy and for the
rule read from Fig. 21b (reference only).

## 0.67.0 (2026-12-03)

Comparison with the lattice Chern number of Fukui, Hatsugai and Suzuki
(arXiv:cond-mat/0503172, cond-mat/0507466): their numbers, shifted meshes, and
VillainFromLinks (tests and reference only).

## 0.66.0 (2026-12-03)

When the mesh of a band model is fine enough (Eqs. (27) and (29)-(31) of
arXiv:2412.18796): where the Chern number of the mesh changes, and a sufficient
condition (test and reference only).

## 0.65.0 (2026-12-03)

The links of the tangent bundle and of the spin-1/2 bundle on the sphere are
parallel transports along great circle arcs, and the angle of a triangle is its
solid angle (or half of it); when a triangulation is fine enough (tests and
reference only).

## 0.64.0 (2026-12-02)

Bundles that are not sums of line bundles: the tangent bundle and the spin-1/2
bundle on a triangulated sphere, and the planes orthogonal to the tautological
lines on the projective plane (tests and reference only).

## 0.63.0 (2026-12-02)

DisplacedCup, CupHomotopy, InterpolatedCup: the 2^d conventions of the cup
product of the cubic lattice, the homotopies between them, and a cup product
that changes from place to place and keeps the Leibniz rule for every 0-cochain
chi (Xu and Chen, arXiv:2410.11034, Sec. 7.2 and Fig. 21); the rule on the layer
is obtained from the homotopy and compared with Fig. 21b in the reference.

## 0.62.0 (2026-12-02)

OccupiedFrame, OverlapLink, BandLinks: the O(r) links of the lowest bands of a
band model (Shiozaki and Chen, arXiv:2412.18796, Sec. III), with frames fixed by
trial vectors; the second Stiefel-Whitney numbers of Eqs. (27)-(31) on meshes
from 4 x 4 on, and the Chern number of a two-band model mod 2 as a separate
check in the reference.

## 0.61.0 (2026-12-02)

W1 and w2 on triangulated closed surfaces (tests and a reference, no new
functions): sums of line bundles on the projective plane with 6 vertices and the
torus with 7 vertices, the Whitney sum formula for the sum of z over the
triangles; SO(2) fields, z = n mod 2 and the first Chern number mod 2.

## 0.60.0 (2026-12-02)

SimplexLiftedFlux, SimplexStiefelWhitneyFlux: the Stiefel-Whitney cochains of
Shiozaki and Chen (arXiv:2412.18796) on a simplicial complex with ordered
vertices; Eq. (23) on triangles, the dependence on the order of the vertices, a
plaquette as two triangles.

## 0.59.0 (2026-12-02)

WhitneySumLift, LiftedFlux: the lift of a direct sum of Shiozaki and Chen
(arXiv:2412.18796, Sec. II C) and the Whitney sum formula for the cochains on
the cubic lattice, z1 + z2 + Cup[s2, s1] mod 2 on every plaquette; the two
orders of the summands differ by the coboundary of the cup-1 product.

## 0.58.0 (2026-12-02)

PlaquetteAngle, StiefelWhitneyAdmissibleQ, CenterMonopoles, BocksteinCochain:
the Z_2 monopoles of an O(r) lattice gauge field, the bound Tr[W] > r - 1 on the
plaquettes under which there are none, and the cochain of the third integral
Stiefel-Whitney class of Shiozaki and Chen (arXiv:2412.18796, Sec. II D).

## 0.57.0 (2026-12-02)

Section 4 of the design: two more strengths of a check and the independence
grades A-C, with the record of the comparisons with Xu and Chen;
docs/DISCREPANCIES.md, starting with the sign of omega in Eq. (3.7) of
arXiv:2410.11034.

## 0.56.0 (2026-12-02)

Templates/: five notebooks to start from (a lattice action, a background field
and its anomaly, exact expectation values, link configurations, the comparison
with a paper) with their .wl copies; Scripts/ExtractTemplates.wls;
RunExamples.wls runs Templates/ too.

## 0.55.0 (2026-12-01)

The layer ``Operadica`NonAbelian` ``: SO3SpinLift, SO3CenterFlux, SUNCenterFlux,
PinLift and StiefelWhitneyFlux and their tests moved out of the Villain layer;
no change in the functions.

## 0.54.0 (2026-12-01)

PinLift, StiefelWhitneyFlux: the lift O(r) -> Pin+(r) of Shiozaki and Chen
(arXiv:2412.18796) computed without a logarithm, and the two Stiefel-Whitney
cochains of an O(r) lattice gauge field; the Whitney sum formula for sums of
real line bundles on the two-torus.

## 0.53.0 (2026-12-01)

SUNCenterFlux: the Z_n 2-cochain of a lattice gauge field with the gauge group
PSU(n) = SU(n) / Z_n; it agrees with SO3CenterFlux for n = 2.

## 0.52.0 (2026-12-01)

SO3SpinLift, SO3CenterFlux: the Z_2 2-cochain of an SO(3) lattice gauge field
(the discrete second Stiefel-Whitney class of Shiozaki and Chen,
arXiv:2412.18796, for r = 3); the 't Hooft flux and the Z_2 monopoles.

## 0.51.0 (2026-12-01)

ChernSimonsMaxwellBulkRoot: the bulk zeros of the lattice Chern-Simons-Maxwell
theory come in pairs z1, 1 / Conjugate[z1] and contribute the phase qx dx
exactly, so only the edge mode gives the gravitational anomaly.

## 0.50.0 (2026-12-01)

ChernSimonsMaxwellEdgePhase: the phase of the chiral edge mode under a twist of
the time direction, and the gravitational anomaly 2 Pi Sign[k] / (24 L) from it
(Section 6.2 of arXiv:2410.11034).

## 0.49.0 (2026-12-01)

ChernSimonsMaxwellEdgeMode: the chiral edge mode of the lattice
Chern-Simons-Maxwell theory on the half space, from the kernel at complex
momenta (Section 4 and Eqs. (6.20)-(6.22) of arXiv:2410.11034).

## 0.48.0 (2026-12-01)

ChernSimonsMaxwellInversePropagator, ChernSimonsMaxwellDecayFactor: the bulk of
the lattice Chern-Simons-Maxwell theory in momentum space (Section 3 and Eqs.
(5.13)-(5.15) of arXiv:2410.11034); the partition function in closed form is
positive.

## 0.47.0 (2026-12-01)

ChernSimonsMaxwellWilsonLoop with the cup product displaced along another
diagonal (the uniform part of Section 7.2 of arXiv:2410.11034); a short way from
PeriodicCochain to arrays.

## 0.46.0 (2026-12-01)

DisplacedLinkingNumber: the phase of one Wilson loop in the lattice
Chern-Simons-Maxwell theory; the spin 1 / (2 k) of the line and the dependence
of the framing on beta / k (Section 7.1 of arXiv:2410.11034).

## 0.45.0 (2026-12-01)

ChernSimonsMaxwellWilsonLoop: Wilson loops in the lattice Chern-Simons-Maxwell
theory on the three-torus; the phase of the linking number of two loops as a
function of beta / k and of their distance.

## 0.44.0 (2026-12-01)

ChenFermionSign: the fermion path integral of J.-Y. Chen (Eqs. (82), (83) of
arXiv:1902.06756) coded from the formula, equal to GuWenGrassmannSign; the
Chern-Simons-Maxwell partition function on the three-torus at odd levels, with
the degeneracy Abs[k].

## 0.43.0 (2026-12-01)

ChernSimonsMaxwellLogPartitionFunction, ChernSimonsMaxwellDegeneracy: the
partition function of the lattice Chern-Simons-Maxwell theory of Xu and Chen on
the three-torus (Section 5 of arXiv:2410.11034) and the ground state degeneracy
Abs[k] read from it.

## 0.42.1 (2026-12-01)

The Chern-Simons term of Xu and Chen (Eq. (2.6) of arXiv:2410.11034) and its
change under the 1-form gauge transformation (2.8), (2.9) as a test against
VillainChernSimons and ChernSimonsLargeGaugeAnomaly.

## 0.42.0 (2026-12-01)

ChenTataGrassmannSign: the Grassmann integral of Chen and Tata (Eqs. (51), (52)
of arXiv:2106.05274, three dimensions) coded from the formula; it equals
GuWenGrassmannSign, and the other convention for the measure changes the
boundary conditions in the directions of odd length.

## 0.41.0 (2026-12-01)

CoboundaryPseudoDeterminant, TorusReidemeisterTorsion, GaussMilgramSum: first
comparison with the lattice Chern-Simons-Maxwell theory of Xu and Chen (the
Reidemeister torsion of Eq. (5.12) of arXiv:2410.11034, the Gauss-Milgram sum of
arXiv:2601.04318).

## 0.40.0 (2026-12-01)

VillainWittenSurface, VillainDyonExpectation: 't Hooft operators with the theta
term on the four-dimensional torus, the Witten effect as a Wilson surface on the
monopoles, and the exact shift of theta by 2 pi.

## 0.39.0 (2026-12-01)

VillainThetaFactor, VillainThetaDualCoupling, VillainThetaExpectation: the theta
term of the modified Villain gauge theory on the four-dimensional torus, seen by
the flux sectors only, and the SL(2, Z) covariance of the partition function.

## 0.38.0 (2026-12-01)

VillainDualCochain, VillainTHooftExpectation: 't Hooft operators of the modified
Villain theory and the exact duality that exchanges them with Wilson operators;
the non-abelian Villain constructions of J.-Y. Chen as a long-term goal in the
design document.

## 0.37.0 (2026-12-01)

VillainMonopolePairExpectation: all pairs of a monopole and an antimonopole by
Fourier transformation, with the pair weight as the measure of diluteness; the
sums over single pairs are not approximations where the pair weight is large.

## 0.36.0 (2026-12-01)

Method -> "Translations": the sum over all translates of monopole sectors by
Fourier transformation, every different sector once; VillainMonopoleShapes.

## 0.35.0 (2026-12-01)

Method -> "Fourier": the energies and expectation values of the Villain theories
with machine numbers by Fourier transformation, for large lattices (16^3, 8^4);
VillainLogPartitionFunction.

## 0.34.0 (2026-11-30)

Expectation values in the original Villain model as sums over monopole sectors
(VillainMonopoleFlux, VillainSectorExpectation, VillainMonopoleGasExpectation,
VillainMonopolePairs, VillainMonopoleField): the Coulomb flux of monopoles
through a Wilson loop, the shifted flux sectors, agreement with the character
expansion on small lattices.

## 0.33.0 (2026-11-30)

The partition function of the modified Villain theory, its exact duality, and
the monopole sectors of the original Villain model (TorusSpanningTreeCount,
CoboundaryLatticeDeterminant, VillainPartitionFunction, VillainDualCoupling,
VillainDualityFactor, VillainMonopoleEnergy, VillainSectorWeight): the lattice
of integer coboundaries and the number of spanning trees, Z_p(beta) and
Z_(d-p-2)(1/(4 pi^2 beta)), the Coulomb energy of monopoles.

## 0.32.0 (2026-11-30)

The modified Villain theory as a free field: exact expectation values
(VillainSelfEnergy, VillainFluxFactor, VillainExpectation, RectangleSurface,
VillainWilsonLoopExpectation): the lattice Coulomb energy of a Wilson loop, the
theta functions of the flux sectors, agreement with the character expansion in
two dimensions.

## 0.31.0 (2026-11-30)

The Villain weight and the exact duality of Z_N cochain models (VillainWeight,
VillainCharacter, ZNVillainWeights, ZNDualWeights, ZNPartitionFunction,
ZNClosedCochainSum, ZNDualityQ): Poisson summation on the cochain complex,
twisted sectors, Kramers-Wannier and Wegner duality on small tori.

## 0.30.0 (2026-11-30)

Observables of compact U(1) link variables (LinkPathAngle, WilsonLoopAngles,
WilsonLoopAverage, PolyakovLoopAngles): rectangular Wilson loops and Polyakov
loops on arrays, Stokes with the Villain field, the Z_k 1-form symmetry;
ArrayCochainQ; the measured timings.

## 0.29.0 (2026-11-30)

Cochain expressions evaluated on arrays (CochainArray, ArrayCochain):
coboundary, cup, higher cup and local operations by cyclic shifts; the Villain
field of link variables, admissibility, monopoles and the sums on arrays;
Scripts/Benchmark.wls.

## 0.28.0 (2026-11-30)

From compact U(1) link variables to Villain fields (VillainFromLinks,
VillainAdmissibleQ, VillainMonopoles, UniformFluxLinks,
VillainChernSimonsPhase): admissible configurations are flat, the topological
charge in four dimensions, the phase of the Chern-Simons weight in three
dimensions.

## 0.27.0 (2026-11-30)

The formulas of arXiv:2601.15939 as they stand (LatticeDBCycle,
LatticeDBStarIntegral): the integral agrees with CechDeRhamStarIntegral modulo
1; the half-integer integral (CechDeRhamHalfIntegral) in the Villain form and as
the framed Wilson loop; the sign of eq. (7.43).

## 0.26.0 (2026-11-23)

The Grassmann integral of Gu and Wen on the triangulation of the dual lattice
(CechDeRhamGrassmannSign): the chain of the second Stiefel-Whitney class is the
sum of all edges, a spin structure is a chain of triangles with that boundary,
and with the boundary conditions the integral is CechDeRhamSpinStructureSign.

## 0.25.0 (2026-11-23)

The sites of the chain of the star integral are the triangulation of the dual
lattice with six tetrahedra in a dual cube; the sign of odd-level Chern-Simons
theory on its cocycles (CechDeRhamSpinStructureSign), a quadratic refinement of
the cup-1 pairing of Steenrod (CechDeRhamCupOnePairing).

## 0.24.0 (2026-11-23)

Framed Wilson loops of the Villain Chern-Simons theory (VillainFramedWilsonLoop,
after arXiv:2303.06160): the response to a background flux, the spin c^2 / (2 k)
and the linking phase from the anomaly of large gauge transformations, and the
loop of charge k as the fermion at odd level.

## 0.23.0 (2026-11-23)

The anomaly of odd-level Chern-Simons theory on the Cech side
(CechDeRhamAnomaly), and large gauge transformations as gauge transformations of
the cocycle (CechDeRhamLargeGauge).

## 0.22.0 (2026-11-23)

The sign of odd-level Chern-Simons theory as a Grassmann integral
(GuWenGrassmannSign), equal to SpinStructureSign with the boundary conditions
SpinStructureHolonomy.

## 0.21.0 (2026-11-23)

The star product and its integral on the Cech-de Rham cocycle; on flat Villain
fields it is the Chern-Simons action at level 2.

## 0.20.0 (2026-11-23)

A flat Villain field as a Cech-de Rham cocycle (the form of the lattice
Deligne-Beilinson cohomology of arXiv:2601.15939), and the anomaly of the Z_N
1-form symmetry of Chern-Simons theory.

## 0.19.0 (2026-11-23)

The signs at odd level and the boundary conditions of the fermion: on fluxes in
a coordinate plane the sign is the quadratic form of a spin structure on the
two-torus.

## 0.18.0 (2026-11-23)

Chern-Simons at odd level: the anomaly of the large gauge transformations as the
descent of k Pi Q(n), and the eight signs that cancel it on a three-torus.

## 0.17.0 (2026-11-23)

The search for correction terms as linear algebra (CochainLinearSolve); the
cup-1 term of Chern-Simons found from its gauge variation.

## 0.16.0 (2026-11-23)

The lines of U(1) Chern-Simons theory; at odd level a bosonic theory times
SuperVec, and the centralizer of the fermion at level 4k.

## 0.15.0 (2026-11-23)

Villain fields as differential cochains (Hopkins-Singer); the commutativity
homotopy; zero modes of the Chern-Simons form.

## 0.14.0 (2026-11-23)

The Deligne-Beilinson product is graded commutative up to cup-1; the theta term
and the Witten effect.

## 0.13.0 (2026-11-22)

U(1) gauge fields in the modified Villain form; the Deligne-Beilinson product;
Chern-Simons on flat fields is Dijkgraaf-Witten.

## 0.12.0 (2026-11-22)

Homology of braid groups and unordered configurations; the approximation theorem
modulo 2 for n = 2.

## 0.11.0 (2026-11-22)

Steenrod squares at the level of cochains; the fermion as (1/2) Sq^2 on
K(Z_2, 3).

## 0.10.0 (2026-11-22)

Braids of paths of little squares; braiding phases from paths; hexagons as
compatibility with operad composition.

## 0.9.0 (2026-11-22)

The little cubes act on loop spaces; the approximation map.

## 0.8.1 (2026-11-22)

ModularQ requires a braided category; example notebooks and their runner.

## 0.8.0 (2026-11-22)

Characters of presented operads, free algebras, the approximation theorem in
rational Poincare series.

## 0.7.0 (2026-11-22)

Cochains on simplices, Steenrod cup-i products, lattice actions as cocycles on
K(Z_N, n).

## 0.6.0 (2026-11-22)

Iterated bar construction, Eilenberg-MacLane spaces, E_n structures as cocycles.

## 0.5.0 (2026-11-22)

Barratt-Eccles operad, its action on lattice cochains, Hirsch homotopy.

## 0.4.0 (2026-11-22)

Presented symmetric operads, nerves of k little cubes, Hirsch defect.

## 0.3.0 (2026-11-22)

Graded and dg operads, A-infinity and associahedra, braid phases.

## 0.2.0 (2026-11-22)

Little cubes, E_n-monoidal categories, gauge layer, bridge.

## 0.1.0 (2026-11-22)

Planar trees, operad axioms, rewriting, lattice cochains.
