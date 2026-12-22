(* ::Package:: *)

(* ====================================================================== *)
(*  Operadica`ChernSimonsMaxwell`                                          *)
(*                                                                        *)
(*  The lattice Chern-Simons-Maxwell theory of Xu and Chen                 *)
(*  (arXiv:2410.11034) as a Gaussian integral: the partition function on   *)
(*  the three-torus and the degeneracy of the ground state; the            *)
(*  propagator, the decay of the bulk modes and the chiral edge mode;      *)
(*  Wilson loops, the linking numbers of displaced curves and the weights  *)
(*  of the framing; and a cup product that changes from layer to layer:    *)
(*  one layer, several layers, a slow change, a cycle of the conventions.  *)
(*                                                                        *)
(*  Up to version 0.90.0 these functions were part of Operadica`Villain`.  *)
(*  The definitions are unchanged.  The three small helpers at the top of  *)
(*  the private part are copies of those in Kernel/Villain.wl.             *)
(*                                                                        *)
(*  The expected values of the tests are those of the references named in  *)
(*  the sections below (reference/cs*_reference.py).                       *)
(*                                                                        *)
(*  Layer: lattice gauge theory.  Depends on: Lattice.                     *)
(* ====================================================================== *)

BeginPackage["Operadica`ChernSimonsMaxwell`", {"Operadica`Lattice`"}];

ChernSimonsMaxwellLogPartitionFunction::usage = "ChernSimonsMaxwellLogPartitionFunction[beta, k, {L1, L2, L3}] gives the logarithm of the partition function of the lattice Chern-Simons-Maxwell theory of arXiv:2410.11034 (Eq. (2.11), beta = 1 / e^2) at the integer level k != 0 on the periodic lattice with three directions (at an odd level the weight below has the further factor z[n]^k with the fermionic sign z, GuWenGrassmannSign with any boundary conditions, which is 1 on the only flux class that contributes, so that the result is the same): the real 1-cochain a with the measure da / (2 Pi) on every link, the integers n on the plaquettes with dn = 0, and the weight Exp[-(beta / 2) |da - 2 Pi n|^2 + I S], S the sum of (k / (4 Pi)) (Cup[a, da] - Cup[a, 2 Pi n] - Cup[2 Pi n, a]). Only the flux class 0 contributes, and Z = Sqrt[det'(d_0^T d_0)] / Sqrt[det'(2 Pi M)] with M = beta d^T d - (I k / (4 Pi)) C, C the symmetric form of the sum of Cup[a, da] (Eq. (5.10) there). It is computed in momentum space with machine numbers: -(1/2) times the sum over q != 0 of Log[f(q)], f(q) = det'(2 Pi M(q)) / (the eigenvalue of the Laplacian); f(q) tends to k^2 for q -> 0.";

ChernSimonsMaxwellDegeneracy::usage = "ChernSimonsMaxwellDegeneracy[beta, k, {L1, L2}, L] gives Z(L)^(L + 1) / Z(L + 1)^L for the partition functions Z(L) of ChernSimonsMaxwellLogPartitionFunction on the lattices {L1, L2, L}. If Z(L) is g Exp[-E0 L] up to corrections that decay with L, this is g: it tends to the ground state degeneracy Abs[k] on the torus, with corrections that decay like Exp[-m L], m of the order k / (2 Pi beta).";

ChernSimonsMaxwellWilsonLoop::usage = "ChernSimonsMaxwellWilsonLoop[beta, k, s, {L1, L2, L3}] gives the expectation value of Exp[I <s, F>] for an integer 2-cochain s, the Wilson loop along the boundary of s, in the lattice Chern-Simons-Maxwell theory of ChernSimonsMaxwellLogPartitionFunction at the level k != 0: Exp[-(1/2) J^T M^+ J] with J = d^T s, M = beta d^T d - (I k / (4 Pi)) C and M^+ its inverse on the complement of the closed 1-cochains, computed in momentum space with machine numbers. For two loops the ratio of the value for s1 + s2 to the product of the values for s1 and s2 is Exp[-J1^T M^+ J2]. For loops far from each other it is the phase Exp[2 Pi I Lk / k] of their linking number Lk. The corrections depend on beta / k and on the distance, and they are not small in general: for beta / k = 0.25 and the distance 4 the phase is 0.81 (2 Pi / k), and the corrections are smallest near beta / k = 0.1. ChernSimonsMaxwellWilsonLoop[beta, k, s, sigma, {L1, L2, L3}] uses in the Chern-Simons term the cup product displaced along sigma, a list of three signs 1 or -1: the link (x, mu) is paired with the plaquette at x + (sigma - 1) / 2 + e_mu. {1, 1, 1} is the cup product of Cup, and sigma and -sigma give the same theory. The value is the complex conjugate of the value for the curve reflected in the axes with sigma_mu = -1, when their number is odd, with the cup product {1, 1, 1}. ChernSimonsMaxwellWilsonLoop[beta, k, s, product, {L1, L2, L3}], with a product as in ChernSimonsMaxwellKernel in place of sigma, computes the same expectation value in position space: Exp[-(1/2) J^T x] with (M + G G^T + N N^T) x = J, where G is the coboundary of the 0-cochains and the columns of N are the three constant 1-cochains. It needs beta > 0 and is meant for small lattices. With DisplacedCup[sigma] it agrees with the form with sigma.";

DisplacedLinkingNumber::usage = "DisplacedLinkingNumber[s, t, {L1, L2, L3}] gives the linking number of the boundary of the integer 2-cochain s, displaced by (1/2, 1/2, 1/2), with the boundary of the integer 2-cochain t on the periodic lattice: the number of times the displaced curve passes through the surface t, with signs. It is the sum of Cup[J, t] for the 1-cochain J of the boundary of s. DisplacedLinkingNumber[s, t, sigma, {L1, L2, L3}] displaces by sigma / 2 for a list sigma of three signs 1 or -1; for {-1, -1, -1} it is the sum of Cup[t, J]. DisplacedLinkingNumber[s, s, sigma, dims] is the self-linking number of the curve with the framing sigma. In the theory of ChernSimonsMaxwellWilsonLoop the phase of two loops far from each other is -(2 Pi / k) times this number. The phase of one loop is -(Pi / k) times its self-linking number, the spin 1 / (2 k) of the line, when that number is the same for all sigma and all parts of the curve are several lattice units long; otherwise it is a mean of the eight numbers with weights that depend on beta / k, the sums of ChernSimonsMaxwellFramingWeights over the octants.";

ChernSimonsMaxwellInversePropagator::usage = "ChernSimonsMaxwellInversePropagator[beta, k, {q1, q2, q3}] gives G(q) = lam(q) + m^2 (1 + Cos[q1 + q2 + q3]) / 2 with lam(q) the sum of 2 - 2 Cos[q_mu] and m = k / (2 Pi beta), for the lattice Chern-Simons-Maxwell theory of ChernSimonsMaxwellLogPartitionFunction. The product of the two eigenvalues of the kernel M(q) outside the gauge direction is beta^2 lam(q) G(q) (Eqs. (3.6), (3.7) of arXiv:2410.11034 in Euclidean signature), and the logarithm of the partition function on the three-torus is Log[Abs[k]] minus the sum over all momenta, q = 0 included, of Log[2 Pi beta] + Log[G(q)] / 2: every factor is positive, and the factor of q = 0 is k^2. Without the Maxwell term G is proportional to 1 + Cos[q1 + q2 + q3], which vanishes for q1 + q2 + q3 = Pi.";

ChernSimonsMaxwellDecayFactor::usage = "ChernSimonsMaxwellDecayFactor[beta, k] gives rho = (2 - m) / (2 + m) with m = Abs[k] / (2 Pi beta): along one axis of the lattice (q2 = q3 = 0) the Fourier transform of 1 / ChernSimonsMaxwellInversePropagator is exactly rho^Abs[r] / (2 m). For m < 2 it decays without a change of sign, like Exp[-m r] for small m (the correlation length 2 Pi beta / Abs[k] of the continuum theory); for m > 2 the sign alternates from site to site, with the length m / 4 for large m; for m = 2, that is beta / Abs[k] = 1 / (4 Pi), it is 0. The corrections to the phases of ChernSimonsMaxwellWilsonLoop decrease with the distance like powers of rho.";

ChernSimonsMaxwellKernel::usage = "ChernSimonsMaxwellKernel[beta, k, product, {L1, L2, L3}] gives the matrix M of the action (1/2) A^T M A of the lattice Chern-Simons-Maxwell theory in position space, M = beta d^T d - (I k / (4 Pi)) (K + K^T), where A^T K A is the sum of product[A, dA] over the cubes of the periodic lattice. product is a function of two cochain expressions that gives a 3-cochain for a 1-cochain and a 2-cochain: Cup, DisplacedCup[eps], InterpolatedCup[chi, eps, mu] with a 0-cochain chi on the lattice, or a pure function. With InterpolatedCup the convention of the cup product changes from place to place (Sec. 7.2 of arXiv:2410.11034), and chi may depend on all three coordinates. The result is a sparse array. Its rows and columns are the links, first those of the direction 1 with the base points in lexicographic order, then those of the directions 2 and 3: the order of Flatten[{a1, a2, a3}] for the arrays of ArrayCochain[1, dims, <|{1} -> a1, {2} -> a2, {3} -> a3|>]. The matrix is found from the product itself: the sum of product[A, dA] is evaluated for a 1-cochain A with one symbol on every link, and K + K^T is the matrix of its second derivatives. If the product satisfies the Leibniz rule, M vanishes on the closed 1-cochains, the coboundaries of the 0-cochains (gauge invariance) and the three constants. With exact beta and k the entries are exact, and 4 Pi I ChernSimonsMaxwellKernel[0, 1, product, dims] is K + K^T. This is meant for small lattices.";

ChernSimonsMaxwellFramingWeights::usage = "ChernSimonsMaxwellFramingWeights[beta, k, {L1, L2, L3}] gives the weights of the displaced copies of a curve in the phase of ChernSimonsMaxwellWilsonLoop on the periodic lattice: an array with the dimensions {L1, L2, L3} whose entry at the position u + 1 is the weight of the copy displaced by u + (1/2, 1/2, 1/2), with u taken modulo the lattice. The phase of the Wilson loop of the surface s is exactly -(Pi / k) times the sum over u of the weight times the linking number of that copy with the curve itself, which is DisplacedLinkingNumber[s, t, {L1, L2, L3}] for t equal to s translated by -u (Eqs. (7.6), (7.7) of arXiv:2410.11034, with the weights of the flux tubes in closed form). The weights add up to 1. They are (w(u) + w(u + (1, 1, 1))) / 2 with w equal to m^2 times the Fourier transform of 1 / ChernSimonsMaxwellInversePropagator and m = k / (2 Pi beta). For a curve whose parts are long compared with the range of the weights the linking number depends only on the octant of the displacement, and the phase is -(Pi / k) times the sum over the eight octants of the weights in the octant times DisplacedLinkingNumber[s, s, sigma, {L1, L2, L3}]. ChernSimonsMaxwellFramingWeights[beta, k, sigma, {L1, L2, L3}] gives the weights for the cup product displaced along sigma, (w(u + (1 - sigma) / 2) + w(u + (1 + sigma) / 2)) / 2 with Cos[q . sigma] in place of Cos[q1 + q2 + q3]; the linking numbers are still those of the displacement u + (1/2, 1/2, 1/2).";

ChernSimonsMaxwellSlowChangeRate::usage = "ChernSimonsMaxwellSlowChangeRate[beta, k, chi, {L1, L2}, w] gives {rx, ry}, the rates of the phases of two Wilson loops when the cup product of ChernSimonsMaxwellWilsonLoop changes slowly along the third direction from DisplacedCup[{1, 1, 1}] to DisplacedCup[{-1, 1, 1}], through InterpolatedCup[chi, {1, 1, 1}, 1] with a chi that depends on the third coordinate only (Section 7.2 of arXiv:2410.11034). For a rectangle of the width w in the plane of the directions 1 and 3 whose two long sides cross the layers where chi rises from 0 to 1, the phase of the loop is Pi / k times the integral of rx over chi from 0 to 1, plus terms of the two ends of the rectangle; for the rectangle in the plane of the directions 2 and 3 it is the same with ry. The terms of the ends cancel in the sum of the two phases. rx is the sum over the momenta q of the periodic L1 x L2 lattice of (2 - 2 Cos[q1 w]) (h2^2 / (h1^2 + h2^2)) b^2 / (2 L1 L2) with h = 2 Sin[q / 2], and ry has Cos[q2 w] in place of Cos[q1 w]. Here b = m^2 c / (h1^2 + h2^2 + m^2 c^2), with c = (1 - chi) Cos[(q1 + q2) / 2] + chi Cos[(q1 - q2) / 2] and m = k / (2 Pi beta), is the flux of a static line in the theory with a constant chi, in units of its total flux. On a square lattice rx + ry is the sum over the plaquettes p of b(p) (b(p) - b(p + w e1) / 2 - b(p + w e2) / 2), for a wide rectangle the sum of the squares of the flux; at chi = 0 and at chi = 1 the flux is the sum of ChernSimonsMaxwellFramingWeights over the third direction. On a large lattice the integral of rx + ry over chi is m^2 / (4 Pi) for small m and m / (2 Sqrt[2]) for large m. This is the term of the first order in the slope of chi; it does not depend on the rule of the layer where chi changes or on the shape of the rise.";

ChernSimonsMaxwellSlowChangePhases::usage = "ChernSimonsMaxwellSlowChangePhases[beta, k, {L1, L2}, w] gives {px, py}, the integrals over chi from 0 to 1 of the two rates of ChernSimonsMaxwellSlowChangeRate[beta, k, chi, {L1, L2}, w], in closed form. For every momentum the integral of b^2 over chi is (Phi[c1] - Phi[c0]) / (c1 - c0) with c0 = Cos[(q1 + q2) / 2], c1 = Cos[(q1 - q2) / 2] and Phi[c] = (m / 2) (ArcTan[m c / h] / h - m c / (h^2 + m^2 c^2)), h^2 = h1^2 + h2^2. Pi / k times px is the phase of the rectangle in the plane of the directions 1 and 3 through a slow change of the cup product, up to the terms of its two ends, and px + py is the sum of the two phases in units of Pi / k. On a square lattice a rectangle through the four slow changes of a cycle (ChernSimonsMaxwellCyclePhases with long ramps) has the phase 2 (px + py) in these units. On a large lattice and for a wide rectangle px + py is m / (2 Sqrt[2]) - 1 + 3 / (2 m) for large m; the constant -1 comes from the momenta {0, Pi} and {Pi, 0}.";

ChernSimonsMaxwellLayerPhases::usage = "ChernSimonsMaxwellLayerPhases[beta, k, {L1, L2}, w] gives {x, y}, the phases in units of Pi / k of two Wilson loops of ChernSimonsMaxwellWilsonLoop when the cup product changes on one layer from DisplacedCup[{1, 1, 1}] to DisplacedCup[{-1, 1, 1}], with the product InterpolatedCup[chi, {1, 1, 1}, 1] for a chi that is 0 below a slice of the third direction and 1 from that slice on (Section 7.2 and Fig. 21 of arXiv:2410.11034). x is for a rectangle of the width w in the plane of the directions 1 and 3 whose two long sides cross the slice, and y for the rectangle in the plane of the directions 2 and 3, on a lattice with L1 x L2 periodic sites in the first two directions that is infinite in the third. For every momentum the flux through the plaquettes of the directions 1 and 2 obeys a recursion with three terms along the third direction, a chain with a complex hopping, and the change on one layer is one term on one slice of this chain; the phases are the sums of the field strength of two static lines over the rectangles (Stokes), so that they have no terms of the ends. x - y is the difference of the flux of a static line between two neighbouring quadrants. x + y depends on beta / k: on a large lattice it is m^2 / (4 Pi) for small m = k / (2 Pi beta) and 0.136688 m for large m, where a slow change gives m / (2 Sqrt[2]) (ChernSimonsMaxwellSlowChangeRate). ChernSimonsMaxwellLayerPhases[beta, k, {chi1, ..., chin}, {L1, L2}, w] gives the two phases when chi is 0 below, chi1, ..., chin on n consecutive layers and 1 above: the flux on the n + 1 slices where chi changes solves a tridiagonal system, and below and above it is a geometric series. {} is the change on one layer, and {1/T, ..., (T - 1)/T} a ramp over T layers. x - y is the same for every list. For T much larger than m, x + y of a ramp approaches the value of a slow change, with a difference of about 0.0127 m^3 / T^2 for large m.";

ChernSimonsMaxwellCyclePhases::usage = "ChernSimonsMaxwellCyclePhases[beta, k, {L1, L2}, w] gives {X, Y}, the phases in units of Pi / k of two Wilson loops of ChernSimonsMaxwellWilsonLoop through a full cycle of the convention of the cup product: DisplacedCup[{1, 1, 1}], DisplacedCup[{-1, 1, 1}], DisplacedCup[{-1, -1, 1}], DisplacedCup[{1, -1, 1}] and DisplacedCup[{1, 1, 1}] again follow each other along the third direction, each change on one layer with the rule of InterpolatedCup, on four consecutive slices (Section 7.2 and Fig. 22 of arXiv:2410.11034). X is for a rectangle of the width w in the plane of the directions 1 and 3 whose two long sides cross the four slices, and Y for the rectangle in the plane of the directions 2 and 3, on a lattice with L1 x L2 periodic sites in the first two directions that is infinite in the third. ChernSimonsMaxwellCyclePhases[beta, k, {T, n}, {L1, L2}, w] makes every change a ramp over T layers and puts n layers of a fixed convention between two changes ({1, 1} is the first form). The flux obeys the recursion of ChernSimonsMaxwellLayerPhases with the term -I (m / 2) h^2 on the slices where a convention changes, h = 2 Sin[q / 2] for the direction that is not flipped, so the whole cycle is one tridiagonal system. X = Y for a wide rectangle. With many layers between the changes X is twice the sum of the two phases of ChernSimonsMaxwellLayerPhases. X depends on beta / k: on a large lattice X + Y is m^2 / Pi for small m = k / (2 Pi beta), and m / 5 plus a constant for large m and a fixed n. X is minus twice the net flux of one static line that crosses a half plane through the line during the cycle, in units of its total flux and counted in the sense in which the displacement of the cup product turns; the four half planes are crossed by the same amount. In the terms of Eq. (7.7) of the paper a change of the linking number by 1 is X = -2 or X = 2: flux tubes that follow the displacement once around the line would give X = -2. ChernSimonsMaxwellCyclePhases[beta, k, {T, n, -1}, {L1, L2}, w] is for the cycle in the other sense, over DisplacedCup[{1, -1, 1}], DisplacedCup[{-1, -1, 1}] and DisplacedCup[{-1, 1, 1}]; its phases are minus those of the first cycle with the two directions exchanged ({T, n, 1} is {T, n}).";

ChernSimonsMaxwellHalfPlaneFlux::usage = "ChernSimonsMaxwellHalfPlaneFlux[beta, k, {chi1, ..., chin}, {L1, L2}, n] gives {cE, cN}, two lists of the length n: the flux of one static line that crosses the half plane E (from the line in the direction 1) and the half plane N (from the line in the direction 2) between the columns d and d + 1 of plaquettes, d = 0, ..., n - 1, summed over the third direction, when the cup product of ChernSimonsMaxwellWilsonLoop changes from DisplacedCup[{1, 1, 1}] to DisplacedCup[{-1, 1, 1}] with the profile of ChernSimonsMaxwellLayerPhases[beta, k, {chi1, ..., chin}, {L1, L2}, w]; {} is a change on one layer. The flux is in units of the total flux of the line and positive in the sense in which the displacement of the cup product turns. The two phases of ChernSimonsMaxwellLayerPhases are -2 times the sums of the first w entries of cE and of cN. With the quantities G and db of the chain for every momentum, the entry d + 1 of cE is -m times the mean over the momenta of Sin[q1 (d + 1/2)] (h1 G - h2 db) / (h1^2 + h2^2), and that of cN is the same with Sin[q2 (d + 1/2)] (h2 G + h1 db). ChernSimonsMaxwellHalfPlaneFlux[beta, k, Infinity, {L1, L2}, n] is the limit of a slow change, in closed form: G is replaced by h2^2 / (2 m) times the integral over chi of the square of the static flux (ChernSimonsMaxwellSlowChangePhases). The lattice is infinite in the third direction.";

ChernSimonsMaxwellEdgeMode::usage = "ChernSimonsMaxwellEdgeMode[beta, k, qx] gives {z1, z3} for the edge mode of the lattice Chern-Simons-Maxwell theory on the half space x3 >= 0 with vanishing field strength on the boundary plane (Section 4 and Eqs. (6.20)-(6.22) of arXiv:2410.11034, in Euclidean signature): the mode is A = (0, 0, 1) z1^x1 Exp[I qx x2] z3^x3 with Abs[z3] < 1. z1 is Exp[-2 sign ArcSinh[Sin[qx / 2]]], and z3 is (1 + sign (m / 2) Exp[-I a]) / (1 - sign (m / 2) Exp[I a]) with m = k / (2 Pi beta) and a = qx / 2 + sign I ArcSinh[Sin[qx / 2]]; sign is 1 for qx below -2 ArcCot[m / 2] and -1 above it. The pair of momenta is a zero of ChernSimonsMaxwellInversePropagator, and at qx = 0 z3 is ChernSimonsMaxwellDecayFactor[beta, k]. After the rotation to real time the dispersion is Sin[omega / 2] = Sin[qx / 2] up to a sign, in one direction only, which changes with the sign of k.";

ChernSimonsMaxwellEdgePhase::usage = "ChernSimonsMaxwellEdgePhase[beta, k, T, qx] gives phi = Arg[(z^T - 1) / (z^T - Exp[-I qx])] for z the factor per time step of ChernSimonsMaxwellEdgeMode[beta, k, qx] and a real qx between -Pi and Pi: the contribution of the edge mode of momentum qx to the phase of the square of the partition function on a lattice with T sites in the time direction, when the identification of the time direction is shifted by one site along the boundary (Eq. (6.23) of arXiv:2410.11034, where T is called beta). ChernSimonsMaxwellEdgePhase[beta, k, T, qx, dx] shifts by dx sites. For large T it is close to qx dx between 0 and -2 ArcCot[m / 2] and to 0 elsewhere. The part of the sum over qx = 2 Pi j / L that is not proportional to L, compared between T1 much larger than L and T2 much smaller than L, is (1/12) (2 Pi / L) dx Sign[k]: the gravitational anomaly 2 Pi Sign[k] dx / (24 L) of the phase of the partition function, from the edge mode alone.";

ChernSimonsMaxwellBulkRoot::usage = "ChernSimonsMaxwellBulkRoot[beta, k, {qx, qy}] gives, for real momenta qx and qy, the zero z1 with Abs[z1] < 1 of ChernSimonsMaxwellInversePropagator as a function of z = Exp[I q] in the third direction: z1 = 2 Conjugate[a] / (c0 + Sqrt[c0^2 - 4 Abs[a]^2]) with c0 = 2 + (2 - 2 Cos[qx]) + (2 - 2 Cos[qy]) + m^2 / 2, a = 1 - (m^2 / 4) Exp[I (qx + qy)] and m = k / (2 Pi beta). The other zero is 1 / Conjugate[z1], so no bulk mode has Abs[z] = 1: the theory has a gap. At qx = qy = 0 it is ChernSimonsMaxwellDecayFactor[beta, k]. Under the twist of ChernSimonsMaxwellEdgePhase the two zeros together contribute the phase qx dx exactly, for every number of time steps, so the bulk modes do not contribute to the gravitational anomaly.";

Begin["`Private`"];

(* ---------------------------------------------------------------------- *)
(* helpers, the same as in Kernel/Villain.wl                              *)
(* ---------------------------------------------------------------------- *)

(* Exp, with 0. where a machine number would underflow *)
vpExp[x_] := If[MachineNumberQ[x] && Re[x] < -700, 0., Exp[x]];

(* the arrays of a cochain: an association from the sets of directions *)
vfArrays[c_, dims_List] :=
  With[{arr = CochainArray[c, dims]}, If[Head[arr] === ArrayCochain, arr[[3]], $Failed]];

(* the degree of a cochain if it is between low and the dimension *)
vfDegree[c_, dims_List, low_Integer] :=
  With[{k = CochainDegree[c]}, If[IntegerQ[k] && low <= k <= Length[dims], k, $Failed]];

(* ---------------------------------------------------------------------- *)
(* the Chern-Simons-Maxwell theory on the three-torus                     *)
(* (Section 5 of arXiv:2410.11034; checked in                             *)
(* reference/csmaxwell_reference.py)                                      *)
(*                                                                        *)
(* M(q) = beta d^dagger d - I cc (W + W^dagger), W = U d, cc = k / (4 Pi): *)
(* d is the coboundary of the 1-cochains in momentum space (rows: the     *)
(* planes 12, 13, 23), U the cup product of a 1-cochain with a 2-cochain. *)
(* M(q) has the zero eigenvalue of the gauge transformations; the product *)
(* of the other two is the sum of the principal 2 x 2 minors.             *)
(* ---------------------------------------------------------------------- *)

cmKernel[q_List, beta_, cc_] :=
  With[{s = Exp[I * q] - 1, e = Exp[I * q]},
    With[{
        d = {{-s[[2]], s[[1]], 0}, {-s[[3]], 0, s[[1]]}, {0, -s[[3]], s[[2]]}},
        u = {{0, 0, e[[1]]}, {0, -e[[2]], 0}, {e[[3]], 0, 0}}
      },
      With[{w = u . d},
        beta * ConjugateTranspose[d] . d - I * cc * (w + ConjugateTranspose[w])
      ]
    ]
  ];

cmMinors[m_] :=
  m[[1, 1]] * m[[2, 2]] - m[[1, 2]] * m[[2, 1]] + m[[1, 1]] * m[[3, 3]] - m[[1, 3]] * m[[3, 1]] +
    m[[2, 2]] * m[[3, 3]] - m[[2, 3]] * m[[3, 2]];

ChernSimonsMaxwellLogPartitionFunction[beta_, k_Integer, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && k != 0 :=
  With[{coupling = N[beta], cc = N[k / (4 Pi)]},
    -(1 / 2) * Total[
      Map[
        Function[j,
          With[{q = N[2 Pi * j / dims]},
            Log[Abs[(2 Pi)^2 * cmMinors[cmKernel[q, coupling, cc]] / Total[2 - 2 * Cos[q]]]]
          ]
        ],
        Rest[Tuples[Map[Function[len, Range[0, len - 1]], dims]]]
      ]
    ]
  ];

ChernSimonsMaxwellDegeneracy[beta_, k_Integer, {l1_Integer?Positive, l2_Integer?Positive}, len_Integer?Positive] /;
    k != 0 :=
  Exp[
    (len + 1) * ChernSimonsMaxwellLogPartitionFunction[beta, k, {l1, l2, len}] -
      len * ChernSimonsMaxwellLogPartitionFunction[beta, k, {l1, l2, len + 1}]
  ];

(* Wilson loops in the Chern-Simons-Maxwell theory (checked in
   reference/cswilson_reference.py): the sum over q != 0 of
   J(q)^dagger (M(q) + g g^dagger)^(-1) J(q), J(q) = d(q)^dagger s(q),
   g = Exp[I q] - 1 the direction of the gauge transformations.  InverseFourier
   gives the components for the plane waves Exp[I q x] *)
(* the kernel with the cup product displaced along sigma (checked in
   reference/cscup_reference.py): the term of the cup product gets the phase
   Exp[I q . (sigma - 1) / 2] *)
cmKernel[q_List, beta_, cc_, sigma_List] :=
  With[{s = Exp[I * q] - 1, e = Exp[I * q + I * (q . ((sigma - 1) / 2))]},
    With[{
        d = {{-s[[2]], s[[1]], 0}, {-s[[3]], 0, s[[1]]}, {0, -s[[3]], s[[2]]}},
        u = {{0, 0, e[[1]]}, {0, -e[[2]], 0}, {e[[3]], 0, 0}}
      },
      With[{w = u . d},
        beta * ConjugateTranspose[d] . d - I * cc * (w + ConjugateTranspose[w])
      ]
    ]
  ];

cmCoboundary[q_List] :=
  With[{s = Exp[I * q] - 1},
    {{-s[[2]], s[[1]], 0}, {-s[[3]], 0, s[[1]]}, {0, -s[[3]], s[[2]]}}
  ];

cmQuadratic[beta_, cc_, sdata_Association, sigma_List, dims_List] :=
  With[{
      st = Map[Function[dirs, InverseFourier[N[Lookup[sdata, Key[dirs]]]]], {{1, 2}, {1, 3}, {2, 3}}]
    },
    Total[
      Map[
        Function[j,
          With[{q = N[2 Pi * j / dims], pos = j + 1},
            With[{
                g = Exp[I * q] - 1,
                current = ConjugateTranspose[cmCoboundary[q]] . Map[Function[arr, Extract[arr, pos]], st]
              },
              Conjugate[current] . LinearSolve[cmKernel[q, beta, cc, sigma] + Outer[Times, g, Conjugate[g]], current]
            ]
          ]
        ],
        Rest[Tuples[Map[Function[len, Range[0, len - 1]], dims]]]
      ]
    ]
  ];

ChernSimonsMaxwellWilsonLoop[beta_, k_Integer, s_, dims : {__Integer?Positive}] /; Length[dims] === 3 && k != 0 :=
  ChernSimonsMaxwellWilsonLoop[beta, k, s, {1, 1, 1}, dims];

ChernSimonsMaxwellWilsonLoop[beta_, k_Integer, s_, sigma : {(1 | -1) ..}, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && Length[sigma] === 3 && k != 0 :=
  If[vfDegree[s, dims, 1] =!= 2,
    $Failed,
    With[{sdata = vfArrays[s, dims]},
      If[!AssociationQ[sdata],
        $Failed,
        vpExp[-(1 / 2) * cmQuadratic[N[beta], N[k / (4 Pi)], sdata, sigma, dims]]
      ]
    ]
  ];

(* linking numbers with a displaced copy (checked in
   reference/csspin_reference.py).  The boundary of the surface with the
   arrays data, the 1-cochain J = d^T s, as the list of its three arrays *)
cmBoundary[data_Association] :=
  With[{
      a = Lookup[data, Key[{1, 2}]],
      b = Lookup[data, Key[{1, 3}]],
      c = Lookup[data, Key[{2, 3}]],
      back = Function[{arr, mu}, RotateRight[arr, UnitVector[3, mu]]]
    },
    {
      a - back[a, 2] + b - back[b, 3],
      c - back[c, 3] + back[a, 1] - a,
      back[b, 1] - b + back[c, 2] - c
    }
  ];

DisplacedLinkingNumber[s_, t_, dims : {__Integer?Positive}] := DisplacedLinkingNumber[s, t, {1, 1, 1}, dims];

(* the link (x, mu) displaced by sigma / 2 passes through the plaquette at
   x + (sigma - 1) / 2 + e_mu in the two other directions *)
DisplacedLinkingNumber[s_, t_, sigma : {(1 | -1) ..}, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && Length[sigma] === 3 :=
  If[vfDegree[s, dims, 1] =!= 2 || vfDegree[t, dims, 1] =!= 2,
    $Failed,
    With[{sdata = vfArrays[s, dims], tdata = vfArrays[t, dims]},
      If[!AssociationQ[sdata] || !AssociationQ[tdata],
        $Failed,
        With[{current = cmBoundary[sdata]},
          Total[
            Map[
              Function[mu,
                Part[{1, -1, 1}, mu] * Total[
                  Part[current, mu] * RotateLeft[
                    Lookup[tdata, Key[Complement[{1, 2, 3}, {mu}]]],
                    (sigma - 1) / 2 + UnitVector[3, mu]
                  ],
                  Infinity
                ]
              ],
              {1, 2, 3}
            ]
          ]
        ]
      ]
    ]
  ];

(* the bulk in momentum space (checked in reference/csbulk_reference.py) *)
ChernSimonsMaxwellInversePropagator[beta_, k_, q_List] /; Length[q] === 3 :=
  Total[2 - 2 * Cos[q]] + (k / (2 Pi * beta))^2 * (1 + Cos[Total[q]]) / 2;

ChernSimonsMaxwellDecayFactor[beta_, k_] :=
  With[{m = Abs[k] / (2 Pi * beta)}, (2 - m) / (2 + m)];

(* the weights of the displaced copies in the phase of one loop (checked in
   reference/csframing_reference.py): m^2 times the Fourier transform of
   1 / G for the cup product displaced along sigma, as the mean of the two
   arrays shifted by (1 - sigma) / 2 and by (1 + sigma) / 2.  G is even in q,
   so that the sign of the exponent of the transform does not matter *)
ChernSimonsMaxwellFramingWeights[beta_, k_Integer, dims : {__Integer?Positive}] /; Length[dims] === 3 && k != 0 :=
  ChernSimonsMaxwellFramingWeights[beta, k, {1, 1, 1}, dims];

ChernSimonsMaxwellFramingWeights[beta_, k_Integer, sigma : {(1 | -1) ..}, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && Length[sigma] === 3 && k != 0 :=
  With[{msq = N[(k / (2 Pi * beta))^2]},
    With[{
        w = msq * Re[
          InverseFourier[
            Table[
              With[{q = N[2 Pi * {j1, j2, j3} / dims]},
                1 / (Total[2 - 2 * Cos[q]] + msq * (1 + Cos[q . sigma]) / 2)
              ],
              {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}, {j3, 0, dims[[3]] - 1}
            ]
          ]
        ] / Sqrt[N[Times @@ dims]]
      },
      (RotateLeft[w, (1 - sigma) / 2] + RotateLeft[w, (1 + sigma) / 2]) / 2
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* the Chern-Simons-Maxwell theory in position space, with any product    *)
(* (checked in reference/csposition_reference.py)                         *)
(*                                                                        *)
(* The 1-cochain A has one variable on every link.  The sum of            *)
(* product[A, dA] over the cubes is a quadratic form in the variables,    *)
(* and K + K^T is the matrix of its second derivatives.  The coboundaries *)
(* of the 0-cochains and of the 1-cochains are read off in the same way.  *)
(* M vanishes on the closed 1-cochains: the coboundaries of the           *)
(* 0-cochains and the three constants.  G G^T + N N^T is added for them;  *)
(* for a current J = d^T s the solution has no closed part, and this term *)
(* does not change it                                                     *)
(* ---------------------------------------------------------------------- *)

(* one variable for every cell: the label is 0 for the sites and mu for the
   links of the direction mu *)
cmGenericArray[label_Integer, dims_List] :=
  Array[Function[{i1, i2, i3}, cmVariable[label, i1, i2, i3]], dims];

(* the values of a cochain with the arrays data, in the order of the sets of
   directions *)
cmFlat[data_Association, p_Integer] :=
  Flatten[Map[Function[dirs, Lookup[data, Key[dirs]]], Subsets[{1, 2, 3}, {p}]]];

(* the matrix of a list of linear forms in the variables vars, and the matrix
   of the second derivatives of a quadratic form *)
cmLinearMatrix[forms_List, vars_List] := Last[CoefficientArrays[forms, vars]];

cmHessian[form_, vars_List] :=
  With[{arrays = CoefficientArrays[Expand[form], vars]},
    If[Length[arrays] === 3,
      arrays[[3]] + Transpose[arrays[[3]]],
      SparseArray[{}, {Length[vars], Length[vars]}]
    ]
  ];

(* {the coboundary of the 1-cochains, the coboundary of the 0-cochains,
   K + K^T} as matrices, or $Failed *)
cmPositionMatrices[product_, dims_List] :=
  With[{
      links = Association[Map[Function[mu, {mu} -> cmGenericArray[mu, dims]], {1, 2, 3}]],
      sites = Association[{{} -> cmGenericArray[0, dims]}]
    },
    With[{field = ArrayCochain[1, dims, links]},
      With[{form = CochainIntegrate[product[field, Coboundary[field]], dims]},
        If[!FreeQ[form, $Failed],
          $Failed,
          {
            cmLinearMatrix[cmFlat[vfArrays[Coboundary[field], dims], 2], cmFlat[links, 1]],
            cmLinearMatrix[cmFlat[vfArrays[Coboundary[ArrayCochain[0, dims, sites]], dims], 1], cmFlat[sites, 0]],
            cmHessian[form, cmFlat[links, 1]]
          }
        ]
      ]
    ]
  ];

ChernSimonsMaxwellKernel[beta_, k_, product_, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && !ListQ[product] :=
  With[{parts = cmPositionMatrices[product, dims]},
    If[parts === $Failed,
      $Failed,
      beta * Transpose[parts[[1]]] . parts[[1]] - (I * k / (4 Pi)) * parts[[3]]
    ]
  ];

ChernSimonsMaxwellWilsonLoop[beta_, k_Integer, s_, product_, dims : {__Integer?Positive}] /;
    Length[dims] === 3 && k != 0 && !ListQ[product] :=
  If[vfDegree[s, dims, 1] =!= 2,
    $Failed,
    With[{sdata = vfArrays[s, dims], parts = cmPositionMatrices[product, dims]},
      If[!AssociationQ[sdata] || parts === $Failed,
        $Failed,
        With[{
            current = N[Normal[Transpose[parts[[1]]] . cmFlat[sdata, 2]]],
            constants = KroneckerProduct[IdentityMatrix[3], ConstantArray[1, {Apply[Times, dims], 1}]]
          },
          vpExp[
            -(1 / 2) * current . LinearSolve[
              Normal[
                N[beta] * Transpose[parts[[1]]] . parts[[1]] - I * N[k / (4 Pi)] * parts[[3]] +
                  parts[[2]] . Transpose[parts[[2]]]
              ] + constants . Transpose[constants],
              current
            ]
          ]
        ]
      ]
    ]
  ];

(* the phase of a slow change of the cup product (checked in
   reference/csslow_reference.py): the flux of a static line in momentum
   space, in units of its total flux, for InterpolatedCup[chi, {1, 1, 1}, 1]
   with a constant chi *)
cmSlowFlux[msq_, q_List, chi_] :=
  With[{c = (1 - chi) * Cos[Total[q] / 2] + chi * Cos[(q[[1]] - q[[2]]) / 2], lam = Total[2 - 2 * Cos[q]]},
    msq * c / (lam + msq * c^2)
  ];

ChernSimonsMaxwellSlowChangeRate[beta_, k_Integer, chi_, dims : {__Integer?Positive}, w_Integer] /;
    Length[dims] === 2 && k != 0 :=
  With[{msq = N[(k / (2 Pi * beta))^2]},
    Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              {2 - 2 * Cos[q[[1]] * w], 2 - 2 * Cos[q[[2]] * w]} *
                ((2 - 2 * Cos[q[[2]]]) / Total[2 - 2 * Cos[q]]) * cmSlowFlux[msq, q, chi]^2
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (2 * Times @@ dims)
  ];

(* the integral of the square of cmSlowFlux over chi from 0 to 1, in closed
   form (checked in reference/csconstant_reference.py): c runs from
   Cos[(q1 + q2) / 2] to Cos[(q1 - q2) / 2]; where the two are equal the flux
   does not depend on chi *)
cmSlowIntegral[m_, q_List] :=
  With[{lam = Total[2 - 2 * Cos[q]], c0 = Cos[Total[q] / 2], c1 = Cos[(q[[1]] - q[[2]]) / 2]},
    If[Abs[c1 - c0] < 10^-12,
      cmSlowFlux[m^2, q, 0]^2,
      With[{root = Sqrt[lam]},
        m * (
          ArcTan[m * c1 / root] / (2 * root) - m * c1 / (2 * (lam + m^2 * c1^2)) -
            ArcTan[m * c0 / root] / (2 * root) + m * c0 / (2 * (lam + m^2 * c0^2))
        ) / (c1 - c0)
      ]
    ]
  ];

ChernSimonsMaxwellSlowChangePhases[beta_, k_Integer, dims : {__Integer?Positive}, w_Integer] /;
    Length[dims] === 2 && k != 0 :=
  With[{m = N[k / (2 Pi * beta)]},
    Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              {2 - 2 * Cos[q[[1]] * w], 2 - 2 * Cos[q[[2]] * w]} *
                ((2 - 2 * Cos[q[[2]]]) / Total[2 - 2 * Cos[q]]) * cmSlowIntegral[m, q]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (2 * Times @@ dims)
  ];

(* a change of the cup product on one layer (checked in
   reference/cschain_reference.py).  For one momentum, per unit of the
   source: the imaginary part of the sum over the layers of h . E, the two
   components of h, lambda, and the difference of the static values of the
   flux above and below.  rt and zp are the factors of the decay below and
   above the slice of the step, and bs is the flux on that slice *)
cmLayerTerms[m_, q_List] :=
  With[{
      hx = 2 * Sin[q[[1]] / 2], hy = 2 * Sin[q[[2]] / 2], lam = Total[2 - 2 * Cos[q]],
      phi = Exp[I * (q[[1]] + q[[2]]) / 2], phip = Exp[I * (q[[2]] - q[[1]]) / 2],
      c = Cos[(q[[1]] + q[[2]]) / 2], cp = Cos[(q[[2]] - q[[1]]) / 2]
    },
    With[{
        b = -m * c / (lam + m^2 * c^2), bp = -m * cp / (lam + m^2 * cp^2),
        t = 1 - (m^2 / 4) * phi^2, tp = 1 - (m^2 / 4) * phip^2,
        kappa = lam + 2 + m^2 / 2,
        dl = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * c^2)],
        dlp = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * cp^2)]
      },
      With[{
          rt = 2 * t / (kappa + dl), zp = 2 * Conjugate[tp] / (kappa + dlp),
          bs = ((t - (kappa + dl) / 2) * b - (tp - (kappa - dlp) / 2) * bp - I * (m / 2) * hx * Exp[I * q[[2]] / 2]) /
            (I * (m / 2) * hy^2 - (dl + dlp) / 2)
        },
        {
          -(m / 2) * Im[
            (bs - b) * (phi + Conjugate[phi] * rt) / (1 - rt) + (bs - bp) * (phip * zp + Conjugate[phip]) / (1 - zp)
          ],
          hx, hy, lam, bp - b
        }
      ]
    ]
  ];

ChernSimonsMaxwellLayerPhases[beta_, k_Integer, dims : {__Integer?Positive}, w_Integer] /;
    Length[dims] === 2 && k != 0 :=
  With[{m = N[k / (2 Pi * beta)]},
    m * Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{terms = cmLayerTerms[m, q]},
                {
                  If[j1 === 0,
                    0,
                    (2 - 2 * Cos[q[[1]] * w]) * (terms[[1]] - (terms[[3]] / terms[[2]]) * terms[[5]]) / terms[[4]]
                  ],
                  If[j2 === 0,
                    0,
                    (2 - 2 * Cos[q[[2]] * w]) * (terms[[1]] + (terms[[2]] / terms[[3]]) * terms[[5]]) / terms[[4]]
                  ]
                }
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

(* a profile of chi over several layers (checked in
   reference/csprofile_reference.py): chi is 0 below, chis on consecutive
   layers and 1 above.  The flux on the slices where chi changes solves a
   tridiagonal system; the result has the form of cmLayerTerms *)

cmProfileTerms[m_, q_List, chis_List] :=
  With[{
      hx = 2 * Sin[q[[1]] / 2], hy = 2 * Sin[q[[2]] / 2], lam = Total[2 - 2 * Cos[q]],
      levels = Join[{0}, chis, {1}], count = Length[chis] + 1,
      e0 = Exp[I * (q[[1]] + q[[2]]) / 2], e1 = Exp[I * (q[[2]] - q[[1]]) / 2]
    },
    With[{
        phis = Map[Function[value, (1 - value) * e0 + value * e1], levels],
        c = Cos[(q[[1]] + q[[2]]) / 2], cp = Cos[(q[[2]] - q[[1]]) / 2],
        kappa = lam + 2 + m^2 / 2
      },
      With[{
          hops = 1 - (m^2 / 4) * phis^2,
          b = -m * c / (lam + m^2 * c^2), bp = -m * cp / (lam + m^2 * cp^2),
          dl = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * c^2)],
          dlp = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * cp^2)]
        },
        With[{
            rt = 2 * First[hops] / (kappa + dl), zp = 2 * Conjugate[Last[hops]] / (kappa + dlp),
            matrix = Table[
              Which[
                i === j,
                  -(lam + 2 - I * (m / 2) * hy^2 * (levels[[i + 1]] - levels[[i]]) +
                      (m^2 / 4) * (Abs[phis[[i + 1]]]^2 + Abs[phis[[i]]]^2)) +
                    If[i === 1, (kappa - dl) / 2, 0] + If[i === count, (kappa - dlp) / 2, 0],
                j === i + 1, hops[[i + 1]],
                j === i - 1, Conjugate[hops[[i]]],
                True, 0
              ],
              {i, count}, {j, count}
            ],
            rhs = Table[
              (m / 2) * (phis[[i + 1]] + Conjugate[phis[[i]]]) -
                If[i === 1, b * (Conjugate[First[hops]] - (kappa - dl) / 2), 0] -
                If[i === count, bp * (Last[hops] - (kappa - dlp) / 2), 0],
              {i, count}
            ]
          },
          With[{flux = LinearSolve[matrix, rhs]},
            {
              -(m / 2) * Im[
                (First[flux] - b) * (e0 + Conjugate[e0] * rt) / (1 - rt) +
                  Sum[phis[[i + 1]] * flux[[i + 1]] + Conjugate[phis[[i + 1]]] * flux[[i]], {i, 1, count - 1}] +
                  (Last[flux] - bp) * (e1 * zp + Conjugate[e1]) / (1 - zp)
              ],
              hx, hy, lam, bp - b
            }
          ]
        ]
      ]
    ]
  ];

ChernSimonsMaxwellLayerPhases[beta_, k_Integer, chis_List, dims : {__Integer?Positive}, w_Integer] /;
    Length[dims] === 2 && k != 0 && VectorQ[chis, NumericQ] :=
  With[{m = N[k / (2 Pi * beta)], heights = N[chis]},
    m * Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{terms = cmProfileTerms[m, q, heights]},
                {
                  If[j1 === 0,
                    0,
                    (2 - 2 * Cos[q[[1]] * w]) * (terms[[1]] - (terms[[3]] / terms[[2]]) * terms[[5]]) / terms[[4]]
                  ],
                  If[j2 === 0,
                    0,
                    (2 - 2 * Cos[q[[2]] * w]) * (terms[[1]] + (terms[[2]] / terms[[3]]) * terms[[5]]) / terms[[4]]
                  ]
                }
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

(* the flux of a static line across the half planes E and N, by the distance
   from the line (checked in reference/cscrossing_reference.py): for a
   profile of chi from the terms of cmProfileTerms, and in the limit of a
   slow change from cmSlowIntegral and the static flux *)

ChernSimonsMaxwellHalfPlaneFlux[
    beta_, k_Integer, chis_List, dims : {__Integer?Positive}, n_Integer?Positive
  ] /; Length[dims] === 2 && k != 0 && VectorQ[chis, NumericQ] :=
  With[{m = N[k / (2 Pi * beta)], heights = N[chis], places = Range[0, n - 1] + 1 / 2},
    -m * Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            Table[0, {2}, {n}],
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{terms = cmProfileTerms[m, q, heights]},
                {
                  Sin[q[[1]] * places] * (terms[[2]] * terms[[1]] - terms[[3]] * terms[[5]]) / terms[[4]],
                  Sin[q[[2]] * places] * (terms[[3]] * terms[[1]] + terms[[2]] * terms[[5]]) / terms[[4]]
                }
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

ChernSimonsMaxwellHalfPlaneFlux[
    beta_, k_Integer, Infinity, dims : {__Integer?Positive}, n_Integer?Positive
  ] /; Length[dims] === 2 && k != 0 :=
  With[{m = N[k / (2 Pi * beta)], places = Range[0, n - 1] + 1 / 2},
    -Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            Table[0, {2}, {n}],
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{
                  hx = 2 * Sin[q[[1]] / 2], hy = 2 * Sin[q[[2]] / 2], lam = Total[2 - 2 * Cos[q]],
                  half = cmSlowIntegral[m, q] / 2, diff = cmSlowFlux[m^2, q, 0] - cmSlowFlux[m^2, q, 1]
                },
                {
                  Sin[q[[1]] * places] * (hx * hy^2 * half - hy * diff) / lam,
                  Sin[q[[2]] * places] * (hy^3 * half + hx * diff) / lam
                }
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

(* a chain of layers with the phases phis, the first and the last continued
   as uniform chains; rises: for every slice between two layers, h^2 times
   the rise of chi there (checked in reference/cscycle_reference.py).  The
   result has the form of cmLayerTerms *)

cmChainTerms[m_, q_List, phis_List, rises_List] :=
  With[{
      hx = 2 * Sin[q[[1]] / 2], hy = 2 * Sin[q[[2]] / 2], lam = Total[2 - 2 * Cos[q]],
      count = Length[rises], c = Re[First[phis]], cp = Re[Last[phis]]
    },
    With[{
        kappa = lam + 2 + m^2 / 2, hops = 1 - (m^2 / 4) * phis^2,
        b = -m * c / (lam + m^2 * c^2), bp = -m * cp / (lam + m^2 * cp^2),
        dl = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * c^2)],
        dlp = Sqrt[lam * (lam + 4) + m^2 * (lam + 4 * cp^2)]
      },
      With[{
          rt = 2 * First[hops] / (kappa + dl), zp = 2 * Conjugate[Last[hops]] / (kappa + dlp),
          matrix = Table[
            Which[
              i === j,
                -(lam + 2 - I * (m / 2) * rises[[i]] + (m^2 / 4) * (Abs[phis[[i + 1]]]^2 + Abs[phis[[i]]]^2)) +
                  If[i === 1, (kappa - dl) / 2, 0] + If[i === count, (kappa - dlp) / 2, 0],
              j === i + 1, hops[[i + 1]],
              j === i - 1, Conjugate[hops[[i]]],
              True, 0
            ],
            {i, count}, {j, count}
          ],
          rhs = Table[
            (m / 2) * (phis[[i + 1]] + Conjugate[phis[[i]]]) -
              If[i === 1, b * (Conjugate[First[hops]] - (kappa - dl) / 2), 0] -
              If[i === count, bp * (Last[hops] - (kappa - dlp) / 2), 0],
            {i, count}
          ]
        },
        With[{flux = LinearSolve[matrix, rhs]},
          {
            -(m / 2) * Im[
              (First[flux] - b) * (First[phis] + Conjugate[First[phis]] * rt) / (1 - rt) +
                Sum[phis[[i + 1]] * flux[[i + 1]] + Conjugate[phis[[i + 1]]] * flux[[i]], {i, 1, count - 1}] +
                (Last[flux] - bp) * (Last[phis] * zp + Conjugate[Last[phis]]) / (1 - zp)
            ],
            hx, hy, lam, bp - b
          }
        ]
      ]
    ]
  ];

(* the layers of the cycle of four changes: the phases, and h^2 times the
   rise of chi on the slices between them; ramps over steps layers, between
   layers of a fixed convention between two changes *)

cmCycleLayers[q_List, steps_Integer, between_Integer] :=
  With[{
      pure = Map[Function[pair, Exp[I * (pair . q) / 2]], {{1, 1}, {-1, 1}, {-1, -1}, {1, -1}, {1, 1}}],
      squares = {(2 * Sin[q[[2]] / 2])^2, (2 * Sin[q[[1]] / 2])^2, (2 * Sin[q[[2]] / 2])^2, (2 * Sin[q[[1]] / 2])^2}
    },
    {
      Join[
        {First[pure]},
        Flatten[
          Table[
            Join[
              Table[(1 - j / steps) * pure[[n]] + (j / steps) * pure[[n + 1]], {j, 1, steps}],
              If[n < 4, Table[pure[[n + 1]], {between - 1}], {}]
            ],
            {n, 1, 4}
          ]
        ]
      ],
      Flatten[
        Table[
          Join[Table[squares[[n]] / steps, {steps}], If[n < 4, Table[0, {between - 1}], {}]],
          {n, 1, 4}
        ]
      ]
    }
  ];

ChernSimonsMaxwellCyclePhases[
    beta_, k_Integer, {steps_Integer?Positive, between_Integer?Positive}, dims : {__Integer?Positive}, w_Integer
  ] /; Length[dims] === 2 && k != 0 :=
  With[{m = N[k / (2 Pi * beta)]},
    m * Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{parts = cmCycleLayers[q, steps, between]},
                With[{terms = cmChainTerms[m, q, parts[[1]], parts[[2]]]},
                  {2 - 2 * Cos[q[[1]] * w], 2 - 2 * Cos[q[[2]] * w]} * terms[[1]] / terms[[4]]
                ]
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

ChernSimonsMaxwellCyclePhases[beta_, k_Integer, dims : {__Integer?Positive}, w_Integer] /;
    Length[dims] === 2 && k != 0 :=
  ChernSimonsMaxwellCyclePhases[beta, k, {1, 1}, dims, w];

(* the cycle in the other sense (sense = -1), over the conventions {1, -1},
   {-1, -1}, {-1, 1}: the layers of the cycle at the momentum with the two
   components exchanged, and the other sign of the terms of the slices
   (checked in reference/cssense_reference.py) *)

cmCycleLayers[q_List, steps_Integer, between_Integer, sense_Integer] :=
  If[sense === 1,
    cmCycleLayers[q, steps, between],
    With[{parts = cmCycleLayers[Reverse[q], steps, between]}, {parts[[1]], -parts[[2]]}]
  ];

ChernSimonsMaxwellCyclePhases[
    beta_, k_Integer, {steps_Integer?Positive, between_Integer?Positive, sense : (1 | -1)},
    dims : {__Integer?Positive}, w_Integer
  ] /; Length[dims] === 2 && k != 0 :=
  With[{m = N[k / (2 Pi * beta)]},
    m * Total[
      Flatten[
        Table[
          If[j1 === 0 && j2 === 0,
            {0, 0},
            With[{q = N[2 Pi * {j1, j2} / dims]},
              With[{parts = cmCycleLayers[q, steps, between, sense]},
                With[{terms = cmChainTerms[m, q, parts[[1]], parts[[2]]]},
                  {2 - 2 * Cos[q[[1]] * w], 2 - 2 * Cos[q[[2]] * w]} * terms[[1]] / terms[[4]]
                ]
              ]
            ]
          ],
          {j1, 0, dims[[1]] - 1}, {j2, 0, dims[[2]] - 1}
        ],
        1
      ]
    ] / (Times @@ dims)
  ];

(* the chiral edge mode (checked in reference/csedge_reference.py): for
   Sin[q1 / 2] = sign I Sin[qx / 2], the list of z1 and of the numerator and
   the denominator of z3 *)
cmEdgeCandidate[m_, qx_, sign_] :=
  With[{t = ArcSinh[Sin[qx / 2]]},
    With[{a = qx / 2 + sign * I * t},
      {Exp[-2 * sign * t], 1 + sign * (m / 2) * Exp[-I * a], 1 - sign * (m / 2) * Exp[I * a]}
    ]
  ];

ChernSimonsMaxwellEdgeMode[beta_, k_, qx_] :=
  With[{m = k / (2 Pi * beta)},
    With[{plus = cmEdgeCandidate[m, qx, 1], minus = cmEdgeCandidate[m, qx, -1]},
      With[{chosen = If[Abs[N[plus[[2]]]] < Abs[N[plus[[3]]]], plus, minus]},
        {chosen[[1]], chosen[[2]] / chosen[[3]]}
      ]
    ]
  ];

(* the phase of the edge mode under a twist (checked in
   reference/csanomaly_reference.py): the logarithm of z1 of the decaying
   mode, and its sign *)
cmEdgeLog[beta_, k_, qx_] :=
  With[{plus = cmEdgeCandidate[k / (2 Pi * beta), qx, 1]},
    With[{sign = If[Abs[N[plus[[2]]]] < Abs[N[plus[[3]]]], 1, -1]},
      {-2 * sign * ArcSinh[Sin[qx / 2]], sign}
    ]
  ];

ChernSimonsMaxwellEdgePhase[beta_, k_, time_, qx_] := ChernSimonsMaxwellEdgePhase[beta, k, time, qx, 1];

ChernSimonsMaxwellEdgePhase[beta_, k_, time_, qx_, dx_] :=
  With[{pair = cmEdgeLog[beta, k, qx]},
    With[{u = N[time * pair[[1]]], w = Exp[-I * N[qx * dx]]},
      Which[
        TrueQ[qx == 0], N[pair[[2]] * ArcTan[dx / time]],
        u <= 0, Arg[(vpExp[u] - 1) / (vpExp[u] - w)],
        True, Arg[(1 - vpExp[-u]) / (1 - w * vpExp[-u])]
      ]
    ]
  ];

(* the zero of G inside the unit circle for real transverse momenta
   (checked in reference/csbulkphase_reference.py) *)
ChernSimonsMaxwellBulkRoot[beta_, k_, {qx_, qy_}] :=
  With[{m2 = (k / (2 Pi * beta))^2},
    With[{
        c0 = 2 + (2 - 2 * Cos[qx]) + (2 - 2 * Cos[qy]) + m2 / 2,
        a = 1 - (m2 / 4) * Exp[I * (qx + qy)]
      },
      2 * Conjugate[a] / (c0 + Sqrt[c0^2 - 4 * Abs[a]^2])
    ]
  ];

End[];

EndPackage[];
