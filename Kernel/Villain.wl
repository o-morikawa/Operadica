(* ::Package:: *)

(* ====================================================================== *)
(*  Operadica`Villain`                                                     *)
(*                                                                        *)
(*  U(1) gauge fields in the modified Villain form, and their product in   *)
(*  differential cohomology (Deligne-Beilinson).                          *)
(*                                                                        *)
(*  A Villain field of degree p is a pair A = (a, n): a real p-cochain a   *)
(*  (the connection) and an integer (p+1)-cochain n (the flux), with       *)
(*                                                                        *)
(*    curvature     F = da - 2 Pi n                                        *)
(*    gauge         a -> a + d lambda                                      *)
(*    large gauge   a -> a + 2 Pi m,  n -> n + dm   (m an integer p-cochain) *)
(*                                                                        *)
(*  Both transformations leave F unchanged.  A flat field has dn = 0 (no   *)
(*  monopoles); in an action this is imposed by a Lagrange multiplier.     *)
(*  The cochains are cochain expressions of Operadica`Lattice`, so that    *)
(*  everything can be evaluated on cubes (CochainValue, CochainEqualQ) and *)
(*  on simplices (SimplexValue, SimplexCochainEqualQ).                    *)
(*                                                                        *)
(*  The Deligne-Beilinson product of A (degree p) and B = (b, n') (degree  *)
(*  q) is the Villain field of degree p + q + 1                           *)
(*                                                                        *)
(*    A * B = ( a cup F_B / (2 Pi) + (-1)^p n cup b ,  - n cup n' ).       *)
(*                                                                        *)
(*  Identities, exact for generic cochains (the terms with dn, dn' vanish  *)
(*  for flat fields):                                                     *)
(*                                                                        *)
(*    F(A * B) = F_A cup F_B / (2 Pi) + (-1)^p (dn cup b - a cup dn')      *)
(*    (A + d lambda) * B :  connection + d(lambda cup F_B / (2 Pi))        *)
(*                                     + (-1)^(p-1) lambda cup dn'         *)
(*    A * (B + d mu)     :  connection - d(n cup mu) + dn cup mu           *)
(*    large, A (by m)    :  connection + 2 Pi (- m cup n') + (-1)^p d(m cup b), *)
(*                          flux + d(- m cup n') + (-1)^p m cup dn'        *)
(*    large, B (by l)    :  connection + 2 Pi (-1)^p n cup l,              *)
(*                          flux + (-1)^p (d(n cup l) - dn cup l)          *)
(*                                                                        *)
(*  so that the product of flat fields is defined on gauge classes.  The   *)
(*  connection of A * B is the Lagrangian of the BF (mutual Chern-Simons)  *)
(*  theory, and half of the connection of A * A that of Chern-Simons       *)
(*  theory: the modified Villain Lagrangian of arXiv:2303.06160, eq. (17), *)
(*  is (k/2) (A * A) - (k/2) a cup_1 dn + phi cup dn.                      *)
(*                                                                        *)
(*  The product is graded commutative up to a gauge transformation: with  *)
(*  e = (-1)^((p+1)(q+1)) and s = (-1)^(p+q),                              *)
(*                                                                        *)
(*    lambda = ((-1)^p a cup b - (-1)^q F_A cup_1 b) / (2 Pi) - s a cup_1 n' *)
(*    m      = s n cup_1 n'                                                *)
(*    conn(A * B) - e conn(B * A) = d lambda + 2 Pi m                      *)
(*          - s F_A cup_1 F_B / (2 Pi) + (-1)^q (a cup_1 dn' - dn cup_1 b)  *)
(*    flux(A * B) - e flux(B * A) = dm - s (dn cup_1 n' - (-1)^p n cup_1 dn') *)
(*                                                                        *)
(*  The homotopy is cup_1, the operation of the E-infinity operad that     *)
(*  exchanges the two factors of the cup product.  The term with           *)
(*  F_A cup_1 F_B is gauge invariant and is not a gauge transformation: it *)
(*  comes from the cup product of cochains not being commutative, has no   *)
(*  counterpart for differential forms, and vanishes if F_A = 0 or F_B = 0. *)
(*                                                                        *)
(*  The theta term of a field of degree p in 2p + 2 dimensions is          *)
(*  (theta / 8 Pi^2) F cup F.  It equals (theta / 4 Pi) F(A * A) plus      *)
(*                                                                        *)
(*    W = - (-1)^p (theta / 4 Pi) (dn cup a - a cup dn),                   *)
(*                                                                        *)
(*  the coupling of the connection to the monopole current dn.  Under      *)
(*  a -> a + d lambda, W changes by                                        *)
(*  - (theta / 4 Pi) d(dn cup lambda - (-1)^p lambda cup dn): a monopole   *)
(*  carries the electric charge theta / 2 Pi (the Witten effect), half of  *)
(*  it from each of the two ways of placing dn next to a.                  *)
(*                                                                        *)
(*  Villain fields are differential cochains.  A differential cochain of  *)
(*  degree k is a triple x = (c, h, w): an integer k-cochain, a real       *)
(*  (k-1)-cochain and a real k-cochain; this is the differential cocycle   *)
(*  of Hopkins and Singer with the differential form replaced by a         *)
(*  cochain.                                                              *)
(*                                                                        *)
(*    d(c, h, w) = (dc, w - c - dh, dw),            d d = 0                *)
(*    x . y = (c1 cup c2, (-1)^k1 c1 cup h2 + h1 cup w2, w1 cup w2)        *)
(*    d(x . y) = dx . y + (-1)^k1 x . dy,   the product is associative     *)
(*                                                                        *)
(*  The Villain field A = (a, n) of degree p is T(A) = (-n, a / 2 Pi,      *)
(*  F / 2 Pi) of degree p + 1.  Then                                       *)
(*                                                                        *)
(*    d T(A) = (-dn, 0, -dn): the definition of F is the vanishing of the  *)
(*      middle component, and dn = 0 is the cocycle condition;             *)
(*    gauge and large gauge transformations add d(-m, -lambda / 2 Pi, 0);  *)
(*    T(A) . T(B) is T(A * B) for flat fluxes (in general the third        *)
(*      components differ by the middle component of d(T(A) . T(B))).      *)
(*                                                                        *)
(*  All identities of the product above follow from the Leibniz rule.      *)
(*  The product is graded commutative up to the homotopy                   *)
(*                                                                        *)
(*    H(x, y) = ( s c1 cup_1 c2,                                           *)
(*                (-1)^k1 h1 cup h2 - (-1)^k2 w1 cup_1 h2                  *)
(*                  - (-1)^(k1+k2) h1 cup_1 c2,                            *)
(*                s w1 cup_1 w2 ),          s = (-1)^(k1+k2+1)             *)
(*    x . y - (-1)^(k1 k2) y . x = d H(x, y) + H(dx, y) + (-1)^k1 H(x, dy) *)
(*                                                                        *)
(*  and H(T(A), T(B)) = (-m, -lambda / 2 Pi, defect / 2 Pi) with the       *)
(*  lambda, m and the defect of the commutativity above: the defect is     *)
(*  the third component of the homotopy, which a gauge transformation      *)
(*  does not have.                                                         *)
(*                                                                        *)
(*  On a three-torus with sides (L1, L2, L3) the quadratic form            *)
(*  sum of a cup da has, besides the closed 1-cochains, two zero modes for *)
(*  each momentum with p1 + p2 + p3 = Pi: 2 V / lcm(L1, L2, L3) of them if *)
(*  the lcm is even and none if all sides are odd.  These are the          *)
(*  staggered modes of arXiv:2303.06160.                                   *)
(*                                                                        *)
(*  Odd level.  With Q(x) = x cup x + x cup_1 dx (the Pontryagin square    *)
(*  plus 2 x cup_1 dx), the Chern-Simons Lagrangian L satisfies in four    *)
(*  dimensions                                                            *)
(*                                                                        *)
(*    dL = (k / 4 Pi) Q(F) - k Pi Q(n) + (k a + d phi) cup dn :            *)
(*                                                                        *)
(*  it is a primitive of the theta term at theta = 2 Pi k up to            *)
(*  k Pi Q(n), which is 2 Pi times an integer cochain only for even k.     *)
(*  Under a large gauge transformation L changes by                        *)
(*  -(k/2) d(m cup a) - k Pi q(m, n) with the integer cochain              *)
(*                                                                        *)
(*    q(m, n) = m cup n + n cup m + m cup_1 dn + dm cup m,                 *)
(*    Q(n + dm) - Q(n) = d q(m, n) + 2 m cup dn,                           *)
(*    q(m, n) + q(m', n + dm) - q(m + m', n) = - d(m' cup m),              *)
(*    q(m, n) = m cup dm + dm cup_1 n + d(m cup m + m cup_1 n) + 2 (...).  *)
(*                                                                        *)
(*  The sum of q(m, n) over a three-torus can be odd, so exp(i S) is not   *)
(*  invariant at odd level.  It is cancelled by a sign z(n), defined for   *)
(*  the integer n that are closed modulo 2, with                           *)
(*                                                                        *)
(*    z(n + dm) = z(n) (-1)^(sum of q(m, n)),                              *)
(*    z(n + n') = z(n) z(n') (-1)^(sum of n cup_1 n').                     *)
(*                                                                        *)
(*  There are eight such functions on a three-torus, labelled by their     *)
(*  values on the three unit fluxes; two of them differ by                 *)
(*  (-1)^(sum of alpha cup n) with alpha flat modulo 2.  They play the     *)
(*  role of the spin structures.  A local expression for z (Majorana       *)
(*  fermions) is not constructed here.                                     *)
(*                                                                        *)
(*  For m along the direction rho and n on the plaquettes that contain     *)
(*  rho (the fluxes whose dual curves lie in a plane orthogonal to rho),   *)
(*  m cup n + n cup m + dm cup m = 0.  On such planar fluxes z depends     *)
(*  only on the class of the dual curve in the plane: z = 1 if it is       *)
(*  trivial, and z = (-1)^e with e a quadratic refinement of the           *)
(*  intersection form of the two-torus.  By Johnson's theorem this is a    *)
(*  spin structure on each coordinate two-torus: the fermion is periodic   *)
(*  in the direction rho if and only if s_(mu nu) = -1, and on a curve     *)
(*  that is not contractible in the plane z is minus the holonomy.         *)
(*                                                                        *)
(*  Cech-de Rham form.  The lattice Deligne-Beilinson cohomology of        *)
(*  Y. Ikeda, arXiv:2601.15939, has the unit cubes as patches; a class of  *)
(*  degree 2 on a three-torus is a triple (A_p, Lambda_pq, N_pqr) with     *)
(*  A_q - A_p = d Lambda_pq, Lambda_qr - Lambda_pr + Lambda_pq = - N_pqr    *)
(*  and N a Cech cocycle.  A flat Villain field (a, n) gives such a triple *)
(*  by descent: with m_p the integer 1-cochain on the cube p with          *)
(*  d m_p = n (zero on a tree of links),                                   *)
(*                                                                        *)
(*    A_p = a / 2 Pi - m_p,                                                *)
(*    Lambda_pq = the sum of m_p - m_q along a path in the intersection,   *)
(*    N_pqr = - (Lambda_qr - Lambda_pr + Lambda_pq).                       *)
(*                                                                        *)
(*  Lambda and N are functions of the flux n alone, and the class of N is  *)
(*  the Chern class: its sums over the triangulated coordinate tori of     *)
(*  the nerve are the fluxes of n.                                         *)
(*                                                                        *)
(*  The star product of two triples, A cup dA', Lambda cup dA', N A',      *)
(*  N Lambda', is summed over a chain of cells with their cubes that is    *)
(*  built by cones (the last cube of a term is the cube based at the base  *)
(*  point of its cell).  The sum is defined modulo 1.  On the triples of   *)
(*  flat Villain fields it is the sum of the connection of DeligneProduct  *)
(*  over 2 Pi, term by term: for the square, the Chern-Simons action at    *)
(*  level 2.                                                               *)
(*                                                                        *)
(*  Checked in reference/villain_reference.py,                            *)
(*  reference/oddlevel_reference.py, reference/cech_reference.py,         *)
(*  reference/star_reference.py, reference/grassmann_reference.py,        *)
(*  reference/wilson_reference.py, reference/kuhn_reference.py,           *)
(*  reference/latticedb_reference.py and reference/links_reference.py.    *)
(*                                                                        *)
(*  Layer: lattice gauge theory.  Depends on: Lattice.                    *)
(* ====================================================================== *)

BeginPackage["Operadica`Villain`", {"Operadica`Lattice`"}];

VillainField::usage = "VillainField[a, n] is a U(1) gauge field of degree p in the modified Villain form: a is a cochain expression of degree p, the real connection, and n a cochain expression of degree p + 1, the integer flux. Its curvature is Coboundary[a] - 2 Pi n.";

VillainConnection::usage = "VillainConnection[A] gives the connection a of the Villain field A = VillainField[a, n].";

VillainFlux::usage = "VillainFlux[A] gives the integer flux n of the Villain field A = VillainField[a, n].";

VillainDegree::usage = "VillainDegree[A] gives the degree p of the connection of the Villain field A.";

VillainCurvature::usage = "VillainCurvature[A] gives the curvature Coboundary[a] - 2 Pi n of the Villain field A = VillainField[a, n]. It does not change under VillainGaugeTransform and VillainLargeGaugeTransform.";

VillainGaugeTransform::usage = "VillainGaugeTransform[A, lam] gives the Villain field A after the gauge transformation a -> a + Coboundary[lam], for a cochain lam of degree p - 1.";

VillainLargeGaugeTransform::usage = "VillainLargeGaugeTransform[A, m] gives the Villain field A after the large gauge transformation a -> a + 2 Pi m, n -> n + Coboundary[m], for an integer cochain m of degree p.";

DeligneProduct::usage = "DeligneProduct[A, B] gives the Deligne-Beilinson product of the Villain fields A = VillainField[a, n] of degree p and B = VillainField[b, n2] of degree q: the Villain field of degree p + q + 1 with the connection Cup[a, F_B] / (2 Pi) + (-1)^p Cup[n, b] and the flux -Cup[n, n2]. For flat fields its curvature is Cup[F_A, F_B] / (2 Pi), and gauge transformations of A or B change it by gauge transformations. The connection of DeligneProduct[A, B] is the Lagrangian of the BF theory of A and B.";

VillainChernSimons::usage = "VillainChernSimons[k][A, phi] gives the Lagrangian of the U(1) Chern-Simons theory at level k for the Villain field A = VillainField[a, n] of degree 1, with the Lagrange multiplier phi (a 0-cochain) for the flatness of n: (k/2) times the connection of DeligneProduct[A, A], minus (k/2) HigherCup[1][a, Coboundary[n]], plus Cup[phi, Coboundary[n]]. It equals ModifiedVillainCS[k][a, n, phi] of Operadica`Gauge`.";

DeligneSwapGauge::usage = "DeligneSwapGauge[A, B] gives the pair {lam, m} of the gauge transformation that relates DeligneProduct[A, B] to (-1)^((p + 1) (q + 1)) times DeligneProduct[B, A], for Villain fields A = VillainField[a, n] of degree p and B = VillainField[b, n2] of degree q: lam = ((-1)^p Cup[a, b] - (-1)^q HigherCup[1][F_A, b]) / (2 Pi) - (-1)^(p + q) HigherCup[1][a, n2] and m = (-1)^(p + q) HigherCup[1][n, n2]. For flat fields, the connection of DeligneProduct[A, B] minus the sign times that of DeligneProduct[B, A] is Coboundary[lam] + 2 Pi m + DeligneSwapDefect[A, B], and the difference of the fluxes is Coboundary[m].";

DeligneSwapDefect::usage = "DeligneSwapDefect[A, B] gives -(-1)^(p + q) HigherCup[1][F_A, F_B] / (2 Pi), the gauge invariant term by which the Deligne-Beilinson product of Villain fields fails to be graded commutative up to gauge transformations. It vanishes if the curvature of A or of B vanishes.";

VillainThetaTerm::usage = "VillainThetaTerm[theta][A] gives the theta term (theta / (8 Pi^2)) Cup[F, F] of the Villain field A = VillainField[a, n], with F its curvature. For a field of degree p it is a cochain of degree 2 p + 2. It does not change under gauge transformations and large gauge transformations, and equals (theta / (4 Pi)) VillainCurvature[DeligneProduct[A, A]] + VillainWittenTerm[theta][A].";

VillainWittenTerm::usage = "VillainWittenTerm[theta][A] gives -(-1)^p (theta / (4 Pi)) (Cup[Coboundary[n], a] - Cup[a, Coboundary[n]]), the part of the theta term of A = VillainField[a, n] that couples the connection a to the monopole current Coboundary[n]. Under a -> a + Coboundary[lam] it changes by a coboundary, with the density that of an electric charge theta / (2 Pi) on the monopole (the Witten effect).";

DifferentialCochain::usage = "DifferentialCochain[c, h, w] is a differential cochain of degree k on the lattice: c is a cochain expression of degree k with integer values, h one of degree k - 1 and w one of degree k, both with real values. It is the differential cocycle of Hopkins and Singer with the differential form replaced by a cochain. Villain fields are the differential cochains given by VillainDifferentialCochain.";

DifferentialComponents::usage = "DifferentialComponents[x] gives the list {c, h, w} of the components of the differential cochain x = DifferentialCochain[c, h, w]. Linear combinations of differential cochains are formed on these lists.";

DifferentialDegree::usage = "DifferentialDegree[x] gives the degree k of the differential cochain x = DifferentialCochain[c, h, w], the degree of c.";

DifferentialCoboundary::usage = "DifferentialCoboundary[x] gives the coboundary DifferentialCochain[Coboundary[c], w - c - Coboundary[h], Coboundary[w]] of the differential cochain x = DifferentialCochain[c, h, w]. Applied twice it gives zero.";

DifferentialProduct::usage = "DifferentialProduct[x, y] gives the product DifferentialCochain[Cup[c1, c2], (-1)^k1 Cup[c1, h2] + Cup[h1, w2], Cup[w1, w2]] of the differential cochains x of degree k1 and y. It is associative and satisfies the Leibniz rule: the coboundary of the product is DifferentialProduct[dx, y] + (-1)^k1 DifferentialProduct[x, dy]. On Villain fields with flat fluxes it is DeligneProduct.";

DifferentialSwapHomotopy::usage = "DifferentialSwapHomotopy[x, y] gives the differential cochain H(x, y) of degree k1 + k2 - 1 with DifferentialProduct[x, y] - (-1)^(k1 k2) DifferentialProduct[y, x] = d H(x, y) + H(dx, y) + (-1)^k1 H(x, dy), for differential cochains x and y of degrees k1 and k2. Its components are built with HigherCup[1]. On Villain fields they are minus the m of DeligneSwapGauge, minus its lam over 2 Pi, and DeligneSwapDefect over 2 Pi.";

VillainDifferentialCochain::usage = "VillainDifferentialCochain[A] gives the Villain field A = VillainField[a, n] of degree p as the differential cochain DifferentialCochain[-n, a / (2 Pi), F / (2 Pi)] of degree p + 1, with F the curvature. Its coboundary has no middle component, and vanishes if Coboundary[n] does. Gauge transformations by lam and large gauge transformations by m add the coboundary of DifferentialCochain[-m, -lam / (2 Pi), 0].";

DifferentialCochainEqualQ::usage = "DifferentialCochainEqualQ[x, y, d] gives True if the differential cochains x and y agree identically on the d-dimensional hypercubic lattice, component by component. Each of x and y is a DifferentialCochain or a list of three components. DifferentialCochainEqualQ[x, y, {L1, ..., Ld}] compares on all cells of a periodic lattice.";

ChernSimonsZeroModeCount::usage = "ChernSimonsZeroModeCount[{L1, L2, L3}] gives the number of zero modes of the quadratic form sum of Cup[a, Coboundary[a]] on the periodic lattice with sides L1, L2, L3, beyond the closed 1-cochains (gauge transformations and flat connections). It is computed from the rank of the matrix of the form and equals 2 StaggeredMomentumCount[{L1, L2, L3}].";

ChernSimonsLargeGaugeAnomaly::usage = "ChernSimonsLargeGaugeAnomaly[m, n] gives the integer cochain q(m, n) = Cup[m, n] + Cup[n, m] + HigherCup[1][m, Coboundary[n]] + Cup[Coboundary[m], m] of degree 3, for a 1-cochain m and a 2-cochain n. Under the large gauge transformation a -> a + 2 Pi m, n -> n + Coboundary[m] the Lagrangian VillainChernSimons[k] changes by -(k/2) Coboundary[Cup[m, a]] - k Pi q(m, n), so that exp(i S) changes by (-1)^(k times the sum of q): the anomaly at odd level k. It is the descent of the four-dimensional Q(n) = Cup[n, n] + HigherCup[1][n, Coboundary[n]]: Q(n + dm) - Q(n) = Coboundary[q(m, n)] + 2 Cup[m, Coboundary[n]].";

SpinStructureSign::usage = "SpinStructureSign[{L1, L2, L3}, {s12, s13, s23}][n] gives the sign z(n) = 1 or -1 of the integer 2-cochain n on the periodic lattice with sides L1, L2, L3; n has to be closed modulo 2, otherwise the result is $Failed. The function z satisfies z(n + dm) = z(n) (-1)^(sum of ChernSimonsLargeGaugeAnomaly[m, n]) for every integer 1-cochain m, so that exp(i S) z(n) is invariant under large gauge transformations at odd level, and z(n + n') = z(n) z(n') (-1)^(sum of HigherCup[1][n, n']). The signs s12, s13, s23 (each 1 or -1) are the values of z on the unit fluxes THooftFluxCochain in the (1, 2), (1, 3) and (2, 3) planes. There are eight such functions, and they play the role of the spin structures of the three-torus: on the fluxes in a coordinate plane z is 1 on contractible curves and minus the holonomy of the spin structure otherwise, see SpinStructureHolonomy. z is computed by solving n = THooftFluxCochain[c, dims] + dm modulo 2.";

SpinStructureHolonomy::usage = "SpinStructureHolonomy[{s12, s13, s23}] gives {h1, h2, h3} = {-s23, -s13, -s12}: the boundary conditions of the fermion in the directions 1, 2, 3 for the spin structure of the three-torus that SpinStructureSign[dims, {s12, s13, s23}] defines, 1 for periodic and -1 for antiperiodic. For a flux n on the plaquettes that contain the direction rho, at one value of the coordinate in that direction, the dual curve lies in a plane orthogonal to rho, and SpinStructureSign gives 1 if the curve is contractible in that plane and minus the product of the h of the directions it winds around an odd number of times otherwise. This is the quadratic form of a spin structure on the two-torus (Johnson): it takes the value -1 on all three nonzero classes exactly if the fermion is periodic in both directions.";

VillainPatchPrimitive::usage = "VillainPatchPrimitive[n, {L1, L2, L3}][p, x, mu] gives the value on the link (x; mu) of the integer 1-cochain m_p on the unit cube with the lowest corner p, with Coboundary[m_p] = n on the plaquettes of that cube, for a closed integer 2-cochain n on the periodic lattice with sides L1, L2, L3 >= 3. m_p vanishes on the tree of the links (.; 1), ((0, ., .); 2), ((0, 0, .); 3) of the cube. The result is $Failed if the link is not in the cube.";

CechDeRhamConnection::usage = "CechDeRhamConnection[A, dims][p, x, mu] gives the value on the link (x; mu) of the local connection A_p = a / (2 Pi) - m_p of the flat Villain field A = VillainField[a, n] on the unit cube with the lowest corner p, with m_p = VillainPatchPrimitive[n, dims]. Its coboundary on the cube is the curvature F / (2 Pi). Together with CechDeRhamTransition and CechDeRhamChern it is a cocycle of Cech-de Rham type for the cover of the three-torus by the unit cubes, in the form of the lattice Deligne-Beilinson cohomology of arXiv:2601.15939: A_q - A_p = d Lambda_pq, Lambda_qr - Lambda_pr + Lambda_pq = - N_pqr, and N is a Cech cocycle.";

CechDeRhamTransition::usage = "CechDeRhamTransition[A, dims][p, q, x] gives the value at the site x of the transition function Lambda_pq of the flat Villain field A on the intersection of the unit cubes with the lowest corners p and q: the sum of m_p - m_q along a path from the lowest corner of the intersection to x. It is an integer, it depends on the flux n only, and A_q - A_p = d Lambda_pq on the links of the intersection. The result is $Failed if x is not in both cubes.";

CechDeRhamChern::usage = "CechDeRhamChern[A, dims][p, q, r] gives the integer N_pqr = -(Lambda_qr - Lambda_pr + Lambda_pq) of the flat Villain field A for three unit cubes with a common point, evaluated at the lowest corner of their intersection (it is the same at every common site). N is a Cech 2-cocycle on the nerve of the cover by the cubes, and its class is the Chern class of the field. The result is $Failed if the three cubes have no common point.";

CechDeRhamCocycleQ::usage = "CechDeRhamCocycleQ[A, {L1, L2, L3}] gives a list of three truth values for the Villain field A = VillainField[a, n] on the periodic lattice: whether Coboundary[m_p] = n on every unit cube (this fails if n is not closed), whether A_q - A_p = d Lambda_pq on the links of every intersection of two cubes, and whether Lambda_qr - Lambda_pr + Lambda_pq is the same integer -N_pqr at every common site of three cubes.";

CechDeRhamChernNumbers::usage = "CechDeRhamChernNumbers[A, {L1, L2, L3}] gives the antisymmetric matrix of the Chern numbers of the Cech cocycle N = CechDeRhamChern[A, dims]: the entry (mu, nu), mu < nu, is minus the sum of N(p, p + e_mu, p + e_mu + e_nu) - N(p, p + e_nu, p + e_mu + e_nu) over the cubes p of a coordinate plane, the pairing of N with the triangulated two-torus in the nerve. It equals THooftFlux[n, dims].";

CechDeRhamTriple::usage = "CechDeRhamTriple[A, {L1, L2, L3}] gives the list {CechDeRhamConnection[A, dims], CechDeRhamTransition[A, dims], CechDeRhamChern[A, dims]} of the flat Villain field A: the three functions conn[p, x, mu], lam[p, q, x], nn[p, q, r] of a cocycle of Cech-de Rham type for the cover of the three-torus by the unit cubes.";

CechDeRhamFundamentalCycle::usage = "CechDeRhamFundamentalCycle[{L1, L2, L3}] gives the chain over which a cocycle of Cech-de Rham type of degree 3 is summed on the periodic lattice with sides L1, L2, L3 >= 3, as an association: the key i = 3, 2, 1, 0 has the list of the terms {c, x, dirs, {p0, ..., pj}}, j = 3 - i, the cell (x; dirs) of dimension i in the cubes p0, ..., pj with the coefficient c = 1 or -1. Key 3: every cube x in itself. Key 2: the plaquette at x normal to mu in the cubes x - e_mu, x with the coefficient (-1)^(mu - 1). Key 1: two triples of cubes for every link. Key 0: six quadruples of cubes for every site. The last cube of every term is the cube with the lowest corner x. With b the boundary of the cells and bc the Cech boundary on ordered tuples, b s3 + bc s2 = 0, b s2 - bc s1 = 0 and b s1 + bc s0 = 0.";

CechDeRhamStarIntegral::usage = "CechDeRhamStarIntegral[{conn1, lam1, nn1}, {conn2, lam2, nn2}, {L1, L2, L3}] gives the list of the four contributions to the integral of the star product of two cocycles of Cech-de Rham type over CechDeRhamFundamentalCycle: the sums of A_p cup dA'_p over the cubes, of Lambda_pq cup dA'_q over the plaquettes, of N_pqr A'_r over the links and of N_pqr Lambda'_rs over the sites (the product of the lattice Deligne-Beilinson cohomology of arXiv:2601.15939). Their total does not change under CechDeRhamGaugeTransform of either factor with mm = 0, and changes by an integer with mm not 0: it is defined modulo 1. CechDeRhamStarIntegral[A, B, dims] for flat Villain fields A = VillainField[a, n] and B = VillainField[b, n2] uses CechDeRhamTriple; then the four contributions are the sum of Cup[a, F_B] / (2 Pi)^2, 0, minus the sum of Cup[n, b] / (2 Pi), and 0, and the total is the sum of VillainConnection[DeligneProduct[A, B]] / (2 Pi). For A = B it is the sum of VillainChernSimons[2] / (2 Pi): the weight at the even level 2 j is Exp[2 Pi I j (the total)]. Half of the total is not defined modulo 1 (odd level).";

CechDeRhamGaugeTransform::usage = "CechDeRhamGaugeTransform[{conn, lam, nn}, xi, mm, {L1, L2, L3}] gives the cocycle of Cech-de Rham type after the gauge transformation A_p -> A_p + d xi_p, Lambda_pq -> Lambda_pq + xi_q - xi_p - mm_pq, N_pqr -> N_pqr + mm_qr - mm_pr + mm_pq, for a function xi[p, x] on the sites x of the cube p and an alternating integer function mm[p, q] of two cubes with a common point.";

GuWenGrassmannSign::usage = "GuWenGrassmannSign[{L1, L2, L3}][n] gives the sign 1 or -1 of the integer 2-cochain n, closed modulo 2, on the periodic cubic lattice as a Grassmann integral of the Gu-Wen type: every plaquette on which n is odd carries one Grassmann variable in each of its two cubes, a cube contributes the product of the variables of its odd faces in the order front 1, back 2, front 3, back 1, front 2, back 3 (front mu is the face at x + e_mu, back mu the face at x), and the pair of a plaquette is integrated with the weight 1 for (the variable later in this order)(the variable earlier in it). The result is the sign of the permutation that sorts the variables into the pairs. It is -1 on a straight flux tube (a closed straight world line of a fermion with periodic boundary conditions), and it satisfies the conditions (i) and (ii) of SpinStructureSign. GuWenGrassmannSign[dims, {h1, h2, h3}][n] multiplies it by h_rho for every odd unit of the flux of n through the plane x_rho = 0, the boundary condition h_rho (1 periodic, -1 antiperiodic) in the direction rho: GuWenGrassmannSign[dims, SpinStructureHolonomy[s]][n] is SpinStructureSign[dims, s][n]. The result is $Failed if n is not closed modulo 2.";

CechDeRhamLargeGauge::usage = "CechDeRhamLargeGauge[m, {L1, L2, L3}] gives the pair {xi, mm} of the gauge transformation of a cocycle of Cech-de Rham type that is the large gauge transformation of a flat Villain field by the integer 1-cochain m: CechDeRhamGaugeTransform[CechDeRhamTriple[A, dims], xi, mm, dims] has the values of CechDeRhamTriple[VillainLargeGaugeTransform[A, m], dims]. xi[p, x] is the sum of m along the path of the tree of the cube p from p to x (direction 3, then 2, then 1), and mm[p, q] is xi[q, c] - xi[p, c] at the lowest corner c of the intersection of the cubes p and q.";

CechDeRhamAnomaly::usage = "CechDeRhamAnomaly[mm, nn, {L1, L2, L3}] gives the integer pairing of the Cech cochain mm_pq N_qrs + N_pqr mm_rs + (mm_qr - mm_pr + mm_pq) mm_rs with the sites of CechDeRhamFundamentalCycle, for an alternating integer function mm[p, q] and a Cech cocycle nn[p, q, r]: m cup N + N cup m + dm cup m with the Cech cup product. The total of CechDeRhamStarIntegral of a cocycle with itself changes by minus this integer under CechDeRhamGaugeTransform with mm. It is the Cech form of ChernSimonsLargeGaugeAnomaly: for the mm of CechDeRhamLargeGauge[m, dims] and the cocycle of a flat Villain field with the flux n it is the sum of ChernSimonsLargeGaugeAnomaly[m, n].";

VillainFramedWilsonLoop::usage = "VillainFramedWilsonLoop[b][A] gives the cochain (Cup[a, b] + Cup[b, a]) / 2 - Pi HigherCup[1][b, n] for the Villain field A = VillainField[a, n] of degree 1 and an integer 2-cochain b in three dimensions. For b the Poincare dual of a closed curve of the dual lattice, Exp[I (its sum)] is the framed Wilson loop of arXiv:2303.06160, eq. (33): two lines of charge 1/2, displaced along the diagonal, and the sheet of n between them. For closed b the sum does not change under VillainGaugeTransform and changes by 2 Pi times an integer under VillainLargeGaugeTransform. The cochain is the response of VillainChernSimons[k] to the background flux n - b / k, and VillainFramedWilsonLoop[k b] is the shift of the flux n by b. Moving the curve, b -> b + Coboundary[v], multiplies the expectation value by Exp[-2 Pi I q / (2 k)] with q the sum of ChernSimonsLargeGaugeAnomaly[v, b]: the spin c^2 / (2 k) of the line of charge c and the linking phase 1 / k.";

CechDeRhamSpinStructureSign::usage = "CechDeRhamSpinStructureSign[{L1, L2, L3}, {s12, s13, s23}][nn] gives the sign 1 or -1 of the Cech 2-cocycle nn[p, q, r] (integer, a cocycle modulo 2) on the triangulation formed by the sites of CechDeRhamFundamentalCycle: the tetrahedra {x - e_a - e_b - e_c, x - e_b - e_c, x - e_c, x} of cubes, six in every dual cube, with the coefficient the sign of the permutation (a, b, c). The cocycle is written as the cocycle of the flux THooftFluxCochain with its Chern numbers plus the coboundary of an integer function m on the edges (row reduction modulo 2), and the sign is that of the flux for the spin structure {s12, s13, s23} times (-1)^CechDeRhamAnomaly[m, .]. It is SpinStructureSign[dims, s][n] on the cocycle of a flat Villain field with the flux n; it changes by (-1)^CechDeRhamAnomaly[mm, nn, dims] when the coboundary of mm is added to nn, so that Exp[I Pi k (the total of CechDeRhamStarIntegral of a cocycle with itself)] times its k-th power is invariant under CechDeRhamGaugeTransform for odd k; and it is a quadratic refinement of CechDeRhamCupOnePairing. The result is $Failed if nn is not a cocycle modulo 2 on the triangulation.";

CechDeRhamCupOnePairing::usage = "CechDeRhamCupOnePairing[nn1, nn2, {L1, L2, L3}] gives, modulo 2, the sum over the tetrahedra {p, q, r, s} of the triangulation of CechDeRhamSpinStructureSign of nn1[p, r, s] nn2[p, q, r] + nn1[p, q, s] nn2[q, r, s]: the cup-1 product of Steenrod of two Cech 2-cochains. For the cocycles of two flat Villain fields with the fluxes n and n2 it is the sum of HigherCup[1][n, n2] modulo 2.";

CechDeRhamGrassmannSign::usage = "CechDeRhamGrassmannSign[{L1, L2, L3}][nn] gives the Grassmann integral of Gu and Wen for the Cech 2-cocycle nn[p, q, r] (integer, a cocycle modulo 2) on the triangulation of CechDeRhamSpinStructureSign: every triangle on which nn is odd carries one Grassmann variable in each of its two tetrahedra; the tetrahedron {v0, v1, v2, v3} with the faces f_i (v_i omitted) contributes the product of the variables of its odd faces in the order f0, f2, f1, f3 if its coefficient is 1 and f3, f1, f2, f0 if it is -1; and the pair of a triangle is integrated with the weight 1 for (the variable of the tetrahedron in which it is f_i with coefficient (-1)^i = 1)(the other one). The result is the sign of the permutation that sorts the variables into the pairs. When the coboundary of a function m on the edges is added to nn, it changes by (-1)^(CechDeRhamAnomaly + the sum of m over all the edges of the triangulation): the sum of all edges is the chain of the second Stiefel-Whitney class for this integral. CechDeRhamGrassmannSign[dims, {h1, h2, h3}][nn] multiplies it by (-1)^(the sum of nn over the triangles {p, p + e_mu, p + e_1 + e_2 + e_3}), whose boundary modulo 2 is the sum of all edges, and by h_rho for an odd Chern number of nn for the plane normal to rho: CechDeRhamGrassmannSign[dims, SpinStructureHolonomy[s]][nn] is CechDeRhamSpinStructureSign[dims, s][nn]. The result is $Failed if nn is not a cocycle modulo 2 on the triangulation.";

LatticeDBCycle::usage = "LatticeDBCycle[{L1, L2, L3}] gives the lattice DB cycle of the three-torus of arXiv:2601.15939, eqs. (7.36), (7.38), (7.41) and (7.43), in the form of CechDeRhamFundamentalCycle. The patch x_(s1 s2 s3) of that paper, the unit cube centred at x + (s1, s2, s3) / 2, is the cube with the lowest corner x + (s - 1) / 2. The part on the sites is minus the expression printed in eq. (7.43) of version 1 of that paper: with the printed sign its Cech boundary is plus the boundary of the part on the links, and the condition b s1 + bc s0 = 0 fails; with the sign used here the three conditions of CechDeRhamFundamentalCycle hold. Its tetrahedra triangulate every dual cube with four tetrahedra around a body diagonal and one at each of two corners; none of them is a tetrahedron of CechDeRhamFundamentalCycle.";

LatticeDBStarIntegral::usage = "LatticeDBStarIntegral[{conn1, lam1, nn1}, {conn2, lam2, nn2}, {L1, L2, L3}] gives the four contributions to the integral of the star product computed as in arXiv:2601.15939, eqs. (6.2), (6.9), (6.15) and (7.9): over LatticeDBCycle, with the patches of every term sorted by a total order of the patches (here the lexicographic order of the lowest corners) and the sign of the sorting permutation in front. The total does not change under CechDeRhamGaugeTransform with mm = 0, changes by an integer with mm not 0, and differs from the total of CechDeRhamStarIntegral by an integer: the two constructions give the same integral modulo 1. The integer depends on the total order and can be odd. LatticeDBStarIntegral[A, B, dims] for flat Villain fields uses CechDeRhamTriple.";

CechDeRhamHalfIntegral::usage = "CechDeRhamHalfIntegral[{conn1, lam1, nn1}, {conn2, lam2, nn2}, {L1, L2, L3}] gives half of (the totals of CechDeRhamStarIntegral in the two orders plus CechDeRhamCupOnePairing[nn1, nn2, dims]): the half-integer integral of arXiv:2601.15939, eq. (7.53). It is defined modulo 1: it changes by an integer under CechDeRhamGaugeTransform of either factor, while half of the two totals alone changes by half-integers. For a cocycle with itself it is the total of CechDeRhamStarIntegral modulo 1. CechDeRhamHalfIntegral[A, B, dims] for flat Villain fields is, modulo 1, the total of CechDeRhamStarIntegral[B, A, dims] minus the sum of HigherCup[1][VillainCurvature[A], VillainCurvature[B]] / (2 (2 Pi)^2). For B with the connection 0 and the flux -b it is the sum of VillainFramedWilsonLoop[b][A] / (2 Pi) modulo 1: the framed Wilson line of that paper is the framed Wilson loop of arXiv:2303.06160.";

VillainFromLinks::usage = "VillainFromLinks[theta, {L1, ..., Ld}] gives the Villain field of the compact U(1) link variables Exp[I theta], for a 1-cochain theta of real angles on the periodic lattice: VillainField[a, n] with a the angles reduced to the interval from -Pi (included) to Pi, and n the integer 2-cochain for which Coboundary[a] - 2 Pi n is the plaquette angle reduced to the same interval. Both are tabulated as PeriodicCochain; if theta is an ArrayCochain (see CochainArray), both are computed on arrays and given as ArrayCochain, which is the form for large lattices. A gauge transformation of the links, theta + Coboundary[lam], gives the Villain field transformed by VillainGaugeTransform with lam and by VillainLargeGaugeTransform with the integers of the reduction, with the same curvature.";

VillainAdmissibleQ::usage = "VillainAdmissibleQ[A, dims] gives True if the curvature of the Villain field A is smaller than Pi / 3 in absolute value on every plaquette of the periodic lattice. Then the flux of A = VillainFromLinks[theta, dims] is closed (no monopoles): the sum of the six plaquette angles of a cube is a multiple of 2 Pi and smaller than 2 Pi in absolute value. VillainAdmissibleQ[A, dims, bound] uses another bound.";

VillainMonopoles::usage = "VillainMonopoles[A, dims] lists the 3-cells of the periodic lattice on which the coboundary of the flux n of A = VillainField[a, n] does not vanish, as rules {x, {mu, nu, rho}} -> value. For A = VillainFromLinks[theta, dims] the value is minus the monopole number of DeGrand and Toussaint, the sum of the reduced plaquette angles over the faces of the cube divided by 2 Pi.";

UniformFluxLinks::usage = "UniformFluxLinks[z, {L1, ..., Ld}] gives link angles (a 1-cochain) on the periodic lattice with the plaquette angle 2 Pi z[[mu, nu]] / (L_mu L_nu) modulo 2 Pi in every (mu, nu) plane, for an antisymmetric integer matrix z: a field of constant curvature with the first Chern numbers z. The flux n of VillainFromLinks[UniformFluxLinks[z, dims], dims] has THooftFlux[n, dims] equal to -z.";

LinkPathAngle::usage = "LinkPathAngle[theta, x, {s1, s2, ...}] gives the sum of the link angles theta (a 1-cochain) along the lattice path that starts at the site x and makes the steps s1, s2, ...: a step mu goes from y to y + e_mu and adds the angle of the link (y; mu), a step -mu goes from y to y - e_mu and subtracts the angle of the link (y - e_mu; mu). For a closed path, Exp[I LinkPathAngle[...]] is the Wilson loop, and the angle does not change under gauge transformations of the links. With a generic cochain the result is symbolic: around a plaquette it is the value of Coboundary[theta]. The coordinates are not reduced, so on a periodic lattice theta has to be periodic (PeriodicCochain, ArrayCochain, UniformFluxLinks).";

WilsonLoopAngles::usage = "WilsonLoopAngles[theta, {mu, r}, {nu, t}, dims] gives the array of the angles of the r x t rectangular Wilson loops of the link angles theta on the periodic lattice with side lengths dims: the entry at the position x + 1 is the sum of the angles along the path from x with r steps in the direction mu, t steps in the direction nu, r steps back and t steps back. It is computed on arrays (theta is evaluated with CochainArray if it is not an ArrayCochain). The 1 x 1 loops are the plaquette angles: the values of Coboundary[theta] for mu < nu. For A = VillainFromLinks[theta, dims] the angle of a loop differs from the sum of the curvature of A over the rectangle by an integer multiple of 2 Pi.";

WilsonLoopAverage::usage = "WilsonLoopAverage[theta, r, t, dims] gives the mean of the cosine of the angles of the r x t rectangular Wilson loops of the link angles theta on the periodic lattice with side lengths dims, over all base points, all planes and both shapes (r along the first direction of the plane, and t along it): the real part of the Wilson loop of one configuration. WilsonLoopAverage[theta, 1, 1, dims] is the mean plaquette. With exact angles the result is exact, and can be a long sum of cosines; apply N to the angles for numbers.";

PolyakovLoopAngles::usage = "PolyakovLoopAngles[theta, mu, dims] gives the array of the angles of the Polyakov loops in the direction mu of the link angles theta on the periodic lattice with side lengths dims: the sums of the angles of the L_mu links of the straight closed lines in the direction mu. The array has the dimensions dims without the entry mu; its position is the base point without the coordinate mu, plus 1. The angles do not change under gauge transformations of the links, and adding (2 Pi / k) w to theta, for a closed integer 1-cochain w that winds once around the direction mu, adds 2 Pi / k to them (the Z_k 1-form symmetry).";

VillainWeight::usage = "VillainWeight[beta][x] gives the Villain weight of the angle x at the coupling beta: the sum over all integers n of Exp[-(beta / 2) (x - 2 Pi n)^2], written with EllipticTheta. It is the weight of one cell of the Villain model when the integer field n is summed freely (monopoles are allowed), a function of x with period 2 Pi. Its Fourier coefficients are VillainCharacter[beta][m].";

VillainCharacter::usage = "VillainCharacter[beta][m] gives the Fourier coefficient Exp[-m^2 / (2 beta)] / Sqrt[2 Pi beta] of the Villain weight: VillainWeight[beta][x] is the sum over all integers m of VillainCharacter[beta][m] Exp[I m x] (Poisson summation).";

ZNVillainWeights::usage = "ZNVillainWeights[beta, n] gives the list of the Villain weights VillainWeight[beta][2 Pi x / n] for x = 0, ..., n - 1: the Villain model restricted to the subgroup Z_n of U(1). ZNDualWeights of it is n / Sqrt[2 Pi beta] times ZNVillainWeights[n^2 / (4 Pi^2 beta), n].";

ZNDualWeights::usage = "ZNDualWeights[{w0, ..., w(n-1)}] gives the Fourier transform of a weight on Z_n: the list of the sums over x of w(x) Exp[-2 Pi I m x / n], for m = 0, ..., n - 1. For even weights (w(x) = w(n - x)) it is real.";

ZNPartitionFunction::usage = "ZNPartitionFunction[{w0, ..., w(n-1)}, p, dims] gives the partition function of the model of a Z_n valued p-cochain a on the periodic lattice with side lengths dims, with the weight w((da)(c)) on every (p+1)-cell c: the sum over all a of the product of the weights (p = 0 is a clock model, p = 1 a gauge theory). The weights may be symbols; the result is then a polynomial in them. It is computed as the number of closed p-cochains times the sum over the coboundaries. ZNPartitionFunction[w, p, dims, B] adds the (p+1)-cochain B to da (a background field, twisted boundary conditions).";

ZNClosedCochainSum::usage = "ZNClosedCochainSum[{u0, ..., u(n-1)}, q, dims] gives the sum, over all closed Z_n valued q-cochains f on the periodic lattice with side lengths dims, of the product of u(f(c)) over the q-cells c. The closed cochains are the coboundaries plus the classes of the torus, so for q >= 1 this is the sum of ZNPartitionFunction[u, q - 1, dims, h] over representatives h of the classes, divided by the number of closed (q-1)-cochains.";

ZNDualityQ::usage = "ZNDualityQ[n, p, dims] gives True if, for generic even weights w on Z_n, ZNPartitionFunction[w, p, dims] equals n^(N_p - N_(p+1)) ZNClosedCochainSum[ZNDualWeights[w], d - p - 1, dims] as polynomials in the weights (N_k is the number of k-cells, d the dimension): the duality of the Z_n model of p-cochains with the model of (d-p-2)-cochains summed over twisted boundary conditions (Kramers-Wannier for d = 2, p = 0; Wegner for d = 3). It is Poisson summation on the cochain complex.";

RectangleSurface::usage = "RectangleSurface[{mu, r}, {nu, t}, dims] gives the integer 2-cochain on the periodic lattice with side lengths dims that counts the plaquettes of the r x t rectangle in the (mu, nu) plane with a corner at the origin: 1 on every plaquette of the rectangle (more where a rectangle longer than the lattice covers a plaquette several times). The sum of the curvature over it is, modulo 2 Pi, the angle of the Wilson loop around the rectangle.";

VillainSelfEnergy::usage = "VillainSelfEnergy[s, dims] gives the squared length of the exact part of the (p+1)-cochain s on the periodic lattice with side lengths dims: the pairing of the current d*s (d* the adjoint of the coboundary) with the inverse of d* d on the coexact p-cochains applied to it. It is computed exactly (a rational number for integer s), with the scalar Green function for each component of d*s. For p = 1 and s the indicator of a surface it is the lattice Coulomb energy of the current around the boundary of the surface. For s = db it is the sum of the squares of db; for closed and coclosed s and for coexact s it is 0; for the plaquette of a lattice with equal sides it is 2 (V - 1) / (d V). With Method -> \"Fourier\" as the last argument it is computed with machine numbers by Fourier transformation, for large lattices; the same holds for VillainMonopoleEnergy, VillainMonopoleFlux, VillainExpectation, VillainWilsonLoopExpectation, VillainSectorWeight, VillainSectorExpectation and VillainMonopoleGasExpectation.";

VillainFluxFactor::usage = "VillainFluxFactor[beta, s, dims] gives the contribution of the flux sectors of the torus to VillainExpectation: the product, over the sets S of p+1 directions, of the sum over the integers z of Exp[-2 Pi^2 beta V z^2 / L_S^2] Cos[2 Pi z sigma_S / L_S], divided by the same sum with sigma_S = 0. Here L_S is the product of the sides in the directions S, V the number of sites and sigma_S the sum of s over the cells with the directions S. It is written with EllipticTheta.";

VillainExpectation::usage = "VillainExpectation[beta, s, dims] gives the expectation value of Exp[I <s, F>] (<s, F> is the sum of s F over the (p+1)-cells) in the modified Villain theory of a p-cochain at the coupling beta on the periodic lattice with side lengths dims: the weight is Exp[-(beta / 2) |F|^2] with F = da - 2 Pi n, and the integer field n is closed (no monopoles). This theory is free, and the result is Exp[-VillainSelfEnergy[s, dims] / (2 beta)] VillainFluxFactor[beta, s, dims].";

VillainWilsonLoopExpectation::usage = "VillainWilsonLoopExpectation[beta, q, {mu, r}, {nu, t}, dims] gives the expectation value of the r x t rectangular Wilson loop of charge q in the (mu, nu) plane, in the modified Villain U(1) gauge theory at the coupling beta on the periodic lattice with side lengths dims: VillainExpectation[beta, q RectangleSurface[{mu, r}, {nu, t}, dims], dims]. In two dimensions it equals the ratio of the sum over m of c_m^(V - A) c_(m+q)^A to the sum of c_m^V, with c_m = VillainCharacter[beta][m], A = r t and V the number of sites.";

TorusSpanningTreeCount::usage = "TorusSpanningTreeCount[dims] gives the number of spanning trees of the periodic lattice with side lengths dims, as a graph (a side of length 2 gives double links, a side of length 1 gives loops): the determinant of the Laplacian with one site removed (matrix-tree theorem). It is the determinant of the lattice of integer 1-coboundaries.";

CoboundaryLatticeDeterminant::usage = "CoboundaryLatticeDeterminant[k, dims] gives the determinant (the squared covolume) of the lattice of the integer k-coboundaries d C^(k-1)(Z) of the periodic lattice with side lengths dims, for k from 0 to the dimension d. With tau = TorusSpanningTreeCount[dims] and V the number of sites it is tau^Binomial[d - 2, k - 1] V^Binomial[d - 2, k - 2] for d >= 2 (tau for k = 1, V for k = d); it is computed from D_0 = 1 and D_(k+1) D_k = tau^Binomial[d - 1, k] V^Binomial[d - 1, k - 1]. The lattice of the integer k-cycles has the same determinant.";

VillainPartitionFunction::usage = "VillainPartitionFunction[beta, p, dims] gives the partition function of the modified Villain theory of a p-cochain at the coupling beta on the periodic lattice with side lengths dims: the integral over the angles a in [0, 2 Pi) on the p-cells and the sum over the closed integer (p+1)-cochains n (no monopoles) of Exp[-(beta / 2) |da - 2 Pi n|^2]. In closed form it is (2 Pi)^(N_p - r_p) (2 Pi / beta)^(r_p / 2) / Sqrt[CoboundaryLatticeDeterminant[p + 1, dims]] times the product, over the sets S of p+1 directions, of EllipticTheta[3, 0, Exp[-2 Pi^2 beta V / L_S^2]], with N_p the number of p-cells, r_p = Binomial[d - 1, p] (V - 1) the rank of the coboundary, V the number of sites and L_S the product of the sides in S. p runs from -1 (no field a; the sum over the constant integers n) to d - 1. For inexact beta the theta functions are summed directly.";

VillainDualCoupling::usage = "VillainDualCoupling[beta] gives the coupling 1 / (4 Pi^2 beta) of the dual of the Villain theory at the coupling beta.";

VillainDualityFactor::usage = "VillainDualityFactor[beta, p, dims] gives the factor (2 Pi)^(N_p - N_(p+2)) (2 Pi beta)^(-N_(p+1) / 2) of the exact duality of the modified Villain theories on the periodic lattice with side lengths dims: VillainPartitionFunction[beta, p, dims] equals VillainDualityFactor[beta, p, dims] VillainPartitionFunction[VillainDualCoupling[beta], d - p - 2, dims] (N_k is the number of k-cells, d the dimension). It follows from Poisson summation over n, with a Lagrange multiplier for dn = 0 that becomes the dual field.";

VillainMonopoleEnergy::usage = "VillainMonopoleEnergy[n, dims] gives the squared length of the coexact part of the k-cochain n on the periodic lattice with side lengths dims: the pairing of dn with the inverse of the Laplacian applied to dn, computed exactly with the scalar Green function for each component of dn. For an integer (p+1)-cochain n of a Villain field it is the Coulomb energy of the monopoles dn: the sector of dn has the weight Exp[-2 Pi^2 beta VillainMonopoleEnergy[n, dims]] times a factor of the flux sectors (VillainSectorWeight). VillainSelfEnergy[n, dims] (the exact part), VillainMonopoleEnergy[n, dims] and the harmonic part, the sum over the sets S of directions of (the sum of n over the cells with the directions S)^2 / V, add up to the sum of the squares of n.";

VillainSectorWeight::usage = "VillainSectorWeight[beta, n, dims] gives the weight of the monopole sector of the integer (p+1)-cochain n in the original Villain model of a p-cochain (n summed freely), relative to the sector without monopoles: the sum over the integer fields with the same dn as n, integrated over a, divided by VillainPartitionFunction[beta, p, dims]. It is Exp[-2 Pi^2 beta VillainMonopoleEnergy[n, dims]] times the product, over the sets S of p+1 directions, of vartheta_S(sigma_S) / vartheta_S(0), with vartheta_S(sigma) the sum over the integers z of Exp[-2 Pi^2 beta V (z + sigma)^2 / L_S^2] and sigma_S = (the sum of n over the cells with the directions S) L_S / V. It depends only on dn. The partition function of the original Villain model is VillainPartitionFunction[beta, p, dims] times the sum of VillainSectorWeight over the monopole configurations. For exact beta the result is written with EllipticTheta; for inexact beta the sums are done directly.";

VillainMonopoleFlux::usage = "VillainMonopoleFlux[s, n, dims] gives the pairing of the k-cochain s with the coexact part of the k-cochain n on the periodic lattice with side lengths dims: the pairing of ds with the inverse of the Laplacian applied to dn, an exact rational number for integer cochains. For an integer (p+1)-cochain n of a Villain field, the curvature in the sector of dn contains -2 Pi times the coexact part of n, the Coulomb field of the monopoles dn; VillainMonopoleFlux[s, n, dims] is the flux of this field through s in units of -2 Pi. It is symmetric, and VillainMonopoleFlux[n, n, dims] is VillainMonopoleEnergy[n, dims].";

VillainSectorExpectation::usage = "VillainSectorExpectation[beta, s, n, dims] gives the expectation value of Exp[I <s, F>] in the monopole sector of the integer (p+1)-cochain n of the Villain model at the coupling beta on the periodic lattice with side lengths dims (all integer fields with the same dn as n, F = da - 2 Pi n). It is Exp[-VillainSelfEnergy[s, dims] / (2 beta)] Exp[-2 Pi I VillainMonopoleFlux[s, n, dims]] times the product, over the sets S of p+1 directions, of vartheta_S(sigma_S, -x_S) / vartheta_S(sigma_S, 0), where vartheta_S(sigma, x) is the sum over the integers z of Exp[-2 Pi^2 beta V (z + sigma)^2 / L_S^2 + 2 Pi I (z + sigma) x], sigma_S = (the sum of n over the cells with the directions S) L_S / V and x_S = (the sum of s over these cells) / L_S. It is a complex number; the sectors of n and of -n give complex conjugates. In the sector without monopoles it is VillainExpectation[beta, s, dims].";

VillainMonopoleGasExpectation::usage = "VillainMonopoleGasExpectation[beta, s, {n1, n2, ...}, dims] gives the expectation value of Exp[I <s, F>] in the original Villain model (the integer field summed freely) with the sum over the monopole sectors restricted to the sector without monopoles, the sectors of the integer (p+1)-cochains n1, n2, ... and the sectors of their negatives: the average of VillainSectorExpectation with the weights VillainSectorWeight. The ni must have different dni, also up to the sign, and none of them may be closed. With all sectors the result would be exact; with a finite list it is an approximation whose error is not estimated. With the empty list it is VillainExpectation[beta, s, dims]. For p = 1 and s = q RectangleSurface[...] it is the Wilson loop of charge q; for p = 0 and s a path of links, the correlation function of the two ends in the XY model.";

VillainMonopolePairs::usage = "VillainMonopolePairs[p, dims] gives the list of the smallest monopole sectors of the Villain model of a p-cochain on the periodic lattice with side lengths dims, as integer (p+1)-cochains: the basis cochains of single (p+1)-cells, one for each monopole configuration d(basis cochain) up to the sign, without the closed ones. In three dimensions with p = 1 these are the pairs of a monopole and an antimonopole in cubes that share a plaquette, in two dimensions with p = 0 the pairs of a vortex and an antivortex across a link, in four dimensions with p = 1 the monopole loops around a plaquette.";

VillainMonopoleField::usage = "VillainMonopoleField[<|x1 -> q1, x2 -> q2, ...|>, dims] gives an integer (d-1)-cochain n on the periodic lattice with side lengths dims (d directions) whose coboundary is the given monopole charge: dn is qi on the d-cell at the site xi and 0 elsewhere. The charges must add up to 0 (otherwise the result is $Failed). n is the sum of strings from the origin to the xi; every other integer field with the same dn differs from it by a closed integer cochain and gives the same sector in VillainSectorWeight, VillainSectorExpectation and VillainMonopoleGasExpectation.";

VillainMonopoleShapes::usage = "VillainMonopoleShapes[p, dims] gives the basis (p+1)-cochains of the (p+1)-cells at the origin of the periodic lattice with side lengths dims, one for every set of p+1 directions. With VillainMonopoleGasExpectation[beta, s, VillainMonopoleShapes[p, dims], dims, Method -> \"Translations\"] the sum runs over all smallest monopole sectors (those of VillainMonopolePairs[p, dims]). In general, VillainMonopoleGasExpectation[beta, s, {n1, n2, ...}, dims, Method -> \"Translations\"] sums over the sector without monopoles and over all translates of the sectors of n1, n2, ... and of their negatives, every different sector once, with machine numbers by Fourier transformation: translates that give the same sector are counted once, and an ni whose monopole charge is a translate of the charge of an earlier one, up to the sign, is dropped.";

VillainMonopolePairExpectation::usage = "VillainMonopolePairExpectation[beta, s, dims] gives estimates of the expectation value of Exp[I <s, F>] in the original Villain model of a (d-2)-cochain on the periodic lattice with side lengths dims (the XY model in two dimensions, the gauge theory in three), from the sector without monopoles and all sectors with one monopole and one antimonopole at any two d-cells. The result is an association: \"Free\" (no monopoles), \"PairWeight\" (the sum of VillainSectorWeight over all pairs and their negatives), \"Ratio\" (the average over these sectors), \"FirstOrder\" (the first order in the weights) and \"Exponentiated\" (independent pairs). The estimates mean something only if the pair weight is small; they are computed with machine numbers, by Fourier transformation, in a time proportional to the number of sites.";

VillainLogPartitionFunction::usage = "VillainLogPartitionFunction[beta, p, dims] gives the logarithm of VillainPartitionFunction[beta, p, dims] as a machine number. The number of spanning trees is taken from the eigenvalues of the Laplacian (the sum of their logarithms), so that it also works on lattices where the exact determinant is out of reach.";

VillainDualCochain::usage = "VillainDualCochain[c, dims] gives the dual of the k-cochain c on the periodic lattice with side lengths dims (d directions): the (d-k)-cochain whose value on the cell (x + e_S, complement of S) is the sign of the permutation (S, complement of S) times the value of c on the cell (x, S), where e_S is the sum of the unit vectors of the directions S. It is the Hodge dual, with the dual lattice identified with the lattice: CochainIntegrate[Cup[a, VillainDualCochain[c, dims]], dims] is the sum of a c over the k-cells. It keeps the sum of the squares and exchanges the exact and the coexact cochains, so that VillainSelfEnergy of the dual is VillainMonopoleEnergy of c and conversely. Applied twice it gives (-1)^(k (d - k)) times c moved by one step in every direction.";

VillainTHooftExpectation::usage = "VillainTHooftExpectation[beta, n, dims] gives the expectation value of the 't Hooft operator of the integer (p+1)-cochain n in the modified Villain theory of a p-cochain at the coupling beta on the periodic lattice with side lengths dims. The operator replaces the condition dn = 0 on the integer field by the monopoles dn of the given n (n is the Dirac sheet), and the expectation value is VillainSectorWeight[beta, n, dims]: the correlation function of vortices for p = 0 in two dimensions and of monopoles for p = 1 in three dimensions; for p = 1 in four dimensions n = VillainDualCochain[RectangleSurface[...], dims] gives the 't Hooft loop around a rectangle of the dual lattice. VillainTHooftExpectation[beta, s, n, dims] gives the expectation value of the 't Hooft operator together with the Wilson operator Exp[I <s, F>]: VillainSectorWeight[beta, n, dims] VillainSectorExpectation[beta, s, n, dims]. The duality exchanges the two operators: for integer s and n of degree k with 1 <= k <= d - 1 the value equals VillainTHooftExpectation[VillainDualCoupling[beta], VillainDualCochain[n, dims], -VillainDualCochain[s, dims], dims]; in particular the 't Hooft operator of n at beta is the Wilson operator of VillainDualCochain[n, dims] at the dual coupling. For s and n that are not integers the first value is Exp[-2 Pi I <s, n>] times the second. With Method -> \"Fourier\" as the last argument it is computed with machine numbers by Fourier transformation.";

VillainThetaFactor::usage = "VillainThetaFactor[beta, theta, dims] gives Z(beta, theta) / Z(beta, 0) for the modified Villain gauge theory on the periodic lattice with four directions and side lengths dims, where the weight is Exp[-(beta / 2) |F|^2 + I theta Q] and Q is the sum of the theta term (1 / (8 Pi^2)) Cup[F, F] (VillainThetaTerm). Without monopoles Q is the Pfaffian of the fluxes of n through the six planes, so theta is seen only by the flux sectors: the result is a product over the three pairs of complementary planes of sums over two integers, computed with machine numbers. It has the period 2 Pi in theta, is even in theta, and on a lattice with equal sides it does not depend on the side length. With tau = theta / (2 Pi) + 2 Pi I beta, the partition function Z(beta, theta) times (2 Pi beta)^(3 V / 2), V the number of sites, does not change under tau -> tau + 1 and tau -> -1 / tau (VillainThetaDualCoupling).";

VillainThetaDualCoupling::usage = "VillainThetaDualCoupling[beta, theta] gives the pair {beta', theta'} with theta' / (2 Pi) + 2 Pi I beta' = -1 / (theta / (2 Pi) + 2 Pi I beta). At theta = 0 it is {VillainDualCoupling[beta], 0}.";

VillainThetaExpectation::usage = "VillainThetaExpectation[beta, theta, s, dims] gives the expectation value of Exp[I <s, F>] for a 2-cochain s in the modified Villain gauge theory with the theta term on the periodic lattice with four directions: Exp[-VillainSelfEnergy[s, dims] / (2 beta)] times the ratio of the sums over the flux sectors with and without the phases of s, computed with machine numbers. At theta = 0 it is VillainExpectation[beta, s, dims]; it is even in theta and has the period 2 Pi. The self energy does not depend on theta: theta enters through the fluxes only, where the electric flux through a plane is moved by theta / (2 Pi) times the magnetic flux through the complementary plane (the Witten effect). With Method -> \"Fourier\" as the last argument the self energy is computed by Fourier transformation.";

VillainWittenSurface::usage = "VillainWittenSurface[n, dims] gives, for a 2-cochain n on the periodic lattice with four directions and side lengths dims, the 2-cochain B n with (B n)(y, S) = (sign(S, S') / 2) (n(y - e_S', S') + n(y + e_S, S')), where S' is the complement of S and e_S the sum of the unit vectors of the directions S: the mean of VillainDualCochain[n, dims] and of the inverse dual. For 2-cochains u and v the sum of Cup[u, v] + Cup[v, u] over the lattice is twice the sum of u (B v). With the theta term the 't Hooft operator of n carries the Wilson operator of the surface -(theta / (2 Pi)) B n: the monopoles have the electric charge theta / (2 Pi), half of it on each of two copies of the dual of n (the Witten effect).";

VillainDyonExpectation::usage = "VillainDyonExpectation[beta, theta, s, n, dims] gives the expectation value of the Wilson operator Exp[I <s, F>] together with the 't Hooft operator of the integer 2-cochain n, in the modified Villain gauge theory with the theta term on the periodic lattice with four directions, divided by the partition function with the theta term. VillainDyonExpectation[beta, theta, n, dims] gives the 't Hooft operator alone. The value is Exp[-G(s - (theta / (2 Pi)) B n) / (2 beta) - 2 Pi^2 beta E(n) - 2 Pi I Phi(s, n)] times the ratio of the sums over the flux sectors, with G = VillainSelfEnergy, E = VillainMonopoleEnergy, Phi = VillainMonopoleFlux and B n = VillainWittenSurface[n, dims]; it is computed with machine numbers by Fourier transformation. At theta = 0 it is VillainTHooftExpectation[beta, s, n, dims]. Under theta -> theta + 2 Pi the value at (s, n) becomes (-1)^(the sum of Cup[n, n]) times the value at (s - B n, n): the monopoles take up one unit of electric charge.";

CoboundaryPseudoDeterminant::usage = "CoboundaryPseudoDeterminant[k, dims] gives the product of the nonzero eigenvalues of d^T d on the k-cochains of the periodic lattice with side lengths dims, where d is the coboundary and k runs from 0 to the number of directions minus 1: (V tau)^Binomial[d - 1, k], with d the number of directions, V the number of sites and tau = TorusSpanningTreeCount[dims]. For k = 0 this is the matrix-tree theorem.";

TorusReidemeisterTorsion::usage = "TorusReidemeisterTorsion[dims] gives the alternating product of det'(d_k), k from 0 to the number of directions minus 1, for the coboundaries d_k of the periodic lattice with side lengths dims, where det'(d_k) is the product of the nonzero singular values, the square root of CoboundaryPseudoDeterminant[k, dims]. With three directions it is R = det'(d_2) det'(d_0) / det'(d_1) of Eq. (5.12) of arXiv:2410.11034. It is 1 for two or more directions, where the exponent of V tau, half the alternating sum of Binomial[d - 1, k], is 0; this is what is expected for a torus, whose cohomology has no torsion.";

ChenTataGrassmannSign::usage = "ChenTataGrassmannSign[{L1, L2, L3}][n] gives the Grassmann integral of Chen and Tata, Eqs. (51) and (52) of arXiv:2106.05274 in three dimensions, for the integer 2-cochain n, closed modulo 2, on the periodic cubic lattice: every plaquette on which n is odd carries theta in one of its two cubes and theta-bar in the other, and a cube contributes theta(3+) theta(2-) theta(1+) theta-bar(3-) theta-bar(2+) theta-bar(1-), where mu+ is the face at x + e_mu and mu- the face at x. The pair of a plaquette is integrated with the weight 1 for theta-bar theta. It equals GuWenGrassmannSign[{L1, L2, L3}][n]. ChenTataGrassmannSign[dims, \"ThetaThetaBar\"][n] uses the weight 1 for theta theta-bar instead (the text of the paper does not fix this choice); it differs by the sign (-1)^(the number of odd plaquettes of n) and equals GuWenGrassmannSign[dims, {(-1)^L1, (-1)^L2, (-1)^L3}][n], another boundary condition when a side is odd. ChenTataGrassmannSign[dims, \"ThetaBarTheta\"] is the first form.";

ChernSimonsMaxwellLogPartitionFunction::usage = "ChernSimonsMaxwellLogPartitionFunction[beta, k, {L1, L2, L3}] gives the logarithm of the partition function of the lattice Chern-Simons-Maxwell theory of arXiv:2410.11034 (Eq. (2.11), beta = 1 / e^2) at the integer level k != 0 on the periodic lattice with three directions (at an odd level the weight below has the further factor z[n]^k with the fermionic sign z, GuWenGrassmannSign with any boundary conditions, which is 1 on the only flux class that contributes, so that the result is the same): the real 1-cochain a with the measure da / (2 Pi) on every link, the integers n on the plaquettes with dn = 0, and the weight Exp[-(beta / 2) |da - 2 Pi n|^2 + I S], S the sum of (k / (4 Pi)) (Cup[a, da] - Cup[a, 2 Pi n] - Cup[2 Pi n, a]). Only the flux class 0 contributes, and Z = Sqrt[det'(d_0^T d_0)] / Sqrt[det'(2 Pi M)] with M = beta d^T d - (I k / (4 Pi)) C, C the symmetric form of the sum of Cup[a, da] (Eq. (5.10) there). It is computed in momentum space with machine numbers: -(1/2) times the sum over q != 0 of Log[f(q)], f(q) = det'(2 Pi M(q)) / (the eigenvalue of the Laplacian); f(q) tends to k^2 for q -> 0.";

ChernSimonsMaxwellDegeneracy::usage = "ChernSimonsMaxwellDegeneracy[beta, k, {L1, L2}, L] gives Z(L)^(L + 1) / Z(L + 1)^L for the partition functions Z(L) of ChernSimonsMaxwellLogPartitionFunction on the lattices {L1, L2, L}. If Z(L) is g Exp[-E0 L] up to corrections that decay with L, this is g: it tends to the ground state degeneracy Abs[k] on the torus, with corrections that decay like Exp[-m L], m of the order k / (2 Pi beta).";

ChenFermionSign::usage = "ChenFermionSign[{L1, L2, L3}][n] gives the fermion path integral of J.-Y. Chen, Eqs. (82) and (83) of arXiv:1902.06756, for the integer 2-cochain n, closed modulo 2, on the periodic cubic lattice: every plaquette on which n is odd carries psi and psi-bar, a cube contributes psi(+x) psi(-z) psi(+y) psi-bar(-x) psi-bar(+z) psi-bar(-y) (the faces of the cube in the six directions), and the pair of a plaquette is integrated with the weight 1 for psi-bar psi, as fixed there by the mass factor 1 + psi-bar psi. It is the sign z_chi[s] of the odd levels in arXiv:2410.11034, and it equals GuWenGrassmannSign[{L1, L2, L3}][n].";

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

VillainChernSimonsPhase::usage = "VillainChernSimonsPhase[k, {L1, L2, L3}, {h1, h2, h3}][A] gives, modulo 1, the phase of the Chern-Simons weight at level k of the flat Villain field A = VillainField[a, n] on the periodic lattice: the sum of VillainChernSimons[k] / (2 Pi), plus 1/2 if k is odd and GuWenGrassmannSign[dims, {h1, h2, h3}][n] is -1 (h_rho is 1 for periodic and -1 for antiperiodic fermions in the direction rho). It does not change under VillainGaugeTransform and VillainLargeGaugeTransform, so for A = VillainFromLinks[theta, dims] with admissible theta it is a function of the link variables, and it does not change when (2 Pi / k) w is added to the angles, for a closed integer 1-cochain w. VillainChernSimonsPhase[k, dims][A] for even k needs no boundary conditions. The result is $Failed if the flux of A is not closed.";

StaggeredMomentumCount::usage = "StaggeredMomentumCount[{L1, ..., Ld}] gives the number of momenta p on the periodic lattice with sides L1, ..., Ld whose components add up to Pi modulo 2 Pi: L1 ... Ld / lcm(L1, ..., Ld) if the lcm is even, and 0 if all sides are odd.";

Begin["`Private`"];

VillainConnection[VillainField[a_, n_]] := a;

VillainFlux[VillainField[a_, n_]] := n;

VillainDegree[VillainField[a_, n_]] := CochainDegree[a];

VillainCurvature[VillainField[a_, n_]] := Coboundary[a] - 2 Pi n;

VillainGaugeTransform[VillainField[a_, n_], lam_] := VillainField[a + Coboundary[lam], n];

VillainLargeGaugeTransform[VillainField[a_, n_], m_] :=
  VillainField[a + 2 Pi m, n + Coboundary[m]];

DeligneProduct[VillainField[a_, n_], VillainField[b_, n2_]] :=
  With[{p = CochainDegree[a]},
    VillainField[
      (1 / (2 Pi)) Cup[a, Coboundary[b] - 2 Pi n2] + (-1)^p Cup[n, b],
      -Cup[n, n2]
    ]
  ];

VillainChernSimons[k_][VillainField[a_, n_], phi_] :=
  (k / 2) VillainConnection[DeligneProduct[VillainField[a, n], VillainField[a, n]]] -
    (k / 2) HigherCup[1][a, Coboundary[n]] +
    Cup[phi, Coboundary[n]];

DeligneSwapGauge[VillainField[a_, n_], VillainField[b_, n2_]] :=
  With[{p = CochainDegree[a], q = CochainDegree[b]},
    {
      (1 / (2 Pi)) ((-1)^p Cup[a, b] - (-1)^q HigherCup[1][Coboundary[a] - 2 Pi n, b]) -
        (-1)^(p + q) HigherCup[1][a, n2],
      (-1)^(p + q) HigherCup[1][n, n2]
    }
  ];

DeligneSwapDefect[VillainField[a_, n_], VillainField[b_, n2_]] :=
  With[{p = CochainDegree[a], q = CochainDegree[b]},
    -((-1)^(p + q) / (2 Pi)) HigherCup[1][Coboundary[a] - 2 Pi n, Coboundary[b] - 2 Pi n2]
  ];

VillainThetaTerm[theta_][VillainField[a_, n_]] :=
  (theta / (8 Pi^2)) Cup[Coboundary[a] - 2 Pi n, Coboundary[a] - 2 Pi n];

VillainWittenTerm[theta_][VillainField[a_, n_]] :=
  With[{p = CochainDegree[a]},
    -((-1)^p theta / (4 Pi)) (Cup[Coboundary[n], a] - Cup[a, Coboundary[n]])
  ];

(* ---------------------------------------------------------------------- *)
(* differential cochains                                                  *)
(* ---------------------------------------------------------------------- *)

dcList[DifferentialCochain[c_, h_, w_]] := {c, h, w};
dcList[x : {_, _, _}] := x;

DifferentialComponents[x_DifferentialCochain] := dcList[x];

DifferentialDegree[DifferentialCochain[c_, h_, w_]] := CochainDegree[c];

DifferentialCoboundary[DifferentialCochain[c_, h_, w_]] :=
  DifferentialCochain[Coboundary[c], w - c - Coboundary[h], Coboundary[w]];

DifferentialProduct[DifferentialCochain[c1_, h1_, w1_], DifferentialCochain[c2_, h2_, w2_]] :=
  With[{k1 = CochainDegree[c1]},
    DifferentialCochain[
      Cup[c1, c2],
      (-1)^k1 Cup[c1, h2] + Cup[h1, w2],
      Cup[w1, w2]
    ]
  ];

DifferentialSwapHomotopy[DifferentialCochain[c1_, h1_, w1_], DifferentialCochain[c2_, h2_, w2_]] :=
  With[{k1 = CochainDegree[c1], k2 = CochainDegree[c2]},
    DifferentialCochain[
      (-1)^(k1 + k2 + 1) HigherCup[1][c1, c2],
      (-1)^k1 Cup[h1, h2] - (-1)^k2 HigherCup[1][w1, h2] - (-1)^(k1 + k2) HigherCup[1][h1, c2],
      (-1)^(k1 + k2 + 1) HigherCup[1][w1, w2]
    ]
  ];

VillainDifferentialCochain[VillainField[a_, n_]] :=
  DifferentialCochain[-n, (1 / (2 Pi)) a, (1 / (2 Pi)) (Coboundary[a] - 2 Pi n)];

DifferentialCochainEqualQ[x_, y_, where_] :=
  With[{u = dcList[x], v = dcList[y]},
    AllTrue[Range[3], Function[i, CochainEqualQ[u[[i]], v[[i]], where]]]
  ];

(* ---------------------------------------------------------------------- *)
(* zero modes of the Chern-Simons quadratic form                          *)
(* ---------------------------------------------------------------------- *)

StaggeredMomentumCount[dims : {__Integer?Positive}] :=
  With[{l = LCM @@ dims},
    If[EvenQ[l], Quotient[Times @@ dims, l], 0]
  ];

(* the form is sum of a cup da with one variable for each link; its matrix
   is the matrix of second derivatives *)

ChernSimonsZeroModeCount[dims : {_Integer?Positive, _Integer?Positive, _Integer?Positive}] :=
  Module[{links, vars, field, poly, hess},
    links = LCells[dims, 1];
    vars = Table[csVar[i], {i, 1, Length[links]}];
    field = PeriodicCochain[1, dims,
      Association[Table[{links[[i, 1]], links[[i, 2]]} -> vars[[i]], {i, 1, Length[links]}]]
    ];
    poly = Expand[CochainIntegrate[Cup[field, Coboundary[field]], dims]];
    hess = D[poly, {vars, 2}];
    Length[vars] - MatrixRank[hess] - (Times @@ dims + 2)
  ];

(* ---------------------------------------------------------------------- *)
(* odd level: the anomaly of the large gauge transformations, and the     *)
(* signs that cancel it on a three-torus                                  *)
(* ---------------------------------------------------------------------- *)

ChernSimonsLargeGaugeAnomaly[m_, n_] :=
  Cup[m, n] + Cup[n, m] + HigherCup[1][m, Coboundary[n]] + Cup[Coboundary[m], m];

(* the antisymmetric matrix with the entries c = {c12, c13, c23} *)
ssMatrix[c_List] :=
  {{0, c[[1]], c[[2]]}, {-c[[1]], 0, c[[3]]}, {-c[[2]], -c[[3]], 0}};

(* the column of the first 1 in a row of a row-reduced matrix, or 0 *)
ssPivot[row_List] := SelectFirst[Range[Length[row]], Function[j, row[[j]] === 1], 0];

(* an integer 1-cochain m with dm = t modulo 2 on the periodic lattice, or
   $Failed if there is none: row reduction modulo 2 of the matrix of the
   coboundary, with the free variables set to 0 *)
ssSolve[t_, dims_List] :=
  Module[{links, plaqs, nl, vars, field, mat, rhs, red, pivots, rows},
    links = LCells[dims, 1];
    plaqs = LCells[dims, 2];
    nl = Length[links];
    vars = Table[ssVar[i], {i, 1, nl}];
    field = PeriodicCochain[1, dims,
      Association[Table[{links[[i, 1]], links[[i, 2]]} -> vars[[i]], {i, 1, nl}]]
    ];
    mat = D[
      Map[Function[cell, CochainValue[Coboundary[field], cell[[1]], cell[[2]]]], plaqs],
      {vars}
    ];
    rhs = Map[Function[cell, Mod[CochainValue[t, cell[[1]], cell[[2]]], 2]], plaqs];
    red = RowReduce[Join[mat, Map[List, rhs], 2], Modulus -> 2];
    pivots = Map[ssPivot, red];
    rows = Select[Range[Length[red]], Function[i, 1 <= pivots[[i]] <= nl]];
    If[MemberQ[pivots, nl + 1],
      $Failed,
      PeriodicCochain[1, dims,
        Association[
          Map[
            Function[i,
              {links[[pivots[[i]], 1]], links[[pivots[[i]], 2]]} -> red[[i, nl + 1]]
            ],
            rows
          ]
        ]
      ]
    ]
  ];

SpinStructureSign[
    dims : {_Integer?Positive, _Integer?Positive, _Integer?Positive},
    signs : {(1 | -1), (1 | -1), (1 | -1)}
  ][n_] :=
  Module[{flux, cls, rep, m, gens, pair},
    flux = THooftFlux[n, dims];
    cls = Mod[{flux[[1, 2]], flux[[1, 3]], flux[[2, 3]]}, 2];
    rep = THooftFluxCochain[ssMatrix[cls], dims];
    m = ssSolve[n - rep, dims];
    If[m === $Failed,
      $Failed,
      gens = Map[Function[u, THooftFluxCochain[ssMatrix[u], dims]], IdentityMatrix[3]];
      pair = Function[{i, j},
        cls[[i]] cls[[j]] CochainIntegrate[HigherCup[1][gens[[i]], gens[[j]]], dims]
      ];
      (Times @@ (signs^cls)) *
        (-1)^(pair[1, 2] + pair[1, 3] + pair[2, 3] +
          CochainIntegrate[ChernSimonsLargeGaugeAnomaly[m, rep], dims])
    ]
  ];

SpinStructureHolonomy[{s12 : (1 | -1), s13 : (1 | -1), s23 : (1 | -1)}] := {-s23, -s13, -s12};

(* ---------------------------------------------------------------------- *)
(* the sign as a Grassmann integral                                        *)
(* ---------------------------------------------------------------------- *)

(* the six faces of the cube x in the order of its Grassmann variables,
   front 1, back 2, front 3, back 1, front 2, back 3, as {site of the
   plaquette, normal direction, tag}.  The tag is 1 in the first three slots
   and 0 in the last three: sorting the variables puts, for every plaquette,
   the variable of its later slot first *)
gwSlots[x_List, dims_List] :=
  {
    {Mod[x + UnitVector[3, 1], dims], 1, 1},
    {x, 2, 1},
    {Mod[x + UnitVector[3, 3], dims], 3, 1},
    {x, 1, 0},
    {Mod[x + UnitVector[3, 2], dims], 2, 0},
    {x, 3, 0}
  };

gwVariable[{y_List, mu_Integer, tag_Integer}, dims_List] :=
  2 (3 ((y[[1]] dims[[2]] + y[[2]]) dims[[3]] + y[[3]]) + mu - 1) + tag;

GuWenGrassmannSign[dims : {_Integer, _Integer, _Integer}][n_] :=
  If[! CochainZeroQ[Coboundary[n], dims, Modulus -> 2],
    $Failed,
    Signature[
      Flatten[
        Map[
          Function[x,
            Map[
              Function[slot, gwVariable[slot, dims]],
              Select[
                gwSlots[x, dims],
                Function[slot, OddQ[CochainValue[n, slot[[1]], DeleteCases[{1, 2, 3}, slot[[2]]]]]]
              ]
            ]
          ],
          Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        ]
      ]
    ]
  ];

(* Eqs. (51), (52) of arXiv:2106.05274 for three dimensions (checked in
   reference/chentata_reference.py): in the cube x the faces 3+, 2-, 1+ carry
   theta and 3-, 2+, 1- carry theta-bar, multiplied in this order.  The tag
   is 1 for theta: sorting puts, for every plaquette, theta-bar first *)
ctSlots[x_List, dims_List] :=
  {
    {Mod[x + UnitVector[3, 3], dims], 3, 1},
    {x, 2, 1},
    {Mod[x + UnitVector[3, 1], dims], 1, 1},
    {x, 3, 0},
    {Mod[x + UnitVector[3, 2], dims], 2, 0},
    {x, 1, 0}
  };

(* Eqs. (82), (83) of arXiv:1902.06756 (checked in reference/chentata_reference.py):
   in the cube x the product is psi(+x) psi(-z) psi(+y) psi-bar(-x)
   psi-bar(+z) psi-bar(-y).  The tag is 1 for psi: sorting gives the weight 1
   to psi-bar psi, as the mass factor 1 + psi-bar psi there *)
jcSlots[x_List, dims_List] :=
  {
    {Mod[x + UnitVector[3, 1], dims], 1, 1},
    {x, 3, 1},
    {Mod[x + UnitVector[3, 2], dims], 2, 1},
    {x, 1, 0},
    {Mod[x + UnitVector[3, 3], dims], 3, 0},
    {x, 2, 0}
  };

ChenFermionSign[dims : {_Integer, _Integer, _Integer}][n_] :=
  If[! CochainZeroQ[Coboundary[n], dims, Modulus -> 2],
    $Failed,
    Signature[
      Flatten[
        Map[
          Function[x,
            Map[
              Function[slot, gwVariable[slot, dims]],
              Select[
                jcSlots[x, dims],
                Function[slot, OddQ[CochainValue[n, slot[[1]], DeleteCases[{1, 2, 3}, slot[[2]]]]]]
              ]
            ]
          ],
          Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        ]
      ]
    ]
  ];

ChenTataGrassmannSign[dims : {_Integer, _Integer, _Integer}][n_] :=
  ChenTataGrassmannSign[dims, "ThetaBarTheta"][n];

ChenTataGrassmannSign[dims : {_Integer, _Integer, _Integer}, weight : ("ThetaBarTheta" | "ThetaThetaBar")][n_] :=
  If[! CochainZeroQ[Coboundary[n], dims, Modulus -> 2],
    $Failed,
    Signature[
      Flatten[
        Map[
          Function[x,
            Map[
              Function[slot,
                gwVariable[
                  {slot[[1]], slot[[2]], If[weight === "ThetaBarTheta", slot[[3]], 1 - slot[[3]]]}, dims
                ]
              ],
              Select[
                ctSlots[x, dims],
                Function[slot, OddQ[CochainValue[n, slot[[1]], DeleteCases[{1, 2, 3}, slot[[2]]]]]]
              ]
            ]
          ],
          Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        ]
      ]
    ]
  ];

GuWenGrassmannSign[dims : {_Integer, _Integer, _Integer}, hol : {(1 | -1), (1 | -1), (1 | -1)}][n_] :=
  With[{base = GuWenGrassmannSign[dims][n]},
    If[base === $Failed,
      $Failed,
      With[{fl = THooftFlux[n, dims]},
        base hol[[1]]^Mod[fl[[2, 3]], 2] hol[[2]]^Mod[fl[[1, 3]], 2] hol[[3]]^Mod[fl[[1, 2]], 2]
      ]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* a flat Villain field as a Cech-de Rham cocycle for the cover of the     *)
(* three-torus by the unit cubes; a cube is labelled by its lowest corner  *)
(* ---------------------------------------------------------------------- *)

VillainPatchPrimitive[n_, dims : {_Integer, _Integer, _Integer}][p_List, x_List, mu_Integer] :=
  With[{r = Mod[x - p, dims]},
    Which[
      ! (SubsetQ[{0, 1}, r] && MemberQ[{1, 2, 3}, mu] && r[[mu]] === 0), $Failed,
      mu === 1, 0,
      mu === 2, If[r[[1]] === 1, CochainValue[n, Mod[p + {0, 0, r[[3]]}, dims], {1, 2}], 0],
      r[[1]] === 0 && r[[2]] === 0, 0,
      r[[1]] === 1 && r[[2]] === 0, CochainValue[n, Mod[p, dims], {1, 3}],
      r[[1]] === 0 && r[[2]] === 1, CochainValue[n, Mod[p, dims], {2, 3}],
      True, CochainValue[n, Mod[p + {0, 1, 0}, dims], {1, 3}] + CochainValue[n, Mod[p, dims], {2, 3}]
    ]
  ];

(* the lowest corner of the intersection of the cubes with the lowest
   corners ps, or $Failed if they have no common point *)
cdrCorner[ps_List, dims_List] :=
  With[{ds = Map[Function[q, Mod[q - First[ps], dims, -1]], ps]},
    If[Max[Abs[ds]] > 1 || AnyTrue[Transpose[ds], Function[col, Max[col] - Min[col] > 1]],
      $Failed,
      Mod[First[ps] + Map[Max, Transpose[ds]], dims]
    ]
  ];

(* the sites common to the cubes ps *)
cdrSites[ps_List, dims_List] :=
  With[{c = cdrCorner[ps, dims]},
    If[c === $Failed,
      {},
      Select[
        Map[Function[r, Mod[c + r, dims]], Tuples[{0, 1}, 3]],
        Function[x, AllTrue[ps, Function[p, SubsetQ[{0, 1}, Mod[x - p, dims]]]]]
      ]
    ]
  ];

CechDeRhamConnection[VillainField[a_, n_], dims : {_Integer, _Integer, _Integer}][p_List, x_List, mu_Integer] :=
  With[{m = VillainPatchPrimitive[n, dims][p, x, mu]},
    If[m === $Failed, $Failed, CochainValue[a, Mod[x, dims], {mu}] / (2 Pi) - m]
  ];

CechDeRhamTransition[VillainField[a_, n_], dims : {_Integer, _Integer, _Integer}][p_List, q_List, x_List] :=
  With[{c = cdrCorner[{p, q}, dims], m = VillainPatchPrimitive[n, dims]},
    If[c === $Failed || ! MemberQ[cdrSites[{p, q}, dims], Mod[x, dims]],
      $Failed,
      With[{r = Mod[x - c, dims]},
        With[{y2 = Mod[c + {r[[1]], 0, 0}, dims], y3 = Mod[c + {r[[1]], r[[2]], 0}, dims]},
          If[r[[1]] === 1, m[p, c, 1] - m[q, c, 1], 0] +
            If[r[[2]] === 1, m[p, y2, 2] - m[q, y2, 2], 0] +
            If[r[[3]] === 1, m[p, y3, 3] - m[q, y3, 3], 0]
        ]
      ]
    ]
  ];

CechDeRhamChern[aa_VillainField, dims : {_Integer, _Integer, _Integer}][p_List, q_List, r_List] :=
  With[{c = cdrCorner[{p, q, r}, dims], lam = CechDeRhamTransition[aa, dims]},
    If[c === $Failed, $Failed, -(lam[q, r, c] - lam[p, r, c] + lam[p, q, c])]
  ];

(* the eight cubes that contain the site x *)
cdrCubesAt[x_List, dims_List] := Map[Function[r, Mod[x - r, dims]], Tuples[{0, 1}, 3]];

CechDeRhamCocycleQ[aa : VillainField[a_, n_], dims : {_Integer, _Integer, _Integer}] :=
  With[{
      pts = Tuples[Map[Function[len, Range[0, len - 1]], dims]],
      m = VillainPatchPrimitive[n, dims],
      conn = CechDeRhamConnection[aa, dims],
      lam = CechDeRhamTransition[aa, dims],
      nn = CechDeRhamChern[aa, dims]
    },
    {
      AllTrue[pts,
        Function[p,
          AllTrue[{{1, 2, 3}, {1, 3, 2}, {2, 3, 1}},
            Function[pl,
              AllTrue[{0, 1},
                Function[t,
                  With[{
                      mu = pl[[1]], nu = pl[[2]],
                      x = Mod[p + t UnitVector[3, pl[[3]]], dims]
                    },
                    m[p, Mod[x + UnitVector[3, mu], dims], nu] - m[p, x, nu] -
                        m[p, Mod[x + UnitVector[3, nu], dims], mu] + m[p, x, mu] ===
                      CochainValue[n, x, {mu, nu}]
                  ]
                ]
              ]
            ]
          ]
        ]
      ],
      AllTrue[pts,
        Function[x,
          AllTrue[Subsets[cdrCubesAt[x, dims], {2}],
            Function[pq,
              With[{sites = cdrSites[pq, dims]},
                AllTrue[sites,
                  Function[y,
                    AllTrue[{1, 2, 3},
                      Function[mu,
                        With[{y2 = Mod[y + UnitVector[3, mu], dims]},
                          ! MemberQ[sites, y2] ||
                            Expand[conn[pq[[2]], y, mu] - conn[pq[[1]], y, mu]] ===
                              lam[pq[[1]], pq[[2]], y2] - lam[pq[[1]], pq[[2]], y]
                        ]
                      ]
                    ]
                  ]
                ]
              ]
            ]
          ]
        ]
      ],
      AllTrue[pts,
        Function[x,
          AllTrue[Subsets[cdrCubesAt[x, dims], {3}],
            Function[pqr,
              Union[
                  Map[
                    Function[y,
                      lam[pqr[[2]], pqr[[3]], y] - lam[pqr[[1]], pqr[[3]], y] + lam[pqr[[1]], pqr[[2]], y]
                    ],
                    cdrSites[pqr, dims]
                  ]
                ] === {-nn[pqr[[1]], pqr[[2]], pqr[[3]]]}
            ]
          ]
        ]
      ]
    }
  ];

CechDeRhamChernNumbers[aa_VillainField, dims : {_Integer, _Integer, _Integer}] :=
  With[{
      nn = CechDeRhamChern[aa, dims],
      pts = Tuples[Map[Function[len, Range[0, len - 1]], dims]]
    },
    With[{
        plane = Function[{mu, nu},
          -Total[
            Map[
              Function[p,
                With[{
                    pm = Mod[p + UnitVector[3, mu], dims],
                    pn = Mod[p + UnitVector[3, nu], dims],
                    pmn = Mod[p + UnitVector[3, mu] + UnitVector[3, nu], dims]
                  },
                  nn[p, pm, pmn] - nn[p, pn, pmn]
                ]
              ],
              Select[pts, Function[p, p[[6 - mu - nu]] === 0]]
            ]
          ]
        ]
      },
      {
        {0, plane[1, 2], plane[1, 3]},
        {-plane[1, 2], 0, plane[2, 3]},
        {-plane[1, 3], -plane[2, 3], 0}
      }
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* the star product of two cocycles of Cech-de Rham type and its integral  *)
(* ---------------------------------------------------------------------- *)

(* a function that keeps the values it has computed *)
cdrMemo[f_] := Module[{store}, store[args___] := store[args] = f[args]; store];

CechDeRhamTriple[aa_VillainField, dims : {_Integer, _Integer, _Integer}] :=
  {
    cdrMemo[CechDeRhamConnection[aa, dims]],
    cdrMemo[CechDeRhamTransition[aa, dims]],
    cdrMemo[CechDeRhamChern[aa, dims]]
  };

(* the cube with the lowest corner x - e_mu1 - e_mu2 - ... *)
cdrDown[x_List, mus_List, dims_List] :=
  Mod[x - Total[Map[Function[dir, UnitVector[3, dir]], mus]], dims];

cdrOthers[mu_Integer] := DeleteCases[{1, 2, 3}, mu];

(* the two terms of the chain on the link (x; mu) *)
cdrLinkTerms[x_List, mu_Integer, dims_List] :=
  With[{al = First[cdrOthers[mu]], be = Last[cdrOthers[mu]], sg = (-1)^(mu - 1)},
    With[{low = cdrDown[x, {al, be}, dims]},
      {
        {sg, x, {mu}, {low, cdrDown[x, {be}, dims], x}},
        {-sg, x, {mu}, {low, cdrDown[x, {al}, dims], x}}
      }
    ]
  ];

(* the two terms of the chain at the site x from the link (x - e_mu; mu) *)
cdrSiteTerms[x_List, mu_Integer, dims_List] :=
  Map[
    Function[term, {term[[1]], x, {}, Append[term[[4]], x]}],
    cdrLinkTerms[cdrDown[x, {mu}, dims], mu, dims]
  ];

CechDeRhamFundamentalCycle[dims : {_Integer, _Integer, _Integer}] :=
  With[{sites = Tuples[Map[Function[len, Range[0, len - 1]], dims]]},
    Association[
      3 -> Map[Function[x, {1, x, {1, 2, 3}, {x}}], sites],
      2 -> Flatten[
        Map[
          Function[x,
            Map[Function[mu, {(-1)^(mu - 1), x, cdrOthers[mu], {cdrDown[x, {mu}, dims], x}}], {1, 2, 3}]
          ],
          sites
        ],
        1
      ],
      1 -> Flatten[
        Map[Function[x, Map[Function[mu, cdrLinkTerms[x, mu, dims]], {1, 2, 3}]], sites],
        2
      ],
      0 -> Flatten[
        Map[Function[x, Map[Function[mu, cdrSiteTerms[x, mu, dims]], {1, 2, 3}]], sites],
        2
      ]
    ]
  ];

(* the coboundary of the local connection on the plaquette (x; al, be) *)
cdrCurvature[conn_, dims_List][p_List, x_List, {al_Integer, be_Integer}] :=
  conn[p, x, al] + conn[p, Mod[x + UnitVector[3, al], dims], be] -
    conn[p, Mod[x + UnitVector[3, be], dims], al] - conn[p, x, be];

(* the four pairings of the star product with a chain; the patches of a
   term are taken in the order in which the term lists them *)
cdrStarSum[{conn1_, lam1_, nn1_}, {conn2_, lam2_, nn2_}, dims_List, cyc_] :=
  With[{curv = cdrCurvature[conn2, dims]},
    {
      Total[
        Map[
          Function[term,
            With[{x = term[[2]], p = term[[4, 1]]},
              term[[1]] (
                conn1[p, x, 1] curv[p, Mod[x + UnitVector[3, 1], dims], {2, 3}] -
                  conn1[p, x, 2] curv[p, Mod[x + UnitVector[3, 2], dims], {1, 3}] +
                  conn1[p, x, 3] curv[p, Mod[x + UnitVector[3, 3], dims], {1, 2}]
              )
            ]
          ],
          Lookup[cyc, 3]
        ]
      ],
      Total[
        Map[
          Function[term,
            term[[1]] lam1[term[[4, 1]], term[[4, 2]], term[[2]]] curv[term[[4, 2]], term[[2]], term[[3]]]
          ],
          Lookup[cyc, 2]
        ]
      ],
      Total[
        Map[
          Function[term,
            term[[1]] nn1[term[[4, 1]], term[[4, 2]], term[[4, 3]]] conn2[term[[4, 3]], term[[2]], term[[3, 1]]]
          ],
          Lookup[cyc, 1]
        ]
      ],
      Total[
        Map[
          Function[term,
            term[[1]] nn1[term[[4, 1]], term[[4, 2]], term[[4, 3]]] lam2[term[[4, 3]], term[[4, 4]], term[[2]]]
          ],
          Lookup[cyc, 0]
        ]
      ]
    }
  ];

CechDeRhamStarIntegral[t1 : {_, _, _}, t2 : {_, _, _}, dims : {_Integer, _Integer, _Integer}] :=
  cdrStarSum[t1, t2, dims, CechDeRhamFundamentalCycle[dims]];

CechDeRhamStarIntegral[aa_VillainField, bb_VillainField, dims : {_Integer, _Integer, _Integer}] :=
  CechDeRhamStarIntegral[CechDeRhamTriple[aa, dims], CechDeRhamTriple[bb, dims], dims];

CechDeRhamGaugeTransform[{conn_, lam_, nn_}, xi_, mm_, dims : {_Integer, _Integer, _Integer}] :=
  {
    cdrMemo[Function[{p, x, mu}, conn[p, x, mu] + xi[p, Mod[x + UnitVector[3, mu], dims]] - xi[p, x]]],
    cdrMemo[Function[{p, q, x}, lam[p, q, x] + xi[q, x] - xi[p, x] - mm[p, q]]],
    cdrMemo[Function[{p, q, r}, nn[p, q, r] + mm[q, r] - mm[p, r] + mm[p, q]]]
  };

(* the sum of the lattice 1-cochain m along the path of the tree of the
   cube p from p to x: direction 3, then 2, then 1 *)
cdrTreeSum[m_, dims_List][p_List, x_List] :=
  With[{r = Mod[x - p, dims]},
    With[{y3 = Mod[p + {0, 0, r[[3]]}, dims]},
      With[{y2 = Mod[y3 + {0, r[[2]], 0}, dims]},
        If[r[[3]] === 1, CochainValue[m, Mod[p, dims], {3}], 0] +
          If[r[[2]] === 1, CochainValue[m, y3, {2}], 0] +
          If[r[[1]] === 1, CochainValue[m, y2, {1}], 0]
      ]
    ]
  ];

CechDeRhamLargeGauge[m_, dims : {_Integer, _Integer, _Integer}] :=
  With[{tree = cdrTreeSum[m, dims]},
    {
      Function[{p, x}, tree[p, x]],
      Function[{p, q}, With[{c = cdrCorner[{p, q}, dims]}, tree[q, c] - tree[p, c]]]
    }
  ];

CechDeRhamAnomaly[mm_, nn_, dims : {_Integer, _Integer, _Integer}] :=
  Total[
    Map[
      Function[term,
        With[{p = term[[4, 1]], q = term[[4, 2]], r = term[[4, 3]], s = term[[4, 4]]},
          term[[1]] (
            mm[p, q] nn[q, r, s] + nn[p, q, r] mm[r, s] + (mm[q, r] - mm[p, r] + mm[p, q]) mm[r, s]
          )
        ]
      ],
      Lookup[CechDeRhamFundamentalCycle[dims], 0]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* framed Wilson loops (arXiv:2303.06160, section IV)                      *)
(* ---------------------------------------------------------------------- *)

VillainFramedWilsonLoop[b_][VillainField[a_, n_]] :=
  (1 / 2) (Cup[a, b] + Cup[b, a]) - Pi HigherCup[1][b, n];

(* ---------------------------------------------------------------------- *)
(* the triangulation formed by the sites of the chain, and the sign on its *)
(* cocycles                                                                *)
(* ---------------------------------------------------------------------- *)

cdrTetrahedra[dims_List] :=
  Map[Function[term, term[[4]]], Lookup[CechDeRhamFundamentalCycle[dims], 0]];

(* the Chern numbers {c12, c13, c23} of a Cech cocycle, modulo 2 *)
cdrChernParity[nn_, dims_List] :=
  With[{pts = Tuples[Map[Function[len, Range[0, len - 1]], dims]]},
    Map[
      Function[pl,
        Mod[
          Total[
            Map[
              Function[p,
                With[{
                    pm = Mod[p + UnitVector[3, pl[[1]]], dims],
                    pn = Mod[p + UnitVector[3, pl[[2]]], dims],
                    pmn = Mod[p + UnitVector[3, pl[[1]]] + UnitVector[3, pl[[2]]], dims]
                  },
                  nn[p, pm, pmn] + nn[p, pn, pmn]
                ]
              ],
              Select[pts, Function[p, p[[6 - pl[[1]] - pl[[2]]]] === 0]]
            ]
          ],
          2
        ]
      ],
      {{1, 2}, {1, 3}, {2, 3}}
    ]
  ];

CechDeRhamCupOnePairing[nn1_, nn2_, dims : {_Integer, _Integer, _Integer}] :=
  Mod[
    Total[
      Map[
        Function[t,
          nn1[t[[1]], t[[3]], t[[4]]] nn2[t[[1]], t[[2]], t[[3]]] +
            nn1[t[[1]], t[[2]], t[[4]]] nn2[t[[2]], t[[3]], t[[4]]]
        ],
        cdrTetrahedra[dims]
      ]
    ],
    2
  ];

CechDeRhamSpinStructureSign[dims : {_Integer, _Integer, _Integer}, signs : {(1 | -1), (1 | -1), (1 | -1)}][nn_] :=
  Module[{tets, tris, edges, ne, index, tube, base, table, mat, rhs, red, pivots, rows, sol},
    tets = cdrTetrahedra[dims];
    tris = Union[Flatten[Map[Function[t, Subsets[t, {3}]], tets], 1]];
    edges = Union[Flatten[Map[Function[t, Subsets[t, {2}]], tets], 1]];
    ne = Length[edges];
    index = Association[Table[edges[[i]] -> i, {i, 1, ne}]];
    tube = THooftFluxCochain[ssMatrix[cdrChernParity[nn, dims]], dims];
    base = CechDeRhamChern[VillainField[0, tube], dims];
    table = Association[Map[Function[f, f -> base[f[[1]], f[[2]], f[[3]]]], tris]];
    mat = Normal[
      SparseArray[
        Flatten[
          Table[
            Map[Function[e, {i, Lookup[index, Key[e]]} -> 1], Subsets[tris[[i]], {2}]],
            {i, 1, Length[tris]}
          ],
          1
        ],
        {Length[tris], ne}
      ]
    ];
    rhs = Map[Function[f, Mod[nn[f[[1]], f[[2]], f[[3]]] - Lookup[table, Key[f]], 2]], tris];
    red = RowReduce[Join[mat, Map[List, rhs], 2], Modulus -> 2];
    pivots = Map[ssPivot, red];
    rows = Select[Range[Length[red]], Function[i, 1 <= pivots[[i]] <= ne]];
    If[MemberQ[pivots, ne + 1],
      $Failed,
      sol = Association[Map[Function[i, edges[[pivots[[i]]]] -> red[[i, ne + 1]]], rows]];
      GuWenGrassmannSign[dims, SpinStructureHolonomy[signs]][tube] *
        (-1)^CechDeRhamAnomaly[
          Function[{p, q}, Lookup[sol, Key[{p, q}], 0]],
          Function[{p, q, r}, Lookup[table, Key[{p, q, r}]]],
          dims
        ]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* the Grassmann integral on the triangulation                             *)
(* ---------------------------------------------------------------------- *)

(* the faces of a tetrahedron of the chain in the order of its Grassmann
   variables, as {triangle, tag}; the tag is 0 for the faces f_i with
   (coefficient) (-1)^i = 1 *)
cdrGrassmannSlots[{c_Integer, x_List, {}, {p_List, q_List, r_List, s_List}}] :=
  If[c === 1,
    {{{q, r, s}, 0}, {{p, q, s}, 0}, {{p, r, s}, 1}, {{p, q, r}, 1}},
    {{{p, q, r}, 0}, {{p, r, s}, 0}, {{p, q, s}, 1}, {{q, r, s}, 1}}
  ];

CechDeRhamGrassmannSign[dims : {_Integer, _Integer, _Integer}][nn_] :=
  Module[{terms, tris, index, odd},
    terms = Lookup[CechDeRhamFundamentalCycle[dims], 0];
    tris = Union[Flatten[Map[Function[term, Subsets[term[[4]], {3}]], terms], 1]];
    index = Association[Table[tris[[i]] -> i, {i, 1, Length[tris]}]];
    odd = Association[Map[Function[f, f -> OddQ[nn[f[[1]], f[[2]], f[[3]]]]], tris]];
    If[
      ! AllTrue[terms,
        Function[term,
          EvenQ[Count[Map[Function[f, Lookup[odd, Key[f]]], Subsets[term[[4]], {3}]], True]]
        ]
      ],
      $Failed,
      Signature[
        Flatten[
          Map[
            Function[term,
              Map[
                Function[slot, 2 Lookup[index, Key[slot[[1]]]] + slot[[2]]],
                Select[cdrGrassmannSlots[term], Function[slot, Lookup[odd, Key[slot[[1]]]]]]
              ]
            ],
            terms
          ]
        ]
      ]
    ]
  ];

CechDeRhamGrassmannSign[dims : {_Integer, _Integer, _Integer}, hol : {(1 | -1), (1 | -1), (1 | -1)}][nn_] :=
  With[{base = CechDeRhamGrassmannSign[dims][nn]},
    If[base === $Failed,
      $Failed,
      With[{
          cls = cdrChernParity[nn, dims],
          chain = Total[
            Flatten[
              Map[
                Function[p,
                  Map[
                    Function[mu, nn[p, Mod[p + UnitVector[3, mu], dims], Mod[p + {1, 1, 1}, dims]]],
                    {1, 2, 3}
                  ]
                ],
                Tuples[Map[Function[len, Range[0, len - 1]], dims]]
              ]
            ]
          ]
        },
        base (-1)^chain hol[[1]]^cls[[3]] hol[[2]]^cls[[2]] hol[[3]]^cls[[1]]
      ]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* the cycle and the product of arXiv:2601.15939, taken literally          *)
(* ---------------------------------------------------------------------- *)

(* the patch x_(s1 s2 s3) of that paper, as the lowest corner of the cube *)
ldbPatch[x_List, s_List, dims_List] := Mod[x + (s - 1) / 2, dims];

(* eqs. (7.38), (7.41) and minus (7.43): {coefficient, directions, patches} *)
ldbTable[2] = {
    {-1, {2, 3}, {{1, 1, 1}, {-1, 1, 1}}},
    {-1, {1, 3}, {{1, -1, 1}, {1, 1, 1}}},
    {-1, {1, 2}, {{1, 1, 1}, {1, 1, -1}}}
  };

ldbTable[1] = {
    {-1, {1}, {{1, 1, 1}, {1, 1, -1}, {1, -1, -1}}},
    {-1, {1}, {{1, 1, 1}, {1, -1, -1}, {1, -1, 1}}},
    {-1, {2}, {{1, 1, 1}, {-1, 1, 1}, {1, 1, -1}}},
    {-1, {2}, {{-1, 1, -1}, {1, 1, -1}, {-1, 1, 1}}},
    {-1, {3}, {{1, 1, 1}, {1, -1, 1}, {-1, -1, 1}}},
    {-1, {3}, {{1, 1, 1}, {-1, -1, 1}, {-1, 1, 1}}}
  };

ldbTable[0] = {
    {1, {}, {{-1, -1, -1}, {-1, 1, 1}, {1, 1, -1}, {-1, 1, -1}}},
    {-1, {}, {{1, 1, 1}, {1, -1, -1}, {-1, -1, 1}, {1, -1, 1}}},
    {1, {}, {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, 1}}},
    {-1, {}, {{1, 1, 1}, {-1, 1, 1}, {-1, -1, 1}, {1, -1, -1}}},
    {1, {}, {{-1, -1, -1}, {-1, -1, 1}, {1, -1, -1}, {-1, 1, 1}}},
    {-1, {}, {{1, 1, 1}, {1, 1, -1}, {-1, 1, 1}, {1, -1, -1}}}
  };

LatticeDBCycle[dims : {_Integer, _Integer, _Integer}] :=
  With[{sites = Tuples[Map[Function[len, Range[0, len - 1]], dims]]},
    Association[
      Join[
        {3 -> Map[Function[x, {1, x, {1, 2, 3}, {x}}], sites]},
        Map[
          Function[key,
            key -> Flatten[
              Map[
                Function[x,
                  Map[
                    Function[row,
                      {row[[1]], x, row[[2]], Map[Function[s, ldbPatch[x, s, dims]], row[[3]]]}
                    ],
                    ldbTable[key]
                  ]
                ],
                sites
              ],
              1
            ]
          ],
          {2, 1, 0}
        ]
      ]
    ]
  ];

(* the patches of every term in the lexicographic order of the lowest
   corners, with the sign of the sorting permutation *)
ldbSorted[cyc_] :=
  Map[
    Function[terms,
      Map[
        Function[term, {term[[1]] Signature[term[[4]]], term[[2]], term[[3]], Sort[term[[4]]]}],
        terms
      ]
    ],
    cyc
  ];

LatticeDBStarIntegral[t1 : {_, _, _}, t2 : {_, _, _}, dims : {_Integer, _Integer, _Integer}] :=
  cdrStarSum[t1, t2, dims, ldbSorted[LatticeDBCycle[dims]]];

LatticeDBStarIntegral[aa_VillainField, bb_VillainField, dims : {_Integer, _Integer, _Integer}] :=
  LatticeDBStarIntegral[CechDeRhamTriple[aa, dims], CechDeRhamTriple[bb, dims], dims];

(* ---------------------------------------------------------------------- *)
(* the half-integer integral (arXiv:2601.15939, eq. (7.53))                *)
(* ---------------------------------------------------------------------- *)

CechDeRhamHalfIntegral[t1 : {_, _, nn1_}, t2 : {_, _, nn2_}, dims : {_Integer, _Integer, _Integer}] :=
  (1 / 2) (
    Total[CechDeRhamStarIntegral[t1, t2, dims]] + Total[CechDeRhamStarIntegral[t2, t1, dims]] +
      CechDeRhamCupOnePairing[nn1, nn2, dims]
  );

CechDeRhamHalfIntegral[aa_VillainField, bb_VillainField, dims : {_Integer, _Integer, _Integer}] :=
  CechDeRhamHalfIntegral[CechDeRhamTriple[aa, dims], CechDeRhamTriple[bb, dims], dims];

(* ---------------------------------------------------------------------- *)
(* compact U(1) link variables                                             *)
(* ---------------------------------------------------------------------- *)

(* the cochain with the values f[x, s] on the p-cells of the periodic lattice *)
vlTable[p_Integer, dims_List, f_] :=
  PeriodicCochain[p, dims,
    Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
  ];

(* the integer nearest to an angle over 2 Pi (half-integers are rounded up) *)
vlTurns[angle_] := Floor[angle / (2 Pi) + 1 / 2];

(* the same on arrays *)
vlData[ArrayCochain[_, _, data_]] := data;

VillainFromLinks[ArrayCochain[1, dims_List, data_Association], dims_List] :=
  With[{a = ArrayCochain[1, dims, Map[Function[arr, arr - 2 Pi vlTurns[arr]], data]]},
    VillainField[
      a,
      ArrayCochain[2, dims, Map[vlTurns, vlData[CochainArray[Coboundary[a], dims]]]]
    ]
  ];

(* an ArrayCochain of another degree or with other side lengths *)
VillainFromLinks[_ArrayCochain, _] := $Failed;

VillainFromLinks[theta_, dims : {__Integer}] :=
  With[{
      a = vlTable[1, dims,
        Function[{x, s},
          With[{angle = CochainValue[theta, x, s]}, angle - 2 Pi vlTurns[angle]]
        ]
      ]
    },
    VillainField[a, vlTable[2, dims, Function[{x, s}, vlTurns[CochainValue[Coboundary[a], x, s]]]]]
  ];

VillainAdmissibleQ[aa_VillainField, dims : {__Integer}] := VillainAdmissibleQ[aa, dims, Pi / 3];

VillainAdmissibleQ[aa : VillainField[_ArrayCochain, _ArrayCochain], dims : {__Integer}, bound_] :=
  With[{curv = CochainArray[VillainCurvature[aa], dims]},
    If[Head[curv] === ArrayCochain, Max[Abs[Values[vlData[curv]]]] < bound, $Failed]
  ];

VillainAdmissibleQ[aa_VillainField, dims : {__Integer}, bound_] :=
  With[{curv = VillainCurvature[aa]},
    AllTrue[LCells[dims, 2], Function[c, Abs[CochainValue[curv, c[[1]], c[[2]]]] < bound]]
  ];

VillainMonopoles[VillainField[_, n_ArrayCochain], dims : {__Integer}] :=
  With[{dn = CochainArray[Coboundary[n], dims]},
    If[Head[dn] === ArrayCochain,
      Sort[
        Flatten[
          KeyValueMap[
            Function[{s, arr},
              Map[
                Function[pos, {pos - 1, s} -> Extract[arr, pos]],
                Position[arr, Except[0], {Length[dims]}, Heads -> False]
              ]
            ],
            vlData[dn]
          ],
          1
        ]
      ],
      $Failed
    ]
  ];

VillainMonopoles[VillainField[a_, n_], dims : {__Integer}] :=
  Select[
    Map[
      Function[c, {c[[1]], c[[2]]} -> CochainValue[Coboundary[n], c[[1]], c[[2]]]],
      LCells[dims, 3]
    ],
    Function[rule, Last[rule] =!= 0]
  ];

UniformFluxLinks[z_?MatrixQ, dims : {__Integer}] :=
  Cochain[1,
    Function[{x, s},
      With[{nu = First[s], y = Mod[x, dims]},
        2 Pi (
          Total[Table[z[[mu, nu]] y[[mu]] / (dims[[mu]] dims[[nu]]), {mu, 1, nu - 1}]] -
            If[y[[nu]] === dims[[nu]] - 1,
              Total[Table[z[[nu, rho]] y[[rho]] / dims[[rho]], {rho, nu + 1, Length[dims]}]],
              0
            ]
        )
      ]
    ]
  ];

VillainChernSimonsPhase[k_Integer, dims : {_Integer, _Integer, _Integer}, hol : {(1 | -1), (1 | -1), (1 | -1)}][
    aa : VillainField[a_, n_]] :=
  If[VillainMonopoles[aa, dims] =!= {},
    $Failed,
    Mod[
      Expand[CochainIntegrate[VillainChernSimons[k][aa, PeriodicCochain[0, dims, <||>]], dims] / (2 Pi)] +
        If[OddQ[k] && GuWenGrassmannSign[dims, hol][n] === -1, 1 / 2, 0],
      1
    ]
  ];

VillainChernSimonsPhase[k_Integer?EvenQ, dims : {_Integer, _Integer, _Integer}][aa_VillainField] :=
  VillainChernSimonsPhase[k, dims, {1, 1, 1}][aa];


(* ---------------------------------------------------------------------- *)
(* observables of the link variables: paths, Wilson loops, Polyakov loops *)
(* (checked in reference/observables_reference.py)                        *)
(* ---------------------------------------------------------------------- *)

(* the sum along a path: the state is {sum so far, site} *)
LinkPathAngle[theta_, x_List, steps : {___Integer}] /;
    AllTrue[steps, Function[st, 1 <= Abs[st] <= Length[x]]] :=
  First[
    Fold[
      Function[{state, st},
        With[{y = state[[2]], unit = UnitVector[Length[x], Abs[st]]},
          If[st > 0,
            {state[[1]] + CochainValue[theta, y, {Abs[st]}], y + unit},
            {state[[1]] - CochainValue[theta, y - unit, {Abs[st]}], y - unit}
          ]
        ]
      ],
      {0, x},
      steps
    ]
  ];

(* the arrays of the link angles, direction -> array *)
vlLinkArrays[theta_, dims_List] :=
  With[{links = CochainArray[theta, dims]},
    If[ArrayCochainQ[links] && CochainDegree[links] === 1, vlData[links], $Failed]
  ];

(* the sums over r consecutive links in the direction mu, from every site *)
vlLine[arr_, len_Integer, mu_Integer, r_Integer] :=
  Total[Table[RotateLeft[arr, j * UnitVector[len, mu]], {j, 0, r - 1}]];

WilsonLoopAngles[theta_, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive}, dims : {__Integer}] /;
    mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] :=
  With[{data = vlLinkArrays[theta, dims], len = Length[dims]},
    If[data === $Failed,
      $Failed,
      With[{
          lm = vlLine[Lookup[data, Key[{mu}]], len, mu, r],
          ln = vlLine[Lookup[data, Key[{nu}]], len, nu, t]
        },
        lm + RotateLeft[ln, r * UnitVector[len, mu]] - RotateLeft[lm, t * UnitVector[len, nu]] - ln
      ]
    ]
  ];

WilsonLoopAverage[theta_, r_Integer?Positive, t_Integer?Positive, dims : {__Integer}] /; Length[dims] >= 2 :=
  With[{links = CochainArray[theta, dims]},
    If[! ArrayCochainQ[links] || CochainDegree[links] =!= 1,
      $Failed,
      Mean[
        Flatten[
          Table[
            {
              Cos[WilsonLoopAngles[links, {mu, r}, {nu, t}, dims]],
              Cos[WilsonLoopAngles[links, {mu, t}, {nu, r}, dims]]
            },
            {mu, 1, Length[dims] - 1}, {nu, mu + 1, Length[dims]}
          ]
        ]
      ]
    ]
  ];

PolyakovLoopAngles[theta_, mu_Integer, dims : {__Integer}] /; 1 <= mu <= Length[dims] :=
  With[{data = vlLinkArrays[theta, dims]},
    If[data === $Failed, $Failed, Total[Lookup[data, Key[{mu}]], {mu}]]
  ];


(* ---------------------------------------------------------------------- *)
(* the Villain weight; the exact duality of Z_n cochain models            *)
(* (checked in reference/duality_reference.py)                            *)
(* ---------------------------------------------------------------------- *)

(* sum over n of Exp[-(beta/2) (x - 2 Pi n)^2]
     = sum over m of Exp[-m^2 / (2 beta)] Exp[I m x] / Sqrt[2 Pi beta] *)
VillainWeight[beta_][x_] := EllipticTheta[3, x / 2, Exp[-1 / (2 beta)]] / Sqrt[2 Pi beta];

VillainCharacter[beta_][m_] := Exp[-m^2 / (2 beta)] / Sqrt[2 Pi beta];

ZNVillainWeights[beta_, n_Integer?Positive] := Table[VillainWeight[beta][2 Pi x / n], {x, 0, n - 1}];

ZNDualWeights[w_List] :=
  With[{n = Length[w]},
    Table[
      Expand[Total[Table[w[[x + 1]] * (Cos[2 Pi m x / n] - I Sin[2 Pi m x / n]), {x, 0, n - 1}]]],
      {m, 0, n - 1}
    ]
  ];

(* the p-cells as {x, s}, in the order of LCells *)
znCells[dims_List, p_Integer] :=
  If[0 <= p <= Length[dims], Map[Function[c, {c[[1]], c[[2]]}], LCells[dims, p]], {}];

(* for every p-cell, the vector of the values of the coboundary of its basis
   cochain on the (p+1)-cells *)
znCoboundaryColumns[dims_List, p_Integer] :=
  With[{cols = znCells[dims, p], rows = znCells[dims, p + 1]},
    With[{index = AssociationThread[cols, Range[Length[cols]]], len = Length[cols]},
      If[rows === {},
        ConstantArray[{}, len],
        Transpose[
          Map[
            Function[cell,
              Total[
                Table[
                  (-1)^(k - 1) * (
                    UnitVector[len,
                      Lookup[index,
                        Key[{
                          Mod[cell[[1]] + UnitVector[Length[dims], cell[[2, k]]], dims],
                          Delete[cell[[2]], k]
                        }]
                      ]
                    ] -
                      UnitVector[len, Lookup[index, Key[{cell[[1]], Delete[cell[[2]], k]}]]]
                  ),
                  {k, 1, Length[cell[[2]]]}
                ]
              ]
            ],
            rows
          ]
        ]
      ]
    ]
  ];

(* the subgroup of (Z_n)^len generated by the vectors gens *)
znSubgroup[gens_List, len_Integer, n_Integer] :=
  Fold[
    Function[{group, g},
      If[MemberQ[group, g],
        group,
        Union[Flatten[Table[Map[Function[v, Mod[v + k * g, n]], group], {k, 0, n - 1}], 1]]
      ]
    ],
    {ConstantArray[0, len]},
    Map[Function[g, Mod[g, n]], gens]
  ];

(* representatives of the classes of H^q(torus; Z): the products of the walls
   x_mu = 0, as vectors on the q-cells *)
znClasses[dims_List, q_Integer] :=
  With[{cells = znCells[dims, q]},
    Map[
      Function[dirs,
        Map[
          Function[c, Boole[c[[2]] === dirs && AllTrue[dirs, Function[mu, c[[1, mu]] === 0]]]],
          cells
        ]
      ],
      Subsets[Range[Length[dims]], {q}]
    ]
  ];

ZNPartitionFunction[w_List, p_Integer?NonNegative, dims : {__Integer}] :=
  ZNPartitionFunction[w, p, dims, 0];

ZNPartitionFunction[w_List, p_Integer?NonNegative, dims : {__Integer}, twist_] /;
    p <= Length[dims] && Length[w] >= 1 :=
  With[{n = Length[w], rows = znCells[dims, p + 1]},
    With[{
        image = znSubgroup[znCoboundaryColumns[dims, p], Length[rows], n],
        shift = If[twist === 0,
          ConstantArray[0, Length[rows]],
          Map[Function[c, CochainValue[twist, c[[1]], c[[2]]]], rows]
        ]
      },
      (n^Length[znCells[dims, p]] / Length[image]) *
        Total[Map[Function[v, Apply[Times, Part[w, Mod[v + shift, n] + 1]]], image]]
    ]
  ];

ZNClosedCochainSum[u_List, q_Integer?NonNegative, dims : {__Integer}] /;
    q <= Length[dims] && Length[u] >= 1 :=
  With[{n = Length[u], len = Length[znCells[dims, q]]},
    With[{
        closed = znSubgroup[
          Join[If[q === 0, {}, znCoboundaryColumns[dims, q - 1]], znClasses[dims, q]],
          len,
          n
        ]
      },
      Total[Map[Function[v, Apply[Times, Part[u, v + 1]]], closed]]
    ]
  ];

(* generic even weights: w(x) = w(n - x) *)
ZNDualityQ[n_Integer?Positive, p_Integer?NonNegative, dims : {__Integer}] /; p < Length[dims] :=
  With[{w = Table[znWeight[Min[x, n - x]], {x, 0, n - 1}]},
    Expand[
      ZNPartitionFunction[w, p, dims] -
        n^(Length[znCells[dims, p]] - Length[znCells[dims, p + 1]]) *
          ZNClosedCochainSum[ZNDualWeights[w], Length[dims] - p - 1, dims]
    ] === 0
  ];


(* ---------------------------------------------------------------------- *)
(* the modified Villain theory as a free field: exact expectation values  *)
(* (checked in reference/expectation_reference.py)                        *)
(*                                                                        *)
(* closed n = coboundary + class; the coboundary is absorbed in a, the    *)
(* class z has the harmonic representative z_S / L_S, so                  *)
(*   F = da' - 2 Pi h_z,   |F|^2 = |da'|^2 + 4 Pi^2 V sum_S z_S^2 / L_S^2 *)
(* ---------------------------------------------------------------------- *)

RectangleSurface[{mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive}, dims : {__Integer}] /;
    mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] :=
  PeriodicCochain[2, dims,
    Counts[
      Flatten[
        Table[
          {Mod[i * UnitVector[Length[dims], mu] + j * UnitVector[Length[dims], nu], dims], Sort[{mu, nu}]},
          {i, 0, r - 1}, {j, 0, t - 1}
        ],
        1
      ]
    ]
  ];

(* the values of a k-cochain on the k-cells, in the order of LCells *)
vxVector[s_, dims_List, k_Integer] :=
  Map[Function[c, CochainValue[s, c[[1]], c[[2]]]], znCells[dims, k]];

(* the current d*s, as a matrix sites x components; the scalar Laplacian with
   the first site pinned (the current of each component sums to 0, so the
   constant that the pinning fixes does not matter) *)
VillainSelfEnergy[s_, dims : {__Integer}] :=
  With[{k = CochainDegree[s], vol = Apply[Times, dims]},
    If[! IntegerQ[k] || k < 1 || k > Length[dims],
      $Failed,
      If[vol === 1,
        0,
        With[{vec = vxVector[s, dims, k], grad = znCoboundaryColumns[dims, 0]},
          With[{
              current = Partition[
                Map[Function[col, col . vec], znCoboundaryColumns[dims, k - 1]],
                Binomial[Length[dims], k - 1]
              ],
              lap = grad . Transpose[grad]
            },
            Total[Rest[current] * LinearSolve[lap[[2 ;; , 2 ;; ]], Rest[current]], 2]
          ]
        ]
      ]
    ]
  ];

VillainFluxFactor[beta_, s_, dims : {__Integer}] :=
  With[{k = CochainDegree[s], vol = Apply[Times, dims]},
    If[! IntegerQ[k] || k < 1 || k > Length[dims],
      $Failed,
      With[{
          sums = Total[Partition[vxVector[s, dims, k], Binomial[Length[dims], k]]],
          areas = Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[Length[dims]], {k}]]
        },
        Apply[Times,
          MapThread[
            Function[{sigma, area},
              With[{nome = Exp[-2 Pi^2 beta vol / area^2]},
                EllipticTheta[3, Pi sigma / area, nome] / EllipticTheta[3, 0, nome]
              ]
            ],
            {sums, areas}
          ]
        ]
      ]
    ]
  ];

VillainExpectation[beta_, s_, dims : {__Integer}] :=
  With[{energy = VillainSelfEnergy[s, dims]},
    If[energy === $Failed, $Failed, Exp[-energy / (2 beta)] * VillainFluxFactor[beta, s, dims]]
  ];

VillainWilsonLoopExpectation[beta_, 0, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive},
    dims : {__Integer}] /; mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] := 1;

VillainWilsonLoopExpectation[beta_, q_Integer, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive},
    dims : {__Integer}] /; mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] :=
  VillainExpectation[beta, q * RectangleSurface[{mu, r}, {nu, t}, dims], dims];


(* ---------------------------------------------------------------------- *)
(* the partition function of the modified Villain theory, its duality,    *)
(* and the monopole sectors of the original Villain model                 *)
(* (checked in reference/monopole_reference.py)                           *)
(*                                                                        *)
(* closed n = dl + class: the sum over l unfolds a to all real cochains   *)
(* modulo 2 Pi (closed integer cochains); the Gaussian integral over the  *)
(* coexact part of a and the volume of the closed directions combine to   *)
(* 1 / Sqrt[determinant of the lattice of integer (p+1)-coboundaries].    *)
(* For general n, with dn = M:  -2 Pi n = exact (absorbed in a)           *)
(*   + coexact (the Coulomb field of M) + harmonic (shifted by sigma_S).  *)
(* ---------------------------------------------------------------------- *)

TorusSpanningTreeCount[dims : {__Integer?Positive}] :=
  If[Apply[Times, dims] === 1,
    1,
    With[{grad = znCoboundaryColumns[dims, 0]},
      Det[(grad . Transpose[grad])[[2 ;; , 2 ;; ]]]
    ]
  ];

(* D_0 = 1,  D_(j+1) D_j = tau^Binomial[d - 1, j] V^Binomial[d - 1, j - 1] *)
vpLatticeDeterminant[k_Integer, dims_List, tau_] :=
  With[{len = Length[dims], vol = Apply[Times, dims]},
    Fold[
      Function[{acc, j}, tau^Binomial[len - 1, j] * vol^Binomial[len - 1, j - 1] / acc],
      1,
      Range[0, k - 1]
    ]
  ];

CoboundaryLatticeDeterminant[k_Integer?NonNegative, dims : {__Integer?Positive}] :=
  vpLatticeDeterminant[k, dims, TorusSpanningTreeCount[dims]];

(* the sum over the integers z of Exp[-Pi t (z + sigma)^2], for inexact t:
   summed directly for t >= 1 and after Poisson resummation for t < 1, over
   the terms above Exp[-700], so that no term underflows *)
vpThetaSum[t_, sigma_] :=
  If[t >= 1,
    With[{radius = Sqrt[700 / (Pi * t)]},
      Total[Table[Exp[-Pi * t * (z + sigma)^2], {z, Ceiling[-radius - sigma], Floor[radius - sigma]}]]
    ],
    With[{radius = Floor[Sqrt[700 * t / Pi]]},
      Total[Table[Exp[-Pi * w^2 / t] * Cos[2 * Pi * w * sigma], {w, -radius, radius}]] / Sqrt[t]
    ]
  ];

(* Exp, with 0. where a machine number would underflow *)
vpExp[x_] := If[MachineNumberQ[x] && Re[x] < -700, 0., Exp[x]];

(* theta_3(0, Exp[-Pi t]) *)
vpThetaZero[t_] :=
  If[NumericQ[t] && InexactNumberQ[t], vpThetaSum[t, 0], EllipticTheta[3, 0, Exp[-Pi * t]]];

(* (the sum of Exp[-Pi t (z + sigma)^2]) / (the same at sigma = 0); the exact
   form uses the Poisson-resummed series, whose argument is real *)
vpThetaRatio[t_, sigma_] :=
  If[sigma === 0,
    1,
    If[NumericQ[t] && InexactNumberQ[t],
      vpThetaSum[t, sigma] / vpThetaSum[t, 0],
      With[{nome = Exp[-Pi / t]}, EllipticTheta[3, Pi * sigma, nome] / EllipticTheta[3, 0, nome]]
    ]
  ];

VillainPartitionFunction[beta_, p_Integer, dims : {__Integer?Positive}] /; -1 <= p <= Length[dims] - 1 :=
  With[{len = Length[dims], vol = Apply[Times, dims]},
    With[{
        count = Binomial[len, p] * vol,
        rank = Binomial[len - 1, p] * (vol - 1),
        volume = CoboundaryLatticeDeterminant[p + 1, dims],
        areas = Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[len], {p + 1}]]
      },
      (2 Pi)^(count - rank) * (2 Pi / beta)^(rank / 2) / Sqrt[volume] *
        Apply[Times, Map[Function[area, vpThetaZero[2 Pi beta vol / area^2]], areas]]
    ]
  ];

VillainDualCoupling[beta_] := 1 / (4 Pi^2 beta);

VillainDualityFactor[beta_, p_Integer, dims : {__Integer?Positive}] /; -1 <= p <= Length[dims] - 1 :=
  With[{len = Length[dims], vol = Apply[Times, dims]},
    (2 Pi)^((Binomial[len, p] - Binomial[len, p + 2]) * vol) * (2 Pi beta)^(-Binomial[len, p + 1] * vol / 2)
  ];

(* the monopole charge dn, as a matrix sites x components; each component
   sums to 0, and the Hodge Laplacian acts on it as the scalar Laplacian *)
VillainMonopoleEnergy[n_, dims : {__Integer?Positive}] :=
  With[{k = CochainDegree[n], len = Length[dims], vol = Apply[Times, dims]},
    If[! IntegerQ[k] || k < 0 || k > len,
      $Failed,
      If[k === len || vol === 1,
        0,
        With[{vec = vxVector[n, dims, k], grad = znCoboundaryColumns[dims, 0]},
          With[{
              charge = Partition[vec . znCoboundaryColumns[dims, k], Binomial[len, k + 1]],
              lap = grad . Transpose[grad]
            },
            Total[Rest[charge] * LinearSolve[lap[[2 ;; , 2 ;; ]], Rest[charge]], 2]
          ]
        ]
      ]
    ]
  ];

VillainSectorWeight[beta_, n_, dims : {__Integer?Positive}] :=
  With[{energy = VillainMonopoleEnergy[n, dims], len = Length[dims], vol = Apply[Times, dims]},
    If[energy === $Failed,
      $Failed,
      With[{k = CochainDegree[n]},
        With[{
            sums = Total[Partition[vxVector[n, dims, k], Binomial[len, k]]],
            areas = Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[len], {k}]]
          },
          vpExp[-2 Pi^2 beta energy] *
            Apply[Times,
              MapThread[
                Function[{total, area},
                  With[{sigma = total * area / vol},
                    vpThetaRatio[2 Pi beta vol / area^2, sigma - Round[sigma]]
                  ]
                ],
                {sums, areas}
              ]
            ]
        ]
      ]
    ]
  ];


(* ---------------------------------------------------------------------- *)
(* expectation values in the original Villain model: the monopole sectors *)
(* (checked in reference/gas_reference.py)                                *)
(*                                                                        *)
(* in the sector of n:  F = da' - 2 Pi (coexact part of n)                *)
(*                          - 2 Pi (harmonic part: (z_S + sigma_S) / L_S) *)
(* ---------------------------------------------------------------------- *)

(* remembered for each lattice: the coboundary columns, and the inverse of
   the Laplacian with the first site removed *)
vgColumns[dims_List, k_Integer] := vgColumns[dims, k] = znCoboundaryColumns[dims, k];

vgGreen[dims_List] := vgGreen[dims] =
  With[{grad = vgColumns[dims, 0]}, Inverse[(grad . Transpose[grad])[[2 ;; , 2 ;; ]]]];

(* d of the k-cochain with the values vec, as a matrix sites x components,
   without the first site *)
vgCharge[vec_List, dims_List, k_Integer] :=
  Rest[Partition[vec . vgColumns[dims, k], Binomial[Length[dims], k + 1]]];

(* <u, Laplacian^+ v> for two such matrices *)
vgPairing[u_List, v_List, dims_List] := Total[u * (vgGreen[dims] . v), 2];

VillainMonopoleFlux[s_, n_, dims : {__Integer?Positive}] :=
  With[{k = CochainDegree[s], other = CochainDegree[n], len = Length[dims], vol = Apply[Times, dims]},
    If[! IntegerQ[k] || k =!= other || k < 0 || k > len,
      $Failed,
      If[k === len || vol === 1,
        0,
        vgPairing[vgCharge[vxVector[s, dims, k], dims, k], vgCharge[vxVector[n, dims, k], dims, k], dims]
      ]
    ]
  ];

(* Exp[re + I im], with 0 below Exp[-600].  The real or the imaginary part of
   a complex exponential can be 10^-19 times its modulus (the sine near a
   multiple of Pi), so the cut is far above the smallest machine number *)
vgTerm[re_, im_] := If[re < -600, 0, Exp[re + I * im]];

(* (the sum over the integers z of Exp[-Pi t (z + sigma)^2 + 2 Pi I (z + sigma) x])
   / (the same at x = 0), for inexact t and sigma between -1/2 and 1/2.  For
   t >= 1 the factor Exp[-Pi t sigma^2] is taken out of both sums (the term
   z = 0 is then of modulus 1); for t < 1 both sums are Poisson resummed *)
vgPhaseSum[t_, sigma_, x_] :=
  If[t >= 1,
    With[{bound = Ceiling[Sqrt[700 / (Pi * t)]] + 1},
      Total[Table[vgTerm[-Pi * t * z * (z + 2 sigma), 2 Pi * (z + sigma) * x], {z, -bound, bound}]] /
        Total[Table[vgTerm[-Pi * t * z * (z + 2 sigma), 0], {z, -bound, bound}]]
    ],
    With[{bound = Ceiling[Sqrt[700 * t / Pi]] + 1},
      Total[Table[vgTerm[-Pi * (w - x)^2 / t, 2 Pi * w * sigma], {w, Floor[x] - bound, Ceiling[x] + bound}]] /
        Total[Table[vgTerm[-Pi * w^2 / t, 0] * Cos[2 Pi * w * sigma], {w, -bound, bound}]]
    ]
  ];

vgPhaseRatio[t_, sigma_, x_] :=
  If[NumericQ[t] && InexactNumberQ[t],
    vgPhaseSum[t, sigma, x],
    With[{nome = Exp[-Pi * t]},
      Exp[2 Pi * I * sigma * x] * EllipticTheta[3, Pi * x + I * Pi * sigma * t, nome] /
        EllipticTheta[3, I * Pi * sigma * t, nome]
    ]
  ];

(* the expectation value in the sector of n divided by Exp[-G(s) / (2 beta)]:
   the phase of the monopole flux and the flux sectors.  svec and nvec are the
   vectors of the values of s and n on the k-cells *)
vgSectorFactor[beta_, svec_List, nvec_List, dims_List, k_Integer] :=
  With[{len = Length[dims], vol = Apply[Times, dims]},
    With[{
        flux = If[k === len || vol === 1,
          0,
          vgPairing[vgCharge[svec, dims, k], vgCharge[nvec, dims, k], dims]
        ],
        ssums = Total[Partition[svec, Binomial[len, k]]],
        nsums = Total[Partition[nvec, Binomial[len, k]]],
        areas = Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[len], {k}]]
      },
      Exp[-2 Pi * I * flux] *
        Apply[Times,
          MapThread[
            Function[{stotal, ntotal, area},
              With[{sigma = ntotal * area / vol},
                vgPhaseRatio[2 Pi beta vol / area^2, sigma - Round[sigma], -stotal / area]
              ]
            ],
            {ssums, nsums, areas}
          ]
        ]
    ]
  ];

(* VillainSectorWeight, from the vector of the values *)
vgSectorWeight[beta_, nvec_List, dims_List, k_Integer] :=
  With[{len = Length[dims], vol = Apply[Times, dims]},
    With[{
        energy = If[k === len || vol === 1,
          0,
          With[{charge = vgCharge[nvec, dims, k]}, vgPairing[charge, charge, dims]]
        ],
        nsums = Total[Partition[nvec, Binomial[len, k]]],
        areas = Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[len], {k}]]
      },
      vpExp[-2 Pi^2 beta energy] *
        Apply[Times,
          MapThread[
            Function[{ntotal, area},
              With[{sigma = ntotal * area / vol},
                vpThetaRatio[2 Pi beta vol / area^2, sigma - Round[sigma]]
              ]
            ],
            {nsums, areas}
          ]
        ]
    ]
  ];

VillainSectorExpectation[beta_, s_, n_, dims : {__Integer?Positive}] :=
  With[{energy = VillainSelfEnergy[s, dims], k = CochainDegree[s], other = CochainDegree[n]},
    If[energy === $Failed || k =!= other,
      $Failed,
      Exp[-energy / (2 beta)] * vgSectorFactor[beta, vxVector[s, dims, k], vxVector[n, dims, k], dims, k]
    ]
  ];

VillainMonopoleGasExpectation[beta_, s_, sectors_List, dims : {__Integer?Positive}] :=
  With[{free = VillainExpectation[beta, s, dims], k = CochainDegree[s]},
    If[free === $Failed || ! AllTrue[sectors, Function[n, CochainDegree[n] === k]],
      $Failed,
      With[{svec = vxVector[s, dims, k], gauss = Exp[-VillainSelfEnergy[s, dims] / (2 beta)]},
        With[{
            terms = Map[
              Function[n,
                With[{nvec = vxVector[n, dims, k]},
                  {vgSectorWeight[beta, nvec, dims, k], vgSectorFactor[beta, svec, nvec, dims, k]}
                ]
              ],
              sectors
            ]
          },
          (free + 2 gauss * Total[Map[Function[pair, pair[[1]] * Re[pair[[2]]]], terms]]) /
            (1 + 2 Total[Map[First, terms]])
        ]
      ]
    ]
  ];

(* the cells whose basis cochain has a coboundary that is not 0 and has not
   occurred before, up to the sign *)
VillainMonopolePairs[p_Integer, dims : {__Integer?Positive}] /; -1 <= p <= Length[dims] - 1 :=
  With[{cells = znCells[dims, p + 1], charges = vgColumns[dims, p + 1]},
    With[{
        keys = Map[
          Function[v, With[{lead = FirstCase[v, Except[0], 0]}, If[lead < 0, -v, v]]],
          charges
        ]
      },
      Map[
        Function[i, PeriodicCochain[p + 1, dims, Association[cells[[i]] -> 1]]],
        Select[
          Map[First, Values[PositionIndex[keys]]],
          Function[i, ! AllTrue[keys[[i]], Function[v, v === 0]]]
        ]
      ]
    ]
  ];

(* for every charge a string from the origin: first in the direction 1, then
   2, ...; a step in the direction mu to the d-cell at z puts -(-1)^(mu - 1)
   times the charge on the cell (z, all directions but mu) *)
VillainMonopoleField[charges_Association, dims : {__Integer?Positive}] :=
  With[{len = Length[dims]},
    If[Total[Values[charges]] =!= 0 ||
        ! AllTrue[Keys[charges], Function[y, VectorQ[y, IntegerQ] && Length[y] === len]],
      $Failed,
      PeriodicCochain[len - 1, dims,
        Merge[
          Map[
            Association,
            Flatten[
              KeyValueMap[
                Function[{y, q},
                  With[{target = Mod[y, dims]},
                    Table[
                      {Join[Take[target, mu - 1], {step}, ConstantArray[0, len - mu]], Delete[Range[len], mu]} ->
                        -(-1)^(mu - 1) * q,
                      {mu, 1, len}, {step, 1, target[[mu]]}
                    ]
                  ]
                ],
                charges
              ]
            ]
          ],
          Total
        ]
      ]
    ]
  ];


(* ---------------------------------------------------------------------- *)
(* Method -> "Fourier": machine numbers on large lattices                 *)
(* (checked in reference/fourier_reference.py)                            *)
(*                                                                        *)
(* The Hodge Laplacian acts on every component of a cochain as the scalar *)
(* Laplacian, with the eigenvalue sum_mu (2 - 2 Cos[2 Pi k_mu / L_mu]) at *)
(* the momentum k.  So <du, Laplacian^+ dv> is, by Parseval, the sum over *)
(* the components and the momenta k != 0 of Conjugate[U] V / eigenvalue.  *)
(* The cochains are evaluated on arrays (CochainArray).                   *)
(*   coexact part  E(n) = <dn, Laplacian^+ dn>                            *)
(*   flux          Phi(s, n) = <ds, Laplacian^+ dn>                       *)
(*   exact part    G(s) = |s|^2 - harmonic part - E(s)                    *)
(* ---------------------------------------------------------------------- *)

(* 1 / eigenvalue at every momentum, and 0 at the momentum 0 *)
vfInverse[dims_List] := vfInverse[dims] =
  With[{
      lam = Apply[Outer,
        Prepend[Map[Function[len, N[Table[2 - 2 Cos[2 Pi j / len], {j, 0, len - 1}]]], dims], Plus]
      ],
      origin = ConstantArray[1, Length[dims]]
    },
    ReplacePart[1 / ReplacePart[lam, origin -> 1.], origin -> 0.]
  ];

(* the arrays of a cochain: an association from the sets of directions *)
vfArrays[c_, dims_List] :=
  With[{arr = CochainArray[c, dims]}, If[Head[arr] === ArrayCochain, arr[[3]], $Failed]];

(* the arrays of the coboundary of the k-cochain with the arrays data *)
vfCoboundary[data_Association, dims_List, k_Integer] :=
  vfArrays[Coboundary[ArrayCochain[k, dims, data]], dims];

vfPairing[u_Association, v_Association, dims_List] :=
  With[{inv = vfInverse[dims]},
    Total[
      Map[
        Function[key,
          Re[Total[Conjugate[Fourier[Lookup[u, Key[key]]]] * Fourier[Lookup[v, Key[key]]] * inv, Infinity]]
        ],
        Keys[u]
      ]
    ]
  ];

(* for every set of k directions the sum of the values; the products of the sides *)
vfSums[data_Association, dims_List, k_Integer] :=
  Map[Function[dirs, Total[Lookup[data, Key[dirs]], Infinity]], Subsets[Range[Length[dims]], {k}]];

vfAreas[dims_List, k_Integer] :=
  Map[Function[dirs, Apply[Times, Part[dims, dirs]]], Subsets[Range[Length[dims]], {k}]];

(* the exact part: the sum of the squares minus the harmonic and the coexact part *)
vfExactPart[data_Association, dims_List, k_Integer] :=
  With[{charge = vfCoboundary[data, dims, k]},
    N[Total[Map[Function[arr, Total[arr^2, Infinity]], Values[data]]] -
        Total[vfSums[data, dims, k]^2] / Apply[Times, dims]] - vfPairing[charge, charge, dims]
  ];

(* Exp[exponent] times the ratios of the flux sectors, formed in logarithms *)
vfWeight[exponent_, ratios_List] :=
  If[Min[ratios] <= 0,
    0.,
    With[{total = exponent + Total[Log[ratios]]}, If[total < -700, 0., Exp[total]]]
  ];

vfSectorWeight[beta_, ndata_Association, dims_List, k_Integer] :=
  With[{vol = Apply[Times, dims], charge = vfCoboundary[ndata, dims, k]},
    vfWeight[
      -2 Pi^2 beta * vfPairing[charge, charge, dims],
      MapThread[
        Function[{ntotal, area},
          With[{sigma = ntotal * area / vol}, vpThetaRatio[2 Pi beta vol / area^2, sigma - Round[sigma]]]
        ],
        {vfSums[ndata, dims, k], vfAreas[dims, k]}
      ]
    ]
  ];

(* the product over the flux sectors of the ratios with the phase of s *)
vfFactor[beta_, ssums_List, nsums_List, dims_List, k_Integer] :=
  With[{vol = Apply[Times, dims]},
    Apply[Times,
      MapThread[
        Function[{stotal, ntotal, area},
          With[{sigma = ntotal * area / vol},
            vgPhaseRatio[2 Pi beta vol / area^2, sigma - Round[sigma], -stotal / area]
          ]
        ],
        {ssums, nsums, vfAreas[dims, k]}
      ]
    ]
  ];

(* the degree of a cochain if it is between low and the dimension *)
vfDegree[c_, dims_List, low_Integer] :=
  With[{k = CochainDegree[c]}, If[IntegerQ[k] && low <= k <= Length[dims], k, $Failed]];

VillainMonopoleEnergy[n_, dims : {__Integer?Positive}, Method -> "Exact"] := VillainMonopoleEnergy[n, dims];

VillainMonopoleEnergy[n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[n, dims, 0]},
    If[k === $Failed,
      $Failed,
      With[{charge = vfCoboundary[vfArrays[n, dims], dims, k]}, vfPairing[charge, charge, dims]]
    ]
  ];

VillainMonopoleFlux[s_, n_, dims : {__Integer?Positive}, Method -> "Exact"] := VillainMonopoleFlux[s, n, dims];

VillainMonopoleFlux[s_, n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[s, dims, 0], other = vfDegree[n, dims, 0]},
    If[k === $Failed || k =!= other,
      $Failed,
      vfPairing[vfCoboundary[vfArrays[s, dims], dims, k], vfCoboundary[vfArrays[n, dims], dims, k], dims]
    ]
  ];

VillainSelfEnergy[s_, dims : {__Integer?Positive}, Method -> "Exact"] := VillainSelfEnergy[s, dims];

VillainSelfEnergy[s_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[s, dims, 1]},
    If[k === $Failed, $Failed, vfExactPart[vfArrays[s, dims], dims, k]]
  ];

VillainExpectation[beta_, s_, dims : {__Integer?Positive}, Method -> "Exact"] := VillainExpectation[beta, s, dims];

VillainExpectation[beta_, s_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[s, dims, 1], coupling = N[beta]},
    If[k === $Failed,
      $Failed,
      With[{data = vfArrays[s, dims]},
        With[{ssums = vfSums[data, dims, k]},
          Exp[-vfExactPart[data, dims, k] / (2 coupling)] *
            Re[vfFactor[coupling, ssums, 0 * ssums, dims, k]]
        ]
      ]
    ]
  ];

VillainWilsonLoopExpectation[beta_, q_Integer, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive},
    dims : {__Integer}, Method -> "Exact"] := VillainWilsonLoopExpectation[beta, q, {mu, r}, {nu, t}, dims];

VillainWilsonLoopExpectation[beta_, 0, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive},
    dims : {__Integer}, Method -> "Fourier"] /; mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] := 1;

VillainWilsonLoopExpectation[beta_, q_Integer, {mu_Integer, r_Integer?Positive}, {nu_Integer, t_Integer?Positive},
    dims : {__Integer}, Method -> "Fourier"] /; mu =!= nu && 1 <= mu <= Length[dims] && 1 <= nu <= Length[dims] :=
  VillainExpectation[beta, q * RectangleSurface[{mu, r}, {nu, t}, dims], dims, Method -> "Fourier"];

VillainSectorWeight[beta_, n_, dims : {__Integer?Positive}, Method -> "Exact"] := VillainSectorWeight[beta, n, dims];

VillainSectorWeight[beta_, n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[n, dims, 0]},
    If[k === $Failed, $Failed, vfSectorWeight[N[beta], vfArrays[n, dims], dims, k]]
  ];

VillainSectorExpectation[beta_, s_, n_, dims : {__Integer?Positive}, Method -> "Exact"] :=
  VillainSectorExpectation[beta, s, n, dims];

VillainSectorExpectation[beta_, s_, n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[s, dims, 1], other = vfDegree[n, dims, 1], coupling = N[beta]},
    If[k === $Failed || k =!= other,
      $Failed,
      With[{sdata = vfArrays[s, dims], ndata = vfArrays[n, dims]},
        Exp[-vfExactPart[sdata, dims, k] / (2 coupling)] *
          Exp[-2 Pi * I * vfPairing[vfCoboundary[sdata, dims, k], vfCoboundary[ndata, dims, k], dims]] *
          vfFactor[coupling, vfSums[sdata, dims, k], vfSums[ndata, dims, k], dims, k]
      ]
    ]
  ];

VillainMonopoleGasExpectation[beta_, s_, sectors_List, dims : {__Integer?Positive}, Method -> "Exact"] :=
  VillainMonopoleGasExpectation[beta, s, sectors, dims];

VillainMonopoleGasExpectation[beta_, s_, sectors_List, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{k = vfDegree[s, dims, 1], coupling = N[beta]},
    If[k === $Failed || ! AllTrue[sectors, Function[n, CochainDegree[n] === k]],
      $Failed,
      With[{sdata = vfArrays[s, dims]},
        With[{
            ssums = vfSums[sdata, dims, k],
            scharge = vfCoboundary[sdata, dims, k],
            gauss = Exp[-vfExactPart[sdata, dims, k] / (2 coupling)]
          },
          With[{
              terms = Map[
                Function[n,
                  With[{ndata = vfArrays[n, dims]},
                    {
                      vfSectorWeight[coupling, ndata, dims, k],
                      Exp[-2 Pi * I * vfPairing[scharge, vfCoboundary[ndata, dims, k], dims]] *
                        vfFactor[coupling, ssums, vfSums[ndata, dims, k], dims, k]
                    }
                  ]
                ],
                sectors
              ]
            },
            gauss * (Re[vfFactor[coupling, ssums, 0 * ssums, dims, k]] +
                2 Total[Map[Function[pair, pair[[1]] * Re[pair[[2]]]], terms]]) /
              (1 + 2 Total[Map[First, terms]])
          ]
        ]
      ]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* Method -> "Translations": the sum over all translates of a few sectors *)
(* (checked in reference/translations_reference.py)                       *)
(*                                                                        *)
(* For the translates n_a of n, with M = dn: the weight and the ratios of *)
(* the flux sectors do not depend on a, and the flux is the correlation   *)
(* C(a) = sum_y U(y + a) M(y), U = Laplacian^+ ds.  With the correlation  *)
(* A(a) = sum_y M(y + a) M(y): M_a = M for the a with A(a) = A(0), and -M *)
(* is a translate of M if some A(a) = -A(0).                              *)
(* ---------------------------------------------------------------------- *)

VillainMonopoleShapes[p_Integer, dims : {__Integer?Positive}] /; -1 <= p <= Length[dims] - 1 :=
  Map[
    Function[dirs, PeriodicCochain[p + 1, dims, Association[{ConstantArray[0, Length[dims]], dirs} -> 1]]],
    Subsets[Range[Length[dims]], {p + 1}]
  ];

(* the sum over the components and y of u(y + a) v(y), for all a (an array),
   from the Fourier transforms of u and v *)
vtCorrelation[fu_Association, fv_Association, dims_List] :=
  Sqrt[N[Apply[Times, dims]]] *
    Total[
      Map[
        Function[key, Re[InverseFourier[Lookup[fu, Key[key]] * Conjugate[Lookup[fv, Key[key]]]]]],
        Keys[fu]
      ]
    ];

(* one more shape: {numerator, denominator, the transforms and norms of the
   charges so far} *)
vtAdd[{num_, den_, accepted_List}, beta_, ssums_List, potential_Association, ndata_Association,
    dims_List, k_Integer] :=
  With[{vol = Apply[Times, dims], fm = Map[Fourier, vfCoboundary[ndata, dims, k]]},
    If[Length[fm] === 0,
      {num, den, accepted},
      With[{auto = Round[Flatten[vtCorrelation[fm, fm, dims]]]},
        With[{norm = First[auto]},
          If[norm === 0 ||
              AnyTrue[accepted,
                Function[old,
                  old[[2]] === norm &&
                    Max[Abs[Round[Flatten[vtCorrelation[fm, old[[1]], dims]]]]] === norm
                ]
              ],
            {num, den, accepted},
            With[{
                stab = Count[auto, norm],
                mult = If[MemberQ[auto, -norm], 1, 2],
                weight = vfSectorWeight[beta, ndata, dims, k],
                ratio = vfFactor[beta, ssums, vfSums[ndata, dims, k], dims, k],
                phases = Total[Exp[-2 Pi * I * Flatten[vtCorrelation[potential, fm, dims]]]]
              },
              {
                num + mult * weight * Re[ratio * phases] / stab,
                den + mult * weight * vol / stab,
                Append[accepted, {fm, norm}]
              }
            ]
          ]
        ]
      ]
    ]
  ];

VillainMonopoleGasExpectation[beta_, s_, shapes_List, dims : {__Integer?Positive}, Method -> "Translations"] :=
  With[{k = vfDegree[s, dims, 1], coupling = N[beta]},
    If[k === $Failed || ! AllTrue[shapes, Function[n, CochainDegree[n] === k]],
      $Failed,
      With[{sdata = vfArrays[s, dims], inv = vfInverse[dims]},
        With[{
            ssums = vfSums[sdata, dims, k],
            gauss = Exp[-vfExactPart[sdata, dims, k] / (2 coupling)],
            potential = Map[Function[arr, Fourier[arr] * inv], vfCoboundary[sdata, dims, k]]
          },
          With[{
              totals = Fold[
                Function[{acc, n}, vtAdd[acc, coupling, ssums, potential, vfArrays[n, dims], dims, k]],
                {Re[vfFactor[coupling, ssums, 0 * ssums, dims, k]], 1, {}},
                shapes
              ]
            },
            gauss * totals[[1]] / totals[[2]]
          ]
        ]
      ]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* all pairs of a monopole and an antimonopole, in the top dimension      *)
(* (checked in reference/pairs_reference.py)                              *)
(*                                                                        *)
(* the pair -1 at x, +1 at x + r (a string with r_mu steps forward):      *)
(*   energy  2 (g(0) - g(r)),  g the Green function of the Laplacian      *)
(*   shifts  sigma_S = -(-1)^(mu - 1) r_mu / L_mu, S all directions but mu *)
(*   flux    U(x + r) - U(x),  U = Laplacian^+ ds                         *)
(* The sum over x of the phases is the correlation of Exp[-2 Pi I U] with *)
(* itself.                                                                *)
(* ---------------------------------------------------------------------- *)

VillainMonopolePairExpectation[beta_, s_, dims : {__Integer?Positive}] :=
  With[{len = Length[dims], vol = Apply[Times, dims], coupling = N[beta], k = vfDegree[s, dims, 1]},
    If[k === $Failed || k =!= len - 1,
      $Failed,
      With[{sdata = vfArrays[s, dims], inv = vfInverse[dims], origin = ConstantArray[1, len]},
        With[{
            ssums = vfSums[sdata, dims, k],
            gauss = Exp[-vfExactPart[sdata, dims, k] / (2 coupling)],
            charge = Lookup[vfCoboundary[sdata, dims, k], Key[Range[len]]],
            green = Re[InverseFourier[inv]] / Sqrt[N[vol]],
            tables = Table[
              With[{
                  t = 2 Pi coupling dims[[mu]]^2 / vol,
                  x = -Total[Lookup[sdata, Key[Delete[Range[len], mu]]], Infinity] * dims[[mu]] / vol
                },
                Table[
                  With[{sigma = -(-1)^(mu - 1) * j / dims[[mu]]},
                    {vpThetaRatio[t, sigma - Round[sigma]], vgPhaseRatio[t, sigma - Round[sigma], x]}
                  ],
                  {j, 0, dims[[mu]] - 1}
                ]
              ],
              {mu, 1, len}
            ]
          },
          With[{
              free = Re[vfFactor[coupling, ssums, 0 * ssums, dims, k]],
              logs = -4 Pi^2 coupling * (Extract[green, origin] - green) +
                Apply[Outer,
                  Prepend[
                    Map[Function[tab, Log[Map[Function[entry, Max[entry[[1]], 10.^-300]], tab]]], tables],
                    Plus
                  ]
                ],
              ratios = Apply[Outer, Prepend[Map[Function[tab, Map[Last, tab]], tables], Times]],
              psi = Exp[-2 Pi * I * Re[InverseFourier[Fourier[charge] * inv]]]
            },
            With[{
                weights = ReplacePart[Exp[Clip[logs, {-600., 700.}]] * UnitStep[logs + 600.], origin -> 0.],
                corr = Sqrt[N[vol]] * InverseFourier[Abs[Fourier[psi]]^2]
              },
              With[{
                  pair = vol * Total[weights, Infinity],
                  num = free + Total[weights * Re[ratios * corr], Infinity]
                },
                Association[
                  "Free" -> gauss * free,
                  "PairWeight" -> pair,
                  "Ratio" -> gauss * num / (1 + pair),
                  "FirstOrder" -> gauss * (num - free * pair),
                  "Exponentiated" -> If[free > 0, gauss * free * vpExp[num / free - 1 - pair], Indeterminate]
                ]
              ]
            ]
          ]
        ]
      ]
    ]
  ];

(* the logarithm of the number of spanning trees: the sum of the logarithms
   of the eigenvalues, minus Log[V] *)
vfLogSpanningTrees[dims_List] :=
  -Total[Log[ReplacePart[vfInverse[dims], ConstantArray[1, Length[dims]] -> 1.]], Infinity] -
    Log[N[Apply[Times, dims]]];

VillainLogPartitionFunction[beta_, p_Integer, dims : {__Integer?Positive}] /; -1 <= p <= Length[dims] - 1 :=
  With[{len = Length[dims], vol = Apply[Times, dims], coupling = N[beta], trees = vfLogSpanningTrees[dims]},
    With[{
        count = Binomial[len, p] * vol,
        rank = Binomial[len - 1, p] * (vol - 1),
        logdet = Fold[
          Function[{acc, j}, Binomial[len - 1, j] * trees + Binomial[len - 1, j - 1] * Log[N[vol]] - acc],
          0,
          Range[0, p]
        ]
      },
      (count - rank) * Log[2. * Pi] + (rank / 2) * Log[2 Pi / coupling] - logdet / 2 +
        Total[Map[Function[area, Log[vpThetaZero[2 Pi coupling vol / area^2]]], vfAreas[dims, p + 1]]]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* 't Hooft operators and the duality with operators                      *)
(* (checked in reference/thooft_reference.py)                             *)
(*                                                                        *)
(* the dual cochain D c:                                                  *)
(*   D c at (x + e_S, complement of S) = sign(S, complement of S) c(x, S) *)
(* so that the integral of a cup D c is the sum of a c.  It exchanges the *)
(* exact and the coexact parts, and the sets S of directions with their   *)
(* complements (areas L_S and V / L_S).  With the Poisson formula for the *)
(* flux sectors:                                                          *)
(*   Q_beta(s, n) = Exp[-2 Pi I <s, n>] Q_(1 / (4 Pi^2 beta))[D n, -D s]  *)
(* ---------------------------------------------------------------------- *)

VillainDualCochain[c_, dims : {__Integer?Positive}] :=
  With[{k = CochainDegree[c], len = Length[dims]},
    If[! IntegerQ[k] || k < 0 || k > len,
      $Failed,
      PeriodicCochain[len - k, dims,
        Association[
          Map[
            Function[cell,
              With[{rest = Complement[Range[len], cell[[2]]]},
                {
                  Mod[
                    cell[[1]] + ReplacePart[ConstantArray[0, len], Map[Function[mu, mu -> 1], cell[[2]]]],
                    dims
                  ],
                  rest
                } -> Signature[Join[cell[[2]], rest]] * CochainValue[c, cell[[1]], cell[[2]]]
              ]
            ],
            znCells[dims, k]
          ]
        ]
      ]
    ]
  ];

(* the 't Hooft operator of n in the modified Villain theory is the sum over
   the integer fields with the monopoles dn, divided by the partition
   function: the weight of the sector *)
VillainTHooftExpectation[beta_, n_, dims : {__Integer?Positive}] := VillainSectorWeight[beta, n, dims];

VillainTHooftExpectation[beta_, s_, n_, dims : {__Integer?Positive}] :=
  With[{weight = VillainSectorWeight[beta, n, dims], value = VillainSectorExpectation[beta, s, n, dims]},
    If[weight === $Failed || value === $Failed, $Failed, weight * value]
  ];

VillainTHooftExpectation[beta_, n_, dims : {__Integer?Positive}, Method -> "Exact"] :=
  VillainTHooftExpectation[beta, n, dims];

VillainTHooftExpectation[beta_, n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  VillainSectorWeight[beta, n, dims, Method -> "Fourier"];

VillainTHooftExpectation[beta_, s_, n_, dims : {__Integer?Positive}, Method -> "Exact"] :=
  VillainTHooftExpectation[beta, s, n, dims];

VillainTHooftExpectation[beta_, s_, n_, dims : {__Integer?Positive}, Method -> "Fourier"] :=
  With[{
      weight = VillainSectorWeight[beta, n, dims, Method -> "Fourier"],
      value = VillainSectorExpectation[beta, s, n, dims, Method -> "Fourier"]
    },
    If[weight === $Failed || value === $Failed, $Failed, weight * value]
  ];


(* ---------------------------------------------------------------------- *)
(* the theta term on the torus with four directions                       *)
(* (checked in reference/theta_reference.py)                              *)
(*                                                                        *)
(* Without monopoles the sum of Cup[F, F] / (8 Pi^2) is the Pfaffian of   *)
(* the fluxes z of n: z12 z34 - z13 z24 + z14 z23.  The sum over the flux *)
(* sectors is a product over the three pairs of complementary planes.     *)
(* With g = 2 Pi beta and a = V / L_S^2 the sum of a pair is              *)
(*   sum of Exp[-Pi g (a m^2 + n^2 / a) + I theta m n]                    *)
(*     = Sqrt[a / g] sum of Exp[-Pi a Abs[k + m tau]^2 / g],              *)
(* tau = theta / (2 Pi) + I g, which gives the action of SL(2, Z).        *)
(* ---------------------------------------------------------------------- *)

vqPlanes = {{{1, 2}, {3, 4}}, {{1, 3}, {2, 4}}, {{1, 4}, {2, 3}}};

(* the sum over the fluxes m, n through a pair of complementary planes of
   Exp[-Pi g (a m^2 + n^2 / a) + I theta m n - 2 Pi I (m x + n y)]; it is
   real, and even in theta *)
vqPairSum[g_, theta_, a_, x_, y_] :=
  With[{rm = Ceiling[Sqrt[700. / (Pi * g * a)]], rn = Ceiling[Sqrt[700. * a / (Pi * g)]]},
    Re[
      Total[
        Table[
          vgTerm[-Pi * g * (a * m^2 + n^2 / a), theta * m * n - 2 * Pi * (m * x + n * y)],
          {m, -rm, rm}, {n, -rn, rn}
        ],
        2
      ]
    ]
  ];

VillainThetaFactor[beta_, theta_, dims : {__Integer?Positive}] /; Length[dims] === 4 :=
  With[{g = 2 * Pi * N[beta], angle = N[theta], vol = Apply[Times, dims]},
    Apply[Times,
      Map[
        Function[pair,
          With[{a = vol / Apply[Times, Part[dims, First[pair]]]^2},
            vqPairSum[g, angle, a, 0, 0] / vqPairSum[g, 0., a, 0, 0]
          ]
        ],
        vqPlanes
      ]
    ]
  ];

VillainThetaDualCoupling[beta_, theta_] :=
  With[{norm = (theta / (2 Pi))^2 + (2 Pi beta)^2}, {beta / norm, -theta / norm}];

(* totals: the sums of s over the plaquettes of the six planes, in the order
   of Subsets[Range[4], {2}] *)
vqExpectation[beta_, theta_, energy_, totals_List, dims_List] :=
  With[{
      g = 2 * Pi * N[beta],
      angle = N[theta],
      vol = Apply[Times, dims],
      sums = Association[Thread[Subsets[Range[4], {2}] -> totals]]
    },
    Exp[-N[energy] / (2 * N[beta])] *
      Apply[Times,
        Map[
          Function[pair,
            With[{
                first = Apply[Times, Part[dims, First[pair]]],
                second = Apply[Times, Part[dims, Last[pair]]]
              },
              vqPairSum[
                  g, angle, vol / first^2,
                  Lookup[sums, Key[First[pair]]] / first,
                  Lookup[sums, Key[Last[pair]]] / second
                ] / vqPairSum[g, angle, vol / first^2, 0, 0]
            ]
          ],
          vqPlanes
        ]
      ]
  ];

VillainThetaExpectation[beta_, theta_, s_, dims : {__Integer?Positive}] /; Length[dims] === 4 :=
  With[{energy = VillainSelfEnergy[s, dims], k = CochainDegree[s]},
    If[energy === $Failed || k =!= 2,
      $Failed,
      vqExpectation[beta, theta, energy, Total[Partition[vxVector[s, dims, 2], 6]], dims]
    ]
  ];

VillainThetaExpectation[beta_, theta_, s_, dims : {__Integer?Positive}, Method -> "Exact"] /; Length[dims] === 4 :=
  VillainThetaExpectation[beta, theta, s, dims];

VillainThetaExpectation[beta_, theta_, s_, dims : {__Integer?Positive}, Method -> "Fourier"] /; Length[dims] === 4 :=
  If[vfDegree[s, dims, 1] =!= 2,
    $Failed,
    With[{data = vfArrays[s, dims]},
      vqExpectation[beta, theta, vfExactPart[data, dims, 2], vfSums[data, dims, 2], dims]
    ]
  ];

(* ---------------------------------------------------------------------- *)
(* 't Hooft operators with the theta term: the Witten effect              *)
(* (checked in reference/dyon_reference.py)                               *)
(*                                                                        *)
(* For 2-cochains u, v on four directions the sum of Cup[u, v] + Cup[v, u] *)
(* is 2 <u, B v>; B vanishes between two exact cochains, between two      *)
(* coexact ones, and between a harmonic and an exact or coexact one.  So  *)
(* the theta term is -(theta / (2 Pi)) <exact part of F, B n> plus the    *)
(* Pfaffian of the harmonic part, and the Gauss integral moves the        *)
(* surface of the Wilson operator by -(theta / (2 Pi)) B n.               *)
(* ---------------------------------------------------------------------- *)

VillainWittenSurface[n_, dims : {__Integer?Positive}] /; Length[dims] === 4 :=
  If[CochainDegree[n] =!= 2,
    $Failed,
    PeriodicCochain[2, dims,
      Association[
        Map[
          Function[cell,
            With[{rest = Complement[Range[4], cell[[2]]]},
              cell -> (Signature[Join[cell[[2]], rest]] / 2) * (
                  CochainValue[
                    n,
                    Mod[cell[[1]] - ReplacePart[{0, 0, 0, 0}, Map[Function[mu, mu -> 1], rest]], dims],
                    rest
                  ] +
                    CochainValue[
                      n,
                      Mod[cell[[1]] + ReplacePart[{0, 0, 0, 0}, Map[Function[mu, mu -> 1], cell[[2]]]], dims],
                      rest
                    ]
                )
            ]
          ],
          znCells[dims, 2]
        ]
      ]
    ]
  ];

(* the sum over m, n of Exp[-Pi g (a M^2 + N^2 / a) + I theta M N - 2 Pi I (M x + N y)]
   with M = m + sigma, N = n + tau *)
vqShiftedSum[g_, theta_, a_, sigma_, tau_, x_, y_] :=
  With[{rm = Sqrt[700. / (Pi * g * a)], rn = Sqrt[700. * a / (Pi * g)]},
    Total[
      Table[
        vgTerm[
          -Pi * g * (a * (m + sigma)^2 + (n + tau)^2 / a),
          theta * (m + sigma) * (n + tau) - 2 * Pi * ((m + sigma) * x + (n + tau) * y)
        ],
        {m, Ceiling[-rm - sigma], Floor[rm - sigma]}, {n, Ceiling[-rn - tau], Floor[rn - tau]}
      ],
      2
    ]
  ];

(* the ratio of the sums over the flux sectors; stotals and ntotals are the
   sums of s and of n over the plaquettes of the six planes *)
vqFluxFactor[g_, theta_, stotals_List, ntotals_List, dims_List] :=
  With[{
      vol = Apply[Times, dims],
      ssums = Association[Thread[Subsets[Range[4], {2}] -> stotals]],
      nsums = Association[Thread[Subsets[Range[4], {2}] -> ntotals]]
    },
    Apply[Times,
      MapThread[
        Function[{pair, eps},
          With[{
              first = Apply[Times, Part[dims, First[pair]]],
              second = Apply[Times, Part[dims, Last[pair]]]
            },
            vqShiftedSum[
                g, eps * theta, vol / first^2,
                Lookup[nsums, Key[First[pair]]] * first / vol,
                Lookup[nsums, Key[Last[pair]]] * second / vol,
                Lookup[ssums, Key[First[pair]]] / first,
                Lookup[ssums, Key[Last[pair]]] / second
              ] / vqPairSum[g, theta, vol / first^2, 0, 0]
          ]
        ],
        {vqPlanes, {1, -1, 1}}
      ]
    ]
  ];

vqDyon[beta_, theta_, sdata_Association, ndata_Association, surface_Association, dims_List] :=
  With[{coupling = N[beta], angle = N[theta]},
    With[{
        moved = Merge[{sdata, Map[Function[arr, -(angle / (2 Pi)) * arr], surface]}, Total],
        charge = vfCoboundary[ndata, dims, 2]
      },
      vpExp[
          -vfExactPart[moved, dims, 2] / (2 coupling) - 2 Pi^2 * coupling * vfPairing[charge, charge, dims] -
            2 Pi * I * vfPairing[vfCoboundary[sdata, dims, 2], charge, dims]
        ] * vqFluxFactor[2 Pi * coupling, angle, vfSums[sdata, dims, 2], vfSums[ndata, dims, 2], dims]
    ]
  ];

VillainDyonExpectation[beta_, theta_, n_, dims : {__Integer?Positive}] /; Length[dims] === 4 :=
  If[vfDegree[n, dims, 1] =!= 2,
    $Failed,
    With[{ndata = vfArrays[n, dims]},
      vqDyon[
        beta, theta, Map[Function[arr, 0 * arr], ndata], ndata,
        vfArrays[VillainWittenSurface[n, dims], dims], dims
      ]
    ]
  ];

VillainDyonExpectation[beta_, theta_, s_, n_, dims : {__Integer?Positive}] /; Length[dims] === 4 :=
  If[vfDegree[s, dims, 1] =!= 2 || vfDegree[n, dims, 1] =!= 2,
    $Failed,
    vqDyon[beta, theta, vfArrays[s, dims], vfArrays[n, dims], vfArrays[VillainWittenSurface[n, dims], dims], dims]
  ];

(* ---------------------------------------------------------------------- *)
(* the nonzero eigenvalues of the coboundaries, and the torsion           *)
(* (checked in reference/monopole_reference.py and xuchen_reference.py)   *)
(* ---------------------------------------------------------------------- *)

CoboundaryPseudoDeterminant[k_Integer, dims : {__Integer?Positive}] :=
  If[k < 0 || k > Length[dims] - 1,
    $Failed,
    (Apply[Times, dims] * TorusSpanningTreeCount[dims])^Binomial[Length[dims] - 1, k]
  ];

TorusReidemeisterTorsion[dims : {__Integer?Positive}] :=
  With[{len = Length[dims]},
    (Apply[Times, dims] * TorusSpanningTreeCount[dims])^(
      Total[Table[(-1)^k * Binomial[len - 1, k], {k, 0, len - 1}]] / 2
    )
  ];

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
