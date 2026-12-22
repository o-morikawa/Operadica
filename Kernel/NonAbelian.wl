(* ::Package:: *)

(* ====================================================================== *)
(*  Operadica`NonAbelian`                                                  *)
(*                                                                        *)
(*  Lattice gauge fields with the gauge groups SO(3), PSU(N) and O(r):     *)
(*  the lifts of the link variables to SU(2), SU(N) and Pin+(r), and the   *)
(*  cochains with values in the center that they define on the            *)
(*  plaquettes: the 't Hooft flux, and the discrete Stiefel-Whitney        *)
(*  classes of Shiozaki and Chen (arXiv:2412.18796); the Z_n monopoles,    *)
(*  the bound on the plaquettes under which there are none, and the       *)
(*  cochain of the third integral Stiefel-Whitney class; the lift of a    *)
(*  direct sum and the Whitney sum formula on the level of cochains; the  *)
(*  same cochains on a simplicial complex with ordered vertices; the      *)
(*  O(r) links of the lowest bands of a band model.                       *)
(*                                                                        *)
(*  This is the extension by a finite center, the second stage on the way  *)
(*  to the non-abelian Villain constructions of J.-Y. Chen                 *)
(*  (arXiv:2406.06673).  The cochains are PeriodicCochain objects of       *)
(*  Operadica`Lattice`.                                                    *)
(*                                                                        *)
(*  For the third stage, SU(2) lattice gauge fields: the interpolation of  *)
(*  the Wilson loops into the plaquettes and the cubes of Zhang and Chen   *)
(*  (arXiv:2411.07195, Sec. 3.1), and the Wilson lines in a cube and on    *)
(*  the boundary of a cube of a hypercube (Eqs. (45)-(48)), from which     *)
(*  the saddle point of the Chern-Simons phase around a hypercube          *)
(*  (Eq. (49)) is made, and that saddle point by numerical integration:    *)
(*  on equal intervals, on a grid that follows the field, and              *)
(*  extrapolated from a grid and its refinement; and the charge at the     *)
(*  saddle point, the sum of the phases over a periodic lattice.  The      *)
(*  links of an instanton in the singular gauge, cut to the lattice, on    *)
(*  which that charge was looked at as the centre and the size change.     *)
(*                                                                        *)
(*  The expected values of the tests are those of                          *)
(*  reference/so3flux_reference.py, sunflux_reference.py,                  *)
(*  pinflux_reference.py, swmonopole_reference.py, whitney_reference.py,   *)
(*  simplexflux_reference.py, band_reference.py,                           *)
(*  su2interpolation_reference.py, su2saddle_reference.py,                 *)
(*  su2grid_reference.py, su2charge_reference.py,                          *)
(*  su2instanton_reference.py, su2secondway_reference.py,                  *)
(*  su2singular_reference.py, su2axes_reference.py and                     *)
(*  su2abelian_reference.py.                                               *)
(* ====================================================================== *)

BeginPackage["Operadica`NonAbelian`", {"Operadica`Lattice`"}];

SO3SpinLift::usage = "SO3SpinLift[r] gives the element of SU(2) with positive trace over the rotation matrix r in SO(3), for a rotation angle below Pi: Cos[t / 2] - I Sin[t / 2] (n . sigma) for the rotation by t about the unit vector n. It is the lift of Shiozaki and Chen (arXiv:2412.18796) for r = 3, and SO3SpinLift[Transpose[r]] is its inverse.";

SO3CenterFlux::usage = "SO3CenterFlux[links, {L1, ..., Ld}] gives the 2-cochain z with values 0 and 1 of an SO(3) lattice gauge field on the periodic lattice, as a PeriodicCochain: links is an association from {x, mu} to the rotation matrix on the link from x in the direction mu. On each plaquette the links are lifted with SO3SpinLift, and z is 0 or 1 when the trace of the product u1 u2 u3^-1 u4^-1 around the plaquette is positive or negative (Eqs. (13)-(15) of arXiv:2412.18796 on the cubic lattice). For rotations about one axis z is the integer of the Villain form of the U(1) field mod 2. A gauge transformation changes z by a coboundary mod 2, so the sum of z over a closed surface mod 2 does not change: it is the second Stiefel-Whitney class of the SO(3) bundle, the 't Hooft flux. In three dimensions the cubes where the coboundary of z is odd are the Z_2 monopoles. It needs rotation angles different from Pi on the links and on the plaquettes.";

SUNCenterFlux::usage = "SUNCenterFlux[links, n, {L1, ..., Ld}] gives the 2-cochain z with values 0, ..., n - 1 of a lattice gauge field with the gauge group PSU(n) = SU(n) / Z_n on the periodic lattice, as a PeriodicCochain: links is an association from {x, mu} to any n x n unitary matrix over the element of PSU(n) on the link. Each link is lifted to V Exp[-2 Pi I m / n] with V = U / Det[U]^(1 / n) and m = Round[n Arg[Tr[V]] / (2 Pi)], the element of SU(n) over it whose trace has its argument between -Pi / n and Pi / n, and z is Round[n Arg[Tr[W]] / (2 Pi)] mod n for the product W = u1 u2 u3^-1 u4^-1 of the lifts around the plaquette. z does not depend on the matrices chosen over the links. For n = 2 it is SO3CenterFlux of the rotations. A gauge transformation changes z by a coboundary mod n, so the sum of z over a closed surface mod n is the 't Hooft flux; the cubes where the coboundary of z is not 0 mod n are the Z_n monopoles. For the uniform flux c in a direction T with Exp[2 Pi I T] = Exp[2 Pi I / n] the sum is -c mod n. It needs traces away from the boundaries between the sectors.";

PinLift::usage = "PinLift[w] gives the lift of w in O(r), r >= 2, to Pin+(r) of Shiozaki and Chen (arXiv:2412.18796), as a matrix of size 2^Floor[r / 2] in the gamma matrices gamma_(2a-1) = Z..Z X 1..1, gamma_(2a) = Z..Z Y 1..1 and, for odd r, gamma_r = Z..Z. For Det[w] = 1 it is the element u of Spin(r) with u gamma_i u^-1 = Sum of gamma_j w_ji and a positive trace, which is Exp[Sum of theta_ij Sigma_ij] for the logarithm of w with angles in (-Pi, Pi); it is computed without a logarithm, as the normalized sum over the subsets I of gamma'_I gamma_I^-1. For Det[w] = -1 it is the lift of w R1 times gamma_1, with R1 the reflection of the first coordinate. It needs the rotation w (or w R1) without the eigenvalue -1.";

StiefelWhitneyFlux::usage = "StiefelWhitneyFlux[links, {L1, ..., Ld}] gives {s, z} for an O(r) lattice gauge field on the periodic lattice, links being an association from {x, mu} to the orthogonal matrix on the link: the 1-cochain s = (1 - Det[w]) / 2 and the 2-cochain z, both with values 0 and 1 and as PeriodicCochain, the discrete first and second Stiefel-Whitney classes of Shiozaki and Chen (arXiv:2412.18796). On a plaquette z is 0 or 1 when the trace of the product of the lifts PinLift around it, u1 u2 u3^-1 u4^-1, is positive or negative. It gives $Failed when the sum of s around some plaquette is odd. For r = 3 and rotations z is SO3CenterFlux. For a sum of real line bundles on the two-torus the sum of z mod 2 is the Whitney sum formula: 1 for the sum of the two Moebius bundles along the two directions.";

PlaquetteAngle::usage = "PlaquetteAngle[links, {L1, ..., Ld}] gives the 2-cochain Theta = 2 ArcSin[Sqrt[r - Tr[W]] / 2] of an O(r) lattice gauge field on the periodic lattice, as a PeriodicCochain: W = w1 w2 w3^-1 w4^-1 is the holonomy around the plaquette, and links is an association from {x, mu} to the orthogonal matrix on the link. For a rotation in one plane (always for r = 2 and r = 3) Theta is the angle of rotation, and for rotations about one axis it is the absolute value of the reduced plaquette angle of the U(1) field. In general, with theta_a the angles of W in its planes of rotation, Theta is at least Sqrt[theta_1^2 + theta_2^2 + ...] when r - Tr[W] <= 4, and Pi otherwise. It does not change under gauge transformations. For a holonomy with determinant -1 it is at least Pi / 2. r - Tr[W] is computed as half of the squared norm of W - 1.";

StiefelWhitneyAdmissibleQ::usage = "StiefelWhitneyAdmissibleQ[links, {L1, ..., Ld}] gives True if PlaquetteAngle[links, dims] is smaller than Pi / 3 on every plaquette of the O(r) lattice gauge field, that is, if Tr[W] > r - 1 for every plaquette holonomy W. Then the two cochains {s, z} of StiefelWhitneyFlux[links, dims] are closed mod 2: the sum of s around every plaquette is even, and the coboundary of z is even on every cube (no Z_2 monopoles). The reason is that the six lifted loops of a cube multiply to 1 in Pin+(r), while -1 is at the distance 2 Pi from 1 in Spin(r) and the lift with positive trace of W is at a distance of at most PlaquetteAngle. In the same way a cube whose six angles add up to less than 2 Pi has no monopole; there are fields with a monopole on a cube whose six angles add up to exactly 2 Pi. For rotations about one axis this is the bound of VillainAdmissibleQ. The bound is not in arXiv:2412.18796, which assumes a sufficiently fine lattice. StiefelWhitneyAdmissibleQ[links, dims, bound] uses another bound for the angle.";

CenterMonopoles::usage = "CenterMonopoles[z, n, {L1, ..., Ld}] lists the 3-cells of the periodic lattice on which the coboundary of the 2-cochain z is not 0 mod n, as rules {x, {mu, nu, rho}} -> value with the value in 1, ..., n - 1: the Z_n monopoles of a lattice gauge field for z = SUNCenterFlux[links, n, dims], and the Z_2 monopoles, with n = 2, for z = SO3CenterFlux[links, dims] or the second part of StiefelWhitneyFlux[links, dims]. A gauge transformation changes z by a coboundary mod n, so the monopoles do not change.";

BocksteinCochain::usage = "BocksteinCochain[z, n, {L1, ..., Ld}] gives the integer cochain (coboundary of Z) / n on the periodic lattice, as a PeriodicCochain, where Z is the cochain with the values 0, ..., n - 1 that equals z mod n; it gives $Failed if the coboundary of z is not 0 mod n on some cell. For n = 2 and z the second part of StiefelWhitneyFlux[links, dims] it is the cochain of the third integral Stiefel-Whitney class of Shiozaki and Chen (arXiv:2412.18796, Sec. II D), which is defined when there are no Z_2 monopoles. On the periodic lattice it is the coboundary of an integer cochain, so its sum over a three-torus is 0.";

WhitneySumLift::usage = "WhitneySumLift[w, wp] gives the lift u(w) u'(wp) in Pin+(r + rp) of the direct sum of w in O(r) and wp in O(rp), r, rp >= 1, of Shiozaki and Chen (arXiv:2412.18796, Sec. II C), as a matrix in the r + rp gamma matrices of PinLift: u(w) is the lift of PinLift written in the gamma matrices 1, ..., r, with the reflection gamma_1, and u'(wp) is the same in the gamma matrices r + 1, ..., r + rp, with the reflection gamma_(r+1). The two factors commute up to the sign (-1)^(s sp), with s = (1 - Det[w]) / 2 and sp = (1 - Det[wp]) / 2. It is PinLift of the direct sum up to a sign, and it is defined also for Det[wp] = -1, where PinLift of the block-diagonal matrix is not (after the reflection is taken out, that matrix has the eigenvalue -1).";

LiftedFlux::usage = "LiftedFlux[lifts, {L1, ..., Ld}] gives the 2-cochain z with values 0 and 1 of link variables that are already lifted, as a PeriodicCochain: lifts is an association from {x, mu} to a unitary matrix (an element of SU(2), Spin(r) or Pin+(r)), and z is 0 or 1 when the trace of the product u1 u2 u3^-1 u4^-1 around the plaquette is positive or negative. It gives $Failed if the trace vanishes on some plaquette, as it does for elements of Pin+(r) when the number of reflections around the plaquette is odd. LiftedFlux[Map[PinLift, links], dims] is the second part of StiefelWhitneyFlux[links, dims]. Multiplying the lifts by signs (-1)^eta changes z by the coboundary of eta mod 2. For the lifts WhitneySumLift[w1, w2] of two fields with the cochains {s1, z1} and {s2, z2} of StiefelWhitneyFlux, z is z1 + z2 + Cup[s2, s1] mod 2 on every plaquette: the Whitney sum formula of arXiv:2412.18796, Eq. (23), on the cubic lattice. With the two fields in the other order it is z1 + z2 + Cup[s1, s2], and the two differ by the coboundary of HigherCup[1][s1, s2] mod 2.";

SimplexLiftedFlux::usage = "SimplexLiftedFlux[lifts] gives the 2-cochain z with values 0 and 1 of lifted variables on the edges of a simplicial complex with ordered vertices, as a cochain Cochain[2, f] that SimplexValue evaluates on a triangle {v0, v1, v2}, v0 < v1 < v2: lifts is an association from the edges {i, j}, i < j, to unitary matrices, and z is 0 or 1 when the trace of u01 u12 u02^-1 is positive or negative (Eqs. (14), (15) of arXiv:2412.18796). The value is Indeterminate where an edge is missing or the trace vanishes. With the lifts WhitneySumLift[w1, w2] of two fields, z is z1 + z2 + Cup[s2, s1] mod 2 on every triangle (Eq. (23)). On a plaquette of the cubic lattice with the corners 0, 1, 2, 3 = x, x + mu, x + nu, x + mu + nu, cut by the diagonal 03 with + or - the product of the lifts of 01 and 13 on it, the z of LiftedFlux is z on {0, 1, 3} plus z on {0, 2, 3} mod 2.";

SimplexStiefelWhitneyFlux::usage = "SimplexStiefelWhitneyFlux[links] gives the two cochains {s, z} of the first and second Stiefel-Whitney classes of Shiozaki and Chen (arXiv:2412.18796, Eqs. (5) and (13)-(15)) for an O(r) gauge field on a simplicial complex with ordered vertices (a branching structure): links is an association from the edges {i, j}, i < j, to orthogonal matrices, s is 0 or 1 on an edge when the determinant is 1 or -1, and z = SimplexLiftedFlux[Map[PinLift, links]]. Both are evaluated with SimplexValue. Because PinLift of the transpose is the inverse, z does not depend on the order of the vertices: after renaming the vertices, with the transpose on the edges whose order is reversed, z has the same value on the image of every triangle. The 2-cochain of the lifts WhitneySumLift does depend on it: it changes by the sum of s1 s2 over the reversed edges of the triangle mod 2.";

OccupiedFrame::usage = "OccupiedFrame[h, r] gives, for a real symmetric matrix h, the N x r matrix whose columns are orthonormal eigenvectors of the r lowest eigenvalues (the frame of the occupied bands of Sec. III of arXiv:2412.18796). The choice of the eigenvectors is that of Eigensystem; any other choice differs by an O(r) matrix from the right. OccupiedFrame[h, r, trial] gives the frame of the same space fixed by the N x r matrix trial: phi . p with p the orthogonal polar factor of Transpose[phi] . trial, which is P . trial . (Transpose[trial] . P . trial)^(-1/2) with the projector P and does not depend on the choice of the eigenvectors. The result is $Failed when h is not real symmetric, when there is no gap between the r-th and the (r+1)-th eigenvalue, or when Transpose[phi] . trial is singular.";

OverlapLink::usage = "OverlapLink[phi1, phi2] gives the orthogonal matrix u . Transpose[v] of the singular value decomposition u . s . Transpose[v] of the overlap Transpose[phi1] . phi2 of two frames (Eq. (4) of arXiv:2412.18796). It is the element w of O(r) with the largest Tr[Transpose[w] . overlap], and Transpose[w] . overlap is symmetric and positive. For complex frames the conjugate transposes are taken and the result is unitary. The result is $Failed when the overlap is singular.";

BandLinks::usage = "BandLinks[h, r, dims] gives the O(r) lattice gauge field of the r lowest bands of a band model on the mesh k = 2 Pi x / dims of the Brillouin zone torus, as an association from {x, mu} to OverlapLink of the frames at x and x + mu: h[k] is the real symmetric Hamiltonian at the momentum k (a list), and the frames are OccupiedFrame[h[k], r, trial] with one fixed matrix trial, so that the links do not depend on the choice of the eigenvectors. BandLinks[h, r, dims, trial] takes the trial vectors trial[x] at the site x; a change of trial is a gauge transformation. StiefelWhitneyFlux[BandLinks[h, r, dims], dims] gives the cochains s and z of the bands, and the sum of z over the plaquettes of a two-dimensional mesh mod 2 is the second Stiefel-Whitney number (Sec. III of arXiv:2412.18796). The result is $Failed when a frame or a link cannot be made: a closed gap, or frames at neighboring points that are orthogonal in some direction (a mesh that is too coarse).";

SU2PlaquetteInterpolation::usage = "SU2PlaquetteInterpolation[u, y] gives the element g_+(u, y) = u^y of SU(2) on the geodesic from 1 to u, for a 2 x 2 matrix u in SU(2) and 0 <= y <= 1: Exp[I y t (n . sigma)] for u = Exp[I t (n . sigma)] with 0 <= t < Pi and a unit vector n. It is the holonomy around the part of a plaquette up to the height y, when the holonomy u around the plaquette is interpolated into the plaquette in the first way of Zhang and Chen (arXiv:2411.07195, Eq. (23)). SU2PlaquetteInterpolation[u, y, {k1, k2, k3}] gives g_-(u, y; k) of the second way (Eq. (24)): Exp[2 Pi I y (k . sigma)] for y <= 1/2, from 1 to -1 in the direction of the unit vector k, and Exp[I (Pi - (2 y - 1) (Pi - t)) (n . sigma)] for y >= 1/2, from -1 to u. SU2PlaquetteInterpolation[u, y, x] with a number 0 <= x <= 1 gives the path of Eq. (41) between the two, which is g_- with k = n for x = 0 and g_+ for x = 1. Each of the three is 1 at y = 0 and u at y = 1, and w . g(u, y; k) . w^-1 is g of w . u . w^-1 and of the vector of w . (k . sigma) . w^-1. The result is $Failed where the path is not defined: for u = -1 in the first way, for u = 1 and y > 1/2 in the second way, and on the path between them for u = -1 and, unless x = 1, for u = 1.";

SU2DirectionInterpolation::usage = "SU2DirectionInterpolation[y, t1, t2] gives the unit vector r(y; t1, t2) of Zhang and Chen (arXiv:2411.07195, Eqs. (36), (37)) for two unit vectors t1 and t2 and 0 <= y <= 1: the direction of the vector part of (Exp[I (t2 . sigma)] . Exp[-I (t1 . sigma)])^y . Exp[I (t1 . sigma)]. It is t1 at y = 0 and t2 at y = 1, it stays on the arc of the great circle between t1 and t2 and is the middle of the arc at y = 1/2, and it turns with t1 and t2 (Eq. (38)). Its angle from t1 is not y times the angle between t1 and t2: at y = 1/4 it is 0.2137 of the angle for an angle of 2, and 0.0426 of the angle for an angle of 3. The result is $Failed for t2 = -t1 at y = 1/2.";

SU2CubeHolonomy::usage = "SU2CubeHolonomy[links, directions, {L1, ..., Ld}, {x, {a, b, c}}, y] gives the holonomy u_c(y) of Zhang and Chen (arXiv:2411.07195, Eq. (28)) of an SU(2) lattice gauge field on the periodic lattice, as a 2 x 2 matrix: the loop from x around the section of the cube {x, {a, b, c}}, a < b < c, at the height 0 <= y <= 1 in the direction c, in the order x -> + y c -> + a -> + b -> - a -> - b -> - y c. links is an association from {x, mu} to the Wilson line from x + mu to x, which a gauge transformation w changes to w(x) . u . w(x + mu)^-1. The holonomy around the plaquette {m, {a, b}}, a < b, is that of the loop m -> + a -> + b -> - a -> - b. directions is an association from {m, {a, b}} to a unit vector k for the plaquettes that are interpolated in the second way of SU2PlaquetteInterpolation; the other plaquettes are interpolated in the first way. u_c(y) is the product of the links of the cube and of SU2PlaquetteInterpolation at the height y of the four plaquettes of the cube that contain the direction c. It is the holonomy around the bottom plaquette {x, {a, b}} at y = 0, and that around the top plaquette {x + c, {a, b}} carried to x along the link at y = 1. A gauge transformation changes it to w(x) . u_c(y) . w(x)^-1 when the vectors change as k . sigma -> w(m) . (k . sigma) . w(m)^-1. The result is $Failed where an interpolation is not defined.";

SU2CubeInterpolation::usage = "SU2CubeInterpolation[links, directions, dims, {x, {a, b, c}}, {yb, yc}] gives the element h(u_c(yc), yb, yc) of SU(2) of Zhang and Chen (arXiv:2411.07195, Eqs. (34), (35), (39), (43)), with links and directions as in SU2CubeHolonomy: the holonomy of the loop x -> + yc c -> + a -> + yb b -> - a -> - yb b -> - yc c in the cube, which interpolates SU2CubeHolonomy at the height yc into the section of the cube. Which of the four functions h is taken follows from directions on the bottom plaquette {x, {a, b}} and on the top plaquette {x + c, {a, b}}. With the first way on both it is SU2PlaquetteInterpolation[u_c(yc), yb]. With the second way on both it is the second way for u_c(yc), with the vector SU2DirectionInterpolation at yc between the vector of the bottom and the vector of the top carried to x. With the second way on the bottom only, the vector turns from that of the bottom to the axis of u_c(1/2) for yc <= 1/2, and the path of Eq. (41) goes over to the first way for yc >= 1/2; with the second way on the top only it is the same in the other order. h is 1 at yb = 0 and u_c(yc) at yb = 1 (Eq. (29)), SU2PlaquetteInterpolation of the bottom plaquette at yc = 0 (Eq. (30)), and that of the top plaquette carried to x at yc = 1 (Eq. (31)); a gauge transformation changes it to w(x) . h . w(x)^-1 (Eq. (33)). Where it is defined it is continuous, with kinks at yb = 1/2 and at yc = 1/2. The result is $Failed where an interpolation is not defined.";

SU2CubeLine::usage = "SU2CubeLine[links, directions, dims, {x, {a, b, c}}, nu, {yb, yc}] gives the Wilson line R from x + nu to x in the cube {x, {a, b, c}} of Zhang and Chen (arXiv:2411.07195, Eqs. (45), (46)), for nu one of a, b, c and links and directions as in SU2CubeHolonomy. For nu = c it is the link. For nu = b it is the line x + b -> + yc c -> - b -> - yc c: SU2PlaquetteInterpolation of the plaquette {x, {b, c}} at the height yc, times the link. For nu = a it is the line x + a -> + yc c -> + yb b -> - a -> - yb b -> - yc c: SU2CubeInterpolation, times SU2PlaquetteInterpolation of the plaquette {x, {a, c}} at the height yc, times the link. A gauge transformation changes R to w(x) . R . w(x + nu)^-1 (Eq. (52)).";

SU2HypercubeLine::usage = "SU2HypercubeLine[links, directions, dims, {x, {d1, d2, d3, d4}}, {mu, s}, {y1, y2}] gives the Wilson line T from x + d1 to x of Zhang and Chen (arXiv:2411.07195, Eqs. (47), (48)) for a point on the boundary of the cube {x + d1, {d2, d3, d4}} of the hypercube {x, {d1, d2, d3, d4}}, d1 < d2 < d3 < d4, with links and directions as in SU2CubeHolonomy. The point is on the face where the coordinate in the direction mu, one of d2, d3, d4, is that of x for s = 0 and that of x + mu for s = 1, and y1, y2 are its coordinates from x in the two other directions, in increasing order of the directions. The line goes from x + d1 in the directions d4, d3, d2 to the point, then by - d1, and back in the directions d2, d3, d4 to x. For s = 0 it is SU2CubeLine with nu = d1 in the cube at x without the direction mu. For s = 1 it is the product of SU2CubeLine with nu = mu in the cube {x, {d2, d3, d4}}, of SU2CubeLine with nu = d1 in the cube at x + mu without the direction mu, and of the inverse of SU2CubeLine with nu = mu in the cube {x + d1, {d2, d3, d4}}. Where the interpolations are defined, the values on two faces agree on the edge where the faces meet, and T is a continuous map from the boundary of the cube, a sphere, to SU(2). The saddle point of the Chern-Simons phase of the hypercube (Eq. (49)) is made of the volume that this sphere encloses and of a term on three plaquettes; they are not computed here. A gauge transformation changes T to w(x) . T . w(x + d1)^-1.";

SU2SaddleTerms::usage = "SU2SaddleTerms[links, directions, dims, {x, {d1, d2, d3, d4}}, n] gives the two terms {w, p} of the saddle point of the Chern-Simons phase around the hypercube of Zhang and Chen (arXiv:2411.07195, Eq. (49)), computed on a grid of n intervals in every direction (n even), with links and directions as in SU2CubeHolonomy. w is the Wess-Zumino-Witten term of the line T of SU2HypercubeLine: -1/Pi times the volume of the unit 3-sphere SU(2) that the image of the boundary of the cube {x + d1, {d2, d3, d4}} under T encloses, so that all of SU(2) gives 2 Pi; it is defined up to multiples of 2 Pi. It is computed as a sum over two triangles in every cell of the grid on the six faces, from the angle and the axis of T times the inverse of the normalized sum of T over the grid. p is the term on the two faces of that cube where the coordinate in the direction d2 or d3 is that of x + d2 or x + d3 (the face in the direction d4 gives nothing): the integral of the trace of products of the three lines SU2CubeLine, whose product is T there, and of their derivatives; it is computed from the means and the differences over the cells of the grid. Each term is unchanged by a gauge transformation, also at a fixed n. The error of both falls as 1/n^2 when the lines have no sharp features; it falls more slowly when an interpolation comes close to a place where it is not defined, and it is larger on faces with plaquettes interpolated in the second way, where the lines turn by half a circle over half of the interval (see SU2SaddleGrid and SU2SaddleExtrapolation). SU2SaddleTerms[links, directions, dims, {x, {d1, d2, d3, d4}}, {g2, g3, g4}] uses, in place of the n equal intervals, the lists of coordinates g2, g3, g4 in the directions d2, d3, d4, each on all faces that contain its direction: a list goes from 0 to 1, increases, and contains 1/2, where the interpolations have kinks. For links Exp[I a sigma_3] with constant plaquette angles f_ab, w is 0 and p goes to (f_12 f_34 - f_13 f_24 + f_14 f_23) / Pi. The result is $Failed where an interpolation is not defined.";

SU2SaddlePhase::usage = "SU2SaddlePhase[links, directions, dims, {x, {d1, d2, d3, d4}}, n] gives the saddle point of the Chern-Simons phase around the hypercube of Zhang and Chen (arXiv:2411.07195, Eq. (49)) mod 2 Pi, a number in the interval (-Pi, Pi]: the sum of the two terms of SU2SaddleTerms on the grid of n intervals. For a smooth field A on a small hypercube, with the link P Exp[I Integral A] for the line from x + mu to x, it goes to 1/(4 Pi) times the integral of Tr[F ^ F], F = dA - I A ^ A, which is 2 Pi times the instanton density. Its sum over the hypercubes of a periodic lattice goes to 0 mod 2 Pi as n grows (Eq. (53)): with equal intervals this was seen for fields with link angles up to 1.6 and all plaquettes interpolated in the first way; for rougher fields and with plaquettes interpolated in the second way it was seen with SU2SaddleExtrapolation. The last argument can also be three lists of coordinates, as in SU2SaddleTerms. The directions d1 < d2 < d3 < d4 play the directions 1, 2, 3, 4 of the paper. The same formula for the field with its axes relabelled or reflected gives, times the determinant of the relabelling, in general another number, also for abelian links; the two differ by terms of the boundary cubes of the hypercube, and their sums over a periodic lattice agree mod 2 Pi.";

SU2SaddleGrid::usage = "SU2SaddleGrid[links, directions, dims, {x, {d1, d2, d3, d4}}, n] gives three lists {g2, g3, g4} of n + 1 coordinates from 0 to 1 in the directions d2, d3, d4 that follow the field in the hypercube, for SU2SaddleTerms and SU2SaddleExtrapolation (n even). It starts from the n equal intervals and repeats two times: on the present lists, the monitor of an interval of a direction is the largest distance (the Frobenius norm of the difference of the matrices) between the values at its two ends, of the line T of SU2HypercubeLine on the faces of the cube {x + d1, {d2, d3, d4}} that contain the direction and of the three lines of SU2CubeLine whose product is T on the upper ones, over the other coordinate; the weight of an interval is its monitor plus its length times the sum of the monitors; the new points cut the summed weights into equal parts, with n/2 intervals below 1/2 and n/2 above, so that 1/2 stays in the list. SU2SaddleGrid[links, directions, dims, {x, {d1, d2, d3, d4}}, n, r] repeats r times; r = 0 gives the equal intervals. The lists do not change under a gauge transformation. For links Exp[I a sigma_3] with constant plaquette angles they are the equal intervals. The result is $Failed where an interpolation is not defined.";

SU2SaddleExtrapolation::usage = "SU2SaddleExtrapolation[links, directions, dims, {x, {d1, d2, d3, d4}}, n] gives {{w1, p1}, {w2, p2}, {w, p}}: the two terms of SU2SaddleTerms on the lists of SU2SaddleGrid with n intervals, the two terms on those lists with the middle of every interval added (2 n intervals), and the extrapolation w = w2 + (w2 - w1) / 3, with w2 - w1 taken in (-Pi, Pi], and p = p2 + (p2 - p1) / 3. The sums of SU2SaddleTerms are of the second order: cutting every interval in two divides the leading error by 4, on any lists, and the extrapolation removes that order. SU2SaddleExtrapolation[links, directions, dims, {x, {d1, d2, d3, d4}}, {g2, g3, g4}] starts from the given lists. w + p is the saddle point of SU2SaddlePhase up to a multiple of 2 Pi. The difference of {w, p} from {w2, p2} shows how far the sums are from their limit; the extrapolation means something only when {w1, p1} and {w2, p2} are already close, which needs more intervals when plaquettes are interpolated in the second way. The sum of w + p over the 16 hypercubes of a periodic lattice 2^4 was within 0.011 of 0 mod 2 Pi from n = 32 for the six fields that were tried, four with plaquettes interpolated in the second way and two with link angles up to 2.0 and 2.4 in the first way, and within 0.0012 from n = 64 for the two slowest of them (Eq. (53)). The result is $Failed where an interpolation is not defined.";

SU2SaddleCharge::usage = "SU2SaddleCharge[links, directions, dims, n] gives the charge at the saddle point of Zhang and Chen (arXiv:2411.07195) of an SU(2) field on the periodic lattice with the four dimensions dims: the sum over all hypercubes {x, {1, 2, 3, 4}} of SU2SaddlePhase[links, directions, dims, {x, {1, 2, 3, 4}}, n] / (2 Pi). In the path integral of the paper a hypercube has q = (d alpha) / (2 Pi) + s with an integer s, and the charge is the sum of q over the hypercubes (Eqs. (7), (8)); at the saddle point alpha is the saddle point of every cube and s makes |q| smallest, so that q is the phase of Eq. (49) in (-Pi, Pi] over 2 Pi. The result is a real number, not rounded; it goes to an integer as n grows (Eq. (53)). n can also be three lists of coordinates, as in SU2SaddleTerms. SU2SaddleCharge[links, directions, dims, n, True] uses the extrapolation of SU2SaddleExtrapolation in every hypercube. For constant abelian flux with the numbers n12 and n34 of flux quanta in the planes 12 and 34 it goes to 2 n12 n34. For the instanton in the singular gauge cut to a lattice 4^4, with the centre at the centre of a hypercube and the size 1.2, it is 1.003 with n = 8, and -1.003 for the anti-instanton; with the sizes 0.3 and 0.7 it is 0.00002 and 0.002, because the hypercube around the centre then has |q| > 1/2 before s is chosen. The paper says that the construction of Luescher is this saddle point for fields with plaquettes near 1; that was not compared. The result is $Failed where an interpolation is not defined, and when dims has not four dimensions.";

SU2InstantonLinks::usage = "SU2InstantonLinks[dims, centre, rho] gives the links of the instanton of Belavin, Polyakov, Schwarz and Tyupkin with the size rho and the centre centre (four real numbers, in units of the lattice spacing) on the periodic lattice with the four dimensions dims, as an association from {x, mu} to 2 x 2 matrices, the form that SU2SaddleTerms and SU2SaddleCharge take. The field is in the singular gauge, A_mu = etabar_{a mu nu} y_nu sigma_a rho^2 / (y^2 (y^2 + rho^2)) with y = x - centre, without images: it is cut at the boundary of the lattice. The link {x, mu}, the line from x + mu to x, is Exp[-I Theta n . sigma] with n the unit vector along etabar_{a mu nu} y_nu, b the length of that vector, r^2 = b^2 + rho^2 and Theta = ArcTan[u / b] - (b / r) ArcTan[u / r] between u = y_mu and y_mu + 1. On the axis through the centre (b = 0) the limit is taken: the link is -1 when it holds the centre in its inside and 1 otherwise; with the centre on a site the eight links at that site are 1, and the field is not continuous in the centre there. SU2InstantonLinks[dims, centre, rho, -1] gives the anti-instanton (eta in place of etabar). With F = dA - i A ^ A the density (1 / (8 Pi^2)) tr(F ^ F) of the instanton has the integral +1. The charge at the saddle point of Zhang and Chen (SU2SaddleCharge, all plaquettes interpolated in the first way) of this field is 1 for large rho and jumps to 0 as rho falls: with the centre at the centre of a hypercube at rho = 0.908, where the phase of that hypercube passes Pi; at the centre of a cube at 0.755, where the loop of the cube at half its height passes -1; at the centre of a plaquette at 0.558, where the plaquette passes -1. With the centre at the centre of a link it stays 1 (down to rho = 0.05), and with the centre on a site it is 0 for every rho that was tried (reference/su2instanton_reference.py). The result is $Failed when dims has not four dimensions, centre has not four real numbers, rho is not a positive number, or the last argument is not 1 or -1.";

Begin["`Private`"];

(* SO(3) lattice gauge fields: the lift to SU(2) and the Z_2 2-cochain
   (checked in reference/so3flux_reference.py) *)
SO3SpinLift[r_?MatrixQ] /; Dimensions[r] === {3, 3} :=
  With[{a = Sqrt[1 + Tr[r]] / 2},
    With[{
        b = (r[[3, 2]] - r[[2, 3]]) / (4 * a),
        c = (r[[1, 3]] - r[[3, 1]]) / (4 * a),
        d = (r[[2, 1]] - r[[1, 2]]) / (4 * a)
      },
      {{a - I * d, -c - I * b}, {c - I * b, a + I * d}}
    ]
  ];

SO3CenterFlux[links_Association, dims : {__Integer?Positive}] :=
  If[
    Length[links] =!= Length[dims] * Apply[Times, dims] ||
      !AllTrue[Keys[links], Function[key, MatchQ[key, {{__Integer}, _Integer}]]],
    $Failed,
    With[{lifts = Map[SO3SpinLift, links], n = Length[dims]},
      PeriodicCochain[2, dims,
        Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[dirs,
                    With[{
                        loop = Lookup[lifts, Key[{x, dirs[[1]]}]] .
                          Lookup[lifts, Key[{Mod[x + UnitVector[n, dirs[[1]]], dims], dirs[[2]]}]] .
                          ConjugateTranspose[Lookup[lifts, Key[{Mod[x + UnitVector[n, dirs[[2]]], dims], dirs[[1]]}]]] .
                          ConjugateTranspose[Lookup[lifts, Key[{x, dirs[[2]]}]]]
                      },
                      {x, dirs} -> If[Re[Tr[loop]] < 0, 1, 0]
                    ]
                  ],
                  Subsets[Range[n], {2}]
                ]
              ],
              Tuples[Map[Function[len, Range[0, len - 1]], dims]]
            ]
          ]
        ]
      ]
    ]
  ];

(* PSU(n) lattice gauge fields (checked in reference/sunflux_reference.py):
   the sector of a trace, and the lift whose trace is in the sector of 1 *)
cfSector[value_, n_] := Round[n * Arg[value] / (2 Pi)];

cfLift[u_, n_] :=
  With[{v = u / Det[u]^(1 / n)},
    v * Exp[-2 Pi * I * cfSector[Tr[v], n] / n]
  ];

SUNCenterFlux[links_Association, n_Integer /; n >= 2, dims : {__Integer?Positive}] :=
  If[
    Length[links] =!= Length[dims] * Apply[Times, dims] ||
      !AllTrue[Keys[links], Function[key, MatchQ[key, {{__Integer}, _Integer}]]] ||
      !AllTrue[Values[links], Function[u, MatrixQ[u] && Dimensions[u] === {n, n}]],
    $Failed,
    With[{lifts = Map[Function[u, cfLift[N[u], n]], links], d = Length[dims]},
      PeriodicCochain[2, dims,
        Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[dirs,
                    With[{
                        loop = Lookup[lifts, Key[{x, dirs[[1]]}]] .
                          Lookup[lifts, Key[{Mod[x + UnitVector[d, dirs[[1]]], dims], dirs[[2]]}]] .
                          ConjugateTranspose[Lookup[lifts, Key[{Mod[x + UnitVector[d, dirs[[2]]], dims], dirs[[1]]}]]] .
                          ConjugateTranspose[Lookup[lifts, Key[{x, dirs[[2]]}]]]
                      },
                      {x, dirs} -> Mod[cfSector[Tr[loop], n], n]
                    ]
                  ],
                  Subsets[Range[d], {2}]
                ]
              ],
              Tuples[Map[Function[len, Range[0, len - 1]], dims]]
            ]
          ]
        ]
      ]
    ]
  ];

(* O(r) lattice gauge fields: the lift to Pin+(r) and the two
   Stiefel-Whitney cochains (checked in reference/pinflux_reference.py) *)
pinGammas[r_Integer] :=
  With[{
      k = Quotient[r, 2],
      px = {{0, 1}, {1, 0}}, py = {{0, -I}, {I, 0}}, pz = {{1, 0}, {0, -1}}, one = {{1, 0}, {0, 1}}
    },
    Join[
      Flatten[
        Table[
          Map[
            Function[mid,
              Apply[KroneckerProduct, Join[{{{1}}}, Table[Which[t < a, pz, t == a, mid, True, one], {t, 1, k}]]]
            ],
            {px, py}
          ],
          {a, 1, k}
        ],
        1
      ],
      If[OddQ[r], {Apply[KroneckerProduct, Join[{{{1}}}, Table[pz, {t, 1, k}]]]}, {}]
    ]
  ];

(* the element of Spin(r) over q in SO(r) with positive trace: the
   normalized sum over the subsets of gamma'_I gamma_I^-1 *)
pinSpinLift[q_] :=
  With[{r = Length[q], g = pinGammas[Length[q]]},
    With[{dim = Length[First[g]], gp = Table[Sum[g[[j]] * q[[j, i]], {j, 1, r}], {i, 1, r}]},
      With[{
          total = Total[
            Map[
              Function[sub,
                Apply[Dot, Join[{IdentityMatrix[dim]}, gp[[sub]]]] .
                  Apply[Dot, Join[{IdentityMatrix[dim]}, g[[Reverse[sub]]]]]
              ],
              Subsets[Range[r]]
            ]
          ]
        },
        total / Sqrt[Total[Flatten[Abs[total]^2]] / dim]
      ]
    ]
  ];

PinLift[w_?MatrixQ] /; Length[w] >= 2 && Dimensions[w] === {Length[w], Length[w]} :=
  If[Det[w] > 0,
    pinSpinLift[w],
    pinSpinLift[w . DiagonalMatrix[Join[{-1}, ConstantArray[1, Length[w] - 1]]]] . First[pinGammas[Length[w]]]
  ];

StiefelWhitneyFlux[links_Association, dims : {__Integer?Positive}] :=
  If[
    Length[links] =!= Length[dims] * Apply[Times, dims] ||
      !AllTrue[Keys[links], Function[key, MatchQ[key, {{__Integer}, _Integer}]]] ||
      !AllTrue[Values[links], Function[w, MatrixQ[w] && Length[w] >= 2 && Dimensions[w] === {Length[w], Length[w]}]],
    $Failed,
    With[{
        lifts = Map[PinLift, links],
        signs = Map[Function[w, If[Det[w] > 0, 0, 1]], links],
        d = Length[dims]
      },
      With[{
          faces = Flatten[
            Map[
              Function[x,
                Map[
                  Function[dirs,
                    With[{
                        a = {x, dirs[[1]]},
                        b = {Mod[x + UnitVector[d, dirs[[1]]], dims], dirs[[2]]},
                        c = {Mod[x + UnitVector[d, dirs[[2]]], dims], dirs[[1]]},
                        e = {x, dirs[[2]]}
                      },
                      {x, dirs} -> If[
                        OddQ[Total[Map[Function[key, Lookup[signs, Key[key]]], {a, b, c, e}]]],
                        $Failed,
                        If[
                          Re[
                            Tr[
                              Lookup[lifts, Key[a]] . Lookup[lifts, Key[b]] .
                                ConjugateTranspose[Lookup[lifts, Key[c]]] . ConjugateTranspose[Lookup[lifts, Key[e]]]
                            ]
                          ] < 0,
                          1,
                          0
                        ]
                      ]
                    ]
                  ],
                  Subsets[Range[d], {2}]
                ]
              ],
              Tuples[Map[Function[len, Range[0, len - 1]], dims]]
            ]
          ]
        },
        If[MemberQ[Map[Last, faces], $Failed],
          $Failed,
          {
            PeriodicCochain[1, dims,
              Association[KeyValueMap[Function[{key, v}, {key[[1]], {key[[2]]}} -> v], signs]]
            ],
            PeriodicCochain[2, dims, Association[faces]]
          }
        ]
      ]
    ]
  ];

(* the Z_n monopoles, the bound on the plaquettes under which an O(r) field
   has none, and the cochain (coboundary of Z) / n
   (checked in reference/swmonopole_reference.py) *)
naLinksQ[links_, dims_] :=
  Length[links] === Length[dims] * Apply[Times, dims] &&
    AllTrue[Keys[links], Function[key, MatchQ[key, {{__Integer}, _Integer}]]] &&
    AllTrue[Values[links], Function[w, MatrixQ[w] && Length[w] >= 2 && Dimensions[w] === {Length[w], Length[w]}]];

(* 2 ArcSin[Sqrt[r - Tr[W]] / 2] for the holonomy W around every plaquette.
   For an orthogonal W, r - Tr[W] is half of the squared norm of W - 1, and
   that form does not lose digits when W is close to 1 *)
naAngles[links_, dims_] :=
  With[{d = Length[dims]},
    Association[
      Flatten[
        Map[
          Function[x,
            Map[
              Function[dirs,
                With[{
                    loop = Lookup[links, Key[{x, dirs[[1]]}]] .
                      Lookup[links, Key[{Mod[x + UnitVector[d, dirs[[1]]], dims], dirs[[2]]}]] .
                      Transpose[Lookup[links, Key[{Mod[x + UnitVector[d, dirs[[2]]], dims], dirs[[1]]}]]] .
                      Transpose[Lookup[links, Key[{x, dirs[[2]]}]]]
                  },
                  {x, dirs} -> 2 * ArcSin[
                    Min[1., Sqrt[Total[Flatten[Abs[N[loop - IdentityMatrix[Length[loop]]]]^2]] / 8]]
                  ]
                ]
              ],
              Subsets[Range[d], {2}]
            ]
          ],
          Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        ]
      ]
    ]
  ];

PlaquetteAngle[links_Association, dims : {__Integer?Positive}] :=
  If[naLinksQ[links, dims], PeriodicCochain[2, dims, naAngles[links, dims]], $Failed];

StiefelWhitneyAdmissibleQ[links_Association, dims : {__Integer?Positive}] :=
  StiefelWhitneyAdmissibleQ[links, dims, Pi / 3];

StiefelWhitneyAdmissibleQ[links_Association, dims : {__Integer?Positive}, bound_] :=
  If[naLinksQ[links, dims], Max[Values[naAngles[links, dims]]] < bound, $Failed];

CenterMonopoles[z_?CochainQ, n_Integer /; n >= 2, dims : {__Integer?Positive}] :=
  If[CochainDegree[z] =!= 2,
    $Failed,
    Select[
      Map[
        Function[cell,
          {cell[[1]], cell[[2]]} -> Mod[CochainValue[Coboundary[z], cell[[1]], cell[[2]]], n]
        ],
        LCells[dims, 3]
      ],
      Function[rule, Last[rule] =!= 0]
    ]
  ];

CenterMonopoles[_, _, _] := $Failed;

(* Z is the cochain with the values 0, ..., n - 1 that equals z mod n *)
BocksteinCochain[z_?CochainQ, n_Integer /; n >= 2, dims : {__Integer?Positive}] :=
  With[{p = CochainDegree[z]},
    If[!IntegerQ[p],
      $Failed,
      With[{lift = Cochain[p, Function[{pt, sub}, Mod[CochainValue[z, pt, sub], n]]]},
        With[{
            values = Map[
              Function[cell,
                {cell[[1]], cell[[2]]} -> CochainValue[Coboundary[lift], cell[[1]], cell[[2]]] / n
              ],
              LCells[dims, p + 1]
            ]
          },
          If[AllTrue[values, Function[rule, IntegerQ[Last[rule]]]],
            PeriodicCochain[p + 1, dims, Association[values]],
            $Failed
          ]
        ]
      ]
    ]
  ];

BocksteinCochain[_, _, _] := $Failed;

(* the lift of a direct sum of Shiozaki and Chen (Sec. II C), and the
   2-cochain of link variables that are already lifted
   (checked in reference/whitney_reference.py) *)

(* the element with positive trace over q in SO(r), written in the gamma
   matrices g, a list of r of them: pinSpinLift with other gamma matrices *)
pinSpinLiftIn[q_, g_] :=
  With[{r = Length[q], dim = Length[First[g]]},
    With[{gp = Table[Sum[g[[j]] * q[[j, i]], {j, 1, r}], {i, 1, r}]},
      With[{
          total = Total[
            Map[
              Function[sub,
                Apply[Dot, Join[{IdentityMatrix[dim]}, gp[[sub]]]] .
                  Apply[Dot, Join[{IdentityMatrix[dim]}, g[[Reverse[sub]]]]]
              ],
              Subsets[Range[r]]
            ]
          ]
        },
        total / Sqrt[Total[Flatten[Abs[total]^2]] / dim]
      ]
    ]
  ];

(* the lift of w in O(r) in the gamma matrices g, with the reflection g[[1]] *)
pinLiftIn[w_, g_] :=
  If[Det[w] > 0,
    pinSpinLiftIn[w, g],
    pinSpinLiftIn[w . DiagonalMatrix[Join[{-1}, ConstantArray[1, Length[w] - 1]]], g] . First[g]
  ];

WhitneySumLift[w_?MatrixQ, wp_?MatrixQ] /;
    Dimensions[w] === {Length[w], Length[w]} && Dimensions[wp] === {Length[wp], Length[wp]} :=
  With[{g = pinGammas[Length[w] + Length[wp]]},
    pinLiftIn[w, Take[g, Length[w]]] . pinLiftIn[wp, Drop[g, Length[w]]]
  ];

LiftedFlux[lifts_Association, dims : {__Integer?Positive}] :=
  If[
    Length[lifts] =!= Length[dims] * Apply[Times, dims] ||
      !AllTrue[Keys[lifts], Function[key, MatchQ[key, {{__Integer}, _Integer}]]] ||
      !AllTrue[Values[lifts], Function[u, MatrixQ[u] && Dimensions[u] === {Length[u], Length[u]}]],
    $Failed,
    With[{d = Length[dims]},
      With[{
          faces = Flatten[
            Map[
              Function[x,
                Map[
                  Function[dirs,
                    With[{
                        loop = Lookup[lifts, Key[{x, dirs[[1]]}]] .
                          Lookup[lifts, Key[{Mod[x + UnitVector[d, dirs[[1]]], dims], dirs[[2]]}]] .
                          ConjugateTranspose[Lookup[lifts, Key[{Mod[x + UnitVector[d, dirs[[2]]], dims], dirs[[1]]}]]] .
                          ConjugateTranspose[Lookup[lifts, Key[{x, dirs[[2]]}]]]
                      },
                      {x, dirs} -> Which[
                        Abs[Re[Tr[loop]]] <= Length[loop] / 10^10, $Failed,
                        Re[Tr[loop]] < 0, 1,
                        True, 0
                      ]
                    ]
                  ],
                  Subsets[Range[d], {2}]
                ]
              ],
              Tuples[Map[Function[len, Range[0, len - 1]], dims]]
            ]
          ]
        },
        If[MemberQ[Map[Last, faces], $Failed], $Failed, PeriodicCochain[2, dims, Association[faces]]]
      ]
    ]
  ];

(* the same cochains on a simplicial complex with ordered vertices
   (checked in reference/simplexflux_reference.py) *)
SimplexLiftedFlux[lifts_Association] :=
  Cochain[2,
    Function[verts,
      With[{
          ua = Lookup[lifts, Key[{verts[[1]], verts[[2]]}]],
          ub = Lookup[lifts, Key[{verts[[2]], verts[[3]]}]],
          uc = Lookup[lifts, Key[{verts[[1]], verts[[3]]}]]
        },
        If[!(MatrixQ[ua] && MatrixQ[ub] && MatrixQ[uc]),
          Indeterminate,
          With[{t = Re[Tr[ua . ub . ConjugateTranspose[uc]]]},
            Which[
              Abs[t] <= Length[ua] / 10^10, Indeterminate,
              t < 0, 1,
              True, 0
            ]
          ]
        ]
      ]
    ]
  ];

SimplexStiefelWhitneyFlux[links_Association] :=
  If[
    !AllTrue[Values[links], Function[m, MatrixQ[m] && Length[m] >= 2 && Dimensions[m] === {Length[m], Length[m]}]],
    $Failed,
    {
      Cochain[1,
        Function[verts,
          With[{link = Lookup[links, Key[{verts[[1]], verts[[2]]}]]},
            If[MatrixQ[link], If[Det[link] > 0, 0, 1], Indeterminate]
          ]
        ]
      ],
      SimplexLiftedFlux[Map[PinLift, links]]
    }
  ];

(* band models: the frames of the lowest eigenvectors and the links between
   them (Sec. III and Eq. (4) of arXiv:2412.18796; checked in
   reference/band_reference.py) *)
naPolar[m_, scale_] :=
  With[{svd = SingularValueDecomposition[m]},
    If[Min[Diagonal[svd[[2]]]] <= scale / 10^10, $Failed, svd[[1]] . ConjugateTranspose[svd[[3]]]]
  ];

naTrial[n_, r_] := Table[Sin[1. + 2.3 * i + 1.3 * j + 2.23 * i * j], {i, 1, n}, {j, 1, r}];

OccupiedFrame[h_?MatrixQ, r_Integer?Positive] /;
    Dimensions[h] === {Length[h], Length[h]} && r < Length[h] && MatrixQ[N[h], Function[t, Head[t] === Real]] :=
  With[{hn = N[h]},
    If[Max[Abs[Flatten[hn - Transpose[hn]]]] > Max[1, Max[Abs[Flatten[hn]]]] / 10^10,
      $Failed,
      With[{es = Eigensystem[(hn + Transpose[hn]) / 2]},
        With[{order = Ordering[es[[1]]]},
          If[es[[1]][[order[[r + 1]]]] - es[[1]][[order[[r]]]] <= Max[1, Max[Abs[es[[1]]]]] / 10^10,
            $Failed,
            Transpose[Orthogonalize[es[[2]][[Take[order, r]]]]]
          ]
        ]
      ]
    ]
  ];

OccupiedFrame[h_, r_, trial_?MatrixQ] /; MatrixQ[N[trial], Function[t, Head[t] === Real]] :=
  With[{phi = OccupiedFrame[h, r]},
    If[!MatrixQ[phi] || Dimensions[trial] =!= Dimensions[phi],
      $Failed,
      With[{p = naPolar[Transpose[phi] . N[trial], Norm[N[trial]]]},
        If[p === $Failed, $Failed, phi . p]
      ]
    ]
  ];

OccupiedFrame[_, _] := $Failed;

OccupiedFrame[_, _, _] := $Failed;

OverlapLink[phi1_?MatrixQ, phi2_?MatrixQ] /;
    Dimensions[phi1] === Dimensions[phi2] && MatrixQ[N[phi1], NumberQ] && MatrixQ[N[phi2], NumberQ] :=
  naPolar[ConjugateTranspose[N[phi1]] . N[phi2], 1];

OverlapLink[_, _] := $Failed;

BandLinks[h_, r_Integer?Positive, dims : {__Integer?Positive}] :=
  With[{origin = h[ConstantArray[0., Length[dims]]]},
    If[!MatrixQ[origin],
      $Failed,
      With[{fixed = naTrial[Length[origin], r]},
        BandLinks[h, r, dims, Function[pt, fixed]]
      ]
    ]
  ];

BandLinks[h_, r_Integer?Positive, dims : {__Integer?Positive}, trial_] :=
  With[{pts = Tuples[Map[Function[len, Range[0, len - 1]], dims]], d = Length[dims]},
    With[{
        frames = Association[
          Map[Function[pt, pt -> OccupiedFrame[h[2. * Pi * pt / dims], r, trial[pt]]], pts]
        ]
      },
      If[!AllTrue[Values[frames], MatrixQ],
        $Failed,
        With[{
            links = Association[
              Flatten[
                Map[
                  Function[pt,
                    Map[
                      Function[mu,
                        {pt, mu} -> OverlapLink[
                          Lookup[frames, Key[pt]],
                          Lookup[frames, Key[Mod[pt + UnitVector[d, mu], dims]]]
                        ]
                      ],
                      Range[d]
                    ]
                  ],
                  pts
                ]
              ]
            ]
          },
          If[AllTrue[Values[links], MatrixQ], links, $Failed]
        ]
      ]
    ]
  ];

(* SU(2) lattice gauge fields: the interpolation of the Wilson loops into the
   plaquettes and the cubes of Zhang and Chen, arXiv:2411.07195, Sec. 3.1,
   and the lines of Eqs. (45)-(48) (checked in
   reference/su2interpolation_reference.py).  An element of SU(2) is
   a0 + I (a . sigma): suVector gives a, suMatrix[t, n] is
   Exp[I t (n . sigma)], and suAngleAxis gives {t, n} with 0 <= t <= Pi,
   where n is None for 1 and -1 *)
suQ[u_] := MatrixQ[u, NumericQ] && Dimensions[u] === {2, 2};

suUnitQ[y_] := Head[N[y]] === Real && 0 <= y <= 1;

suDirectionQ[k_] :=
  VectorQ[N[k], Function[t, Head[t] === Real]] && Length[k] === 3 && Norm[N[k]] > 0;

suNormal[k_] := N[k] / Norm[N[k]];

suVector[u_] := {Im[u[[1, 2]]], Re[u[[1, 2]]], Im[u[[1, 1]]]};

suMatrix[angle_, axis_] :=
  {
    {Cos[angle] + I * Sin[angle] * axis[[3]], Sin[angle] * (axis[[2]] + I * axis[[1]])},
    {Sin[angle] * (-axis[[2]] + I * axis[[1]]), Cos[angle] - I * Sin[angle] * axis[[3]]}
  };

suAngleAxis[u_] :=
  With[{vec = suVector[u]},
    With[{len = Norm[vec]},
      {ArcTan[Re[u[[1, 1]]], len], If[len < 10^-13, None, vec / len]}
    ]
  ];

(* the plaquette: g_+ of Eq. (23), g_- of Eq. (24), the path of Eq. (41) *)
suPlus[u_, y_] :=
  With[{ta = suAngleAxis[u]},
    If[ta[[2]] === None,
      If[Re[u[[1, 1]]] > 0, {{1., 0.}, {0., 1.}}, $Failed],
      suMatrix[y * ta[[1]], ta[[2]]]
    ]
  ];

suMinus[u_, y_, k_] :=
  If[y <= 1 / 2,
    suMatrix[2 * Pi * y, k],
    With[{ta = suAngleAxis[u]},
      If[ta[[2]] === None,
        If[Re[u[[1, 1]]] < 0, {{-1., 0.}, {0., -1.}}, $Failed],
        suMatrix[Pi - (2 * y - 1) * (Pi - ta[[1]]), ta[[2]]]
      ]
    ]
  ];

suBridge[u_, y_, x_] :=
  With[{ta = suAngleAxis[u]},
    If[ta[[2]] === None,
      If[Re[u[[1, 1]]] > 0 && x == 1, {{1., 0.}, {0., 1.}}, $Failed],
      With[{top = Pi - Pi * x + ta[[1]] * x / 2},
        suMatrix[
          If[y <= 1 / 2, top * 2 * y, ta[[1]] + (top - ta[[1]]) * (2 - 2 * y)],
          ta[[2]]
        ]
      ]
    ]
  ];

suMinusAlong[u_, y_, k_] := If[VectorQ[k], suMinus[u, y, k], $Failed];

(* the direction of Eqs. (36), (37); the product of the two exponentials is
   never -1, so its power is defined *)
suDirection[y_, t1_, t2_] :=
  With[{vec = suVector[suPlus[suMatrix[1., t2] . suMatrix[-1., t1], y] . suMatrix[1., t1]]},
    If[Norm[vec] < 10^-13, $Failed, vec / Norm[vec]]
  ];

(* the vector of w (k . sigma) w^-1 *)
suRotate[w_, k_] := suVector[w . suMatrix[Pi / 2, k] . ConjugateTranspose[w]];

SU2PlaquetteInterpolation[u_?suQ, y_?suUnitQ] := suPlus[N[u], N[y]];

SU2PlaquetteInterpolation[u_?suQ, y_?suUnitQ, k_?suDirectionQ] := suMinus[N[u], N[y], suNormal[k]];

SU2PlaquetteInterpolation[u_?suQ, y_?suUnitQ, x_?suUnitQ] := suBridge[N[u], N[y], N[x]];

SU2PlaquetteInterpolation[_, _] := $Failed;

SU2PlaquetteInterpolation[_, _, _] := $Failed;

SU2DirectionInterpolation[y_?suUnitQ, t1_?suDirectionQ, t2_?suDirectionQ] :=
  suDirection[N[y], suNormal[t1], suNormal[t2]];

SU2DirectionInterpolation[_, _, _] := $Failed;

(* the field on the periodic lattice: the links, and the vectors of the
   plaquettes that are interpolated in the second way *)
suFieldQ[links_, vecs_, dims_] :=
  MatchQ[dims, {__Integer?Positive}] && AssociationQ[links] && AssociationQ[vecs] &&
    Length[links] === Length[dims] * Apply[Times, dims] &&
    AllTrue[Keys[links], Function[key, MatchQ[key, {{__Integer}, _Integer}]]] &&
    AllTrue[Values[links], suQ] &&
    AllTrue[Keys[vecs], Function[key, MatchQ[key, {{__Integer}, {_Integer, _Integer}}]]] &&
    AllTrue[Values[vecs], suDirectionQ];

suCellQ[dims_, {n_, cell_}, size_] :=
  VectorQ[n, IntegerQ] && Length[n] === Length[dims] && VectorQ[cell, IntegerQ] &&
    Length[cell] === size && cell === Union[cell] && 1 <= Min[cell] && Max[cell] <= Length[dims];

suCellQ[_, _, _] := False;

suStep[x_, dims_, mu_] := Mod[x + UnitVector[Length[dims], mu], dims];

suLink[links_, dims_, x_, mu_] := Lookup[links, Key[{Mod[x, dims], mu}]];

suDot[factors_] := If[AllTrue[factors, MatrixQ], Apply[Dot, factors], $Failed];

suInverse[u_] := If[MatrixQ[u], ConjugateTranspose[u], $Failed];

(* the holonomy of the plaquette {m, {a, b}}: m -> +a -> +b -> -a -> -b *)
suPlaquette[links_, dims_, m_, a_, b_] :=
  suLink[links, dims, m, b] . suLink[links, dims, suStep[m, dims, b], a] .
    ConjugateTranspose[suLink[links, dims, suStep[m, dims, a], b]] .
    ConjugateTranspose[suLink[links, dims, m, a]];

(* its interpolation up to the height y in the direction b *)
suLoop[links_, vecs_, dims_, m_, a_, b_, y_] :=
  With[{k = Lookup[vecs, Key[{Mod[m, dims], {a, b}}], None]},
    If[k === None,
      suPlus[suPlaquette[links, dims, m, a, b], y],
      suMinus[suPlaquette[links, dims, m, a, b], y, k]
    ]
  ];

(* u_c(y) of Eq. (28) *)
suCubeLoop[links_, vecs_, dims_, n_, {al_, be_, ga_}, y_] :=
  With[{na = suStep[n, dims, al], nb = suStep[n, dims, be]},
    suDot[{
      suLoop[links, vecs, dims, n, be, ga, y],
      suLink[links, dims, n, be],
      suLoop[links, vecs, dims, nb, al, ga, y],
      suLink[links, dims, nb, al],
      ConjugateTranspose[suLink[links, dims, na, be]],
      suInverse[suLoop[links, vecs, dims, na, be, ga, y]],
      ConjugateTranspose[suLink[links, dims, n, al]],
      suInverse[suLoop[links, vecs, dims, n, al, ga, y]]
    }]
  ];

(* h of Eqs. (34), (35), (39), (43): k1 is the vector of the bottom, k2 that
   of the top carried to n *)
suCubePath[links_, vecs_, dims_, n_, {al_, be_, ga_}, yb_, yg_] :=
  With[{
      k1 = Lookup[vecs, Key[{Mod[n, dims], {al, be}}], None],
      k2 = With[{k = Lookup[vecs, Key[{suStep[n, dims, ga], {al, be}}], None]},
        If[k === None, None, suRotate[suLink[links, dims, n, ga], k]]
      ],
      uc = suCubeLoop[links, vecs, dims, n, {al, be, ga}, yg]
    },
    Which[
      !MatrixQ[uc], $Failed,
      k1 === None && k2 === None, suPlus[uc, yb],
      k1 =!= None && k2 =!= None, suMinusAlong[uc, yb, suDirection[yg, k1, k2]],
      True,
      With[{half = suCubeLoop[links, vecs, dims, n, {al, be, ga}, 0.5]},
        With[{axis = If[MatrixQ[half], suAngleAxis[half][[2]], None]},
          Which[
            axis === None, $Failed,
            k1 =!= None && yg <= 1 / 2, suMinusAlong[uc, yb, suDirection[2 * yg, k1, axis]],
            k1 =!= None, suBridge[uc, yb, 2 * yg - 1],
            yg <= 1 / 2, suBridge[uc, yb, 1 - 2 * yg],
            True, suMinusAlong[uc, yb, suDirection[2 * yg - 1, axis, k2]]
          ]
        ]
      ]
    ]
  ];

(* R of Eqs. (45), (46) *)
suCubeLine[links_, vecs_, dims_, n_, {al_, be_, ga_}, nu_, yb_, yg_] :=
  Which[
    nu === ga, suLink[links, dims, n, ga],
    nu === be, suDot[{suLoop[links, vecs, dims, n, be, ga, yg], suLink[links, dims, n, be]}],
    True,
    suDot[{
      suCubePath[links, vecs, dims, n, {al, be, ga}, yb, yg],
      suLoop[links, vecs, dims, n, al, ga, yg],
      suLink[links, dims, n, al]
    }]
  ];

(* T of Eq. (48) on the face {mu, s} of the cube {n + d1, {d2, d3, d4}} *)
suHypercubeLine[links_, vecs_, dims_, n_, cell_, mu_, s_, {y1_, y2_}] :=
  With[{first = First[cell], inner = Rest[cell], rest = DeleteCases[Rest[cell], mu]},
    If[s === 0,
      suCubeLine[links, vecs, dims, n, Prepend[rest, first], first, y1, y2],
      With[{
          coords = Map[
            Function[dir, Which[dir === mu, 1., dir === rest[[1]], y1, True, y2]],
            inner
          ]
        },
        suDot[{
          suCubeLine[links, vecs, dims, n, inner, mu, coords[[2]], coords[[3]]],
          suCubeLine[links, vecs, dims, suStep[n, dims, mu], Prepend[rest, first], first, y1, y2],
          suInverse[
            suCubeLine[links, vecs, dims, suStep[n, dims, first], inner, mu, coords[[2]], coords[[3]]]
          ]
        }]
      ]
    ]
  ];

SU2CubeHolonomy[links_, vecs_, dims_, cell_, y_] /;
    suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 3] && suUnitQ[y] :=
  suCubeLoop[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], N[y]];

SU2CubeHolonomy[_, _, _, _, _] := $Failed;

SU2CubeInterpolation[links_, vecs_, dims_, cell_, {yb_, yg_}] /;
    suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 3] && suUnitQ[yb] && suUnitQ[yg] :=
  suCubePath[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], N[yb], N[yg]];

SU2CubeInterpolation[_, _, _, _, _] := $Failed;

SU2CubeLine[links_, vecs_, dims_, cell_, nu_, {yb_, yg_}] /;
    suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 3] && MemberQ[cell[[2]], nu] &&
      suUnitQ[yb] && suUnitQ[yg] :=
  suCubeLine[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], nu, N[yb], N[yg]];

SU2CubeLine[_, _, _, _, _, _] := $Failed;

SU2HypercubeLine[links_, vecs_, dims_, cell_, {mu_, s : (0 | 1)}, {y1_, y2_}] /;
    suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 4] && MemberQ[Rest[cell[[2]]], mu] &&
      suUnitQ[y1] && suUnitQ[y2] :=
  suHypercubeLine[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], mu, s, {N[y1], N[y2]}];

SU2HypercubeLine[_, _, _, _, _, _] := $Failed;

(* the saddle point of the Chern-Simons phase around a hypercube, Eq. (49) of
   Zhang and Chen (checked in reference/su2saddle_reference.py).  The first
   term is -1/Pi times the volume of the unit 3-sphere that the image of the
   boundary of the cube {n + d1, {d2, d3, d4}} under T encloses.  With
   T . g0^-1 = Cos[t] + I Sin[t] (m . sigma), the volume form is the
   derivative of suVolume[t] times the area form of m, so the volume is the
   sum over the six faces, with the outward orientation, of the integral of
   that 2-form: on a triangle, the mean of suVolume at the vertices times the
   solid angle of the three directions m.  The base point g0 is the
   normalized sum of T over the grid, which changes like T under a gauge
   transformation.  The second term is on the faces in the directions d2
   and d3: the lines A, B, C of suFaceLines with T = A . B . C^-1.  Both
   sums use the values at the corners of the cells only, and the integrands
   are 2-forms, so the grid of a face can be any product of two lists of
   coordinates *)
suVolume[t_] := (t - Sin[t] * Cos[t]) / 2;

suSolidAngle[n1_, n2_, n3_] :=
  With[{x = 1 + n1 . n2 + n2 . n3 + n3 . n1, y = n1 . Cross[n2, n3]},
    If[Abs[y] < 10^-12 && x < 10^-12, 0., 2 * ArcTan[x, y]]
  ];

suTriangle[p1_, p2_, p3_] :=
  If[p1[[2]] === None || p2[[2]] === None || p3[[2]] === None,
    0.,
    (suVolume[p1[[1]]] + suVolume[p2[[1]]] + suVolume[p3[[1]]]) / 3 *
      suSolidAngle[p1[[2]], p2[[2]], p3[[2]]]
  ];

suFaceVolume[grid_, base_] :=
  With[{polar = Map[Function[t, suAngleAxis[t . ConjugateTranspose[base]]], grid, {2}]},
    Total[
      Flatten[
        Table[
          suTriangle[polar[[i, j]], polar[[i + 1, j]], polar[[i + 1, j + 1]]] +
            suTriangle[polar[[i, j]], polar[[i + 1, j + 1]], polar[[i, j + 1]]],
          {i, 1, Length[grid] - 1}, {j, 1, Length[First[grid]] - 1}
        ]
      ]
    ]
  ];

(* the mean and the two differences over the four corners of a cell *)
suMean[g_] := (g[[1, 1]] + g[[2, 1]] + g[[1, 2]] + g[[2, 2]]) / 4;

suStepOne[g_] := (g[[2, 1]] + g[[2, 2]] - g[[1, 1]] - g[[1, 2]]) / 2;

suStepTwo[g_] := (g[[1, 2]] + g[[2, 2]] - g[[1, 1]] - g[[2, 1]]) / 2;

(* a, b, c: the corner values of A, B and C^-1; the mean of T is a real
   multiple of an element of SU(2), so its inverse is the conjugate
   transpose over the determinant *)
suCellTerm[a_, b_, c_] :=
  With[{am = suMean[a], bm = suMean[b], cm = suMean[c]},
    With[{tm = am . bm . cm},
      If[Re[Det[tm]] < 10^-30,
        0.,
        Re[
          Tr[
            ConjugateTranspose[tm] . (
              am . suStepOne[b] . suStepTwo[c] + suStepOne[a] . bm . suStepTwo[c] +
                suStepOne[a] . suStepTwo[b] . cm - am . suStepTwo[b] . suStepOne[c] -
                suStepTwo[a] . bm . suStepOne[c] - suStepTwo[a] . suStepOne[b] . cm
            )
          ]
        ] / Re[Det[tm]]
      ]
    ]
  ];

suFacePlaquette[abc_] :=
  Total[
    Flatten[
      Table[
        suCellTerm[
          abc[[{i, i + 1}, {j, j + 1}, 1]],
          abc[[{i, i + 1}, {j, j + 1}, 2]],
          Map[ConjugateTranspose, abc[[{i, i + 1}, {j, j + 1}, 3]], {2}]
        ],
        {i, 1, Length[abc] - 1}, {j, 1, Length[First[abc]] - 1}
      ]
    ]
  ];

(* grids: one list of coordinates for each of the directions d2, d3, d4,
   used on every face that contains the direction, so that the triangles on
   the six faces make a closed surface.  A list goes from 0 to 1, increases,
   and contains 1/2, where the interpolations have kinks *)
suGridQ[g_] :=
  VectorQ[g, suUnitQ] && Length[g] >= 3 && N[First[g]] == 0 && N[Last[g]] == 1 &&
    Apply[Less, N[g]] && MemberQ[N[g], 0.5];

suGridsQ[grids_] := ListQ[grids] && Length[grids] === 3 && AllTrue[grids, suGridQ];

(* the two lists of the face in the direction mu *)
suFaceGrids[grids_, inner_, mu_] := Pick[grids, Map[Function[dir, dir =!= mu], inner]];

(* {A, B, C} on the grid of the face where the coordinate in the direction
   mu is that of n + mu, and T on the grid of the opposite face *)
suFaceLines[links_, vecs_, dims_, n_, cell_, mu_, grids_] :=
  With[{
      first = First[cell], inner = Rest[cell], rest = DeleteCases[Rest[cell], mu],
      ys = suFaceGrids[grids, Rest[cell], mu]
    },
    Table[
      With[{
          coords = Map[
            Function[dir, Which[dir === mu, 1., dir === rest[[1]], y1, True, y2]],
            inner
          ]
        },
        {
          suCubeLine[links, vecs, dims, n, inner, mu, coords[[2]], coords[[3]]],
          suCubeLine[links, vecs, dims, suStep[n, dims, mu], Prepend[rest, first], first, y1, y2],
          suCubeLine[links, vecs, dims, suStep[n, dims, first], inner, mu, coords[[2]], coords[[3]]]
        }
      ],
      {y1, ys[[1]]}, {y2, ys[[2]]}
    ]
  ];

suFaceLow[links_, vecs_, dims_, n_, cell_, mu_, grids_] :=
  With[{
      first = First[cell], rest = DeleteCases[Rest[cell], mu],
      ys = suFaceGrids[grids, Rest[cell], mu]
    },
    Table[
      suCubeLine[links, vecs, dims, n, Prepend[rest, first], first, y1, y2],
      {y1, ys[[1]]}, {y2, ys[[2]]}
    ]
  ];

suBase[up_, low_] :=
  With[{total = Total[Flatten[{up, low}, 3]]},
    With[{norm = Sqrt[Re[Det[total]]]},
      If[norm < 10^-9, low[[1, 1, 1]], total / norm]
    ]
  ];

(* {lines, up, low}: {A, B, C} and T = A . B . C^-1 on the three upper faces
   and T on the three lower ones; $Failed where an interpolation is not
   defined *)
suFaces[links_, vecs_, dims_, n_, cell_, grids_] :=
  With[{
      lines = Map[Function[mu, suFaceLines[links, vecs, dims, n, cell, mu, grids]], Rest[cell]],
      low = Map[Function[mu, suFaceLow[links, vecs, dims, n, cell, mu, grids]], Rest[cell]]
    },
    If[!FreeQ[{lines, low}, $Failed],
      $Failed,
      {
        lines,
        Map[Function[abc, abc[[1]] . abc[[2]] . ConjugateTranspose[abc[[3]]]], lines, {3}],
        low
      }
    ]
  ];

suSaddle[links_, vecs_, dims_, n_, cell_, grids_] :=
  With[{faces = suFaces[links, vecs, dims, n, cell, grids]},
    If[faces === $Failed,
      $Failed,
      With[{lines = faces[[1]], up = faces[[2]], low = faces[[3]]},
        With[{base = suBase[up, low]},
          {
            -(
              suFaceVolume[up[[1]], base] - suFaceVolume[low[[1]], base] -
                suFaceVolume[up[[2]], base] + suFaceVolume[low[[2]], base] +
                suFaceVolume[up[[3]], base] - suFaceVolume[low[[3]], base]
            ) / Pi,
            -(suFacePlaquette[lines[[1]]] - suFacePlaquette[lines[[2]]]) / (4 * Pi)
          }
        ]
      ]
    ]
  ];

(* into the interval (-Pi, Pi] *)
suWrap[t_] := t - 2 * Pi * Ceiling[(t - Pi) / (2 * Pi)];

(* the grid that follows the field (checked in
   reference/su2grid_reference.py).  suSteps: for each interval of the first
   index of an array of matrices, the largest distance between the matrices
   at its two ends, over the second index *)
suSteps[g_] := Map[Max, Map[Function[d, Norm[Flatten[d]]], Differences[g], {2}]];

(* for one face: the steps along its first and along its second coordinate,
   over T on the lower and on the upper face and over A, B, C *)
suFaceSteps[lines_, up_, low_] :=
  With[{arrays = {low, up, lines[[All, All, 1]], lines[[All, All, 2]], lines[[All, All, 3]]}},
    {
      Map[Max, Transpose[Map[suSteps, arrays]]],
      Map[Max, Transpose[Map[Function[g, suSteps[Transpose[g]]], arrays]]]
    }
  ];

(* the monitors of the directions d2, d3, d4 from the steps of the faces in
   the directions d2, d3, d4: the coordinates of a face are those of the two
   other directions, in their order *)
suMonitors[steps_] :=
  {
    Map[Max, Transpose[{steps[[2, 1]], steps[[3, 1]]}]],
    Map[Max, Transpose[{steps[[1, 1]], steps[[3, 2]]}]],
    Map[Max, Transpose[{steps[[1, 2]], steps[[2, 2]]}]]
  };

(* the count - 1 points that cut the summed weights of the intervals of the
   list ts into count equal parts *)
suEqualShares[ts_, weights_, count_] :=
  With[{cum = Accumulate[Prepend[weights, 0.]]},
    Map[
      Function[share,
        With[{k = LengthWhile[Rest[cum], Function[c, c < share]] + 1},
          ts[[k]] + (share - cum[[k]]) / (cum[[k + 1]] - cum[[k]]) * (ts[[k + 1]] - ts[[k]])
        ]
      ],
      Last[cum] * Range[1, count - 1] / count
    ]
  ];

(* the weight of an interval is its monitor plus its length times the sum of
   the monitors; the two halves keep their numbers of intervals, and 1/2
   stays in the list *)
suRedistribute[ts_, monitor_] :=
  With[{total = Total[monitor], half = Position[ts, 0.5][[1, 1]], count = (Length[ts] - 1) / 2},
    If[total == 0,
      ts,
      With[{weights = monitor + Differences[ts] * total},
        Join[
          {First[ts]},
          suEqualShares[Take[ts, half], Take[weights, half - 1], count],
          {ts[[half]]},
          suEqualShares[Drop[ts, half - 1], Drop[weights, half - 1], count],
          {Last[ts]}
        ]
      ]
    ]
  ];

suAdapt[links_, vecs_, dims_, n_, cell_, grids_] :=
  With[{faces = suFaces[links, vecs, dims, n, cell, grids]},
    If[faces === $Failed,
      $Failed,
      MapThread[
        suRedistribute,
        {
          grids,
          suMonitors[Table[suFaceSteps[faces[[1, k]], faces[[2, k]], faces[[3, k]]], {k, 3}]]
        }
      ]
    ]
  ];

suAdapted[links_, vecs_, dims_, n_, cell_, size_, rounds_] :=
  Nest[
    Function[lists, If[lists === $Failed, $Failed, suAdapt[links, vecs, dims, n, cell, lists]]],
    Table[N[Range[0, size] / size], 3],
    rounds
  ];

(* the list with the middle of every interval added, and the extrapolation
   from the sums on a grid and on the refined grid, which are of the second
   order *)
suRefine[g_] := Riffle[g, (Most[g] + Rest[g]) / 2];

suExtrapolate[coarse_, fine_] :=
  {
    fine[[1]] + suWrap[fine[[1]] - coarse[[1]]] / 3,
    fine[[2]] + (fine[[2]] - coarse[[2]]) / 3
  };

SU2SaddleTerms[links_, vecs_, dims_, cell_, size_Integer] /;
    size >= 2 && EvenQ[size] && suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 4] :=
  suSaddle[
    Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], Table[N[Range[0, size] / size], 3]
  ];

SU2SaddleTerms[links_, vecs_, dims_, cell_, grids_List] /;
    suGridsQ[grids] && suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 4] :=
  suSaddle[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], N[grids]];

SU2SaddleTerms[_, _, _, _, _] := $Failed;

SU2SaddlePhase[links_, vecs_, dims_, cell_, size_] :=
  With[{terms = SU2SaddleTerms[links, vecs, dims, cell, size]},
    If[terms === $Failed, $Failed, suWrap[Total[terms]]]
  ];

SU2SaddleGrid[links_, vecs_, dims_, cell_, size_Integer, rounds_Integer : 2] /;
    size >= 2 && EvenQ[size] && rounds >= 0 && suFieldQ[links, vecs, dims] && suCellQ[dims, cell, 4] :=
  suAdapted[Map[N, links], Map[suNormal, vecs], dims, cell[[1]], cell[[2]], size, rounds];

SU2SaddleGrid[_, _, _, _, _] := $Failed;

SU2SaddleGrid[_, _, _, _, _, _] := $Failed;

SU2SaddleExtrapolation[links_, vecs_, dims_, cell_, size_] :=
  With[{grids = If[IntegerQ[size], SU2SaddleGrid[links, vecs, dims, cell, size], size]},
    If[!suGridsQ[grids],
      $Failed,
      With[{
          coarse = SU2SaddleTerms[links, vecs, dims, cell, grids],
          fine = SU2SaddleTerms[links, vecs, dims, cell, Map[suRefine, N[grids]]]
        },
        If[coarse === $Failed || fine === $Failed,
          $Failed,
          {coarse, fine, suExtrapolate[coarse, fine]}
        ]
      ]
    ]
  ];

(* the charge at the saddle point (checked in
   reference/su2charge_reference.py): the phase of every hypercube in
   (-Pi, Pi], with equal intervals or lists (False) or extrapolated (True),
   summed over the periodic lattice and divided by 2 Pi *)
suChargePhase[links_, vecs_, dims_, site_, size_, False] :=
  SU2SaddlePhase[links, vecs, dims, {site, {1, 2, 3, 4}}, size];

suChargePhase[links_, vecs_, dims_, site_, size_, True] :=
  With[{three = SU2SaddleExtrapolation[links, vecs, dims, {site, {1, 2, 3, 4}}, size]},
    If[three === $Failed, $Failed, suWrap[Total[Last[three]]]]
  ];

SU2SaddleCharge[links_, vecs_, dims_, size_, extrapolate_ : False] /;
    Length[dims] === 4 && suFieldQ[links, vecs, dims] && (extrapolate === True || extrapolate === False) :=
  With[{
      phases = Map[
        Function[site, suChargePhase[links, vecs, dims, site, size, extrapolate]],
        Tuples[Map[Function[len, Range[0, len - 1]], dims]]
      ]
    },
    If[!FreeQ[phases, $Failed], $Failed, Total[phases] / (2 * Pi)]
  ];

SU2SaddleCharge[_, _, _, _] := $Failed;

SU2SaddleCharge[_, _, _, _, _] := $Failed;

(* the instanton in the singular gauge (checked in
   reference/su2instanton_reference.py): the vector of the link {x, mu},
   eta_{a mu nu} y_nu (sign 1) or etabar_{a mu nu} y_nu (sign -1) with
   y = x - centre; the angle Theta of the link in closed form; and the
   link, with the limit on the axis through the centre *)
suRealQ[t_] := Head[N[t]] === Real;

suInstantonAxis[y_, mu_, sign_] :=
  If[mu === 4,
    -sign * Most[y],
    Cross[UnitVector[3, mu], Most[y]] + sign * Last[y] * UnitVector[3, mu]
  ];

suInstantonAngle[u_, b_, rho_] :=
  With[{root = Sqrt[b^2 + rho^2]},
    ArcTan[(u + 1) / b] - ArcTan[u / b] - (b / root) * (ArcTan[(u + 1) / root] - ArcTan[u / root])
  ];

suInstantonLink[y_, mu_, rho_, sign_] :=
  With[{axis = suInstantonAxis[y, mu, sign]},
    With[{b = Norm[axis]},
      Which[
        b > 10^-12, suMatrix[-suInstantonAngle[y[[mu]], b, rho], axis / b],
        y[[mu]] < -10^-12 && y[[mu]] + 1 > 10^-12, -N[IdentityMatrix[2]],
        True, N[IdentityMatrix[2]]
      ]
    ]
  ];

SU2InstantonLinks[dims_, centre_, rho_, charge_ : 1] /;
    MatchQ[dims, {_Integer?Positive, _Integer?Positive, _Integer?Positive, _Integer?Positive}] &&
      VectorQ[centre, suRealQ] && Length[centre] === 4 && suRealQ[rho] && rho > 0 &&
      (charge === 1 || charge === -1) :=
  With[{origin = N[centre], size = N[rho]},
    Association[
      Flatten[
        Map[
          Function[x, Map[Function[mu, {x, mu} -> suInstantonLink[x - origin, mu, size, -charge]], Range[4]]],
          Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        ]
      ]
    ]
  ];

SU2InstantonLinks[_, _, _] := $Failed;

SU2InstantonLinks[_, _, _, _] := $Failed;

End[];

EndPackage[];
