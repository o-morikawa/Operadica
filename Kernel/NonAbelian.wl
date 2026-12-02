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
(*  Operadica`Lattice`.  The expected values of the tests are those of     *)
(*  reference/so3flux_reference.py, sunflux_reference.py,                  *)
(*  pinflux_reference.py, swmonopole_reference.py, whitney_reference.py,   *)
(*  simplexflux_reference.py and band_reference.py.                        *)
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

End[];

EndPackage[];
