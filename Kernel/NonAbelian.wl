(* ::Package:: *)

(* ====================================================================== *)
(*  Operadica`NonAbelian`                                                  *)
(*                                                                        *)
(*  Lattice gauge fields with the gauge groups SO(3), PSU(N) and O(r):     *)
(*  the lifts of the link variables to SU(2), SU(N) and Pin+(r), and the   *)
(*  cochains with values in the center that they define on the            *)
(*  plaquettes: the 't Hooft flux, and the discrete Stiefel-Whitney        *)
(*  classes of Shiozaki and Chen (arXiv:2412.18796).                       *)
(*                                                                        *)
(*  This is the extension by a finite center, the second stage on the way  *)
(*  to the non-abelian Villain constructions of J.-Y. Chen                 *)
(*  (arXiv:2406.06673).  The cochains are PeriodicCochain objects of       *)
(*  Operadica`Lattice`.  The expected values of the tests are those of     *)
(*  reference/so3flux_reference.py, sunflux_reference.py and               *)
(*  pinflux_reference.py.                                                  *)
(* ====================================================================== *)

BeginPackage["Operadica`NonAbelian`", {"Operadica`Lattice`"}];

SO3SpinLift::usage = "SO3SpinLift[r] gives the element of SU(2) with positive trace over the rotation matrix r in SO(3), for a rotation angle below Pi: Cos[t / 2] - I Sin[t / 2] (n . sigma) for the rotation by t about the unit vector n. It is the lift of Shiozaki and Chen (arXiv:2412.18796) for r = 3, and SO3SpinLift[Transpose[r]] is its inverse.";

SO3CenterFlux::usage = "SO3CenterFlux[links, {L1, ..., Ld}] gives the 2-cochain z with values 0 and 1 of an SO(3) lattice gauge field on the periodic lattice, as a PeriodicCochain: links is an association from {x, mu} to the rotation matrix on the link from x in the direction mu. On each plaquette the links are lifted with SO3SpinLift, and z is 0 or 1 when the trace of the product u1 u2 u3^-1 u4^-1 around the plaquette is positive or negative (Eqs. (13)-(15) of arXiv:2412.18796 on the cubic lattice). For rotations about one axis z is the integer of the Villain form of the U(1) field mod 2. A gauge transformation changes z by a coboundary mod 2, so the sum of z over a closed surface mod 2 does not change: it is the second Stiefel-Whitney class of the SO(3) bundle, the 't Hooft flux. In three dimensions the cubes where the coboundary of z is odd are the Z_2 monopoles. It needs rotation angles different from Pi on the links and on the plaquettes.";

SUNCenterFlux::usage = "SUNCenterFlux[links, n, {L1, ..., Ld}] gives the 2-cochain z with values 0, ..., n - 1 of a lattice gauge field with the gauge group PSU(n) = SU(n) / Z_n on the periodic lattice, as a PeriodicCochain: links is an association from {x, mu} to any n x n unitary matrix over the element of PSU(n) on the link. Each link is lifted to V Exp[-2 Pi I m / n] with V = U / Det[U]^(1 / n) and m = Round[n Arg[Tr[V]] / (2 Pi)], the element of SU(n) over it whose trace has its argument between -Pi / n and Pi / n, and z is Round[n Arg[Tr[W]] / (2 Pi)] mod n for the product W = u1 u2 u3^-1 u4^-1 of the lifts around the plaquette. z does not depend on the matrices chosen over the links. For n = 2 it is SO3CenterFlux of the rotations. A gauge transformation changes z by a coboundary mod n, so the sum of z over a closed surface mod n is the 't Hooft flux; the cubes where the coboundary of z is not 0 mod n are the Z_n monopoles. For the uniform flux c in a direction T with Exp[2 Pi I T] = Exp[2 Pi I / n] the sum is -c mod n. It needs traces away from the boundaries between the sectors.";

PinLift::usage = "PinLift[w] gives the lift of w in O(r), r >= 2, to Pin+(r) of Shiozaki and Chen (arXiv:2412.18796), as a matrix of size 2^Floor[r / 2] in the gamma matrices gamma_(2a-1) = Z..Z X 1..1, gamma_(2a) = Z..Z Y 1..1 and, for odd r, gamma_r = Z..Z. For Det[w] = 1 it is the element u of Spin(r) with u gamma_i u^-1 = Sum of gamma_j w_ji and a positive trace, which is Exp[Sum of theta_ij Sigma_ij] for the logarithm of w with angles in (-Pi, Pi); it is computed without a logarithm, as the normalized sum over the subsets I of gamma'_I gamma_I^-1. For Det[w] = -1 it is the lift of w R1 times gamma_1, with R1 the reflection of the first coordinate. It needs the rotation w (or w R1) without the eigenvalue -1.";

StiefelWhitneyFlux::usage = "StiefelWhitneyFlux[links, {L1, ..., Ld}] gives {s, z} for an O(r) lattice gauge field on the periodic lattice, links being an association from {x, mu} to the orthogonal matrix on the link: the 1-cochain s = (1 - Det[w]) / 2 and the 2-cochain z, both with values 0 and 1 and as PeriodicCochain, the discrete first and second Stiefel-Whitney classes of Shiozaki and Chen (arXiv:2412.18796). On a plaquette z is 0 or 1 when the trace of the product of the lifts PinLift around it, u1 u2 u3^-1 u4^-1, is positive or negative. It gives $Failed when the sum of s around some plaquette is odd. For r = 3 and rotations z is SO3CenterFlux. For a sum of real line bundles on the two-torus the sum of z mod 2 is the Whitney sum formula: 1 for the sum of the two Moebius bundles along the two directions.";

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

End[];

EndPackage[];
