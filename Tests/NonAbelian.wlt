(* NonAbelian: lattice gauge fields with the gauge groups SO(3), PSU(N) and
   O(r); the lifts to SU(2), SU(N) and Pin+(r) and the cochains with values
   in the center.
   The expected values are those of reference/so3flux_reference.py,
   reference/sunflux_reference.py, reference/pinflux_reference.py,
   reference/swmonopole_reference.py, reference/whitney_reference.py,
   reference/simplexflux_reference.py, reference/surface_reference.py,
   reference/band_reference.py, reference/tangent_reference.py,
   reference/geodesic_reference.py, reference/meshcondition_reference.py,
   reference/fhs_reference.py, reference/su2interpolation_reference.py and
   reference/su2saddle_reference.py. *)

(* the Z_2 2-cochain of an SO(3) lattice gauge field
   (reference/so3flux_reference.py): a field on 4 x 4 before and after a
   gauge transformation (the parity of the sum does not change), and the
   uniform flux c = 1, 2, 3 on 5 x 4, whose sum is c mod 2 *)

VerificationTest[
  With[{
      pts = Function[dims, Tuples[Map[Function[len, Range[0, len - 1]], dims]]],
      gauge = Function[x, RotationMatrix[1.1 + 0.7 * x[[1]] - 0.4 * x[[2]], {1., x[[1]] + 1., x[[2]] - 1.5}]]
    },
    With[{
        field = Function[dims,
          Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      {x, mu} -> RotationMatrix[
                        2.5 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * mu],
                        {Cos[x[[1]] + mu], Sin[2 * x[[2]] + mu], 0.5}
                      ]
                    ],
                    {1, 2}
                  ]
                ],
                pts[dims]
              ]
            ]
          ]
        ],
        uniform = Function[{dims, c},
          Association[
            Flatten[
              Map[
                Function[x,
                  {
                    {x, 1} -> RotationMatrix[N[-2 Pi * c * x[[2]] / (dims[[1]] * dims[[2]])], {0, 0, 1}],
                    {x, 2} -> RotationMatrix[
                      N[If[x[[2]] == dims[[2]] - 1, 2 Pi * c * x[[1]] / dims[[1]], 0]],
                      {0, 0, 1}
                    ]
                  }
                ],
                pts[dims]
              ]
            ]
          ]
        ],
        transformed = Function[{links, dims},
          Association[
            KeyValueMap[
              Function[{key, r},
                key -> gauge[key[[1]]] . r . Transpose[gauge[Mod[key[[1]] + UnitVector[2, key[[2]]], dims]]]
              ],
              links
            ]
          ]
        ],
        values = Function[{z, dims},
          Table[CochainValue[z, {i, j}, {1, 2}], {i, 0, dims[[1]] - 1}, {j, 0, dims[[2]] - 1}]
        ]
      },
      {
        values[SO3CenterFlux[field[{4, 4}], {4, 4}], {4, 4}],
        values[SO3CenterFlux[transformed[field[{4, 4}], {4, 4}], {4, 4}], {4, 4}],
        Table[Total[Flatten[values[SO3CenterFlux[uniform[{5, 4}, c], {5, 4}], {5, 4}]]], {c, 1, 3}],
        Table[
          Total[Flatten[values[SO3CenterFlux[transformed[uniform[{5, 4}, c], {5, 4}], {5, 4}], {5, 4}]]],
          {c, 1, 3}
        ],
        Max[
          Abs[
            Flatten[
              SO3SpinLift[RotationMatrix[1.2, {1, 2, 2}]] -
                (Cos[0.6] * {{1, 0}, {0, 1}} -
                  I * Sin[0.6] * ({{0, 1}, {1, 0}} + 2 * {{0, -I}, {I, 0}} + 2 * {{1, 0}, {0, -1}}) / 3)
            ]
          ]
        ] < 10^-12,
        SO3CenterFlux[<||>, {4, 4}]
      }
    ]
  ],
  {
    {{0, 0, 1, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 1, 0, 1}},
    {{0, 0, 1, 0}, {0, 0, 0, 0}, {0, 0, 0, 1}, {0, 1, 0, 0}},
    {1, 2, 3},
    {1, 2, 5},
    True,
    $Failed
  },
  TestID -> "NonAbelian-so3-center-flux"
]

(* the Z_n 2-cochain of a PSU(n) lattice gauge field
   (reference/sunflux_reference.py): n = 3 on 4 x 4 before and after a gauge
   transformation (the sums 10 and 7 are equal mod 3), independence of the
   matrices over the links, the uniform flux c = 1, 2, 3 on 5 x 4 (the sum
   is -c mod 3), and n = 2 against SO3CenterFlux *)

VerificationTest[
  With[{
      pts = Function[dims, Tuples[Map[Function[len, Range[0, len - 1]], dims]]],
      mat = Function[{a, b, c, d},
        DiagonalMatrix[{Exp[I * a], Exp[I * b], Exp[-I * (a + b)]}] .
          {{Cos[c], -Sin[c], 0}, {Sin[c], Cos[c], 0}, {0, 0, 1}} .
          {{1, 0, 0}, {0, Cos[d], -Sin[d]}, {0, Sin[d], Cos[d]}}
      ],
      values = Function[{z, dims},
        Table[CochainValue[z, {i, j}, {1, 2}], {i, 0, dims[[1]] - 1}, {j, 0, dims[[2]] - 1}]
      ]
    },
    With[{
        field = Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[mu,
                    {x, mu} -> mat[
                      1.12 * Sin[1.1 * x[[1]] + 0.6 * mu],
                      0.96 * Cos[0.9 * x[[2]] + mu],
                      0.64 * Sin[x[[1]] + 2 * x[[2]] + mu],
                      0.56 * Cos[1.7 * x[[1]] - x[[2]] + 0.3 * mu]
                    ]
                  ],
                  {1, 2}
                ]
              ],
              pts[{4, 4}]
            ]
          ]
        ],
        gauge = Function[x,
          mat[0.5 + 0.3 * x[[1]], 0.2 - 0.4 * x[[2]], 0.9 + 0.5 * x[[1]] * x[[2]], 1.3 - 0.6 * x[[2]]]
        ],
        uniform = Function[c,
          Association[
            Flatten[
              Map[
                Function[x,
                  With[{
                      t1 = N[-2 Pi * c * x[[2]] / 20],
                      t2 = N[If[x[[2]] == 3, 2 Pi * c * x[[1]] / 5, 0]]
                    },
                    {
                      {x, 1} -> DiagonalMatrix[{Exp[I * t1 / 3], Exp[I * t1 / 3], Exp[-2 I * t1 / 3]}],
                      {x, 2} -> DiagonalMatrix[{Exp[I * t2 / 3], Exp[I * t2 / 3], Exp[-2 I * t2 / 3]}]
                    }
                  ]
                ],
                pts[{5, 4}]
              ]
            ]
          ]
        ],
        rot = Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[mu,
                    {x, mu} -> RotationMatrix[
                      2.5 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * mu],
                      {Cos[x[[1]] + mu], Sin[2 * x[[2]] + mu], 0.5}
                    ]
                  ],
                  {1, 2}
                ]
              ],
              pts[{4, 4}]
            ]
          ]
        ]
      },
      {
        values[SUNCenterFlux[field, 3, {4, 4}], {4, 4}],
        values[
          SUNCenterFlux[
            Association[
              KeyValueMap[
                Function[{key, u},
                  key -> gauge[key[[1]]] . u .
                    ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[2, key[[2]]], {4, 4}]]]
                ],
                field
              ]
            ],
            3, {4, 4}
          ],
          {4, 4}
        ],
        values[SUNCenterFlux[Map[Function[u, Exp[0.7 I] * u], field], 3, {4, 4}], {4, 4}] ===
          values[SUNCenterFlux[field, 3, {4, 4}], {4, 4}],
        Table[Total[Flatten[values[SUNCenterFlux[uniform[c], 3, {5, 4}], {5, 4}]]], {c, 1, 3}],
        values[SUNCenterFlux[Map[SO3SpinLift, rot], 2, {4, 4}], {4, 4}] ===
          values[SO3CenterFlux[rot, {4, 4}], {4, 4}],
        SUNCenterFlux[field, 2, {4, 4}]
      }
    ]
  ],
  {
    {{0, 0, 0, 0}, {0, 0, 0, 2}, {0, 0, 0, 0}, {2, 2, 2, 2}},
    {{0, 0, 0, 0}, {0, 0, 0, 1}, {2, 0, 0, 1}, {0, 0, 2, 1}},
    True,
    {2, 4, 6},
    True,
    $Failed
  },
  TestID -> "NonAbelian-sun-center-flux"
]

(* the lift O(r) -> Pin+(r) and the two Stiefel-Whitney cochains
   (reference/pinflux_reference.py): values of the lift; r = 3 against
   SO3CenterFlux; sums of real line bundles on 4 x 4 after a gauge
   transformation (the sum of the two Moebius bundles has one plaquette with
   z = 1, twice the same bundle has none); $Failed when s is not closed *)

VerificationTest[
  With[{
      pts = Tuples[{Range[0, 3], Range[0, 3]}],
      plane = Function[{r, i, t},
        ReplacePart[IdentityMatrix[r], {{i, i} -> Cos[t], {i, i + 1} -> -Sin[t], {i + 1, i} -> Sin[t], {i + 1, i + 1} -> Cos[t]}]
      ]
    },
    With[{
        gauge = Function[{x, r},
          Apply[Dot, Table[plane[r, i, 0.4 + 0.3 * x[[1]] - 0.2 * x[[2]] + 0.5 * (i - 1)], {i, 1, r - 1}]]
        ],
        bundle = Function[twists,
          Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      {x, mu} -> DiagonalMatrix[
                        Map[Function[tw, If[tw == mu && x[[mu]] == 3, -1., 1.]], twists]
                      ]
                    ],
                    {1, 2}
                  ]
                ],
                pts
              ]
            ]
          ]
        ],
        values = Function[{c, dirs}, Table[CochainValue[c, {i, j}, dirs], {i, 0, 3}, {j, 0, 3}]],
        rot = Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[mu,
                    {x, mu} -> RotationMatrix[
                      2.5 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * mu],
                      {Cos[x[[1]] + mu], Sin[2 * x[[2]] + mu], 0.5}
                    ]
                  ],
                  {1, 2}
                ]
              ],
              pts
            ]
          ]
        ]
      },
      With[{
          links = Function[twists,
            Association[
              KeyValueMap[
                Function[{key, w},
                  key -> gauge[key[[1]], Length[twists]] . w .
                    Transpose[gauge[Mod[key[[1]] + UnitVector[2, key[[2]]], {4, 4}], Length[twists]]]
                ],
                bundle[twists]
              ]
            ]
          ]
        },
        With[{moved = Function[twists, StiefelWhitneyFlux[links[twists], {4, 4}]]},
        {
          Max[Abs[Flatten[PinLift[RotationMatrix[0.7]] - {{Exp[-0.35 I], 0}, {0, Exp[0.35 I]}}]]] < 10^-12,
          Max[Abs[Flatten[PinLift[{{-1, 0}, {0, 1}}] - {{0, 1}, {1, 0}}]]] < 10^-12,
          Max[Abs[Flatten[PinLift[rot[{{1, 2}, 1}]] - SO3SpinLift[rot[{{1, 2}, 1}]]]]] < 10^-10,
          values[StiefelWhitneyFlux[rot, {4, 4}][[2]], {1, 2}] === values[SO3CenterFlux[rot, {4, 4}], {1, 2}],
          {values[moved[{1, 2}][[2]], {1, 2}], values[moved[{1, 2}][[1]], {1}], values[moved[{1, 2}][[1]], {2}]},
          Total[Flatten[values[moved[{1, 1}][[2]], {1, 2}]]],
          values[moved[{1, 2, 0}][[2]], {1, 2}],
          StiefelWhitneyFlux[
            Association[links[{1, 2}], {{1, 1}, 1} -> links[{1, 2}][{{1, 1}, 1}] . {{-1., 0.}, {0., 1.}}],
            {4, 4}
          ]
        }
        ]
      ]
    ]
  ],
  {
    True, True, True, True,
    {
      {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 1}},
      {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {1, 1, 1, 1}},
      {{0, 0, 0, 1}, {0, 0, 0, 1}, {0, 0, 0, 1}, {0, 0, 0, 1}}
    },
    0,
    {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 1}},
    $Failed
  },
  TestID -> "NonAbelian-stiefel-whitney-flux"
]

(* the angle of the plaquette holonomies and the bound Pi / 3
   (reference/swmonopole_reference.py): the uniform flux c = 1, ..., 4 on
   5 x 4 has the angle 2 Pi c / 20 on every plaquette, before and after a
   gauge transformation, and is below Pi / 3 for c = 1, 2, 3; on 3 x 3 with
   the links 1 in O(2) and one link reflected, the two plaquettes with that
   link have the angle Pi / 2 *)

VerificationTest[
  With[{
      pts = Function[sides, Tuples[Map[Function[len, Range[0, len - 1]], sides]]],
      gauge = Function[x, RotationMatrix[1.1 + 0.7 * x[[1]] - 0.4 * x[[2]], {1., x[[1]] + 1., x[[2]] - 1.5}]]
    },
    With[{
        uniform = Function[c,
          Association[
            Flatten[
              Map[
                Function[x,
                  {
                    {x, 1} -> RotationMatrix[N[-2 Pi * c * x[[2]] / 20], {0, 0, 1}],
                    {x, 2} -> RotationMatrix[N[If[x[[2]] == 3, 2 Pi * c * x[[1]] / 5, 0]], {0, 0, 1}]
                  }
                ],
                pts[{5, 4}]
              ]
            ]
          ]
        ],
        transformed = Function[links,
          Association[
            KeyValueMap[
              Function[{key, r},
                key -> gauge[key[[1]]] . r . Transpose[gauge[Mod[key[[1]] + UnitVector[2, key[[2]]], {5, 4}]]]
              ],
              links
            ]
          ]
        ],
        angles = Function[{links, sides},
          Flatten[
            Table[
              CochainValue[PlaquetteAngle[links, sides], {i, j}, {1, 2}],
              {i, 0, sides[[1]] - 1}, {j, 0, sides[[2]] - 1}
            ]
          ]
        ],
        reflected = Association[
          Join[
            Flatten[Map[Function[x, {{x, 1} -> {{1., 0.}, {0., 1.}}, {x, 2} -> {{1., 0.}, {0., 1.}}}], pts[{3, 3}]]],
            {{{1, 1}, 1} -> {{-1., 0.}, {0., 1.}}}
          ]
        ]
      },
      {
        Table[Max[Abs[angles[uniform[k], {5, 4}] - 2 Pi * k / 20]] < 10^-10, {k, 1, 4}],
        Table[Max[Abs[angles[transformed[uniform[k]], {5, 4}] - 2 Pi * k / 20]] < 10^-10, {k, 1, 4}],
        Table[StiefelWhitneyAdmissibleQ[transformed[uniform[k]], {5, 4}], {k, 1, 4}],
        {
          StiefelWhitneyAdmissibleQ[uniform[4], {5, 4}, 0.39 * Pi],
          StiefelWhitneyAdmissibleQ[uniform[4], {5, 4}, 0.41 * Pi]
        },
        Round[2 * angles[reflected, {3, 3}] / Pi],
        StiefelWhitneyAdmissibleQ[reflected, {3, 3}],
        StiefelWhitneyFlux[reflected, {3, 3}],
        PlaquetteAngle[<||>, {4, 4}],
        StiefelWhitneyAdmissibleQ[<||>, {4, 4}]
      }
    ]
  ],
  {
    {True, True, True, True},
    {True, True, True, True},
    {True, True, True, False},
    {False, True},
    {0, 0, 0, 1, 1, 0, 0, 0, 0},
    False,
    $Failed,
    $Failed,
    $Failed
  },
  TestID -> "NonAbelian-plaquette-angle"
]

(* Z_2 monopoles and the bound (reference/swmonopole_reference.py): the U(1)
   field with the angles 5 a / 4 around the bottom face and a / 4 around the
   top face of the cube at {1, 1, 1} on 3 x 3 x 3, as rotations in SO(3)
   after a gauge transformation and in O(2) after a gauge transformation
   with reflections, for a = 0.05 Pi, 0.18 Pi, 0.22 Pi and 1.001 Pi / 3: the
   monopoles (for the last two, on that cube and on the cube below it),
   whether every plaquette is below Pi / 3, and the sum of the angles of the
   six faces of the cube (10 a, and 2 Pi when there is a monopole) *)

VerificationTest[
  With[{
      pts = Tuples[{Range[0, 2], Range[0, 2], Range[0, 2]}],
      shifted = Function[{x, mu}, Mod[x + UnitVector[3, mu], {3, 3, 3}]],
      gauge3 = Function[x,
        RotationMatrix[
          0.5 + 0.3 * x[[1]] - 0.5 * x[[2]] + 0.2 * x[[3]],
          {1., x[[1]] + 1., x[[2]] - 1.5 + 0.5 * x[[3]]}
        ]
      ],
      gauge2 = Function[x,
        RotationMatrix[0.3 + 0.2 * x[[1]] - 0.25 * x[[2]] - 0.3 * x[[3]]] .
          DiagonalMatrix[{If[OddQ[x[[1]] + x[[2]] * x[[3]]], -1., 1.], 1.}]
      ],
      cubeFaces = {
        {{2, 1, 1}, {2, 3}}, {{1, 1, 1}, {2, 3}}, {{1, 2, 1}, {1, 3}},
        {{1, 1, 1}, {1, 3}}, {{1, 1, 2}, {1, 2}}, {{1, 1, 1}, {1, 2}}
      }
    },
    With[{
        linkAngles = Function[size,
          Association[
            Join[
              Flatten[Map[Function[x, {{x, 1} -> 0., {x, 2} -> 0., {x, 3} -> 0.}], pts]],
              {
                {{1, 1, 1}, 1} -> 5 * size / 4, {{2, 1, 1}, 2} -> 5 * size / 4,
                {{1, 2, 1}, 1} -> -5 * size / 4, {{1, 1, 1}, 2} -> -5 * size / 4,
                {{1, 1, 2}, 1} -> size / 4, {{2, 1, 2}, 2} -> size / 4,
                {{1, 2, 2}, 1} -> -size / 4, {{1, 1, 2}, 2} -> -size / 4
              }
            ]
          ]
        ],
        moved = Function[{links, gauge},
          Association[
            KeyValueMap[
              Function[{key, w}, key -> gauge[key[[1]]] . w . Transpose[gauge[shifted[key[[1]], key[[2]]]]]],
              links
            ]
          ]
        ]
      },
      Map[
        Function[a,
          With[{
              links3 = moved[Map[Function[t, RotationMatrix[t, {0, 0, 1}]], linkAngles[a]], gauge3],
              links2 = moved[Map[Function[t, RotationMatrix[t]], linkAngles[a]], gauge2]
            },
            {
              CenterMonopoles[SO3CenterFlux[links3, {3, 3, 3}], 2, {3, 3, 3}],
              CenterMonopoles[StiefelWhitneyFlux[links2, {3, 3, 3}][[2]], 2, {3, 3, 3}],
              StiefelWhitneyAdmissibleQ[links3, {3, 3, 3}],
              StiefelWhitneyAdmissibleQ[links2, {3, 3, 3}],
              Abs[
                Total[
                  Map[
                    Function[face, CochainValue[PlaquetteAngle[links3, {3, 3, 3}], face[[1]], face[[2]]]],
                    cubeFaces
                  ]
                ] / Pi - If[5 * a < Pi, 10 * a / Pi, 2]
              ] < 10^-9
            }
          ]
        ],
        N[{0.05 * Pi, 0.18 * Pi, 0.22 * Pi, 1.001 * Pi / 3}]
      ]
    ]
  ],
  {
    {{}, {}, True, True, True},
    {{}, {}, False, False, True},
    {
      {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1},
      {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1},
      False, False, True
    },
    {
      {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1},
      {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1},
      False, False, True
    }
  },
  TestID -> "NonAbelian-center-monopoles"
]

(* the cochain (coboundary of Z) / n (reference/swmonopole_reference.py):
   for z = 1 on one plaquette, the two cubes with a monopole mod 2 and
   mod 3, and $Failed; for the coboundary of eta = 1 on one link, mod 2 and
   mod 3, the two cubes with the values 1 and -1; for a smooth SO(3) field
   after a gauge transformation with large angles (it is below Pi / 3 on
   every plaquette and has z = 1 on 16 plaquettes), no monopoles, the four
   cubes where the cochain is not 0, and its sum 0 *)

VerificationTest[
  With[{
      pts = Tuples[{Range[0, 2], Range[0, 2], Range[0, 2]}],
      one = PeriodicCochain[2, {3, 3, 3}, <|{{1, 1, 1}, {1, 2}} -> 1|>],
      eta = PeriodicCochain[1, {3, 3, 3}, <|{{1, 1, 1}, {3}} -> 1|>],
      gauge = Function[x,
        RotationMatrix[
          2.5 * Sin[0.2 + 2.6 * x[[1]] + 0.5 * x[[2]] + 0.6 * x[[3]]],
          {Cos[x[[1]] + 0.3], Sin[x[[2]] + 2 * x[[3]] + 0.5], 0.4 + 0.3 * x[[3]]}
        ]
      ]
    },
    With[{
        links = Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[mu,
                    {x, mu} -> gauge[x] .
                      RotationMatrix[
                        0.3 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.9 * x[[3]] + 0.7 * mu],
                        {Cos[x[[1]] + mu], Sin[2 * x[[2]] + mu], 0.5 + 0.2 * x[[3]]}
                      ] . Transpose[gauge[Mod[x + UnitVector[3, mu], {3, 3, 3}]]]
                  ],
                  {1, 2, 3}
                ]
              ],
              pts
            ]
          ]
        ],
        nonzero = Function[c,
          Select[
            Map[Function[x, x -> CochainValue[c, x, {1, 2, 3}]], pts],
            Function[rule, Last[rule] =!= 0]
          ]
        ],
        count = Function[c, Total[Map[Function[cell, CochainValue[c, cell]], LCells[{3, 3, 3}, 2]]]]
      },
      With[{flux = SO3CenterFlux[links, {3, 3, 3}]},
        {
          CenterMonopoles[one, 2, {3, 3, 3}],
          CenterMonopoles[one, 3, {3, 3, 3}],
          BocksteinCochain[one, 2, {3, 3, 3}],
          nonzero[BocksteinCochain[Coboundary[eta], 2, {3, 3, 3}]],
          nonzero[BocksteinCochain[Coboundary[eta], 3, {3, 3, 3}]],
          StiefelWhitneyAdmissibleQ[links, {3, 3, 3}],
          count[flux],
          CenterMonopoles[flux, 2, {3, 3, 3}],
          nonzero[BocksteinCochain[flux, 2, {3, 3, 3}]],
          CochainIntegrate[BocksteinCochain[flux, 2, {3, 3, 3}], {3, 3, 3}],
          BocksteinCochain[flux, 1, {3, 3, 3}],
          CenterMonopoles[links, 2, {3, 3, 3}]
        }
      ]
    ]
  ],
  {
    {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 1},
    {{{1, 1, 0}, {1, 2, 3}} -> 1, {{1, 1, 1}, {1, 2, 3}} -> 2},
    $Failed,
    {{0, 1, 1} -> 1, {1, 0, 1} -> -1},
    {{0, 1, 1} -> 1, {1, 0, 1} -> -1},
    True,
    16,
    {},
    {{0, 1, 2} -> 1, {0, 2, 1} -> -1, {1, 0, 2} -> -1, {1, 2, 0} -> 1},
    0,
    $Failed,
    $Failed
  },
  TestID -> "NonAbelian-bockstein"
]

(* the Whitney sum formula on the level of cochains
   (reference/whitney_reference.py; Eqs. (21)-(23) of arXiv:2412.18796 on the
   cubic lattice).  Two O(2) fields on 4 x 4, twisted in the directions 1 and
   2, and an O(3) and an O(2) field on 3 x 3 x 3, twisted in the directions 1
   and 3, all after gauge transformations with reflections.  For each pair:
   the 2-cochain of the lifts WhitneySumLift is z1 + z2 + Cup[s2, s1] mod 2 on
   every plaquette; with the fields in the other order it is
   z1 + z2 + Cup[s1, s2]; the two differ by the coboundary of the cup-1
   product of s1 and s2 (on 12 and on 16 plaquettes); the sums of z1, z2 and
   of the two cochains.  Then: changing the sign of two lifts changes the
   cochain by the coboundary; LiftedFlux of the lifts PinLift is the z of
   StiefelWhitneyFlux; the lifts for r = r' = 1; the two Moebius bundles
   (one plaquette with the value 1); twice the same bundle; $Failed *)

VerificationTest[
  With[{
      o2 = Function[{t, flip}, RotationMatrix[t] . DiagonalMatrix[{If[flip, -1., 1.], 1.}]],
      o3 = Function[{t, axis, flip}, RotationMatrix[t, axis] . DiagonalMatrix[{If[flip, -1., 1.], 1., 1.}]],
      pts = Function[sides, Tuples[Map[Function[len, Range[0, len - 1]], sides]]]
    },
    With[{
        moved = Function[{raw, gauge, sides},
          Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      {x, mu} -> gauge[x] . raw[x, mu] .
                        Transpose[gauge[Mod[x + UnitVector[Length[sides], mu], sides]]]
                    ],
                    Range[Length[sides]]
                  ]
                ],
                pts[sides]
              ]
            ]
          ]
        ],
        sumLifts = Function[{a, b},
          Association[
            KeyValueMap[Function[{key, w}, key -> WhitneySumLift[w, Lookup[b, Key[key]]]], a]
          ]
        ],
        total = Function[{c, sides}, Total[Map[Function[cell, CochainValue[c, cell]], LCells[sides, 2]]]],
        line = Function[dir,
          Association[
            Flatten[
              Map[
                Function[x, Map[Function[mu, {x, mu} -> {{If[mu == dir && x[[mu]] == 3, -1, 1]}}], {1, 2}]],
                pts[{4, 4}]
              ]
            ]
          ]
        ]
      },
      With[{
          e1 = moved[
            Function[{y, nu}, o2[0.5 * Sin[1.3 * y[[1]] + 2.1 * y[[2]] + 0.7 * nu], nu == 1 && y[[1]] == 3]],
            Function[y, o2[0.3 + 0.1 * y[[1]] - 0.2 * y[[2]], OddQ[y[[2]]]]],
            {4, 4}
          ],
          e2 = moved[
            Function[{y, nu}, o2[0.5 * Sin[1.3 * y[[1]] + 2.1 * y[[2]] + 0.7 * nu + 0.8], nu == 2 && y[[2]] == 3]],
            Function[y, o2[0.2 + 0.15 * y[[1]] - 0.1 * y[[2]], OddQ[y[[1]] * y[[2]] + y[[2]]]]],
            {4, 4}
          ],
          f1 = moved[
            Function[{y, nu},
              o3[
                0.5 * Sin[1.3 * y[[1]] + 2.1 * y[[2]] + 0.9 * y[[3]] + 0.7 * nu],
                {Cos[y[[1]] + nu], Sin[2 * y[[2]] + nu], 0.5 + 0.2 * y[[3]]},
                nu == 1 && y[[1]] == 2
              ]
            ],
            Function[y,
              o3[
                0.2 + 0.15 * y[[1]] - 0.2 * y[[2]] + 0.1 * y[[3]],
                {1., y[[1]] + 1., y[[2]] - 1.5 + 0.5 * y[[3]]},
                OddQ[y[[2]] + y[[1]] * y[[3]]]
              ]
            ],
            {3, 3, 3}
          ],
          f2 = moved[
            Function[{y, nu},
              o2[0.5 * Sin[1.3 * y[[1]] + 2.1 * y[[2]] + 0.9 * y[[3]] + 0.7 * nu + 0.8], nu == 3 && y[[3]] == 2]
            ],
            Function[y, o2[0.2 + 0.15 * y[[1]] - 0.1 * y[[2]] + 0.05 * y[[3]], OddQ[y[[1]] * y[[2]] + y[[3]]]]],
            {3, 3, 3}
          ],
          report = Function[{a, b, sides},
            With[{
                first = StiefelWhitneyFlux[a, sides],
                second = StiefelWhitneyFlux[b, sides],
                zt = LiftedFlux[sumLifts[a, b], sides],
                zo = LiftedFlux[sumLifts[b, a], sides]
              },
              {
                CochainEqualQ[zt, first[[2]] + second[[2]] + Cup[second[[1]], first[[1]]], sides, Modulus -> 2],
                CochainEqualQ[zo, first[[2]] + second[[2]] + Cup[first[[1]], second[[1]]], sides, Modulus -> 2],
                CochainEqualQ[zt - zo, Coboundary[HigherCup[1][first[[1]], second[[1]]]], sides, Modulus -> 2],
                Total[
                  Map[Function[cell, Mod[CochainValue[zt, cell] - CochainValue[zo, cell], 2]], LCells[sides, 2]]
                ],
                {total[first[[2]], sides], total[second[[2]], sides], total[zt, sides], total[zo, sides]}
              }
            ]
          ]
        },
        With[{lifts = sumLifts[e1, e2]},
          {
            report[e1, e2, {4, 4}],
            report[f1, f2, {3, 3, 3}],
            CochainEqualQ[
              LiftedFlux[
                Association[
                  KeyValueMap[
                    Function[{key, u}, key -> If[MemberQ[{{{1, 1}, 1}, {{2, 3}, 2}}, key], -u, u]],
                    lifts
                  ]
                ],
                {4, 4}
              ],
              LiftedFlux[lifts, {4, 4}] +
                Coboundary[PeriodicCochain[1, {4, 4}, <|{{1, 1}, {1}} -> 1, {{2, 3}, {2}} -> 1|>]],
              {4, 4},
              Modulus -> 2
            ],
            CochainEqualQ[LiftedFlux[Map[PinLift, e1], {4, 4}], StiefelWhitneyFlux[e1, {4, 4}][[2]], {4, 4}],
            {
              WhitneySumLift[{{-1}}, {{1}}],
              WhitneySumLift[{{1}}, {{-1}}],
              WhitneySumLift[{{-1}}, {{-1}}],
              WhitneySumLift[{{1}}, {{1}}]
            },
            Table[
              CochainValue[LiftedFlux[sumLifts[line[1], line[2]], {4, 4}], {i, j}, {1, 2}],
              {i, 0, 3}, {j, 0, 3}
            ],
            total[LiftedFlux[sumLifts[line[2], line[1]], {4, 4}], {4, 4}],
            total[LiftedFlux[sumLifts[line[1], line[1]], {4, 4}], {4, 4}],
            LiftedFlux[sumLifts[Association[line[1], {{1, 1}, 1} -> {{-1}}], line[2]], {4, 4}],
            LiftedFlux[<||>, {4, 4}]
          }
        ]
      ]
    ]
  ],
  {
    {True, True, True, 12, {0, 0, 7, 7}},
    {True, True, True, 16, {0, 0, 35, 35}},
    True,
    True,
    {
      {{0, 1}, {1, 0}},
      {{0, -I}, {I, 0}},
      {{I, 0}, {0, -I}},
      {{1, 0}, {0, 1}}
    },
    {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 1}},
    1,
    0,
    $Failed,
    $Failed
  },
  TestID -> "NonAbelian-whitney-sum"
]

(* the Stiefel-Whitney cochains on simplices
   (reference/simplexflux_reference.py; Eqs. (5), (11)-(15), (23) of
   arXiv:2412.18796): two O(2) fields on the complex with all the simplices
   on the vertices 0, ..., 4, with reflections at the vertices 1, 4 and 1, 2.
   On the triangles 012, 013, ..., 234: z1, z2 and the cochain of the lifts
   WhitneySumLift; it is z1 + z2 + Cup[s2, s1] mod 2, in the other order
   z1 + z2 + Cup[s1, s2], and the two differ by the coboundary of the cup-1
   product.  After renaming the vertices as 3, 0, 4, 1, 2: z1 has the same
   values on the images of the triangles; the cochain of the direct sum
   changes by the sum of s1 s2 over the reversed edges.  Its coboundary is
   even on the five tetrahedra *)

VerificationTest[
  With[{
      o2 = Function[{t, flip}, RotationMatrix[t] . DiagonalMatrix[{If[flip, -1., 1.], 1.}]],
      triangles = Subsets[Range[0, 4], {3}],
      perm = {3, 0, 4, 1, 2}
    },
    With[{
        edgeField = Function[{phase, flips},
          Association[
            Map[
              Function[e,
                e -> o2[0.5 + 0.9 * e[[1]], MemberQ[flips, e[[1]]]] .
                  RotationMatrix[0.4 * Sin[1.1 * e[[1]] + 2.3 * e[[2]] + phase]] .
                  Transpose[o2[0.5 + 0.9 * e[[2]], MemberQ[flips, e[[2]]]]]
              ],
              Subsets[Range[0, 4], {2}]
            ]
          ]
        ],
        renamed = Function[links,
          Association[
            KeyValueMap[
              Function[{e, w},
                If[perm[[e[[1]] + 1]] < perm[[e[[2]] + 1]],
                  {perm[[e[[1]] + 1]], perm[[e[[2]] + 1]]} -> w,
                  {perm[[e[[2]] + 1]], perm[[e[[1]] + 1]]} -> Transpose[w]
                ]
              ],
              links
            ]
          ]
        ],
        sumLifts = Function[{a, b},
          Association[KeyValueMap[Function[{e, w}, e -> WhitneySumLift[w, Lookup[b, Key[e]]]], a]]
        ],
        onTriangles = Function[c, Map[Function[tri, SimplexValue[c, tri]], triangles]],
        onImages = Function[c, Map[Function[tri, SimplexValue[c, Sort[perm[[tri + 1]]]]], triangles]]
      },
      With[{e1 = edgeField[0., {1, 4}], e2 = edgeField[0.8, {1, 2}]},
        With[{
            first = SimplexStiefelWhitneyFlux[e1],
            second = SimplexStiefelWhitneyFlux[e2],
            zt = SimplexLiftedFlux[sumLifts[e1, e2]],
            zo = SimplexLiftedFlux[sumLifts[e2, e1]],
            zr = SimplexStiefelWhitneyFlux[renamed[e1]],
            ztr = SimplexLiftedFlux[sumLifts[renamed[e1], renamed[e2]]]
          },
          {
            onTriangles[first[[2]]],
            onTriangles[second[[2]]],
            onTriangles[zt],
            Mod[onTriangles[zt - first[[2]] - second[[2]] - Cup[second[[1]], first[[1]]]], 2],
            Mod[onTriangles[zo - first[[2]] - second[[2]] - Cup[first[[1]], second[[1]]]], 2],
            Mod[onTriangles[zt - zo - Coboundary[HigherCup[1][first[[1]], second[[1]]]]], 2],
            onImages[zr[[2]]],
            onImages[ztr],
            Mod[
              onImages[ztr] - onTriangles[zt] -
                Map[
                  Function[tri,
                    Total[
                      Map[
                        Function[e,
                          If[perm[[e[[1]] + 1]] > perm[[e[[2]] + 1]],
                            SimplexValue[first[[1]], e] * SimplexValue[second[[1]], e],
                            0
                          ]
                        ],
                        Subsets[tri, {2}]
                      ]
                    ]
                  ],
                  triangles
                ],
              2
            ],
            Map[Function[tet, Mod[SimplexValue[Coboundary[zt], tet], 2]], Subsets[Range[0, 4], {4}]],
            SimplexValue[SimplexLiftedFlux[<||>], {0, 1, 2}],
            SimplexStiefelWhitneyFlux[<|{0, 1} -> 1|>]
          }
        ]
      ]
    ]
  ],
  {
    {1, 1, 1, 0, 0, 0, 0, 0, 0, 0},
    {0, 1, 0, 1, 0, 1, 0, 0, 0, 0},
    {0, 1, 1, 1, 1, 1, 0, 0, 1, 1},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {1, 1, 1, 0, 0, 0, 0, 0, 0, 0},
    {1, 0, 0, 1, 0, 1, 0, 1, 1, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0},
    Indeterminate,
    $Failed
  },
  TestID -> "NonAbelian-simplex-flux"
]

(* a plaquette of the cubic lattice and its two triangles
   (reference/simplexflux_reference.py): two O(2) fields on 2 x 2 after gauge
   transformations with reflections, with the lifts WhitneySumLift.  The
   cochain of LiftedFlux on the four plaquettes; then, for the plaquette at x
   with the corners 0, 1, 2, 3 = x, x + 1, x + 2, x + 1 + 2 and with
   (-1)^x1 times the product of the lifts of 01 and 13 on the diagonal 03,
   the values on the triangles {0, 1, 3} and {0, 2, 3}: their sum is the
   value on the plaquette mod 2 *)

VerificationTest[
  With[{
      o2 = Function[{t, flip}, RotationMatrix[t] . DiagonalMatrix[{If[flip, -1., 1.], 1.}]],
      pts = Tuples[{{0, 1}, {0, 1}}]
    },
    With[{
        field = Function[{phase, gauge},
          Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      {x, mu} -> gauge[x] .
                        RotationMatrix[0.5 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * mu + phase]] .
                        Transpose[gauge[Mod[x + UnitVector[2, mu], {2, 2}]]]
                    ],
                    {1, 2}
                  ]
                ],
                pts
              ]
            ]
          ]
        ]
      },
      With[{
          a = field[0., Function[y, o2[0.3 + 0.1 * y[[1]] - 0.2 * y[[2]], OddQ[y[[2]]]]]],
          b = field[0.8, Function[y, o2[0.2 + 0.15 * y[[1]] - 0.1 * y[[2]], OddQ[y[[1]] * y[[2]] + y[[2]]]]]]
        },
        With[{
            lifts = Association[KeyValueMap[Function[{key, w}, key -> WhitneySumLift[w, Lookup[b, Key[key]]]], a]]
          },
          With[{
              cut = Function[x,
                SimplexLiftedFlux[
                  Association[
                    {0, 1} -> Lookup[lifts, Key[{x, 1}]],
                    {1, 3} -> Lookup[lifts, Key[{Mod[x + {1, 0}, {2, 2}], 2}]],
                    {0, 2} -> Lookup[lifts, Key[{x, 2}]],
                    {2, 3} -> Lookup[lifts, Key[{Mod[x + {0, 1}, {2, 2}], 1}]],
                    {0, 3} -> (-1)^x[[1]] *
                      (Lookup[lifts, Key[{x, 1}]] . Lookup[lifts, Key[{Mod[x + {1, 0}, {2, 2}], 2}]])
                  ]
                ]
              ]
            },
            {
              Map[Function[x, CochainValue[LiftedFlux[lifts, {2, 2}], x, {1, 2}]], pts],
              Map[Function[x, {SimplexValue[cut[x], {0, 1, 3}], SimplexValue[cut[x], {0, 2, 3}]}], pts]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {0, 1, 0, 1},
    {{0, 0}, {0, 1}, {1, 1}, {1, 0}}
  },
  TestID -> "NonAbelian-simplex-plaquette"
]

(* w1 and w2 on a closed surface (reference/surface_reference.py; Sec. II B
   to II D of arXiv:2412.18796): the projective plane with 6 vertices and 10
   triangles.  The cocycle that is 1 on the five edges below is not a
   coboundary, and L is its line bundle.  For sums of copies of L and of the
   trivial line bundle, after a gauge transformation with reflections, the
   sum of z over all the triangles (the value of w2) and the sum of s along
   the loop 0, 1, 2, which is not contractible (the value of w1): for
   1 + 1, L + 1, L + L in O(2) and L + 1 + 1, L + L + 1, L + L + L in O(3).
   The bundle L + L has w1 = 0 and w2 = 1.  Then z of L + L on the ten
   triangles, the same on their images after renaming the vertices, z of
   L + L + L, and the sum of the cup product of the cocycle with itself *)

VerificationTest[
  With[{
      triangles = {{0, 1, 3}, {0, 1, 5}, {0, 2, 3}, {0, 2, 4}, {0, 4, 5}, {1, 2, 4}, {1, 2, 5}, {1, 3, 4}, {2, 3, 5}, {3, 4, 5}},
      twisted = {{0, 1}, {0, 3}, {1, 5}, {2, 3}, {2, 5}},
      perm = {4, 2, 5, 0, 3, 1}
    },
    With[{
        edgeList = Union[Flatten[Map[Function[tri, Subsets[tri, {2}]], triangles], 1]],
        gauge2 = Function[i, RotationMatrix[0.5 + 1.3 * i] . DiagonalMatrix[{If[MemberQ[{1, 4}, i], -1., 1.], 1.}]],
        gauge3 = Function[i,
          RotationMatrix[0.7 + i, {1., 0.4 * i + 1., i - 1.2}] . DiagonalMatrix[{If[MemberQ[{1, 4}, i], -1., 1.], 1., 1.}]
        ],
        cocycle = Cochain[1, Function[verts, If[MemberQ[twisted, verts], 1, 0]]],
        onTriangles = Function[c, Map[Function[tri, SimplexValue[c, tri]], triangles]],
        renamed = Function[links,
          Association[
            KeyValueMap[
              Function[{e, w},
                If[perm[[e[[1]] + 1]] < perm[[e[[2]] + 1]],
                  {perm[[e[[1]] + 1]], perm[[e[[2]] + 1]]} -> w,
                  {perm[[e[[2]] + 1]], perm[[e[[1]] + 1]]} -> Transpose[w]
                ]
              ],
              links
            ]
          ]
        ]
      },
      With[{
          bundle = Function[{gauge, mask},
            Association[
              Map[
                Function[e,
                  e -> gauge[e[[1]]] .
                    DiagonalMatrix[(-1)^(mask * If[MemberQ[twisted, e], 1, 0])] .
                    Transpose[gauge[e[[2]]]]
                ],
                edgeList
              ]
            ]
          ],
          classes = Function[links,
            With[{sz = SimplexStiefelWhitneyFlux[links]},
              {
                Mod[Total[onTriangles[sz[[2]]]], 2],
                Mod[SimplexValue[sz[[1]], {0, 1}] + SimplexValue[sz[[1]], {1, 2}] + SimplexValue[sz[[1]], {0, 2}], 2]
              }
            ]
          ]
        },
        {
          Length[edgeList],
          Map[Function[mask, classes[bundle[gauge2, mask]]], {{0, 0}, {1, 0}, {1, 1}}],
          Map[Function[mask, classes[bundle[gauge3, mask]]], {{1, 0, 0}, {1, 1, 0}, {1, 1, 1}}],
          onTriangles[SimplexStiefelWhitneyFlux[bundle[gauge2, {1, 1}]][[2]]],
          Map[
            Function[tri,
              SimplexValue[SimplexStiefelWhitneyFlux[renamed[bundle[gauge2, {1, 1}]]][[2]], Sort[perm[[tri + 1]]]]
            ],
            triangles
          ],
          onTriangles[SimplexStiefelWhitneyFlux[bundle[gauge3, {1, 1, 1}]][[2]]],
          Mod[Total[onTriangles[Cup[cocycle, cocycle]]], 2]
        }
      ]
    ]
  ],
  {
    15,
    {{0, 0}, {0, 1}, {1, 0}},
    {{0, 1}, {1, 0}, {1, 1}},
    {0, 0, 0, 0, 0, 1, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 1, 0, 0, 0, 0},
    {1, 0, 0, 0, 0, 1, 1, 1, 0, 1},
    1
  },
  TestID -> "NonAbelian-surface-rp2"
]

(* the same on the torus with 7 vertices and 14 triangles
   (reference/surface_reference.py), with two cocycles a and b whose classes
   are a basis.  The sum of z for La + Lb, Lb + La, La + La, Lb + Lb and
   La + 1; the sums of the cup products of a and b.  Then two SO(2) fields,
   the rotations by the angles t on the edges: for the integers n with
   t01 + t12 - t02 = F + 2 Pi n and F between -Pi and Pi, z is n mod 2 on
   every triangle, and with the signs of the triangles of an orientation, the
   sum of the signs times F is 2 Pi times the first Chern number c of the
   field, 1 and 2 here; the sum of z is c mod 2.  For each field: z, n, c *)

VerificationTest[
  With[{
      triangles = {{0, 1, 3}, {0, 1, 5}, {0, 2, 3}, {0, 2, 6}, {0, 4, 5}, {0, 4, 6}, {1, 2, 4},
        {1, 2, 6}, {1, 3, 4}, {1, 5, 6}, {2, 3, 5}, {2, 4, 5}, {3, 4, 6}, {3, 5, 6}},
      signs = {1, -1, -1, 1, 1, -1, 1, -1, -1, 1, 1, -1, 1, -1},
      first = {{0, 1}, {0, 2}, {0, 3}, {1, 5}, {1, 6}, {2, 6}},
      second = {{0, 1}, {0, 4}, {0, 5}, {1, 3}, {3, 4}, {4, 6}}
    },
    With[{
        edgeList = Union[Flatten[Map[Function[tri, Subsets[tri, {2}]], triangles], 1]],
        gauge = Function[i, RotationMatrix[0.4 + 1.3 * i] . DiagonalMatrix[{If[MemberQ[{1, 3, 6}, i], -1., 1.], 1.}]],
        ca = Cochain[1, Function[verts, If[MemberQ[first, verts], 1, 0]]],
        cb = Cochain[1, Function[verts, If[MemberQ[second, verts], 1, 0]]],
        onTriangles = Function[c, Map[Function[tri, SimplexValue[c, tri]], triangles]]
      },
      With[{
          bundle = Function[{ea, eb},
            Association[
              Map[
                Function[e,
                  e -> gauge[e[[1]]] .
                    DiagonalMatrix[{If[MemberQ[ea, e], -1, 1], If[MemberQ[eb, e], -1, 1]}] .
                    Transpose[gauge[e[[2]]]]
                ],
                edgeList
              ]
            ]
          ],
          angleField = Function[{amp, p, q, phase},
            Association[Map[Function[e, e -> amp * Sin[p * e[[1]] + q * e[[2]] + phase]], edgeList]]
          ]
        },
        {
          Length[edgeList],
          Map[
            Function[pair, Mod[Total[onTriangles[SimplexStiefelWhitneyFlux[bundle[pair[[1]], pair[[2]]]][[2]]]], 2]],
            {{first, second}, {second, first}, {first, first}, {second, second}, {first, {}}}
          ],
          Mod[
            {
              {Total[onTriangles[Cup[ca, ca]]], Total[onTriangles[Cup[ca, cb]]]},
              {Total[onTriangles[Cup[cb, ca]]], Total[onTriangles[Cup[cb, cb]]]}
            },
            2
          ],
          Map[
            Function[angles,
              With[{
                  raw = Map[
                    Function[tri,
                      Lookup[angles, Key[tri[[{1, 2}]]]] + Lookup[angles, Key[tri[[{2, 3}]]]] -
                        Lookup[angles, Key[tri[[{1, 3}]]]]
                    ],
                    triangles
                  ]
                },
                With[{winding = Round[raw / (2 Pi)]},
                  {
                    onTriangles[SimplexStiefelWhitneyFlux[Map[RotationMatrix, angles]][[2]]],
                    winding,
                    Round[Total[signs * (raw - 2 Pi * winding)] / (2 Pi)]
                  }
                ]
              ]
            ],
            {angleField[1.5, 1.7, 0.7, 3.8], angleField[1.8, 2.3, 1.9, 0.1]}
          ]
        }
      ]
    ]
  ],
  {
    21,
    {1, 1, 0, 0, 0},
    {{0, 1}, {1, 0}},
    {
      {
        {0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
        {0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
        1
      },
      {
        {1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0},
        {1, 0, 0, 0, 0, 1, 0, 0, 1, -1, -1, 0, 1, 0},
        2
      }
    }
  },
  TestID -> "NonAbelian-surface-torus"
]

(* frames of the lowest bands and the links between them
   (reference/band_reference.py; Sec. III and Eq. (4) of arXiv:2412.18796):
   the model of Eq. (27) with m = 1 at k = (0.7, 1.9).  The frame of the two
   lowest eigenvectors is orthonormal and spans the image of the projector
   (1 - H / E) / 2.  The frame fixed by trial vectors is
   P T (T^T P T)^(-1/2), with the numbers of the reference.  The link to the
   frame at k = (1.2, 2.4): the numbers of the reference; it is orthogonal,
   its transpose times the overlap is symmetric, with the sum of the
   singular values of the overlap as its trace (the maximum over O(2)).
   Then a link of two frames of rank 1, and the cases without a result: no
   gap, a matrix that is not symmetric, orthogonal frames *)

VerificationTest[
  With[{
      sxs0 = KroneckerProduct[PauliMatrix[1], IdentityMatrix[2]],
      sysy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]],
      szs0 = KroneckerProduct[PauliMatrix[3], IdentityMatrix[2]],
      trial = Table[Sin[0.3 + 1.1 * i + 1.7 * j + 0.4 * i * j], {i, 1, 4}, {j, 1, 2}]
    },
    With[{
        model = Function[k, Sin[k[[1]]] * sxs0 + Sin[k[[2]]] * sysy + (1. - Cos[k[[1]]] - Cos[k[[2]]]) * szs0],
        energy = Function[k, Sqrt[Sin[k[[1]]]^2 + Sin[k[[2]]]^2 + (1. - Cos[k[[1]]] - Cos[k[[2]]])^2]]
      },
      With[{
          ha = model[{0.7, 1.9}],
          projector = (IdentityMatrix[4] - model[{0.7, 1.9}] / energy[{0.7, 1.9}]) / 2
        },
        With[{
            free = OccupiedFrame[ha, 2],
            first = OccupiedFrame[ha, 2, trial],
            second = OccupiedFrame[model[{1.2, 2.4}], 2, trial]
          },
          With[{link = OverlapLink[first, second], overlap = Transpose[first] . second},
            {
              Dimensions[free],
              Max[Abs[Flatten[Transpose[free] . free - IdentityMatrix[2]]]] < 10^-12,
              Max[Abs[Flatten[free . Transpose[free] - projector]]] < 10^-12,
              Max[
                Abs[
                  Flatten[
                    first - projector . trial . MatrixPower[Transpose[trial] . projector . trial, -1/2]
                  ]
                ]
              ] < 10^-10,
              Max[
                Abs[
                  Flatten[
                    first - {{-0.127022398, -0.5144378826}, {-0.5144378826, 0.127022398},
                      {0.7950008466, 0.2952839806}, {0.2952839806, -0.7950008466}}
                  ]
                ]
              ] < 10^-8,
              Max[Abs[Flatten[link - {{0.9887606599, 0.1495070484}, {-0.1495070484, 0.9887606599}}]]] < 10^-8,
              Max[Abs[Flatten[Transpose[link] . link - IdentityMatrix[2]]]] < 10^-12,
              Max[Abs[Flatten[Transpose[link] . overlap - Transpose[Transpose[link] . overlap]]]] < 10^-12,
              Abs[Tr[Transpose[link] . overlap] - Total[SingularValueList[overlap]]] < 10^-12,
              OverlapLink[{{1.}, {0.}}, {{-0.6}, {0.8}}],
              OccupiedFrame[DiagonalMatrix[{1., 1., 2.}], 1],
              OccupiedFrame[{{0., 1.}, {0., 0.}}, 1],
              OverlapLink[{{1.}, {0.}}, {{0.}, {1.}}]
            }
          ]
        ]
      ]
    ]
  ],
  {{4, 2}, True, True, True, True, True, True, True, True, {{-1.}}, $Failed, $Failed, $Failed},
  TestID -> "NonAbelian-band-frames"
]

(* the second Stiefel-Whitney number of a band model
   (reference/band_reference.py; Eqs. (27), (28) of arXiv:2412.18796):
   H = sin kx sx.s0 + sin ky sy.sy + (m - cos kx - cos ky) sz.s0 with the two
   lowest bands, on the 6 x 6 mesh.  For m = -3, -1, 1, 3: the sum of z over
   the plaquettes and the sums of s along the two cycles, all mod 2; the first
   is 1 for 0 < |m| < 2.  The same for m = 1 with trial vectors that depend on
   the site (another gauge).  At m = 2 the gap closes at k = 0 and there is
   no result.  Then z for m = 1 on the 16 plaquettes of the 4 x 4 mesh, and
   the 8 x 8 model H + sz.s0 with a fixed symmetric perturbation and the four
   lowest bands, for m = 1 and 3 *)

VerificationTest[
  With[{
      sxs0 = KroneckerProduct[PauliMatrix[1], IdentityMatrix[2]],
      sysy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]],
      szs0 = KroneckerProduct[PauliMatrix[3], IdentityMatrix[2]],
      extra = Table[
        (Sin[1.7 * i + 2.3 * j + 0.5 * i * j] + Sin[1.7 * j + 2.3 * i + 0.5 * i * j]) / 2,
        {i, 1, 8}, {j, 1, 8}
      ]
    },
    With[{
        model = Function[m,
          Function[k, Sin[k[[1]]] * sxs0 + Sin[k[[2]]] * sysy + (m - Cos[k[[1]]] - Cos[k[[2]]]) * szs0]
        ],
        summary = Function[{links, size},
          With[{sz = StiefelWhitneyFlux[links, size]},
            {
              Mod[
                Total[
                  Map[
                    Function[x, CochainValue[sz[[2]], x, {1, 2}]],
                    Tuples[Map[Function[len, Range[0, len - 1]], size]]
                  ]
                ],
                2
              ],
              Mod[Total[Map[Function[step, CochainValue[sz[[1]], {step, 0}, {1}]], Range[0, size[[1]] - 1]]], 2],
              Mod[Total[Map[Function[step, CochainValue[sz[[1]], {0, step}, {2}]], Range[0, size[[2]] - 1]]], 2]
            }
          ]
        ]
      },
      With[{
          large = Function[mass,
            Function[momentum, ArrayFlatten[{{model[mass][momentum], 0}, {0, szs0}}] + 0.2 * extra]
          ]
        },
        {
          Map[Function[m, summary[BandLinks[model[m], 2, {6, 6}], {6, 6}]], {-3., -1., 1., 3.}],
          summary[
            BandLinks[model[1.], 2, {6, 6},
              Function[x,
                Table[
                  Sin[1. + 2.3 * i + 1.3 * j + 2.23 * i * j + 1.1 * x[[1]] + 0.4 * x[[2]]],
                  {i, 1, 4}, {j, 1, 2}
                ]
              ]
            ],
            {6, 6}
          ],
          BandLinks[model[2.], 2, {6, 6}],
          Map[
            Function[x, CochainValue[StiefelWhitneyFlux[BandLinks[model[1.], 2, {4, 4}], {4, 4}][[2]], x, {1, 2}]],
            Tuples[{Range[0, 3], Range[0, 3]}]
          ],
          Map[Function[m, summary[BandLinks[large[m], 4, {6, 6}], {6, 6}]], {1., 3.}]
        }
      ]
    ]
  ],
  {
    {{0, 0, 0}, {1, 0, 0}, {1, 0, 0}, {0, 0, 0}},
    {1, 0, 0},
    $Failed,
    {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {{1, 0, 0}, {0, 0, 0}}
  },
  TestID -> "NonAbelian-band-model"
]

(* the Whitney sum formula for band models (reference/band_reference.py;
   Eqs. (29)-(31) of arXiv:2412.18796): the direct sum of
   sin kx sx + (mx - cos kx) sz and sin ky sx + (my - cos ky) sz, with the
   two lowest bands on the 6 x 6 mesh.  For (mx, my) = (0.5, 0.5),
   (0.5, 1.5), (1.5, 0.5), (1.5, 1.5), (-0.5, 0.5): the sum of z and the sums
   of s along the kx and the ky cycle; the sum of s is 1 along kx for
   |mx| < 1 and along ky for |my| < 1, and the sum of z is their product.
   Then z for (0.5, 0.5) on the 4 x 4 mesh, and the lowest band of one
   summand alone, where the links are signs: the number of negative links
   along the kx cycle mod 2, for m = 0.5 and 1.5 *)

VerificationTest[
  With[{
      block = Function[{m, t}, Sin[t] * PauliMatrix[1] + (m - Cos[t]) * PauliMatrix[3]],
      summary = Function[{links, size},
        With[{sz = StiefelWhitneyFlux[links, size]},
          {
            Mod[
              Total[
                Map[
                  Function[x, CochainValue[sz[[2]], x, {1, 2}]],
                  Tuples[Map[Function[len, Range[0, len - 1]], size]]
                ]
              ],
              2
            ],
            Mod[Total[Map[Function[step, CochainValue[sz[[1]], {step, 0}, {1}]], Range[0, size[[1]] - 1]]], 2],
            Mod[Total[Map[Function[step, CochainValue[sz[[1]], {0, step}, {2}]], Range[0, size[[2]] - 1]]], 2]
          }
        ]
      ]
    },
    With[{
        model = Function[{mx, my},
          Function[k, ArrayFlatten[{{block[mx, k[[1]]], 0}, {0, block[my, k[[2]]]}}]]
        ]
      },
      {
        Map[
          Function[pair, summary[BandLinks[model[pair[[1]], pair[[2]]], 2, {6, 6}], {6, 6}]],
          {{0.5, 0.5}, {0.5, 1.5}, {1.5, 0.5}, {1.5, 1.5}, {-0.5, 0.5}}
        ],
        Map[
          Function[x, CochainValue[StiefelWhitneyFlux[BandLinks[model[0.5, 0.5], 2, {4, 4}], {4, 4}][[2]], x, {1, 2}]],
          Tuples[{Range[0, 3], Range[0, 3]}]
        ],
        Map[
          Function[m,
            With[{signs = BandLinks[Function[k, block[m, k[[1]]]], 1, {6, 6}]},
              Mod[
                Total[Map[Function[step, If[Lookup[signs, Key[{{step, 0}, 1}]][[1, 1]] > 0, 0, 1]], Range[0, 5]]],
                2
              ]
            ]
          ],
          {0.5, 1.5}
        ]
      }
    ]
  ],
  {
    {{1, 1, 1}, {0, 1, 0}, {0, 0, 1}, {0, 0, 0}, {1, 1, 1}},
    {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {1, 0}
  },
  TestID -> "NonAbelian-band-whitney"
]

(* bundles from projectors on the icosahedron, a triangulation of the sphere
   with 12 vertices (reference/tangent_reference.py): frames of the image
   of a projector at the vertices, fixed by trial vectors, and the links
   OverlapLink of the 30 edges.  The tangent bundle, the planes orthogonal to
   the position vector: z on the 20 triangles and its sum, 0.  The bundle of
   the spin-1/2 states, the image of (1 + p.sigma) / 2 in C^2 = R^4: z and
   its sum, 1 (the Chern number mod 2).  The same with a trivial line added
   and a rotation at every vertex, an SO(3) field: the sum of z is 1 *)

VerificationTest[
  With[{golden = N[GoldenRatio]},
    With[{
        raw = Join[
          Flatten[Table[{0., s1, s2 * golden}, {s1, {1, -1}}, {s2, {1, -1}}], 1],
          Flatten[Table[{s1, s2 * golden, 0.}, {s1, {1, -1}}, {s2, {1, -1}}], 1],
          Flatten[Table[{s2 * golden, 0., s1}, {s1, {1, -1}}, {s2, {1, -1}}], 1]
        ],
        trial = Function[{n, r}, Table[Sin[0.4 + 0.4 * i + 0.7 * j + 1.7 * i * j], {i, 1, n}, {j, 1, r}]]
      },
      With[{
          pts = Map[Normalize, raw],
          faces = Select[Subsets[Range[12], {3}],
            Function[tri, AllTrue[Subsets[tri, {2}], Function[e, Abs[Norm[raw[[e[[1]]]] - raw[[e[[2]]]]] - 2] < 10^-9]]]
          ]
        },
        With[{
            edgeList = Union[Flatten[Map[Function[tri, Subsets[tri, {2}]], faces], 1]],
            spin = Function[q,
              With[{pc = (IdentityMatrix[2] + q[[1]] * PauliMatrix[1] + q[[2]] * PauliMatrix[2] + q[[3]] * PauliMatrix[3]) / 2},
                ArrayFlatten[{{Re[pc], -Im[pc]}, {Im[pc], Re[pc]}}]
              ]
            ]
          },
          With[{
              linksOf = Function[frames,
                Association[Map[Function[e, e -> OverlapLink[frames[[e[[1]]]], frames[[e[[2]]]]]], edgeList]]
              ],
              onFaces = Function[c, Map[Function[tri, SimplexValue[c, tri]], faces]]
            },
            With[{
                tangent = linksOf[
                  Map[Function[p, OccupiedFrame[Outer[Times, p, p] - IdentityMatrix[3], 2, trial[3, 2]]], pts]
                ],
                spinor = linksOf[Map[Function[p, OccupiedFrame[-spin[p], 2, trial[4, 2]]], pts]]
              },
              With[{
                  wide = Association[
                    KeyValueMap[
                      Function[{e, w},
                        e -> RotationMatrix[0.7 + 0.8 * e[[1]], {1., 0.4 * e[[1]] + 1., e[[1]] - 1.2}] .
                          ArrayFlatten[{{w, 0}, {0, {{1}}}}] .
                          Transpose[RotationMatrix[0.7 + 0.8 * e[[2]], {1., 0.4 * e[[2]] + 1., e[[2]] - 1.2}]]
                      ],
                      spinor
                    ]
                  ]
                },
                {
                  Length[faces],
                  Length[edgeList],
                  onFaces[SimplexStiefelWhitneyFlux[tangent][[2]]],
                  Mod[Total[onFaces[SimplexStiefelWhitneyFlux[tangent][[2]]]], 2],
                  onFaces[SimplexStiefelWhitneyFlux[spinor][[2]]],
                  Mod[Total[onFaces[SimplexStiefelWhitneyFlux[spinor][[2]]]], 2],
                  Mod[Total[onFaces[SimplexStiefelWhitneyFlux[wide][[2]]]], 2]
                }
              ]
            ]
          ]
        ]
      ]
    ]
  ],
  {
    20,
    30,
    {0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0},
    0,
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0},
    1,
    1
  },
  TestID -> "NonAbelian-projector-sphere"
]

(* bundles from projectors on the projective plane with 6 vertices, the
   icosahedron with opposite points identified
   (reference/tangent_reference.py): at every vertex a line through the
   origin of R^3.  L is the bundle of the lines and E that of the planes
   orthogonal to them; the loop 0, 1, 2 is not a triangle.  The number of
   negative links of L on the loop mod 2 (w1 of L); for E: z on the ten
   triangles, its sum and the sum of s on the loop (w(E) = 1 + a + a^2, so
   that E is not a sum of line bundles); the tangent bundle, the links of E
   times the signs of L: the sum of z, the Euler number 1 mod 2; E + L with
   the lifts WhitneySumLift: the cochain, Cup[s of L, s of E], and z of E
   plus this cup product, which is the cochain of the lifts on every
   triangle; and the frames of R^3, a pure gauge: the sum of z *)

VerificationTest[
  With[{
      golden = N[GoldenRatio],
      triangles = {{0, 1, 4}, {0, 1, 5}, {0, 2, 3}, {0, 2, 4}, {0, 3, 5}, {1, 2, 3}, {1, 2, 5}, {1, 3, 4}, {2, 4, 5}, {3, 4, 5}},
      trial = Function[{n, r}, Table[Sin[0.4 + 0.4 * i + 0.7 * j + 1.7 * i * j], {i, 1, n}, {j, 1, r}]]
    },
    With[{
        lines = Map[Normalize,
          {{0., 1., golden}, {0., 1., -golden}, {1., golden, 0.}, {1., -golden, 0.}, {golden, 0., 1.}, {-golden, 0., 1.}}
        ],
        edgeList = Union[Flatten[Map[Function[tri, Subsets[tri, {2}]], triangles], 1]],
        onTriangles = Function[c, Map[Function[tri, SimplexValue[c, tri]], triangles]]
      },
      With[{
          lineFrames = Map[Function[p, OccupiedFrame[-Outer[Times, p, p], 1, trial[3, 1]]], lines],
          planeFrames = Map[Function[p, OccupiedFrame[Outer[Times, p, p], 2, trial[3, 2]]], lines]
        },
        With[{
            lineLinks = Association[
              Map[Function[e, e -> OverlapLink[lineFrames[[e[[1]] + 1]], lineFrames[[e[[2]] + 1]]]], edgeList]
            ],
            planeLinks = Association[
              Map[Function[e, e -> OverlapLink[planeFrames[[e[[1]] + 1]], planeFrames[[e[[2]] + 1]]]], edgeList]
            ]
          },
          With[{
              sLine = Cochain[1, Function[verts, If[Lookup[lineLinks, Key[verts]][[1, 1]] > 0, 0, 1]]],
              plane = SimplexStiefelWhitneyFlux[planeLinks],
              onLoop = Function[c, Mod[SimplexValue[c, {0, 1}] + SimplexValue[c, {1, 2}] + SimplexValue[c, {0, 2}], 2]]
            },
            {
              Length[edgeList],
              onLoop[sLine],
              onTriangles[plane[[2]]],
              Mod[Total[onTriangles[plane[[2]]]], 2],
              onLoop[plane[[1]]],
              Mod[
                Total[
                  onTriangles[
                    SimplexStiefelWhitneyFlux[
                      Association[
                        KeyValueMap[Function[{e, w}, e -> Lookup[lineLinks, Key[e]][[1, 1]] * w], planeLinks]
                      ]
                    ][[2]]
                  ]
                ],
                2
              ],
              onTriangles[
                SimplexLiftedFlux[
                  Association[
                    KeyValueMap[Function[{e, w}, e -> WhitneySumLift[w, Lookup[lineLinks, Key[e]]]], planeLinks]
                  ]
                ]
              ],
              Mod[onTriangles[Cup[sLine, plane[[1]]]], 2],
              Mod[onTriangles[plane[[2]] + Cup[sLine, plane[[1]]]], 2],
              Mod[
                Total[
                  onTriangles[
                    SimplexStiefelWhitneyFlux[
                      Association[
                        Map[
                          Function[e,
                            e -> Transpose[Join[planeFrames[[e[[1]] + 1]], lineFrames[[e[[1]] + 1]], 2]] .
                              Join[planeFrames[[e[[2]] + 1]], lineFrames[[e[[2]] + 1]], 2]
                          ],
                          edgeList
                        ]
                      ]
                    ][[2]]
                  ]
                ],
                2
              ]
            }
          ]
        ]
      ]
    ]
  ],
  {
    15,
    1,
    {0, 0, 0, 0, 1, 0, 0, 0, 0, 0},
    1,
    1,
    1,
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 1, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    0
  },
  TestID -> "NonAbelian-projector-projective-plane"
]

(* the links as parallel transport, and the angle of a triangle as its area
   (reference/geodesic_reference.py): four points on the sphere, frames of
   the tangent planes and of the spin-1/2 states fixed by trial vectors.
   The link of the points 1 and 2 (at an angle below Pi / 2) is the parallel
   transport along the arc of the great circle, written in the frames:
   Transpose[frame 1] . Transpose[rotation of 1 to 2] . frame 2.  For the
   points 1 and 4 (above Pi / 2) the determinant has the other sign.  For
   the triangle 1, 2, 3 the angle of the rotation w12 w23 w13^-1 is the
   solid angle A of the triangle for the tangent bundle, and A / 2 for the
   spin-1/2 states; 10^6 A rounded *)

VerificationTest[
  With[{
      pts = Map[Normalize, {{1., 0.2, 0.1}, {0.3, 1., -0.2}, {0.1, 0.4, 1.}, {-1., 0.3, 0.2}}],
      trial = Function[{n, r}, Table[Sin[0.4 + 0.4 * i + 0.7 * j + 1.7 * i * j], {i, 1, n}, {j, 1, r}]],
      spin = Function[q,
        With[{pc = (IdentityMatrix[2] + q[[1]] * PauliMatrix[1] + q[[2]] * PauliMatrix[2] + q[[3]] * PauliMatrix[3]) / 2},
          ArrayFlatten[{{Re[pc], -Im[pc]}, {Im[pc], Re[pc]}}]
        ]
      ],
      turn = Function[h, ArcTan[(h[[1, 1]] + h[[2, 2]]) / 2, Abs[h[[2, 1]] - h[[1, 2]]] / 2]]
    },
    With[{
        planes = Map[Function[p, OccupiedFrame[Outer[Times, p, p] - IdentityMatrix[3], 2, trial[3, 2]]], pts],
        states = Map[Function[p, OccupiedFrame[-spin[p], 2, trial[4, 2]]], pts],
        area = 2 * ArcTan[
          1 + pts[[1]] . pts[[2]] + pts[[2]] . pts[[3]] + pts[[3]] . pts[[1]],
          Abs[pts[[1]] . Cross[pts[[2]], pts[[3]]]]
        ]
      },
      With[{
          moved = Function[{a, b},
            Transpose[planes[[a]]] . Transpose[RotationMatrix[{pts[[a]], pts[[b]]}]] . planes[[b]]
          ],
          around = Function[frames,
            turn[
              OverlapLink[frames[[1]], frames[[2]]] . OverlapLink[frames[[2]], frames[[3]]] .
                Transpose[OverlapLink[frames[[1]], frames[[3]]]]
            ]
          ]
        },
        {
          Max[Abs[Flatten[OverlapLink[planes[[1]], planes[[2]]] - moved[1, 2]]]] < 10^-10,
          Round[Det[OverlapLink[planes[[1]], planes[[2]]]] * Det[moved[1, 2]]],
          Round[Det[OverlapLink[planes[[1]], planes[[4]]]] * Det[moved[1, 4]]],
          Round[10^6 * area],
          Abs[around[planes] - area] < 10^-10,
          Abs[2 * around[states] - area] < 10^-10
        }
      ]
    ]
  ],
  {True, 1, -1, 856244, True, True},
  TestID -> "NonAbelian-geodesic-transport"
]

(* the angles of the triangles are their areas, on a triangulation without
   symmetry (reference/geodesic_reference.py): the icosahedron with the
   vertex v moved by 0.2 {Sin[1.3 v + 0.5], Sin[2.1 v + 1.1],
   Sin[0.7 v + 2.3]} and projected to the sphere; the triangles are those of
   the icosahedron.  All edges have an angle below Pi / 2.  For the tangent
   bundle the angle of every triangle is its solid angle, and the sum is
   4 Pi (the Euler number 2); for the spin-1/2 states it is half the solid
   angle, and the sum is 2 Pi (the Chern number 1).  The smallest and the
   largest solid angle times 1000, rounded *)

VerificationTest[
  With[{golden = N[GoldenRatio]},
    With[{
        raw = Join[
          Flatten[Table[{0., s1, s2 * golden}, {s1, {1, -1}}, {s2, {1, -1}}], 1],
          Flatten[Table[{s1, s2 * golden, 0.}, {s1, {1, -1}}, {s2, {1, -1}}], 1],
          Flatten[Table[{s2 * golden, 0., s1}, {s1, {1, -1}}, {s2, {1, -1}}], 1]
        ],
        trial = Function[{n, r}, Table[Sin[0.4 + 0.4 * i + 0.7 * j + 1.7 * i * j], {i, 1, n}, {j, 1, r}]],
        spin = Function[q,
          With[{pc = (IdentityMatrix[2] + q[[1]] * PauliMatrix[1] + q[[2]] * PauliMatrix[2] + q[[3]] * PauliMatrix[3]) / 2},
            ArrayFlatten[{{Re[pc], -Im[pc]}, {Im[pc], Re[pc]}}]
          ]
        ],
        turn = Function[h, ArcTan[(h[[1, 1]] + h[[2, 2]]) / 2, Abs[h[[2, 1]] - h[[1, 2]]] / 2]]
      },
      With[{
          pts = Table[
            Normalize[raw[[v]] + 0.2 * {Sin[1.3 * v + 0.5], Sin[2.1 * v + 1.1], Sin[0.7 * v + 2.3]}],
            {v, 1, 12}
          ],
          faces = Select[Subsets[Range[12], {3}],
            Function[tri, AllTrue[Subsets[tri, {2}], Function[e, Abs[Norm[raw[[e[[1]]]] - raw[[e[[2]]]]] - 2] < 10^-9]]]
          ]
        },
        With[{
            planes = Map[Function[p, OccupiedFrame[Outer[Times, p, p] - IdentityMatrix[3], 2, trial[3, 2]]], pts],
            states = Map[Function[p, OccupiedFrame[-spin[p], 2, trial[4, 2]]], pts],
            areas = Map[
              Function[tri,
                2 * ArcTan[
                  1 + pts[[tri[[1]]]] . pts[[tri[[2]]]] + pts[[tri[[2]]]] . pts[[tri[[3]]]] + pts[[tri[[3]]]] . pts[[tri[[1]]]],
                  Abs[pts[[tri[[1]]]] . Cross[pts[[tri[[2]]]], pts[[tri[[3]]]]]]
                ]
              ],
              faces
            ],
            around = Function[{frames, corners},
              turn[
                OverlapLink[frames[[corners[[1]]]], frames[[corners[[2]]]]] .
                  OverlapLink[frames[[corners[[2]]]], frames[[corners[[3]]]]] .
                  Transpose[OverlapLink[frames[[corners[[1]]]], frames[[corners[[3]]]]]]
              ]
            ]
          },
          With[{
              flat = Map[Function[tri, around[planes, tri]], faces],
              half = Map[Function[tri, around[states, tri]], faces]
            },
            {
              Length[faces],
              Min[
                Map[
                  Function[e, pts[[e[[1]]]] . pts[[e[[2]]]]],
                  Union[Flatten[Map[Function[tri, Subsets[tri, {2}]], faces], 1]]
                ]
              ] > 0,
              Max[Abs[flat - areas]] < 10^-9,
              Abs[Total[flat] - 4 * Pi] < 10^-9,
              Max[Abs[2 * half - areas]] < 10^-9,
              Abs[Total[half] - 2 * Pi] < 10^-9,
              Round[1000 * Min[areas]],
              Round[1000 * Max[areas]]
            }
          ]
        ]
      ]
    ]
  ],
  {20, True, True, True, True, True, 473, 832},
  TestID -> "NonAbelian-geodesic-area"
]

(* how fine the mesh of a band model has to be
   (reference/meshcondition_reference.py): the model of Eq. (27) of
   arXiv:2412.18796 with the two lowest bands, where the sum of z is 1 for
   0 < |m| < 2 on a fine mesh.  On a mesh with L odd it is 0 for
   -2 < m < -2 Cos[Pi / L]: the plaquette around k = (Pi, Pi) has the angle
   Pi at m = -2 Cos[Pi / L] and not at m = -2.  A mesh with L even contains
   the point (Pi, Pi).  For m = -1.94, -1.66, -1.58, 1.9: the sum of z on
   the meshes L = 5, 6, 7 (-2 Cos[Pi / 5] = -1.618, -2 Cos[Pi / 7] = -1.802).
   At m = 1 - Cos[Pi / 5] the frames at the two neighbors of k = (Pi, 0) are
   orthogonal and there are no links.  At m = -2 Cos[Pi / 5] the plaquette
   around (Pi, Pi) of the mesh L = 5 has the angle Pi, and the others are
   below Pi / 2.  Then the lowest band of sin kx sx + (m - cos kx) sz
   (Eq. (29)), where the number of negative links along the kx cycle is odd
   for |m| < 1 on a fine mesh: on a mesh with L odd it is even for
   -1 < m < -Cos[Pi / L]; (L, m) = (5, -0.9), (5, -0.7), (6, -0.9), with
   -Cos[Pi / 5] = -0.809 *)

VerificationTest[
  With[{
      sxs0 = KroneckerProduct[PauliMatrix[1], IdentityMatrix[2]],
      sysy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]],
      szs0 = KroneckerProduct[PauliMatrix[3], IdentityMatrix[2]]
    },
    With[{
        model = Function[m,
          Function[k, Sin[k[[1]]] * sxs0 + Sin[k[[2]]] * sysy + (m - Cos[k[[1]]] - Cos[k[[2]]]) * szs0]
        ],
        block = Function[{m, t}, Sin[t] * PauliMatrix[1] + (m - Cos[t]) * PauliMatrix[3]],
        number = Function[{links, side},
          With[{sz = StiefelWhitneyFlux[links, {side, side}]},
            Mod[
              Total[
                Map[
                  Function[x, CochainValue[sz[[2]], x, {1, 2}]],
                  Tuples[{Range[0, side - 1], Range[0, side - 1]}]
                ]
              ],
              2
            ]
          ]
        ]
      },
      With[{
          angles = PlaquetteAngle[BandLinks[model[-2 * Cos[Pi / 5.]], 2, {5, 5}], {5, 5}]
        },
        {
          Map[
            Function[mass,
              Map[Function[size, number[BandLinks[model[mass], 2, {size, size}], size]], {5, 6, 7}]
            ],
            {-1.94, -1.66, -1.58, 1.9}
          ],
          BandLinks[model[1 - Cos[Pi / 5.]], 2, {5, 5}],
          Abs[CochainValue[angles, {2, 2}, {1, 2}] - Pi] < 10^-6,
          Max[
            Map[
              Function[x, CochainValue[angles, x, {1, 2}]],
              DeleteCases[Tuples[{Range[0, 4], Range[0, 4]}], {2, 2}]
            ]
          ] < Pi / 2,
          Map[
            Function[pair,
              With[{signs = BandLinks[Function[k, block[pair[[2]], k[[1]]]], 1, {pair[[1]], pair[[1]]}]},
                Mod[
                  Total[
                    Map[
                      Function[step, If[Lookup[signs, Key[{{step, 0}, 1}]][[1, 1]] > 0, 0, 1]],
                      Range[0, pair[[1]] - 1]
                    ]
                  ],
                  2
                ]
              ]
            ],
            {{5, -0.9}, {5, -0.7}, {6, -0.9}}
          ]
        }
      ]
    ]
  ],
  {
    {{0, 1, 0}, {0, 1, 1}, {1, 1, 1}, {1, 1, 1}},
    $Failed,
    True,
    True,
    {0, 1, 1}
  },
  TestID -> "NonAbelian-band-mesh"
]

(* the mesh and the points where the gap closes (reference/fhs_reference.py):
   the model of Eq. (27) of arXiv:2412.18796, where the sum of z is 1 for
   0 < |m| < 2 on a fine mesh.  The point k = (Pi, Pi), where the gap closes
   at m = -2, is not a point of the mesh L = 5: at m = -2 there are links,
   the sum of z is 0, and the largest angle of a plaquette is 0.496 Pi.  On
   the mesh L = 6 there is no result at m = -2.  A mesh shifted by half a
   plaquette, k = 2 Pi (x + 1/2) / L, with L even contains no point where the
   gap can close, and the sum of z is 0 for 2 Cos[Pi / L] < |m| < 2: L = 6
   (2 Cos[Pi / 6] = 1.732) for m = 1.77, 1.17, -1.69, -1.76.  With L odd the
   shifted mesh contains (Pi, Pi) and not (0, 0), and the sum is 0 for
   2 Cos[Pi / L] < m < 2: L = 5 (2 Cos[Pi / 5] = 1.618) for
   m = 1.67, 1.26, -1.95 *)

VerificationTest[
  With[{
      sxs0 = KroneckerProduct[PauliMatrix[1], IdentityMatrix[2]],
      sysy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]],
      szs0 = KroneckerProduct[PauliMatrix[3], IdentityMatrix[2]]
    },
    With[{
        model = Function[{m, shift},
          Function[k,
            Sin[k[[1]] + shift] * sxs0 + Sin[k[[2]] + shift] * sysy +
              (m - Cos[k[[1]] + shift] - Cos[k[[2]] + shift]) * szs0
          ]
        ],
        number = Function[{links, side},
          With[{sz = StiefelWhitneyFlux[links, {side, side}]},
            Mod[
              Total[
                Map[
                  Function[x, CochainValue[sz[[2]], x, {1, 2}]],
                  Tuples[{Range[0, side - 1], Range[0, side - 1]}]
                ]
              ],
              2
            ]
          ]
        ]
      },
      With[{critical = BandLinks[model[-2., 0.], 2, {5, 5}]},
        With[{angles = PlaquetteAngle[critical, {5, 5}]},
          {
            number[critical, 5],
            Round[
              1000 * Max[Map[Function[x, CochainValue[angles, x, {1, 2}]], Tuples[{Range[0, 4], Range[0, 4]}]]] / Pi
            ],
            BandLinks[model[-2., 0.], 2, {6, 6}],
            Map[
              Function[mass, number[BandLinks[model[mass, Pi / 6.], 2, {6, 6}], 6]],
              {1.77, 1.17, -1.69, -1.76}
            ],
            Map[Function[mass, number[BandLinks[model[mass, Pi / 5.], 2, {5, 5}], 5]], {1.67, 1.26, -1.95}]
          }
        ]
      ]
    ]
  ],
  {0, 496, $Failed, {0, 1, 1, 0}, {0, 1, 1}},
  TestID -> "NonAbelian-band-shifted-mesh"
]

(* the interpolation of the holonomy of a plaquette into the plaquette of
   Zhang and Chen (arXiv:2411.07195, Eqs. (21)-(26), (36)-(38), (41), (42);
   reference/su2interpolation_reference.py): the values of the three paths
   and of the direction for one u and k; the end values (21) of the three
   paths; the conjugation (26); the path of Eq. (41) at x = 0 and x = 1
   (42); the end values and the rotation of the direction (38), and the
   middle of the arc; the places where there is no result *)

VerificationTest[
  With[{
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      quat = Function[mat,
        Round[10^6 * {Re[mat[[1, 1]]], Im[mat[[1, 2]]], Re[mat[[1, 2]]], Im[mat[[1, 1]]]}]
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ],
      far = Function[{p, q}, Max[Abs[Flatten[p - q]]]]
    },
    With[{
        u = elem[1.1, unit[{0.3, -0.5, 0.8}]],
        axis = unit[{0.3, -0.5, 0.8}],
        k = unit[{0.6, 0.2, -0.7}],
        w = elem[0.7, unit[{-0.4, 0.9, 0.2}]],
        t1 = unit[{0.2, 0.9, -0.4}],
        t2 = unit[{-0.7, 0.1, 0.5}],
        ys = {0., 0.2, 0.5, 0.8, 1.},
        paths = {
          Function[{v, y, dir}, SU2PlaquetteInterpolation[v, y]],
          Function[{v, y, dir}, SU2PlaquetteInterpolation[v, y, dir]],
          Function[{v, y, dir}, SU2PlaquetteInterpolation[v, y, 0.4]]
        }
      },
      With[{uw = w . u . ConjugateTranspose[w], kw = turn[w, k]},
        {
          quat[SU2PlaquetteInterpolation[u, 0.3]],
          quat[SU2PlaquetteInterpolation[u, 0.3, k]],
          quat[SU2PlaquetteInterpolation[u, 0.8, k]],
          quat[SU2PlaquetteInterpolation[u, 0.3, 0.4]],
          quat[SU2PlaquetteInterpolation[u, 0.8, 0.4]],
          Round[10^6 * SU2DirectionInterpolation[0.25, {1, 0, 0}, {Cos[2.], Sin[2.], 0}]],
          Max[
            Map[
              Function[path, Max[far[path[u, 0, k], IdentityMatrix[2]], far[path[u, 1, k], u]]],
              paths
            ]
          ] < 10^-12,
          Max[
            Map[
              Function[path,
                Map[
                  Function[y, far[path[uw, y, kw], w . path[u, y, k] . ConjugateTranspose[w]]],
                  ys
                ]
              ],
              paths
            ]
          ] < 10^-12,
          Max[
            Map[
              Function[y,
                Max[
                  far[SU2PlaquetteInterpolation[u, y, 0], SU2PlaquetteInterpolation[u, y, axis]],
                  far[SU2PlaquetteInterpolation[u, y, 1], SU2PlaquetteInterpolation[u, y]]
                ]
              ],
              ys
            ]
          ] < 10^-12,
          Max[
            far[SU2DirectionInterpolation[0, t1, t2], t1],
            far[SU2DirectionInterpolation[1, t1, t2], t2],
            Map[
              Function[y,
                far[
                  turn[w, SU2DirectionInterpolation[y, t1, t2]],
                  SU2DirectionInterpolation[y, turn[w, t1], turn[w, t2]]
                ]
              ],
              ys
            ]
          ] < 10^-12,
          far[SU2DirectionInterpolation[0.5, t1, t2], unit[t1 + t2]] < 10^-12,
          SU2PlaquetteInterpolation[-IdentityMatrix[2], 0.3],
          SU2PlaquetteInterpolation[IdentityMatrix[2], 0.8, k],
          quat[SU2PlaquetteInterpolation[IdentityMatrix[2], 0.3]],
          quat[SU2PlaquetteInterpolation[-IdentityMatrix[2], 0.8, k]],
          SU2DirectionInterpolation[0.5, {0, 0, 1}, {0, 0, -1}],
          SU2PlaquetteInterpolation[u, 1.2]
        }
      ]
    ]
  ],
  {
    {946042, 98200, -163666, 261866},
    {-309017, 604871, 201624, -705683},
    {-338988, 285103, -475171, 760274},
    {302985, 288801, -481335, 770137},
    {68760, 302329, -503881, 806209},
    {910029, 414545, 0},
    True, True, True, True, True,
    $Failed, $Failed, {1000000, 0, 0, 0}, {-1000000, 0, 0, 0}, $Failed, $Failed
  },
  TestID -> "NonAbelian-su2-plaquette-interpolation"
]

(* the interpolation into a cube of Zhang and Chen (arXiv:2411.07195,
   Eqs. (28)-(44); reference/su2interpolation_reference.py), for a field on
   2^4 with links far from 1 and the second way on a third of the
   plaquettes: u_c(0.3) of the cube {(0, 0, 0, 0), {1, 3, 4}}; h at
   (0.4, 0.7) and (0.4, 0.2) for the four pairs of ways on the bottom and
   the top; for the four pairs and two cubes, the end values (29), the
   bottom (30) and the top (31), the conjugation (33) with the gauge
   transformation of the field and of the vectors, and the continuity at
   y_c = 1/2 *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      grid = {0., 0.3, 0.5, 0.8, 1.},
      flags = {{False, False}, {True, True}, {True, False}, {False, True}},
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      quat = Function[mat,
        Round[10^6 * {Re[mat[[1, 1]]], Im[mat[[1, 2]]], Re[mat[[1, 2]]], Im[mat[[1, 1]]]}]
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ],
      far = Function[{p, q}, Max[Abs[Flatten[p - q]]]]
    },
    With[{
        link = Function[{x, mu},
          elem[
            2.4 * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        vector = Function[{m, a, b},
          unit[{
            Cos[1.1 * m[[1]] + 0.9 * m[[3]] + 0.7 * a + 2.0 * b],
            Sin[0.8 * m[[2]] + 1.4 * m[[4]] + 1.9 * a - 0.6 * b],
            Cos[2.4 * m[[1]] - 1.3 * m[[2]] + 0.6 * m[[3]] * m[[4]] + 0.5 * a * b]
          }]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4]
      },
      With[{
          links = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu]], Range[4]]], pts]]
          ],
          vecs = Association[
            Flatten[
              Map[
                Function[m,
                  Map[
                    Function[pq,
                      If[Mod[m[[1]] + 2 * m[[2]] + m[[3]] + pq[[1]] + pq[[2]], 3] === 0,
                        {{m, pq} -> vector[m, pq[[1]], pq[[2]]]},
                        {}
                      ]
                    ],
                    Subsets[Range[4], {2}]
                  ]
                ],
                pts
              ]
            ]
          ]
        },
        With[{
            at = Function[{x, mu}, Lookup[links, Key[{Mod[x, dims], mu}]]],
            moved = Function[{ls, ks},
              {
                Association[
                  KeyValueMap[
                    Function[{key, link0},
                      key -> gauge[key[[1]]] . link0 .
                        ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                    ],
                    ls
                  ]
                ],
                Association[KeyValueMap[Function[{key, kvec}, key -> turn[gauge[key[[1]]], kvec]], ks]]
              }
            ],
            labelled = Function[{n, cell, bottom, top},
              With[{keys = {{n, Most[cell]}, {Mod[n + UnitVector[4, Last[cell]], dims], Most[cell]}}},
                Join[
                  KeyDrop[vecs, keys],
                  Association[
                    Join[
                      If[bottom, {keys[[1]] -> vector[keys[[1, 1]], cell[[1]], cell[[2]]]}, {}],
                      If[top, {keys[[2]] -> vector[keys[[2, 1]], cell[[1]], cell[[2]]]}, {}]
                    ]
                  ]
                ]
              ]
            ]
          },
          With[{
              check = Function[{n, cell, bottom, top},
                With[{
                    vs = labelled[n, cell, bottom, top],
                    up = Mod[n + UnitVector[4, Last[cell]], dims],
                    lift = at[n, Last[cell]],
                    plaq = Function[m,
                      at[m, cell[[2]]] . at[m + UnitVector[4, cell[[2]]], cell[[1]]] .
                        ConjugateTranspose[at[m + UnitVector[4, cell[[1]]], cell[[2]]]] .
                        ConjugateTranspose[at[m, cell[[1]]]]
                    ]
                  },
                  With[{
                      h = Function[{yb, yg}, SU2CubeInterpolation[links, vs, dims, {n, cell}, {yb, yg}]],
                      mv = moved[links, vs],
                      face = Function[{m, minus, yb},
                        If[minus,
                          SU2PlaquetteInterpolation[plaq[m], yb, vector[m, cell[[1]], cell[[2]]]],
                          SU2PlaquetteInterpolation[plaq[m], yb]
                        ]
                      ]
                    },
                    {
                      Max[
                        Map[
                          Function[yg,
                            Max[
                              far[h[0, yg], IdentityMatrix[2]],
                              far[h[1, yg], SU2CubeHolonomy[links, vs, dims, {n, cell}, yg]]
                            ]
                          ],
                          grid
                        ],
                        Map[
                          Function[yb,
                            Max[
                              far[h[yb, 0], face[n, bottom, yb]],
                              far[h[yb, 1], lift . face[up, top, yb] . ConjugateTranspose[lift]]
                            ]
                          ],
                          grid
                        ],
                        Map[
                          Function[yb,
                            Map[
                              Function[yg,
                                far[
                                  SU2CubeInterpolation[mv[[1]], mv[[2]], dims, {n, cell}, {yb, yg}],
                                  gauge[n] . h[yb, yg] . ConjugateTranspose[gauge[n]]
                                ]
                              ],
                              grid
                            ]
                          ],
                          grid
                        ]
                      ] < 10^-10,
                      Max[Map[Function[yb, far[h[yb, 0.5 - 10^-9], h[yb, 0.5 + 10^-9]]], grid]] < 10^-6
                    }
                  ]
                ]
              ]
            },
            {
              quat[SU2CubeHolonomy[links, vecs, dims, {{0, 0, 0, 0}, {1, 3, 4}}, 0.3]],
              Map[
                Function[pair,
                  With[{vs = labelled[{0, 0, 0, 0}, {1, 3, 4}, pair[[1]], pair[[2]]]},
                    {
                      quat[SU2CubeInterpolation[links, vs, dims, {{0, 0, 0, 0}, {1, 3, 4}}, {0.4, 0.7}]],
                      quat[SU2CubeInterpolation[links, vs, dims, {{0, 0, 0, 0}, {1, 3, 4}}, {0.4, 0.2}]]
                    }
                  ]
                ],
                flags
              ],
              Flatten[
                Map[
                  Function[pair,
                    {
                      check[{0, 0, 0, 0}, {1, 3, 4}, pair[[1]], pair[[2]]],
                      check[{1, 0, 1, 1}, {2, 3, 4}, pair[[1]], pair[[2]]]
                    }
                  ],
                  flags
                ]
              ]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {973546, -187666, 129345, -16138},
    {
      {{803607, 110093, 394568, -431754}, {961052, 52009, -53510, 266102}},
      {{-809017, 485774, 61647, 325138}, {-809017, 569966, 64748, 128210}},
      {{-190974, 181576, 650759, -712090}, {-809017, 463902, 288570, -216826}},
      {{-809017, 289198, 493292, -136084}, {387096, 173516, -178526, 887794}}
    },
    {True, True, True, True, True, True, True, True, True, True, True, True, True, True, True, True}
  },
  TestID -> "NonAbelian-su2-cube-interpolation"
]

(* the Wilson lines of Zhang and Chen (arXiv:2411.07195, Eqs. (45)-(48),
   (52); reference/su2interpolation_reference.py) for the same field: two
   lines R of the cube {(0, 0, 0, 0), {1, 3, 4}} and the line T on the two
   faces in the direction 3 of the hypercube at (0, 0, 0, 0); the end
   values of R; R after the gauge transformation (52); the 12 pairs of
   faces of the cube {x + 1, {2, 3, 4}} that meet in an edge, and the
   agreement of T on the edges for two hypercubes; T at the corner x + 1
   (the link) and at the opposite corner (the product of seven links); T
   after the gauge transformation; T for the field with all links 1; u_c
   for that field with the second way on one plaquette; arguments without a
   result *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      grid = {0., 0.2, 0.5, 0.75, 1.},
      faces = Tuples[{{2, 3, 4}, {0, 1}}],
      origin = {0, 0, 0, 0},
      unitv = Function[mu, UnitVector[4, mu]],
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      quat = Function[mat,
        Round[10^6 * {Re[mat[[1, 1]]], Im[mat[[1, 2]]], Re[mat[[1, 2]]], Im[mat[[1, 1]]]}]
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ],
      far = Function[{p, q}, Max[Abs[Flatten[p - q]]]]
    },
    With[{
        link = Function[{x, mu},
          elem[
            2.4 * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        vector = Function[{m, a, b},
          unit[{
            Cos[1.1 * m[[1]] + 0.9 * m[[3]] + 0.7 * a + 2.0 * b],
            Sin[0.8 * m[[2]] + 1.4 * m[[4]] + 1.9 * a - 0.6 * b],
            Cos[2.4 * m[[1]] - 1.3 * m[[2]] + 0.6 * m[[3]] * m[[4]] + 0.5 * a * b]
          }]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4]
      },
      With[{
          links = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu]], Range[4]]], pts]]
          ],
          vecs = Association[
            Flatten[
              Map[
                Function[m,
                  Map[
                    Function[pq,
                      If[Mod[m[[1]] + 2 * m[[2]] + m[[3]] + pq[[1]] + pq[[2]], 3] === 0,
                        {{m, pq} -> vector[m, pq[[1]], pq[[2]]]},
                        {}
                      ]
                    ],
                    Subsets[Range[4], {2}]
                  ]
                ],
                pts
              ]
            ]
          ],
          pairs = Select[Subsets[faces, {2}], Function[pair, pair[[1, 1]] =!= pair[[2, 1]]]],
          trivial = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> IdentityMatrix[2]], Range[4]]], pts]]
          ]
        },
        With[{
            at = Function[{x, mu}, Lookup[links, Key[{Mod[x, dims], mu}]]],
            moved = Function[{ls, ks},
              {
                Association[
                  KeyValueMap[
                    Function[{key, link0},
                      key -> gauge[key[[1]]] . link0 .
                        ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                    ],
                    ls
                  ]
                ],
                Association[KeyValueMap[Function[{key, kvec}, key -> turn[gauge[key[[1]]], kvec]], ks]]
              }
            ]
          },
          With[{
              mv = moved[links, vecs],
              rline = Function[{ls, ks, n, cell, nu, y}, SU2CubeLine[ls, ks, dims, {n, cell}, nu, y]],
              tline = Function[{ls, ks, n, face, y}, SU2HypercubeLine[ls, ks, dims, {n, {1, 2, 3, 4}}, face, y]]
            },
            With[{
                on = Function[{n, face, along, t, value},
                  tline[links, vecs, n, face,
                    Map[Function[dir, If[dir === along, t, value]], DeleteCases[{2, 3, 4}, face[[1]]]]
                  ]
                ]
              },
              {
                quat[rline[links, vecs, origin, {1, 3, 4}, 1, {0.4, 0.7}]],
                quat[rline[links, vecs, origin, {1, 3, 4}, 3, {0.4, 0.7}]],
                quat[tline[links, vecs, origin, {3, 0}, {0.3, 0.6}]],
                quat[tline[links, vecs, origin, {3, 1}, {0.3, 0.6}]],
                Max[
                  far[rline[links, vecs, origin, {1, 3, 4}, 3, {0.3, 0}], at[origin, 3]],
                  far[
                    rline[links, vecs, origin, {1, 3, 4}, 3, {0.3, 1}],
                    at[origin, 4] . at[unitv[4], 3] . ConjugateTranspose[at[unitv[3], 4]]
                  ],
                  far[rline[links, vecs, origin, {1, 3, 4}, 1, {0, 0}], at[origin, 1]],
                  far[
                    rline[links, vecs, origin, {1, 3, 4}, 1, {1, 0}],
                    at[origin, 3] . at[unitv[3], 1] . ConjugateTranspose[at[unitv[1], 3]]
                  ]
                ] < 10^-10,
                Max[
                  Map[
                    Function[cube,
                      Map[
                        Function[nu,
                          Map[
                            Function[y,
                              far[
                                rline[mv[[1]], mv[[2]], cube[[1]], cube[[2]], nu, y],
                                gauge[cube[[1]]] . rline[links, vecs, cube[[1]], cube[[2]], nu, y] .
                                  ConjugateTranspose[gauge[Mod[cube[[1]] + unitv[nu], dims]]]
                              ]
                            ],
                            {{0.3, 0.7}, {0.8, 0.2}, {1., 0.6}}
                          ]
                        ],
                        cube[[2]]
                      ]
                    ],
                    {{origin, {1, 3, 4}}, {{1, 0, 1, 1}, {2, 3, 4}}}
                  ]
                ] < 10^-10,
                Length[pairs],
                Max[
                  Map[
                    Function[n,
                      Map[
                        Function[pair,
                          With[{lam = First[Complement[{2, 3, 4}, {pair[[1, 1]], pair[[2, 1]]}]]},
                            Map[
                              Function[t,
                                far[
                                  on[n, pair[[1]], lam, t, pair[[2, 2]]],
                                  on[n, pair[[2]], lam, t, pair[[1, 2]]]
                                ]
                              ],
                              grid
                            ]
                          ]
                        ],
                        pairs
                      ]
                    ],
                    {origin, {1, 0, 1, 1}}
                  ]
                ] < 10^-10,
                Max[
                  far[tline[links, vecs, origin, {2, 0}, {0, 0}], at[origin, 1]],
                  far[
                    tline[links, vecs, origin, {4, 1}, {1, 1}],
                    at[origin, 4] . at[unitv[4], 3] . at[unitv[3] + unitv[4], 2] .
                      at[unitv[2] + unitv[3] + unitv[4], 1] .
                      ConjugateTranspose[at[unitv[1] + unitv[3] + unitv[4], 2]] .
                      ConjugateTranspose[at[unitv[1] + unitv[4], 3]] . ConjugateTranspose[at[unitv[1], 4]]
                  ]
                ] < 10^-10,
                Max[
                  Map[
                    Function[face,
                      Map[
                        Function[y,
                          far[
                            tline[mv[[1]], mv[[2]], origin, face, y],
                            gauge[origin] . tline[links, vecs, origin, face, y] .
                              ConjugateTranspose[gauge[unitv[1]]]
                          ]
                        ],
                        {{0.3, 0.6}, {0.9, 0.1}}
                      ]
                    ],
                    faces
                  ]
                ] < 10^-10,
                quat[tline[trivial, Association[], origin, {3, 1}, {0.3, 0.6}]],
                quat[
                  SU2CubeHolonomy[trivial, Association[{{origin, {3, 4}} -> {0, 0, 1}}], dims, {origin, {1, 3, 4}}, 0.3]
                ],
                SU2CubeHolonomy[trivial, Association[{{origin, {3, 4}} -> {0, 0, 1}}], dims, {origin, {1, 3, 4}}, 0.8],
                SU2CubeLine[links, vecs, dims, {origin, {1, 3, 4}}, 2, {0.4, 0.7}],
                SU2HypercubeLine[links, vecs, dims, {origin, {1, 2, 3, 4}}, {1, 0}, {0.3, 0.6}],
                SU2CubeInterpolation[links, vecs, dims, {origin, {1, 4, 3}}, {0.4, 0.7}],
                SU2CubeHolonomy[links, vecs, {2, 2, 2}, {{0, 0, 0}, {1, 2, 3}}, 0.3]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    {76130, 164909, -933450, 309324},
    {534988, -730208, 411854, -104691},
    {447595, -742726, -1799, -498009},
    {701066, 58728, -533232, 469810},
    True, True, 12, True, True, True,
    {1000000, 0, 0, 0},
    {-309017, 0, 0, 951057},
    $Failed, $Failed, $Failed, $Failed, $Failed
  },
  TestID -> "NonAbelian-su2-interpolated-lines"
]

(* the saddle point of the Chern-Simons phase around a hypercube of Zhang and
   Chen (arXiv:2411.07195, Eq. (49); reference/su2saddle_reference.py) for
   links Exp[I a sigma_3] with constant plaquette angles: the first term is
   0; the second term at n = 8; the closed form
   (f_12 f_34 - f_13 f_24 + f_14 f_23) / Pi; the error at n = 16 against
   that at n = 8; the phase is the second term; all links 1; a field where an
   interpolation is not defined, and arguments without a result *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      pts = Tuples[{0, 1}, 4],
      angle = Function[{a, b}, 0.25 * (Sin[1.7 * b + 2.3 * a] - Sin[1.7 * a + 2.3 * b])]
    },
    With[{
        abel = Association[
          Flatten[
            Map[
              Function[x,
                Map[
                  Function[mu,
                    With[{phase = (0.25 * Sin[1.7 * mu + 2.3 * Range[4]]) . x},
                      {x, mu} -> {{Cos[phase] + I * Sin[phase], 0}, {0, Cos[phase] - I * Sin[phase]}}
                    ]
                  ],
                  Range[4]
                ]
              ],
              pts
            ]
          ]
        ],
        trivial = Association[
          Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> IdentityMatrix[2]], Range[4]]], pts]]
        ],
        closed = (angle[1, 2] * angle[3, 4] - angle[1, 3] * angle[2, 4] + angle[1, 4] * angle[2, 3]) / Pi,
        one = Association[{{{0, 0, 0, 0}, {3, 4}} -> {0, 0, 1}}]
      },
      With[{
          coarse = SU2SaddleTerms[abel, Association[], dims, {origin, {1, 2, 3, 4}}, 8],
          fine = SU2SaddleTerms[abel, Association[], dims, {origin, {1, 2, 3, 4}}, 16]
        },
        {
          Abs[coarse[[1]]] < 10^-12,
          Round[10^9 * coarse[[2]]],
          Round[10^9 * closed],
          Abs[fine[[2]] - closed] < Abs[coarse[[2]] - closed] / 3.9,
          Abs[SU2SaddlePhase[abel, Association[], dims, {origin, {1, 2, 3, 4}}, 8] - coarse[[2]]] < 10^-12,
          Max[Abs[SU2SaddleTerms[trivial, Association[], dims, {origin, {1, 2, 3, 4}}, 4]]] < 10^-12,
          Abs[SU2SaddlePhase[trivial, Association[], dims, {origin, {1, 2, 3, 4}}, 4]] < 10^-12,
          SU2SaddleTerms[trivial, one, dims, {origin, {1, 2, 3, 4}}, 4],
          SU2SaddlePhase[trivial, one, dims, {origin, {1, 2, 3, 4}}, 4],
          SU2SaddleTerms[abel, Association[], dims, {origin, {1, 2, 3, 4}}, 5],
          SU2SaddleTerms[abel, Association[], dims, {origin, {1, 2, 3}}, 4],
          SU2SaddleTerms[abel, Association[], dims, {origin, {1, 2, 3, 4}}, 0]
        }
      ]
    ]
  ],
  {True, 16999197, 16996852, True, True, True, True, $Failed, $Failed, $Failed, $Failed, $Failed},
  TestID -> "NonAbelian-su2-saddle-abelian"
]

(* the two terms of the saddle point (reference/su2saddle_reference.py) for
   the field of the tests above on 2^4, with link angles up to 1.0 and all
   plaquettes interpolated in the first way: two hypercubes at n = 8 and the
   phase of the second; with link angles up to 2.4 and a third of the
   plaquettes interpolated in the second way: one hypercube at n = 4 and its
   phase; both terms after a gauge transformation of the two fields; the sum
   of the two terms over the 16 hypercubes at n = 4 for the first field
   (it goes to 0 mod 2 Pi as n grows: Eq. (53); the reference has n = 8, 16,
   32) *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      hyper = {1, 2, 3, 4},
      nano = Function[t, Round[10^9 * t]],
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ]
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        vector = Function[{m, a, b},
          unit[{
            Cos[1.1 * m[[1]] + 0.9 * m[[3]] + 0.7 * a + 2.0 * b],
            Sin[0.8 * m[[2]] + 1.4 * m[[4]] + 1.9 * a - 0.6 * b],
            Cos[2.4 * m[[1]] - 1.3 * m[[2]] + 0.6 * m[[3]] * m[[4]] + 0.5 * a * b]
          }]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4]
      },
      With[{
          field = Function[strength,
            Association[
              Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, strength]], Range[4]]], pts]]
            ]
          ],
          vecs = Association[
            Flatten[
              Map[
                Function[m,
                  Map[
                    Function[pq,
                      If[Mod[m[[1]] + 2 * m[[2]] + m[[3]] + pq[[1]] + pq[[2]], 3] === 0,
                        {{m, pq} -> vector[m, pq[[1]], pq[[2]]]},
                        {}
                      ]
                    ],
                    Subsets[Range[4], {2}]
                  ]
                ],
                pts
              ]
            ]
          ],
          moved = Function[{ls, ks},
            {
              Association[
                KeyValueMap[
                  Function[{key, link0},
                    key -> gauge[key[[1]]] . link0 .
                      ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                  ],
                  ls
                ]
              ],
              Association[KeyValueMap[Function[{key, kvec}, key -> turn[gauge[key[[1]]], kvec]], ks]]
            }
          ]
        },
        With[{smooth = field[1.0], rough = field[2.4]},
          With[{
              near = SU2SaddleTerms[smooth, Association[], dims, {origin, hyper}, 8],
              other = SU2SaddleTerms[smooth, Association[], dims, {{1, 0, 1, 1}, hyper}, 8],
              coarse = SU2SaddleTerms[rough, vecs, dims, {origin, hyper}, 4],
              mvs = moved[smooth, Association[]],
              mvr = moved[rough, vecs]
            },
            {
              nano[near],
              nano[other],
              nano[SU2SaddlePhase[smooth, Association[], dims, {{1, 0, 1, 1}, hyper}, 8]],
              nano[coarse],
              nano[SU2SaddlePhase[rough, vecs, dims, {origin, hyper}, 4]],
              Max[Abs[SU2SaddleTerms[mvs[[1]], mvs[[2]], dims, {origin, hyper}, 8] - near]] < 10^-10,
              Max[Abs[SU2SaddleTerms[mvr[[1]], mvr[[2]], dims, {origin, hyper}, 4] - coarse]] < 10^-10,
              nano[
                Total[
                  Map[Function[site, SU2SaddleTerms[smooth, Association[], dims, {site, hyper}, 4]], pts]
                ]
              ]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {90829038, 197401338},
    {66710248, -6956957},
    59753290,
    {6914945955, -3248736833},
    -2616976186,
    True, True,
    {-612821900, 251082968}
  },
  TestID -> "NonAbelian-su2-saddle-terms"
]

(* the grids of the saddle point (reference/su2grid_reference.py), on 2^4.
   For links Exp[I a sigma_3] with constant plaquette angles the grid that
   follows the field is the equal intervals.  For the field of the tests
   above with link angles up to 1.0: three lists of equal intervals give the
   terms of the integer argument; the terms on three uneven lists.  For that
   field with the link {(0, 0, 0, 0), 4} multiplied by -1 and the six
   plaquettes around it interpolated in the second way: the lists from 8
   intervals, the two terms and the phase on them; the lists and the terms
   after a gauge transformation; no round and two rounds; arguments without
   a result (an odd number of intervals, a negative number of rounds, a field
   where an interpolation is not defined, lists without 1/2, not increasing,
   two lists, not from 0) *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      hyper = {1, 2, 3, 4},
      nano = Function[t, Round[10^9 * t]],
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ]
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4],
        even = Table[N[Range[0, 8] / 8], 3]
      },
      With[{
          smooth = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, 1.0]], Range[4]]], pts]]
          ],
          abel = Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      With[{phase = (0.25 * Sin[1.7 * mu + 2.3 * Range[4]]) . x},
                        {x, mu} -> {{Cos[phase] + I * Sin[phase], 0}, {0, Cos[phase] - I * Sin[phase]}}
                      ]
                    ],
                    Range[4]
                  ]
                ],
                pts
              ]
            ]
          ],
          trivial = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> IdentityMatrix[2]], Range[4]]], pts]]
          ],
          second = Association[
            Flatten[
              Map[
                Function[dir,
                  {
                    {origin, {dir, 4}} -> {0, 0, 1},
                    {Mod[origin + UnitVector[4, dir], dims], {dir, 4}} -> {0, 0, 1}
                  }
                ],
                Range[3]
              ]
            ]
          ]
        },
        With[{
            flipped = Association[smooth, {origin, 4} -> -smooth[{origin, 4}]],
            moved = Function[{ls, ks},
              {
                Association[
                  KeyValueMap[
                    Function[{key, link0},
                      key -> gauge[key[[1]]] . link0 .
                        ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                    ],
                    ls
                  ]
                ],
                Association[KeyValueMap[Function[{key, kvec}, key -> turn[gauge[key[[1]]], kvec]], ks]]
              }
            ]
          },
          With[{
              grids = SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 8],
              mv = moved[flipped, second]
            },
            With[{
                after = SU2SaddleGrid[mv[[1]], mv[[2]], dims, {origin, hyper}, 8],
                terms = SU2SaddleTerms[flipped, second, dims, {origin, hyper}, grids]
              },
              {
                Max[Abs[Flatten[SU2SaddleGrid[abel, Association[], dims, {origin, hyper}, 8] - even]]] < 10^-12,
                Max[
                  Abs[
                    SU2SaddleTerms[smooth, Association[], dims, {origin, hyper}, even] -
                      SU2SaddleTerms[smooth, Association[], dims, {origin, hyper}, 8]
                  ]
                ] < 10^-14,
                nano[
                  SU2SaddleTerms[smooth, Association[], dims, {origin, hyper},
                    {{0, 1/5, 1/2, 3/5, 1}, {0, 1/2, 1}, {0, 1/10, 3/10, 1/2, 9/10, 1}}
                  ]
                ],
                nano[grids],
                nano[terms],
                nano[SU2SaddlePhase[flipped, second, dims, {origin, hyper}, grids]],
                Max[Abs[Flatten[after - grids]]] < 10^-10,
                Max[Abs[SU2SaddleTerms[mv[[1]], mv[[2]], dims, {origin, hyper}, after] - terms]] < 10^-10,
                SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 8, 0] === even,
                SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 8, 2] === grids,
                SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 7],
                SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 8, -1],
                SU2SaddleGrid[trivial, Association[{{origin, {3, 4}} -> {0, 0, 1}}], dims, {origin, hyper}, 4],
                SU2SaddleTerms[smooth, Association[], dims, {origin, hyper}, {{0, 1}, {0, 1/2, 1}, {0, 1/2, 1}}],
                SU2SaddleTerms[smooth, Association[], dims, {origin, hyper},
                  {{0, 1/2, 1/2, 1}, {0, 1/2, 1}, {0, 1/2, 1}}
                ],
                SU2SaddleTerms[smooth, Association[], dims, {origin, hyper}, {{0, 1/2, 1}, {0, 1/2, 1}}],
                SU2SaddleTerms[smooth, Association[], dims, {origin, hyper},
                  {{0.1, 0.5, 1}, {0, 1/2, 1}, {0, 1/2, 1}}
                ]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    True, True,
    {145599903, 241435118},
    {
      {0, 125000000, 250000000, 375000000, 500000000, 625000000, 750000000, 875000000, 1000000000},
      {0, 123151027, 247414708, 373006281, 500000000, 624040969, 749020978, 874513460, 1000000000},
      {0, 123776480, 248112165, 373394956, 500000000, 625052246, 750205651, 875251548, 1000000000}
    },
    {87940045, 278581389},
    366521434,
    True, True, True, True,
    $Failed, $Failed, $Failed, $Failed, $Failed, $Failed, $Failed
  },
  TestID -> "NonAbelian-su2-saddle-grid"
]

(* the extrapolation of the saddle point (reference/su2grid_reference.py), on
   2^4, from 4 intervals and their refinement to 8.  For links
   Exp[I a sigma_3] with constant plaquette angles: the second term on the
   two grids (the first of them to 10^-8, because 10^9 times it is close to
   a half-integer) and extrapolated, the closed form, the first term is 0,
   and the extrapolation is within 10^-8 of the closed form.  For the field of the
   tests above with link angles up to 1.0, and for that field with one link
   multiplied by -1 and the six plaquettes around it interpolated in the
   second way: the three pairs of terms of one hypercube (with the second way
   4 intervals are too few: the first term changes by 0.43 when the grid is
   refined); the lists as the argument; the first pair is that of
   SU2SaddleTerms; after a gauge transformation.  The sums of the three pairs
   over the 16 hypercubes for the first field: the two terms add to -0.3608
   and -0.0820 on the two grids and to 0.0109 extrapolated (0 mod 2 Pi in the
   limit: Eq. (53)).  All links 1; arguments without a result *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      hyper = {1, 2, 3, 4},
      nano = Function[t, Round[10^9 * t]],
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      turn = Function[{rot, vec},
        With[{
            conj = rot . (vec[[1]] * PauliMatrix[1] + vec[[2]] * PauliMatrix[2] + vec[[3]] * PauliMatrix[3]) .
              ConjugateTranspose[rot]
          },
          {Re[conj[[1, 2]]], Im[conj[[2, 1]]], Re[conj[[1, 1]]]}
        ]
      ],
      rate = Function[{p, q}, 0.25 * (Sin[1.7 * q + 2.3 * p] - Sin[1.7 * p + 2.3 * q])]
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4],
        closed = (rate[1, 2] * rate[3, 4] - rate[1, 3] * rate[2, 4] + rate[1, 4] * rate[2, 3]) / Pi
      },
      With[{
          smooth = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, 1.0]], Range[4]]], pts]]
          ],
          abel = Association[
            Flatten[
              Map[
                Function[x,
                  Map[
                    Function[mu,
                      With[{phase = (0.25 * Sin[1.7 * mu + 2.3 * Range[4]]) . x},
                        {x, mu} -> {{Cos[phase] + I * Sin[phase], 0}, {0, Cos[phase] - I * Sin[phase]}}
                      ]
                    ],
                    Range[4]
                  ]
                ],
                pts
              ]
            ]
          ],
          trivial = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> IdentityMatrix[2]], Range[4]]], pts]]
          ],
          second = Association[
            Flatten[
              Map[
                Function[dir,
                  {
                    {origin, {dir, 4}} -> {0, 0, 1},
                    {Mod[origin + UnitVector[4, dir], dims], {dir, 4}} -> {0, 0, 1}
                  }
                ],
                Range[3]
              ]
            ]
          ]
        },
        With[{
            flipped = Association[smooth, {origin, 4} -> -smooth[{origin, 4}]],
            moved = Function[{ls, ks},
              {
                Association[
                  KeyValueMap[
                    Function[{key, link0},
                      key -> gauge[key[[1]]] . link0 .
                        ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                    ],
                    ls
                  ]
                ],
                Association[KeyValueMap[Function[{key, kvec}, key -> turn[gauge[key[[1]]], kvec]], ks]]
              }
            ]
          },
          With[{
              exa = SU2SaddleExtrapolation[abel, Association[], dims, {origin, hyper}, 4],
              exs = SU2SaddleExtrapolation[smooth, Association[], dims, {{1, 0, 1, 1}, hyper}, 4],
              exf = SU2SaddleExtrapolation[flipped, second, dims, {origin, hyper}, 4],
              grids = SU2SaddleGrid[flipped, second, dims, {origin, hyper}, 4],
              mv = moved[flipped, second]
            },
            {
              Round[10^8 * exa[[1, 2]]],
              nano[Rest[exa[[All, 2]]]],
              nano[closed],
              Max[Abs[exa[[All, 1]]]] < 10^-12,
              Abs[exa[[3, 2]] - closed] < 10^-8,
              nano[exs],
              nano[exf],
              Max[Abs[Flatten[SU2SaddleExtrapolation[flipped, second, dims, {origin, hyper}, grids] - exf]]] < 10^-12,
              Max[Abs[SU2SaddleTerms[flipped, second, dims, {origin, hyper}, grids] - exf[[1]]]] < 10^-12,
              Max[Abs[Flatten[SU2SaddleExtrapolation[mv[[1]], mv[[2]], dims, {origin, hyper}, 4] - exf]]] < 10^-10,
              nano[
                Total[
                  Map[
                    Function[site, SU2SaddleExtrapolation[smooth, Association[], dims, {site, hyper}, 4]],
                    pts
                  ]
                ]
              ],
              Max[Abs[Flatten[SU2SaddleExtrapolation[trivial, Association[], dims, {origin, hyper}, 4]]]] < 10^-12,
              SU2SaddleExtrapolation[smooth, Association[], dims, {origin, hyper}, 5],
              SU2SaddleExtrapolation[smooth, Association[], dims, {origin, hyper},
                {{0, 1}, {0, 1/2, 1}, {0, 1/2, 1}}
              ],
              SU2SaddleExtrapolation[trivial, Association[{{origin, {3, 4}} -> {0, 0, 1}}], dims, {origin, hyper}, 4]
            }
          ]
        ]
      ]
    ]
  ],
  {
    1700624,
    {16999197, 16996851},
    16996852,
    True, True,
    {{77021883, -23777947}, {66867118, -6968745}, {63482197, -1365677}},
    {{-340396898, 313375932}, {87780721, 278558503}, {230506594, 266952694}},
    True, True, True,
    {{-610349588, 249583801}, {-277560052, 195567366}, {-166630207, 177561887}},
    True,
    $Failed, $Failed, $Failed
  },
  TestID -> "NonAbelian-su2-saddle-extrapolation"
]

(* the charge at the saddle point (reference/su2charge_reference.py), on
   2^4.  Constant abelian flux, one quantum in the plane 12 and one in the
   plane 34 (links Exp[I a sigma_3] with a_2 = f x_1, a_1 = -2 f x_2 on
   x_1 = 1, f = Pi / 2, and the same in the directions 3, 4): the charge
   goes to 2; here with 4 equal intervals (2.0526) and extrapolated from 4
   intervals (1.9997).  With the flux in the plane 34 reversed: the
   opposite.  After a gauge transformation, and with three lists of equal
   intervals: the same.  The field of the tests above with link angles up
   to 1.0, which has no charge: -0.0576 with 4 intervals (it goes to 0).
   Arguments without a result: two quanta in the plane 12 (the plaquettes
   are -1, where the interpolation is not defined), an odd number of
   intervals, a last argument that is not True or False, three dimensions *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      nano = Function[t, Round[10^9 * t]],
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      diag = Function[phase, {{Cos[phase] + I * Sin[phase], 0}, {0, Cos[phase] - I * Sin[phase]}}]
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        gauge = Function[x,
          elem[
            0.8 + 0.5 * Sin[1.3 * x[[1]] + 0.7 * x[[2]] - 0.9 * x[[3]] + 2.1 * x[[4]]],
            unit[{
              Cos[0.6 * x[[1]] + 1.5 * x[[3]]],
              Sin[1.1 * x[[2]] - 0.4 * x[[4]]] + 0.3,
              Cos[0.9 * x[[1]] - 1.2 * x[[2]] + 0.5 * x[[4]]]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4],
        fluxlink = Function[{x, mu, n12, n34},
          diag[
            (Pi / 2) * Which[
              mu == 1, -2 * n12 * x[[1]] * x[[2]],
              mu == 2, n12 * x[[1]],
              mu == 3, -2 * n34 * x[[3]] * x[[4]],
              True, n34 * x[[3]]
            ]
          ]
        ]
      },
      With[{
          flux = Function[{n12, n34},
            Association[
              Flatten[
                Map[Function[x, Map[Function[mu, {x, mu} -> fluxlink[x, mu, n12, n34]], Range[4]]], pts]
              ]
            ]
          ],
          smooth = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, 1.0]], Range[4]]], pts]]
          ],
          moved = Function[ls,
            Association[
              KeyValueMap[
                Function[{key, link0},
                  key -> gauge[key[[1]]] . link0 .
                    ConjugateTranspose[gauge[Mod[key[[1]] + UnitVector[4, key[[2]]], dims]]]
                ],
                ls
              ]
            ]
          ]
        },
        With[{plus = flux[1, 1]},
          With[{coarse = SU2SaddleCharge[plus, Association[], dims, 4]},
            {
              nano[coarse],
              nano[SU2SaddleCharge[plus, Association[], dims, 4, True]],
              nano[SU2SaddleCharge[flux[1, -1], Association[], dims, 4]],
              Abs[SU2SaddleCharge[moved[plus], Association[], dims, 4] - coarse] < 10^-10,
              Abs[SU2SaddleCharge[plus, Association[], dims, Table[Range[0, 4] / 4, 3]] - coarse] < 10^-12,
              nano[SU2SaddleCharge[smooth, Association[], dims, 4]],
              SU2SaddleCharge[flux[2, 1], Association[], dims, 4],
              SU2SaddleCharge[plus, Association[], dims, 5],
              SU2SaddleCharge[plus, Association[], dims, 4, 1],
              SU2SaddleCharge[Association[], Association[], {2, 2, 2}, 4]
            }
          ]
        ]
      ]
    ]
  ],
  {2052550202, 1999712053, -2052550202, True, True, -57572539, $Failed, $Failed, $Failed, $Failed},
  TestID -> "NonAbelian-su2-saddle-charge"
]

(* the links of the instanton in the singular gauge
   (reference/su2instanton_reference.py), on 4^4.  A link is given by the
   four numbers of u = a + i (b sigma_1 + c sigma_2 + d sigma_3), times
   10^9.  The centre at the centre of a hypercube, the size 6/5: the number
   of links, two links, and the second of them for the anti-instanton (a
   link in the direction 4 is then the inverse); every link is unitary
   with the determinant 1.  The centre at the centre of a link: that link
   is -1, the next link on the same axis is 1.  The centre on a site: the
   links that leave the site are 1, and so is one that arrives.  Arguments
   without a result: three dimensions, a centre with three numbers, the
   size 0, a last argument that is not 1 or -1 *)

VerificationTest[
  With[{
      dims = {4, 4, 4, 4},
      mid = {3/2, 3/2, 3/2, 3/2},
      four = Function[u, Round[10^9 * {Re[u[[1, 1]]], Im[u[[1, 2]]], Re[u[[1, 2]]], Im[u[[1, 1]]]}]]
    },
    With[{
        plus = SU2InstantonLinks[dims, mid, 6/5],
        minus = SU2InstantonLinks[dims, mid, 6/5, -1],
        onlink = SU2InstantonLinks[dims, {2, 2, 2, 3/2}, 4/5],
        onsite = SU2InstantonLinks[dims, {2, 2, 2, 2}, 4/5]
      },
      {
        Length[plus],
        four[Lookup[plus, Key[{{1, 1, 1, 1}, 1}]]],
        four[Lookup[plus, Key[{{2, 1, 0, 3}, 4}]]],
        four[Lookup[minus, Key[{{2, 1, 0, 3}, 4}]]],
        Max[Map[Function[u, Max[Abs[u . ConjugateTranspose[u] - IdentityMatrix[2]]]], Values[plus]]] < 10^-13,
        Max[Map[Function[u, Abs[Det[u] - 1]], Values[plus]]] < 10^-13,
        four[Lookup[onlink, Key[{{2, 2, 2, 1}, 4}]]],
        four[Lookup[onlink, Key[{{2, 2, 2, 2}, 4}]]],
        Union[Map[Function[mu, four[Lookup[onsite, Key[{{2, 2, 2, 2}, mu}]]]], Range[4]]],
        four[Lookup[onsite, Key[{{2, 2, 2, 1}, 4}]]],
        SU2InstantonLinks[{4, 4, 4}, mid, 6/5],
        SU2InstantonLinks[dims, {3/2, 3/2, 3/2}, 6/5],
        SU2InstantonLinks[dims, mid, 0],
        SU2InstantonLinks[dims, mid, 6/5, 2]
      }
    ]
  ],
  {
    1024,
    {786394398, -356643544, -356643544, 356643544},
    {998969975, -13681402, 13681402, 41044207},
    {998969975, 13681402, -13681402, -41044207},
    True,
    True,
    {-1000000000, 0, 0, 0},
    {1000000000, 0, 0, 0},
    {{1000000000, 0, 0, 0}},
    {1000000000, 0, 0, 0},
    $Failed,
    $Failed,
    $Failed,
    $Failed
  },
  TestID -> "NonAbelian-su2-instanton-links"
]

(* the phase of Eq. (49) of a hypercube next to the centre of the
   instanton, with 8 equal intervals, times 10^9
   (reference/su2instanton_reference.py).  The centre at the centre of the
   hypercube {1, 1, 1, 1}: the size 6/5 (1.482), the anti-instanton (the
   opposite), and the sizes 9/10 and 19/20, between which the phase passes
   Pi (-3.046 and 2.802; the charge is 0 below and 1 above).  The centre at
   the centre of the cube between the hypercubes {1, 1, 1, 1} and
   {2, 1, 1, 1}: the two phases at the size 7/10 (-0.847, -0.848; they
   are equal when the integrals are exact) and one at 4/5 (1.968): between
   these sizes the loop of the cube passes -1 and the phase jumps by Pi.
   The centre at the centre of a plaquette: the sizes 1/2 and 3/5 (-0.130
   and 1.358; the plaquette passes -1 between them, and the phase jumps by
   Pi / 2).  The centre at the centre of a link, the size 3/10 (0.818; it
   goes to 2 Pi / 8).  The centre on a site, the size 1 (-0.098) *)

VerificationTest[
  With[{
      dims = {4, 4, 4, 4},
      nano = Function[t, Round[10^9 * t]],
      mid = {3/2, 3/2, 3/2, 3/2},
      oncube = {2, 3/2, 3/2, 3/2},
      onface = {2, 2, 3/2, 3/2}
    },
    With[{
        phase = Function[{centre, rho, charge, site},
          SU2SaddlePhase[
            SU2InstantonLinks[dims, centre, rho, charge], Association[], dims, {site, {1, 2, 3, 4}}, 8
          ]
        ]
      },
      {
        nano[phase[mid, 6/5, 1, {1, 1, 1, 1}]],
        nano[phase[mid, 6/5, -1, {1, 1, 1, 1}]],
        nano[phase[mid, 9/10, 1, {1, 1, 1, 1}]],
        nano[phase[mid, 19/20, 1, {1, 1, 1, 1}]],
        nano[phase[oncube, 7/10, 1, {1, 1, 1, 1}]],
        nano[phase[oncube, 7/10, 1, {2, 1, 1, 1}]],
        nano[phase[oncube, 4/5, 1, {1, 1, 1, 1}]],
        nano[phase[onface, 1/2, 1, {1, 1, 1, 1}]],
        nano[phase[onface, 3/5, 1, {1, 1, 1, 1}]],
        nano[phase[{2, 2, 2, 3/2}, 3/10, 1, {1, 2, 2, 1}]],
        nano[phase[{2, 2, 2, 2}, 1, 1, {1, 2, 2, 1}]]
      }
    ]
  ],
  {
    1482167004, -1482167004, -3045671686, 2801684433, -847032748, -848033305, 1967820648, -129608335,
    1357547570, 818085775, -98259707
  },
  TestID -> "NonAbelian-su2-instanton-phases"
]

(* the charge at the saddle point of the instanton on 4^4 with the centre
   at the centre of a hypercube and the size 6/5, with 4 equal intervals,
   times 10^9 (reference/su2instanton_reference.py): 1.0136; it goes to 1
   (1.0034 with 8 intervals, 1.000004 extrapolated from 8, in
   reference/su2charge_reference.py) *)

VerificationTest[
  With[{dims = {4, 4, 4, 4}},
    Round[
      10^9 * SU2SaddleCharge[SU2InstantonLinks[dims, {3/2, 3/2, 3/2, 3/2}, 6/5], Association[], dims, 4]
    ]
  ],
  1013575605,
  TestID -> "NonAbelian-su2-instanton-charge"
]

(* the second way of interpolating the plaquette around the centre of the
   instanton (reference/su2secondway_reference.py), on 4^4: the phase of
   Eq. (49) of the hypercube {1, 1, 1, 1} with 8 equal intervals, times
   10^9.  The centre is at the centre of the plaquette {{2, 2, 1, 1},
   {3, 4}}, which is the rotation about sigma_3 by an angle that grows with
   the size and is Pi at the size 0.558; with every plaquette interpolated
   in the first way the charge is 0 below that size and 1 above.  That
   plaquette alone is interpolated in the second way, with the direction
   {0, 0, 1} (the charge is 0 at every size) or {0, 0, -1} (the charge is 1
   at every size), at the sizes 1/2 and 3/5: -0.137, 1.522, -0.245, 1.405.
   The same with the plaquette {{1, 1, 2, 2}, {1, 2}} around the centre,
   which is a face of cubes whose interpolation is of the mixed kinds; there
   the direction for the charge 0 is {0, 0, -1}: -0.327, 1.377.  Last, the
   two phases at the size 3/5 extrapolated from 8 intervals differ by
   Pi / 2 (within 0.003; -0.0011 in the reference) *)

VerificationTest[
  With[{
      dims = {4, 4, 4, 4},
      nano = Function[t, Round[10^9 * t]],
      cell = {{1, 1, 1, 1}, {1, 2, 3, 4}},
      mid = {2, 2, 3/2, 3/2},
      face = {{2, 2, 1, 1}, {3, 4}},
      other = {3/2, 3/2, 2, 2},
      bottom = {{1, 1, 2, 2}, {1, 2}}
    },
    With[{
        phase = Function[{c, p, k, rho},
          SU2SaddlePhase[SU2InstantonLinks[dims, c, rho], Association[{p -> k}], dims, cell, 8]
        ],
        better = Function[{c, p, k, rho},
          Total[
            Last[SU2SaddleExtrapolation[SU2InstantonLinks[dims, c, rho], Association[{p -> k}], dims, cell, 8]]
          ]
        ]
      },
      {
        nano[phase[mid, face, {0, 0, 1}, 1/2]],
        nano[phase[mid, face, {0, 0, -1}, 1/2]],
        nano[phase[mid, face, {0, 0, 1}, 3/5]],
        nano[phase[mid, face, {0, 0, -1}, 3/5]],
        nano[phase[other, bottom, {0, 0, -1}, 3/5]],
        nano[phase[other, bottom, {0, 0, 1}, 3/5]],
        Abs[
          Mod[better[mid, face, {0, 0, -1}, 3/5] - better[mid, face, {0, 0, 1}, 3/5] - Pi / 2, 2 * Pi, -Pi]
        ] < 0.003
      }
    ]
  ],
  {-136546242, 1522433693, -245114352, 1404901357, -326642577, 1376706253, True},
  TestID -> "NonAbelian-su2-instanton-second-way"
]

(* the places where the interpolation into a cube is not defined, Eqs.
   (54)-(57) (reference/su2singular_reference.py), on 2^4 with link angles
   up to 1.6: how many times the phase of Eq. (49) of a hypercube turns
   along a closed line of 8 fields around such a place (8 equal intervals).
   The cube is {{0, 0, 0, 0}, {1, 2, 3}}; the hypercubes {0, 0, 0, 0} and
   {0, 0, 0, 1} share it.  With the bottom face interpolated in the second
   way: its direction around the opposite of the axis of the loop of the
   cube at half its height (the two hypercubes: 1 and -1), and around that
   axis (0).  With both faces in the second way: the direction of the top
   around the one that is opposite to the bottom after it is carried down
   (-1).  Then one link of the cube is multiplied by Exp[I v . sigma] with v
   on a circle of radius 0.1 around a v where the loop of the cube is -1 or
   1 at the height 1/4 (the link {{0, 1, 0, 0}, 1}) or 3/4 (the link
   {{0, 1, 1, 0}, 1}).  Both faces in the first way, the loop -1 at 1/4: -1.
   The bottom in the second way: the loop 1 at 1/4 (-1), 1 at 3/4 (0; the
   paper lists this place, the phase does not turn around it), -1 at 1/4
   (0; not in the list), -1 at 3/4 (-1) *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      cell = {{0, 0, 0, 0}, {1, 2, 3, 4}},
      beside = {{0, 0, 0, 1}, {1, 2, 3, 4}},
      bottom = {{0, 0, 0, 0}, {1, 2}},
      top = {{0, 0, 1, 0}, {1, 2}},
      low = {{0, 1, 0, 0}, 1},
      high = {{0, 1, 1, 0}, 1},
      angles = 2 * Pi * Range[0, 7] / 8
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        pts = Tuples[{0, 1}, 4],
        kone = unit[{0.3, -0.5, 0.8}],
        frame = Function[dir,
          With[{seed = If[Abs[dir[[1]]] < 0.9, {1., 0., 0.}, {0., 1., 0.}]},
            With[{across = unit[seed - (seed . dir) * dir]}, {across, Cross[dir, across]}]
          ]
        ],
        count = Function[values,
          Round[Total[Mod[Differences[Append[values, First[values]]], 2 * Pi, -Pi]] / (2 * Pi)]
        ]
      },
      With[{
          rough = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, 1.6]], Range[4]]], pts]]
          ],
          around = Function[{centre, opening},
            With[{mid = unit[centre]},
              With[{pair = frame[mid]},
                Map[
                  Function[t, Cos[opening] * mid + Sin[opening] * (Cos[t] * pair[[1]] + Sin[t] * pair[[2]])],
                  angles
                ]
              ]
            ]
          ],
          circle = Function[{centre, tangent, radius},
            With[{pair = frame[unit[tangent]]},
              Map[Function[t, centre + radius * (Cos[t] * pair[[1]] + Sin[t] * pair[[2]])], angles]
            ]
          ]
        },
        With[{
            moved = Function[{key, v},
              Association[rough, key -> elem[Norm[v], v / Norm[v]] . Lookup[rough, Key[key]]]
            ]
          },
          {
            count[
              Map[
                Function[k, SU2SaddlePhase[rough, Association[{bottom -> k}], dims, cell, 8]],
                around[{0.444621, -0.543491, 0.71199}, 0.3]
              ]
            ],
            count[
              Map[
                Function[k, SU2SaddlePhase[rough, Association[{bottom -> k}], dims, beside, 8]],
                around[{0.444621, -0.543491, 0.71199}, 0.3]
              ]
            ],
            count[
              Map[
                Function[k, SU2SaddlePhase[rough, Association[{bottom -> k}], dims, cell, 8]],
                around[{-0.444621, 0.543491, -0.71199}, 0.3]
              ]
            ],
            count[
              Map[
                Function[k, SU2SaddlePhase[rough, Association[{bottom -> kone, top -> k}], dims, cell, 8]],
                around[{-0.690416, -0.204866, -0.693798}, 0.3]
              ]
            ],
            count[
              Map[
                Function[v, SU2SaddlePhase[moved[low, v], Association[], dims, cell, 8]],
                circle[{1.611415, 0.148533, -0.567265}, {0.441753, -0.068462, 0.894521}, 0.1]
              ]
            ],
            count[
              Map[
                Function[v, SU2SaddlePhase[moved[low, v], Association[{bottom -> kone}], dims, cell, 8]],
                circle[{-0.61794, 0.142023, 1.849489}, {0.081464, 0.795025, 0.601082}, 0.1]
              ]
            ],
            count[
              Map[
                Function[v, SU2SaddlePhase[moved[high, v], Association[{bottom -> kone}], dims, cell, 8]],
                circle[{0.132438, -0.184831, 1.080664}, {-0.588985, 0.714372, -0.377848}, 0.1]
              ]
            ],
            count[
              Map[
                Function[v, SU2SaddlePhase[moved[low, v], Association[{bottom -> kone}], dims, cell, 8]],
                circle[{1.611415, 0.148533, -0.567265}, {0.441753, -0.068462, 0.894521}, 0.1]
              ]
            ],
            count[
              Map[
                Function[v, SU2SaddlePhase[moved[high, v], Association[{bottom -> kone}], dims, cell, 8]],
                circle[{0.41069, -1.878328, -1.100213}, {0.627177, 0.283361, -0.725503}, 0.1]
              ]
            ]
          }
        ]
      ]
    ]
  ],
  {1, -1, 0, -1, -1, -1, 0, 0, -1},
  TestID -> "NonAbelian-su2-cube-singular-places"
]

(* Eq. (49) with the roles of the directions changed
   (reference/su2axes_reference.py).  For a list {d1, d2, d3, d4} the field
   is written in the coordinates x'_i = x_{d_i}, so that the directions 1, 2,
   3, 4 of the paper are d1, d2, d3, d4; the phase depends on the list.  On
   the field of the tests on 2^4: the phases for four lists (4 intervals).
   The direction 1 reflected: the phase of the mirror field at the image of
   the hypercube is minus the phase, to rounding.  Abelian links: the limit
   in closed form, a quadratic form in the plaquette angles, for two lists
   (in 10^-9), and the extrapolated value against it.  Eq. (73): with two
   links on no common boundary cube changed, the change of the phase is the
   sum of the two single changes; with two links of one cube it is not *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      plain = {1, 2, 3, 4},
      unit = Function[v, v / Norm[v]],
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      nano = Function[value, Round[10^9 * value]],
      pts = Tuples[{0, 1}, 4]
    },
    With[{
        link = Function[{x, mu, strength},
          elem[
            strength * (0.6 + 0.4 * Cos[1.7 * x[[1]] + 2.3 * x[[2]] + 0.4 * x[[3]] + 1.1 * x[[4]] + 0.8 * mu]),
            unit[{
              Sin[1.9 * x[[1]] + 0.6 * x[[2]] + 2.9 * x[[3]] + 0.4 * x[[4]] + 1.3 * mu],
              Cos[0.5 * x[[1]] + 0.3 * x[[2]] + 2.2 * x[[4]] + 1.7 * mu],
              Sin[1.2 * x[[2]] + 0.7 * x[[3]] + 2.6 * x[[4]] + 2.1 * mu]
            }]
          ]
        ],
        up = Function[{x, dirs}, Mod[x + Total[Map[Function[dir, UnitVector[4, dir]], dirs]], 2]],
        slope = Function[{x, mu},
          0.4 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * x[[3]] + 1.9 * x[[4]] + 0.9 * mu]
        ],
        wone = elem[0.7, unit[{0.3, -0.5, 0.8}]],
        wtwo = elem[0.9, unit[{-0.6, 0.2, 0.7}]],
        changed = Function[{field, key, w}, Association[field, key -> w . Lookup[field, Key[key]]]],
        relabel = Function[{field, order},
          Association[
            Flatten[
              Map[
                Function[x,
                  Map[Function[mu, {x, mu} -> Lookup[field, Key[{x[[Ordering[order]]], order[[mu]]}]]], Range[4]]
                ],
                pts
              ]
            ]
          ]
        ]
      },
      With[{
          smooth = Association[
            Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> link[x, mu, 1.0]], Range[4]]], pts]]
          ],
          abel = Association[
            Flatten[
              Map[Function[x, Map[Function[mu, {x, mu} -> elem[slope[x, mu], {0., 0., 1.}]], Range[4]]], pts]
            ]
          ],
          loop = Function[{m, a, b}, slope[m, b] + slope[up[m, {b}], a] - slope[up[m, {a}], b] - slope[m, a]],
          cross = Function[{p, q}, p[[2]] * q[[1]] - p[[1]] * q[[2]]]
        },
        With[{
            mirror = Association[
              Flatten[
                Map[
                  Function[x,
                    Map[
                      Function[mu,
                        {x, mu} -> If[mu === 1,
                          ConjugateTranspose[Lookup[smooth, Key[{ReplacePart[x, 1 -> Mod[-x[[1]] - 1, 2]], 1}]]],
                          Lookup[smooth, Key[{ReplacePart[x, 1 -> Mod[-x[[1]], 2]], mu}]]
                        ]
                      ],
                      Range[4]
                    ]
                  ],
                  pts
                ]
              ]
            ],
            means = Function[{m, al, be, ga},
              {
                loop[m, al, ga] + (loop[up[m, {ga}], al, be] - loop[m, al, be]) / 2,
                (loop[m, al, be] + loop[up[m, {ga}], al, be]) / 2
              }
            ],
            phase = Function[field,
              Total[SU2SaddleExtrapolation[field, Association[], dims, {origin, plain}, 8][[3]]]
            ]
          },
          With[{
              closed = Function[cell,
                With[{
                    lower = means[origin, cell[[2]], cell[[3]], cell[[4]]],
                    upper = means[up[origin, {cell[[1]]}], cell[[2]], cell[[3]], cell[[4]]],
                    beside = means[up[origin, {cell[[2]]}], cell[[1]], cell[[3]], cell[[4]]]
                  },
                  (
                    -(cross[beside, upper] + cross[lower, upper] - cross[lower, beside]) / 2 +
                      (loop[origin, cell[[3]], cell[[4]]] + loop[up[origin, {cell[[1]]}], cell[[3]], cell[[4]]]) *
                        (
                          loop[up[origin, {cell[[3]]}], cell[[1]], cell[[2]]] +
                            loop[up[origin, {cell[[3]], cell[[4]]}], cell[[1]], cell[[2]]]
                        ) / 4
                  ) / Pi
                ]
              ],
              base = phase[smooth],
              one = phase[changed[smooth, {origin, 4}, wone]]
            },
            {
              Map[
                Function[cell,
                  nano[SU2SaddlePhase[relabel[smooth, cell], Association[], dims, {origin, plain}, 4]]
                ],
                {{2, 1, 3, 4}, {1, 2, 4, 3}, {4, 3, 2, 1}, {3, 1, 4, 2}}
              ],
              Abs[
                SU2SaddlePhase[mirror, Association[], dims, {{1, 0, 0, 0}, plain}, 4] +
                  SU2SaddlePhase[smooth, Association[], dims, {origin, plain}, 4]
              ] < 10^-12,
              Map[Function[cell, nano[closed[cell]]], {plain, {3, 1, 4, 2}}],
              Map[
                Function[cell,
                  With[{
                      terms = SU2SaddleExtrapolation[
                        relabel[abel, cell], Association[], dims, {origin, plain}, 8
                      ][[3]]
                    },
                    Abs[terms[[1]]] < 10^-12 && Abs[terms[[2]] - closed[cell]] < 10^-6
                  ]
                ],
                {plain, {3, 1, 4, 2}}
              ],
              Abs[
                Mod[
                  phase[changed[changed[smooth, {origin, 4}, wone], {{1, 1, 1, 0}, 4}, wtwo]] - one -
                    phase[changed[smooth, {{1, 1, 1, 0}, 4}, wtwo]] + base,
                  2 * Pi,
                  -Pi
                ]
              ] < 0.0005,
              Abs[
                Mod[
                  phase[changed[changed[smooth, {origin, 4}, wone], {{1, 0, 0, 0}, 4}, wtwo]] - one -
                    phase[changed[smooth, {{1, 0, 0, 0}, 4}, wtwo]] + base,
                  2 * Pi,
                  -Pi
                ]
              ] > 0.03
            }
          ]
        ]
      ]
    ]
  ],
  {
    {-334198032, -96584310, -6862533, -255699300},
    True,
    {13200397, 18228691},
    {True, True},
    True,
    True
  },
  TestID -> "NonAbelian-su2-saddle-direction-lists"
]

(* abelian links and the cup product (reference/su2abelian_reference.py).
   For links exp(i a sigma_3) the limit of Eq. (49) is, with f = da - 2 Pi n
   the plaquette angles (n the integers nearest to da / 2 Pi, the flux of a
   Villain field),
   (1 / 2 Pi) [mean over the 16 conventions of (f cup f) - dM], where M of a
   cube is the mean of its two plaquettes in its first two directions times
   the mean of its two plaquettes in its last two.  On the flux (1, 1) on 2^4
   with a noise (plaquette angles up to 2.37): W = 0; P, extrapolated from 8
   intervals, against the formula on all 16 hypercubes; dn = 0 and the sum
   of n cup n is 2 (Eq. (26) of arXiv:2406.06673); the sum of the formula
   over the lattice is 2 (2 Pi), and that of P to the accuracy of the
   integrals; at the origin, in 10^-9: the formula, (1 / 2 Pi) f cup f, and
   the mean over the conventions, which give 8 different values there *)

VerificationTest[
  With[{
      dims = {2, 2, 2, 2},
      origin = {0, 0, 0, 0},
      plain = {1, 2, 3, 4},
      elem = Function[{angle, nvec},
        {
          {Cos[angle] + I * Sin[angle] * nvec[[3]], Sin[angle] * (nvec[[2]] + I * nvec[[1]])},
          {Sin[angle] * (-nvec[[2]] + I * nvec[[1]]), Cos[angle] - I * Sin[angle] * nvec[[3]]}
        }
      ],
      nano = Function[value, Round[10^9 * value]],
      pts = Tuples[{0, 1}, 4],
      slope = Function[{x, mu},
        Switch[mu,
          1, If[x[[1]] === 1, -Pi * x[[2]], 0],
          2, (Pi / 2) * x[[1]],
          3, If[x[[3]] === 1, -Pi * x[[4]], 0],
          _, (Pi / 2) * x[[3]]
        ] + 0.3 * Sin[1.3 * x[[1]] + 2.1 * x[[2]] + 0.7 * x[[3]] + 1.9 * x[[4]] + 0.9 * mu]
      ]
    },
    With[{
        links = Association[
          Flatten[Map[Function[x, Map[Function[mu, {x, mu} -> elem[slope[x, mu], {0., 0., 1.}]], Range[4]]], pts]]
        ],
        conn = PeriodicCochain[1, dims,
          Association[Flatten[Map[Function[x, Map[Function[mu, {x, {mu}} -> slope[x, mu]], Range[4]]], pts]]]
        ]
      },
      With[{
          flux = Cochain[2, Function[{x, s}, Round[CochainValue[Coboundary[conn], x, s] / (2 * Pi)]]]
        },
        With[{
            curv = Coboundary[conn] - 2 * Pi * flux
          },
          With[{
              half = Function[{x, plane, third},
                (CochainValue[curv, x, plane] + CochainValue[curv, x + UnitVector[4, third], plane]) / 2
              ],
              cups = Map[Function[eps, DisplacedCup[eps][curv, curv]], Tuples[{1, -1}, 4]],
              terms = Map[
                Function[x, SU2SaddleExtrapolation[links, Association[], dims, {x, plain}, 8][[3]]],
                pts
              ]
            },
            With[{
                middle = Cochain[3,
                  Function[{x, s}, half[x, {s[[1]], s[[2]]}, s[[3]]] * half[x, {s[[2]], s[[3]]}, s[[1]]]]
                ],
                mean = Function[x, Mean[Map[Function[c, CochainValue[c, x, plain]], cups]]]
              },
              With[{
                  formula = Function[x, (mean[x] - CochainValue[Coboundary[middle], x, plain]) / (2 * Pi)]
                },
                With[{
                    values = Map[formula, pts]
                  },
                  {
                    Max[Abs[terms[[All, 1]]]] < 10^-12,
                    Max[Abs[Mod[terms[[All, 2]] - values, 2 * Pi, -Pi]]] < 10^-4,
                    CochainZeroQ[Coboundary[flux], dims],
                    CochainIntegrate[Cup[flux, flux], dims],
                    Abs[Total[values] / (2 * Pi) - 2] < 10^-9,
                    Abs[Total[terms[[All, 2]]] / (2 * Pi) - 2] < 10^-4,
                    Map[
                      nano,
                      {
                        formula[origin],
                        CochainValue[Cup[curv, curv], origin, plain] / (2 * Pi),
                        mean[origin] / (2 * Pi)
                      }
                    ],
                    Length[
                      Union[Map[Function[c, nano[CochainValue[c, origin, plain] / (2 * Pi)]], cups]]
                    ]
                  }
                ]
              ]
            ]
          ]
        ]
      ]
    ]
  ],
  {True, True, True, 2, True, True, {936535776, 846250813, 820660870}, 8},
  TestID -> "NonAbelian-su2-abelian-cup-product"
]
