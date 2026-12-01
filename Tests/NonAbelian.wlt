(* NonAbelian: lattice gauge fields with the gauge groups SO(3), PSU(N) and
   O(r); the lifts to SU(2), SU(N) and Pin+(r) and the cochains with values
   in the center.
   The expected values are those of reference/so3flux_reference.py,
   reference/sunflux_reference.py and reference/pinflux_reference.py. *)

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
