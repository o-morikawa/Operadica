(* ChernSimonsMaxwell: the lattice Chern-Simons-Maxwell theory of Xu and Chen
   (arXiv:2410.11034).  These tests were in Tests/Villain.wlt up to version
   0.90.0 and are unchanged; they keep the names that they had there.  The
   references are named in the comments of the tests. *)

(* the partition function of the Chern-Simons-Maxwell theory on the
   three-torus, Section 5 of arXiv:2410.11034
   (reference/csmaxwell_reference.py): its logarithm on four lattices, and the
   ground state degeneracy Abs[k] read from Z(L)^(L + 1) / Z(L + 1)^L *)

VerificationTest[
  {
    MapThread[
      Function[{args, value}, Abs[Apply[ChernSimonsMaxwellLogPartitionFunction, args] / value - 1] < 10^-9],
      {
        {{1., 2, {2, 2, 2}}, {0.5, 2, {2, 3, 4}}, {1., 2, {4, 4, 4}}, {1., 4, {4, 4, 4}}, {1, 2, {3, 3, 12}}},
        {-19.325075067643052, -46.64568421005457, -170.23248303273454, -171.12031261087012, -287.0711197128636}
      }
    ],
    MapThread[
      Function[{args, value}, Abs[Apply[ChernSimonsMaxwellDegeneracy, args] / value - 1] < 10^-7],
      {
        {{1., 2, {3, 3}, 8}, {1., 2, {3, 3}, 32}, {1., 4, {3, 3}, 16}, {1., 6, {3, 3}, 16}, {0.3, 2, {3, 3}, 16}},
        {2.594449937390398, 2.0006763398587104, 4.000912157645582, 6.000004070015634, 2.0000001454321907}
      }
    ],
    Abs[ChernSimonsMaxwellDegeneracy[1., 4, {3, 3}, 32] - 4] < 10^-6,
    Abs[ChernSimonsMaxwellDegeneracy[1., 6, {3, 3}, 32] - 6] < 10^-6,
    Abs[ChernSimonsMaxwellDegeneracy[1., 2, {4, 4}, 32] - 2] < 10^-3,
    Head[ChernSimonsMaxwellLogPartitionFunction[1., 0, {2, 2, 2}]]
  },
  {
    {True, True, True, True, True},
    {True, True, True, True, True},
    True,
    True,
    True,
    ChernSimonsMaxwellLogPartitionFunction
  },
  TestID -> "Villain-chern-simons-maxwell"
]

(* the Chern-Simons-Maxwell theory at odd levels
   (reference/csmaxwell_reference.py): the same formula, and the degeneracy
   Abs[k] *)

VerificationTest[
  {
    MapThread[
      Function[{args, value}, Abs[Apply[ChernSimonsMaxwellDegeneracy, args] / value - 1] < 10^-7],
      {
        {{1., 3, {3, 3}, 16}, {1., 3, {3, 3}, 32}, {1., 5, {3, 3}, 16}, {0.3, 1, {3, 3}, 16}, {0.3, 1, {3, 3}, 32}},
        {3.0089167526417677, 3.0000068548325003, 5.000070946056704, 1.0012900481545828, 1.0000004031645306}
      }
    ],
    ChernSimonsMaxwellDegeneracy[1., -3, {3, 3}, 16] == ChernSimonsMaxwellDegeneracy[1., 3, {3, 3}, 16],
    MapThread[
      Function[{k, value}, Abs[ChernSimonsMaxwellLogPartitionFunction[1., k, {4, 4, 4}] / value - 1] < 10^-9],
      {{1, 3}, {-170.00350419230932, -170.6077278856546}}
    ]
  },
  {{True, True, True, True, True}, True, {True, True}},
  TestID -> "Villain-chern-simons-maxwell-odd"
]

(* Wilson loops in the Chern-Simons-Maxwell theory
   (reference/cswilson_reference.py): values on 4 x 4 x 4; on 20^3 the ratio
   for an 8 x 8 loop and a 10 x 8 loop through it is the phase 2 Pi / k of the
   linking number to 10^-3 (k = 2 at beta = 0.2, k = 3 at beta = 0.3), and for
   a loop beside it the phase is small *)

VerificationTest[
  {
    With[{dims = {4, 4, 4}},
      With[{
          s = RectangleSurface[{1, 2}, {2, 2}, dims],
          t = PeriodicCochain[2, dims,
            <|{{1, 1, 3}, {1, 3}} -> 1, {{1, 1, 0}, {1, 3}} -> 1, {{2, 1, 3}, {1, 3}} -> 1, {{2, 1, 0}, {1, 3}} -> 1|>]
        },
        {
          Abs[ChernSimonsMaxwellWilsonLoop[1., 2, s, dims] - 0.3968456951866581] < 10^-10,
          Abs[ChernSimonsMaxwellWilsonLoop[1., 2, t, dims] - 0.3968456951866581] < 10^-10,
          Abs[
            ChernSimonsMaxwellWilsonLoop[1., 2, s + t, dims] - (0.15635468452864737 + 0.014230382919908514 I)
          ] < 10^-10,
          Abs[ChernSimonsMaxwellWilsonLoop[0.3, 3, s, dims] - 0.09169666195215181] < 10^-10,
          Abs[
            ChernSimonsMaxwellWilsonLoop[0.3, 3, s + t, dims] - (0.0038979010641340167 + 0.005998774199732918 I)
          ] < 10^-10,
          ChernSimonsMaxwellWilsonLoop[1., 2, PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>], dims]
        }
      ]
    ],
    With[{dims = {20, 20, 20}},
      With[{
          first = RectangleSurface[{1, 8}, {2, 8}, dims],
          linked = PeriodicCochain[2, dims,
            Association[Flatten[Table[{{i, 4, Mod[j, 20]}, {1, 3}} -> 1, {i, 4, 13}, {j, -4, 3}]]]],
          beside = PeriodicCochain[2, dims,
            Association[Flatten[Table[{{i, 4, Mod[j, 20]}, {1, 3}} -> 1, {i, 12, 17}, {j, -4, 3}]]]],
          w = Function[{b, k, u}, ChernSimonsMaxwellWilsonLoop[b, k, u, dims]]
        },
        With[{a2 = w[0.2, 2, first], a3 = w[0.3, 3, first]},
          With[{
              two = Log[w[0.2, 2, first + linked] / (a2 * w[0.2, 2, linked])],
              three = Log[w[0.3, 3, first + linked] / (a3 * w[0.3, 3, linked])],
              side = Log[w[0.2, 2, first + beside] / (a2 * w[0.2, 2, beside])]
            },
            {
              Abs[Log[a2] + 17.16582148733694] < 10^-8,
              Abs[Log[a3] + 11.443880991557934] < 10^-8,
              Abs[two - (-0.0013843351038348686 + 3.1391329595585007 I)] < 10^-6,
              Abs[three - (-0.0009228900692233995 + 2.092755306372333 I)] < 10^-6,
              Abs[Im[two] * 2 / (2 Pi) - 1] < 2 * 10^-3,
              Abs[Im[three] * 3 / (2 Pi) - 1] < 2 * 10^-3,
              Abs[side - (-0.0006756712909525564 - 0.01579063773202588 I)] < 10^-6
            }
          ]
        ]
      ]
    ]
  },
  {
    {True, True, True, True, True, $Failed},
    {True, True, True, True, True, True, True}
  },
  TestID -> "Villain-chern-simons-maxwell-wilson"
]

(* linking numbers with a displaced copy (reference/csspin_reference.py):
   the two loops of the test above, and a figure eight in the plane with one
   strand lifted over the length 2 w around the crossing *)

VerificationTest[
  {
    With[{dims = {20, 20, 20}},
      With[{
          first = RectangleSurface[{1, 8}, {2, 8}, dims],
          linked = PeriodicCochain[2, dims,
            Association[Flatten[Table[{{i, 4, Mod[j, 20]}, {1, 3}} -> 1, {i, 4, 13}, {j, -4, 3}]]]],
          beside = PeriodicCochain[2, dims,
            Association[Flatten[Table[{{i, 4, Mod[j, 20]}, {1, 3}} -> 1, {i, 12, 17}, {j, -4, 3}]]]]
        },
        {
          Map[Function[sg, DisplacedLinkingNumber[first, linked, sg, dims]], Tuples[{1, -1}, 3]],
          DisplacedLinkingNumber[linked, first, dims],
          DisplacedLinkingNumber[first, beside, dims],
          DisplacedLinkingNumber[first, first, dims],
          DisplacedLinkingNumber[first, PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>], dims]
        }
      ]
    ],
    With[{dims = {24, 24, 24}},
      With[{
          curl = Function[w,
            PeriodicCochain[2, dims,
              Association[
                Flatten[{
                  Table[{{i, j, 0}, {1, 2}} -> 1, {i, 3, 8}, {j, 3, 8}],
                  Table[{{i, j, 0}, {1, 2}} -> -1, {i, 9, 14}, {j, 9, 14}],
                  Table[{{i, 9, z}, {1, 3}} -> 1, {i, 9 - w, 8 + w}, {z, 0, 2}]
                }]
              ]
            ]
          ]
        },
        {
          Map[Function[sg, DisplacedLinkingNumber[curl[3], curl[3], sg, dims]], Tuples[{1, -1}, 3]],
          Map[Function[sg, DisplacedLinkingNumber[curl[6], curl[6], sg, dims]], Tuples[{1, -1}, 3]]
        }
      ]
    ]
  },
  {
    {{-1, -1, -1, -1, -1, -1, -1, -1}, -1, 0, 0, $Failed},
    {{-1, -1, -1, -1, -1, -1, -1, -1}, {0, 0, -1, -1, -1, -1, 0, 0}}
  },
  TestID -> "Villain-displaced-linking-number"
]

(* the phase of one Wilson loop (reference/csspin_reference.py), 28^3 at
   beta / k = 0.1: -(Pi / k) times the self-linking number when it does not
   depend on the displacement; for the curve with the numbers 0, 0, -1, -1
   and its mirror image with 1, 1, 0, 0 the phases times k / Pi differ by 1 *)

VerificationTest[
  With[{dims = {28, 28, 28}},
    With[{
        curl = Function[w,
          PeriodicCochain[2, dims,
            Association[
              Flatten[{
                Table[{{i, j, 0}, {1, 2}} -> 1, {i, 3, 10}, {j, 3, 10}],
                Table[{{i, j, 0}, {1, 2}} -> -1, {i, 11, 18}, {j, 11, 18}],
                Table[{{i, 11, z}, {1, 3}} -> 1, {i, 11 - w, 10 + w}, {z, 0, 3}]
              }]
            ]
          ]
        ],
        reflected = Function[w,
          PeriodicCochain[2, dims,
            Association[
              Flatten[{
                Table[{{27 - i, j, 0}, {1, 2}} -> -1, {i, 3, 10}, {j, 3, 10}],
                Table[{{27 - i, j, 0}, {1, 2}} -> 1, {i, 11, 18}, {j, 11, 18}],
                Table[{{27 - i, 11, z}, {1, 3}} -> -1, {i, 11 - w, 10 + w}, {z, 0, 3}]
              }]
            ]
          ]
        ]
      },
      With[{
          four = Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, curl[4], dims]],
          eight = Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, curl[8], dims]],
          other = Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, reflected[8], dims]]
        },
        {
          DisplacedLinkingNumber[curl[4], curl[4], dims],
          Abs[four - (-38.44396596866079 + 1.5708247851290866 I)] < 10^-6,
          Abs[Im[four] * 2 / Pi + DisplacedLinkingNumber[curl[4], curl[4], dims]] < 10^-4,
          Map[Function[sg, DisplacedLinkingNumber[curl[8], curl[8], sg, dims]], Tuples[{1, -1}, 3]],
          Map[Function[sg, DisplacedLinkingNumber[reflected[8], reflected[8], sg, dims]], Tuples[{1, -1}, 3]],
          Abs[eight - (-38.8009970918194 + 0.5781141475488848 I)] < 10^-6,
          Abs[other - (-38.801030999163764 - 0.9924280257929816 I)] < 10^-6,
          Abs[(Im[eight] - Im[other]) * 2 / Pi - 1] < 2 * 10^-4
        }
      ]
    ]
  ],
  {-1, True, True, {0, 0, -1, -1, -1, -1, 0, 0}, {1, 1, 0, 0, 0, 0, 1, 1}, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-spin"
]

(* the Chern-Simons term with the cup product displaced along another
   diagonal (reference/cscup_reference.py): sigma and -sigma give the same
   value; the value for {-1, 1, 1} is the complex conjugate of the value for
   the curve reflected in the first axis; on 28^3 the curve with the
   self-linking numbers 0, 0, -1, -1 has the phases 0.632 Pi / k and
   0.368 Pi / k for {-1, 1, 1} and {1, 1, -1} at beta / k = 0.1 *)

VerificationTest[
  {
    With[{dims = {12, 12, 12}},
      With[{
          small = PeriodicCochain[2, dims,
            Association[
              Flatten[{
                Table[{{i, j, 0}, {1, 2}} -> 1, {i, 2, 4}, {j, 2, 4}],
                Table[{{i, j, 0}, {1, 2}} -> -1, {i, 5, 7}, {j, 5, 7}],
                Table[{{i, 5, z}, {1, 3}} -> 1, {i, 4, 5}, {z, 0, 1}]
              }]
            ]
          ],
          reflected = PeriodicCochain[2, dims,
            Association[
              Flatten[{
                Table[{{11 - i, j, 0}, {1, 2}} -> -1, {i, 2, 4}, {j, 2, 4}],
                Table[{{11 - i, j, 0}, {1, 2}} -> 1, {i, 5, 7}, {j, 5, 7}],
                Table[{{11 - i, 5, z}, {1, 3}} -> -1, {i, 4, 5}, {z, 0, 1}]
              }]
            ]
          ],
          w = Function[{u, sg}, ChernSimonsMaxwellWilsonLoop[0.3, 2, u, sg, dims]]
        },
        {
          Abs[w[small, {1, 1, 1}] / ChernSimonsMaxwellWilsonLoop[0.3, 2, small, dims] - 1] < 10^-12,
          Abs[w[small, {1, 1, 1}] - (9.72490063530503*^-6 + 1.3278388197760989*^-5 I)] < 10^-15,
          Abs[w[small, {-1, 1, 1}] - (1.0327086276953436*^-5 + 1.3593939692378587*^-5 I)] < 10^-15,
          Abs[w[small, {-1, 1, 1}] / w[small, {1, -1, -1}] - 1] < 10^-10,
          Abs[w[small, {-1, 1, 1}] / Conjugate[w[reflected, {1, 1, 1}]] - 1] < 10^-10,
          ChernSimonsMaxwellWilsonLoop[0.3, 2, PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>], {1, 1, -1}, dims]
        }
      ]
    ],
    With[{dims = {28, 28, 28}},
      With[{
          whole = PeriodicCochain[2, dims,
            Association[
              Flatten[{
                Table[{{i, j, 0}, {1, 2}} -> 1, {i, 3, 10}, {j, 3, 10}],
                Table[{{i, j, 0}, {1, 2}} -> -1, {i, 11, 18}, {j, 11, 18}],
                Table[{{i, 11, z}, {1, 3}} -> 1, {i, 3, 18}, {z, 0, 3}]
              }]
            ]
          ]
        },
        {
          Abs[
            Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, whole, {-1, 1, 1}, dims]] -
              (-38.80103099916383 + 0.9924280257929917 I)
          ] < 10^-6,
          Abs[
            Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, whole, {1, 1, -1}, dims]] -
              (-38.80099709181943 + 0.5781141475488879 I)
          ] < 10^-6
        }
      ]
    ]
  },
  {{True, True, True, True, True, $Failed}, {True, True}},
  TestID -> "Villain-chern-simons-maxwell-cup-convention"
]

(* the bulk of the Chern-Simons-Maxwell theory in momentum space
   (reference/csbulk_reference.py): the partition function in closed form
   against the determinants, and the exact decay rho^r / (2 m) along an axis *)

VerificationTest[
  With[{
      closed = Function[{b, k, dims},
        Log[Abs[k]] - Total[
          Map[
            Function[j, Log[2 Pi * b] + Log[ChernSimonsMaxwellInversePropagator[b, k, N[2 Pi * j / dims]]] / 2],
            Tuples[Map[Function[len, Range[0, len - 1]], dims]]
          ]
        ]
      ]
    },
    {
      Abs[closed[1., 2, {3, 4, 5}] - ChernSimonsMaxwellLogPartitionFunction[1., 2, {3, 4, 5}]] < 10^-10,
      Abs[closed[0.3, 3, {4, 4, 3}] - ChernSimonsMaxwellLogPartitionFunction[0.3, 3, {4, 4, 3}]] < 10^-10,
      Abs[closed[0.7, -4, {3, 3, 6}] - ChernSimonsMaxwellLogPartitionFunction[0.7, -4, {3, 3, 6}]] < 10^-10,
      Abs[closed[1., 2, {3, 4, 5}] + 159.332566759652] < 10^-9,
      ChernSimonsMaxwellInversePropagator[1 / (2 Pi), 3, {0, 0, 0}],
      ChernSimonsMaxwellInversePropagator[1 / (2 Pi), 4, {Pi, 0, 0}],
      {
        ChernSimonsMaxwellDecayFactor[1 / Pi, 1],
        ChernSimonsMaxwellDecayFactor[1 / (4 Pi), 1],
        ChernSimonsMaxwellDecayFactor[1 / (2 Pi), 4],
        ChernSimonsMaxwellDecayFactor[1 / (2 Pi), -4]
      },
      Max[
        Table[
          Abs[
            Total[
              Table[
                Cos[N[2 Pi * j * r / 40]] /
                  ChernSimonsMaxwellInversePropagator[1 / (2 Pi), 4, {N[2 Pi * j / 40], 0, 0}],
                {j, 0, 39}
              ]
            ] / 40 - ChernSimonsMaxwellDecayFactor[1 / (2 Pi), 4]^r / 8
          ],
          {r, 0, 6}
        ]
      ] < 10^-12
    }
  ],
  {True, True, True, True, 9, 4, {3/5, 0, -1/3, -1/3}, True},
  TestID -> "Villain-chern-simons-maxwell-bulk"
]

(* the chiral edge mode of the Chern-Simons-Maxwell theory
   (reference/csedge_reference.py): values, the decay into the bulk, a zero
   of the inverse propagator, and the direction (z1 above or below 1), which
   changes at q_c = -2.5253 for beta = 0.5, k = 2 and with the sign of k *)

VerificationTest[
  With[{mode = Function[qx, ChernSimonsMaxwellEdgeMode[0.5, 2, qx]]},
    {
      ChernSimonsMaxwellEdgeMode[1 / (2 Pi), 4, 0],
      ChernSimonsMaxwellEdgeMode[1 / (2 Pi), 4, 0][[2]] === ChernSimonsMaxwellDecayFactor[1 / (2 Pi), 4],
      Max[Abs[mode[-3.] - {5.8078028397085415, 0.7131345094198764 - 0.4376787135828446 I}]] < 10^-12,
      Max[Abs[mode[-1.] - {0.39634574945226836, 0.4866835163752771 - 0.16638241465293768 I}]] < 10^-12,
      Max[Abs[mode[0.3] - {1.346858565354799, 0.5341589445884078 + 0.008422965378195762 I}]] < 10^-12,
      Max[Abs[mode[2.] - {4.615638945138753, 0.6034520648326751 - 0.16252858348412047 I}]] < 10^-12,
      AllTrue[Range[-3., 3., 0.25], Function[qx, Abs[mode[qx][[2]]] < 1]],
      Max[
        Map[
          Function[qx,
            With[{z = mode[qx]},
              Abs[ChernSimonsMaxwellInversePropagator[0.5, 2, {-I * Log[z[[1]]], qx, -I * Log[z[[2]]]}]]
            ]
          ],
          Range[-3., 3., 0.25]
        ]
      ] < 10^-12,
      {mode[-2.6][[1]] > 1, mode[-2.45][[1]] < 1, mode[0.3][[1]] > 1, ChernSimonsMaxwellEdgeMode[0.5, -2, 0.3][[1]] < 1}
    }
  ],
  {{1, -1/3}, True, True, True, True, True, True, True, {True, True, True, True}},
  TestID -> "Villain-chern-simons-maxwell-edge"
]

(* the phase of the edge mode under a twist of the time direction
   (reference/csanomaly_reference.py): values, and the sum over the momenta
   of a boundary of 64 sites of the difference between T = 4000 and T = 8 *)

VerificationTest[
  With[{phase = Function[{t, q}, ChernSimonsMaxwellEdgePhase[0.5, 2, t, q]]},
    {
      Abs[phase[12, -1.] + 1.0000126454163207] < 10^-12,
      Abs[phase[12, 0.3] + 0.008521479457843527] < 10^-12,
      Abs[phase[12, 0.] + ArcTan[1 / 12]] < 10^-12,
      Abs[phase[400, -1.] + 1] < 10^-12,
      Abs[phase[8, -2.6] - 5.868345227056832*^-7] < 10^-12,
      Abs[ChernSimonsMaxwellEdgePhase[0.5, -2, 12, 1.] - 1.0000126454163207] < 10^-12,
      Abs[
        Total[
          Map[
            Function[j,
              With[{q = N[2 Pi * If[j <= 32, j, j - 64] / 64]}, phase[4000, q] - phase[8, q]]
            ],
            Range[0, 63]
          ]
        ] - 0.5341827785727702
      ] < 10^-10
    }
  ],
  {True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-edge-phase"
]

(* the bulk zeros under the twist (reference/csbulkphase_reference.py):
   values, zeros of the inverse propagator, and the phase q dx of the pair
   z1, 1 / Conjugate[z1] for every number of time steps *)

VerificationTest[
  With[{
      root = Function[{qx, qy}, ChernSimonsMaxwellBulkRoot[0.5, 2, {qx, qy}]],
      pair = Function[{t, qx, qy, dx},
        With[{z = ChernSimonsMaxwellBulkRoot[0.5, 2, {qx, qy}], w = Exp[-I * qx * dx]},
          Arg[((z^t - 1) / (z^t - w)) * (((1 / Conjugate[z])^t - 1) / ((1 / Conjugate[z])^t - w)) * w]
        ]
      ]
    },
    {
      ChernSimonsMaxwellBulkRoot[1 / (2 Pi), 4, {0, 0}],
      Abs[root[0.3, -1.1] - (0.299339341095836 - 0.023409494665383532 I)] < 10^-12,
      Abs[root[2., 3.] - (0.10903268047544415 - 0.01090702214635286 I)] < 10^-12,
      Abs[root[0., 0.] - ChernSimonsMaxwellDecayFactor[0.5, 2]] < 10^-12,
      Abs[ChernSimonsMaxwellInversePropagator[0.5, 2, {-I * Log[root[0.3, -1.1]], 0.3, -1.1}]] < 10^-12,
      Abs[ChernSimonsMaxwellInversePropagator[0.5, 2, {I * Log[Conjugate[root[2., 3.]]], 2., 3.}]] < 10^-12,
      Max[Abs[{pair[7, 0.3, -1.1, 1], pair[20, 2., 3., 1], pair[3, -2.5, 0.4, 2], pair[12, 1., 1., 3]}]] < 10^-10
    }
  ],
  {-1/3, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-bulk-root"
]

(* the flux of a static line by quadrants (reference/csquadrant_reference.py),
   24 x 24 x 4 at beta / k = 0.1: two lines at (6, 6) and (18, 6), and the
   flux of the first through the 6 x 6 plaquettes of each quadrant, in units
   of 2 Pi / k, from the phase of the Wilson loop of the lines together with
   the boundary of the quadrant.  The two quadrants of the diagonal carry the
   same flux, and so do the two others; the four add up to 1; with the
   convention (-1, 1, 1) the two kinds are exchanged.  The flux in the two
   quadrants off the diagonal is the weight in the phase of the curve with
   the self-linking numbers 0, 0, -1, -1: the last entry compares it with the
   number of the test Villain-chern-simons-maxwell-spin (28^3) *)

VerificationTest[
  With[{dims = {24, 24, 4}},
    With[{
        strip = Flatten[Table[{{i, 6, z}, {1, 3}} -> 1, {i, 6, 17}, {z, 0, 3}]],
        region = Function[{ax, ay},
          Flatten[
            Table[
              {{i, j, 0}, {1, 2}} -> 1,
              {i, If[ax > 0, 6, 0], If[ax > 0, 11, 5]}, {j, If[ay > 0, 6, 0], If[ay > 0, 11, 5]}
            ]
          ]
        ],
        logw = Function[{rules, conv},
          Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, PeriodicCochain[2, dims, Association[rules]], conv, dims]]
        ]
      },
      With[{
          flux = Function[{sx, sy, sg},
            Im[logw[Join[strip, region[sx, sy]], sg] - logw[strip, sg] - logw[region[sx, sy], sg]] / Pi
          ]
        },
        With[{
            pp = flux[1, 1, {1, 1, 1}], pm = flux[1, -1, {1, 1, 1}],
            mp = flux[-1, 1, {1, 1, 1}], mm = flux[-1, -1, {1, 1, 1}],
            turned = flux[1, 1, {-1, 1, 1}]
          },
          {
            Abs[pp - 0.316208865563353] < 10^-8,
            Abs[pm - 0.1837898011134098] < 10^-8,
            Abs[mp - pm] < 10^-9,
            Abs[mm - pp] < 10^-9,
            Abs[pp + pm + mp + mm - 1] < 10^-4,
            Abs[turned - mp] < 10^-9,
            Abs[pm + mp - 0.5781141475488848 * 2 / Pi] < 10^-3
          }
        ]
      ]
    ]
  ],
  {True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-quadrants"
]

(* the weights of the displaced copies in the phase of one loop
   (reference/csframing_reference.py; Eqs. (7.6), (7.7) of arXiv:2410.11034
   with the weights in closed form).  4 x 4 x 6 at beta / k = 0.1, a surface
   of four plaquettes that is not flat: the linking numbers of its boundary
   displaced by u + (1/2, 1/2, 1/2) with the boundary itself for the 96
   values of u (the surface translated by -u), and the phase of the Wilson
   loop as -(Pi / k) times their sum with the weights, for the cup product
   of the package and for the one displaced along (-1, 1, 1) *)

VerificationTest[
  With[{dims = {4, 4, 6}},
    With[{
        rules = {
          {{0, 0, 0}, {1, 2}} -> 1, {{1, 0, 0}, {2, 3}} -> 1,
          {{1, 0, 1}, {1, 2}} -> -1, {{1, 1, 1}, {1, 3}} -> 1
        },
        sites = Tuples[{Range[0, 3], Range[0, 3], Range[0, 5]}]
      },
      With[{
          s = PeriodicCochain[2, dims, Association[rules]],
          moved = Function[shift,
            PeriodicCochain[
              2, dims,
              Association[Map[Function[rule, {Mod[rule[[1, 1]] - shift, dims], rule[[1, 2]]} -> rule[[2]]], rules]]
            ]
          ]
        },
        With[{
            numbers = Map[Function[u, DisplacedLinkingNumber[s, moved[u], dims]], sites],
            phase = Function[sg, Im[Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, s, sg, dims]]]],
            weights = Function[conv,
              With[{arr = ChernSimonsMaxwellFramingWeights[0.2, 2, conv, dims]},
                Map[Function[v, Extract[arr, v + 1]], sites]
              ]
            ]
          },
          {
            Union[numbers],
            Count[numbers, 0],
            Abs[Total[weights[{1, 1, 1}]] - 1] < 10^-10,
            Abs[phase[{1, 1, 1}] + 0.89378922898294] < 10^-9,
            Abs[phase[{1, 1, 1}] + (Pi / 2) * Total[weights[{1, 1, 1}] * numbers]] < 10^-10,
            Abs[phase[{-1, 1, 1}] + 0.5311354264729] < 10^-9,
            Abs[phase[{-1, 1, 1}] + (Pi / 2) * Total[weights[{-1, 1, 1}] * numbers]] < 10^-10
          }
        ]
      ]
    ]
  ],
  {{-2, 0, 1, 2}, 86, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-framing-identity"
]

(* the sums of the weights over the octants of the displacement
   (reference/csframing_reference.py), 24^3 at beta / k = 0.1.  An octant and
   the opposite one carry the same weight; the pair of the cup product
   carries (1 + 3 e) / 4 and each of the three others (1 - e) / 4 with the
   number e of the test Villain-chern-simons-maxwell-quadrants; with the cup
   product displaced along (-1, 1, 1) the large weight is on that pair.  The
   sum over the third direction is the flux of a static line by quadrants
   (the number of that test, which used 6 x 6 plaquettes), and the two pairs
   off the diagonal of the first two directions carry the phase of the curve
   of the test Villain-chern-simons-maxwell-spin *)

VerificationTest[
  With[{
      wt = ChernSimonsMaxwellFramingWeights[0.2, 2, {24, 24, 24}],
      other = ChernSimonsMaxwellFramingWeights[0.2, 2, {-1, 1, 1}, {24, 24, 24}],
      octant = Function[{arr, sg},
        Total[
          Flatten[
            arr[[
              If[sg[[1]] > 0, 1 ;; 12, 13 ;; 24],
              If[sg[[2]] > 0, 1 ;; 12, 13 ;; 24],
              If[sg[[3]] > 0, 1 ;; 12, 13 ;; 24]
            ]]
          ]
        ]
      ]
    },
    With[{pair = Function[{field, dir}, octant[field, dir] + octant[field, -dir]]},
      {
        Abs[Total[Flatten[wt]] - 1] < 10^-10,
        Abs[octant[wt, {1, 1, 1}] - octant[wt, {-1, -1, -1}]] < 10^-10,
        Abs[pair[wt, {1, 1, 1}] - 0.448629966908657] < 10^-9,
        Map[Function[way, Abs[pair[wt, way] - 0.183790011030447] < 10^-9], {{1, 1, -1}, {1, -1, 1}, {-1, 1, 1}}],
        Abs[pair[other, {-1, 1, 1}] - pair[wt, {1, 1, 1}]] < 10^-10,
        Abs[octant[wt, {1, 1, 1}] + octant[wt, {1, 1, -1}] - 0.316208865563353] < 10^-5,
        Abs[pair[wt, {1, -1, 1}] + pair[wt, {-1, 1, 1}] - 0.5781141475488848 * 2 / Pi] < 10^-3
      }
    ]
  ],
  {True, True, True, {True, True, True}, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-framing-weights"
]

(* the Chern-Simons-Maxwell theory in position space, with any product
   (reference/csposition_reference.py).  ChernSimonsMaxwellKernel finds the
   matrix from the product itself.  3 x 3 x 4, exact integers: K + K^T is
   symmetric and vanishes on the coboundary of a 0-cochain and on the three
   constants, for one cup product and for InterpolatedCup with a chi that
   depends on all three coordinates; d^T d as well.  Changing the convention
   where chi is not 0 adds the matrix of chi H(dA, dA) for the homotopy H
   (the identity of Lattice-cup-homotopy-field-strength, summed over the
   lattice).  Without the term of H in the product, K + K^T does not vanish
   on the coboundary.  The sums of the absolute values of the entries are
   those of the reference *)

VerificationTest[
  With[{dims = {3, 3, 4}},
    With[{
        chi = PeriodicCochain[0, dims,
          Association[{{{0, 0, 0}, {}} -> 1, {{1, 2, 3}, {}} -> -2, {{2, 1, 1}, {}} -> 3, {{2, 2, 1}, {}} -> 1}]
        ],
        gauge = PeriodicCochain[0, dims,
          Association[{{{0, 1, 0}, {}} -> 2, {{1, 1, 2}, {}} -> -1, {{2, 0, 3}, {}} -> 3, {{1, 2, 1}, {}} -> 1}]
        ],
        form = Function[product, Normal[4 Pi I * ChernSimonsMaxwellKernel[0, 1, product, dims]]],
        constants = Table[Flatten[Table[If[nu === mu, 1, 0], {nu, 1, 3}, {n, 1, 36}]], {mu, 1, 3}]
      },
      With[{
          closed = Prepend[
            constants,
            With[{data = CochainArray[Coboundary[gauge], dims][[3]]},
              Flatten[Map[Function[dir, Lookup[data, Key[{dir}]]], {1, 2, 3}]]
            ]
          ],
          maxwell = Normal[ChernSimonsMaxwellKernel[1, 0, Cup, dims]],
          plain = form[DisplacedCup[{1, 1, 1}]],
          first = form[InterpolatedCup[chi, {1, 1, 1}, 1]],
          second = form[InterpolatedCup[chi, {1, -1, 1}, 3]],
          broken = form[
            Function[{a, b},
              DisplacedCup[{1, 1, 1}][a, b] + Cup[chi, DisplacedCup[{-1, 1, 1}][a, b] - DisplacedCup[{1, 1, 1}][a, b]]
            ]
          ]
        },
        {
          Dimensions[plain],
          form[Cup] === plain,
          AllTrue[
            {maxwell, plain, form[DisplacedCup[{-1, 1, 1}]], first, second},
            Function[mat, mat === Transpose[mat] && AllTrue[closed, Function[v, Union[mat . v] === {0}]]]
          ],
          first - plain === form[Function[{a, b}, Cup[chi, CupHomotopy[{1, 1, 1}, 1][Coboundary[a], b]]]],
          second - form[DisplacedCup[{1, -1, 1}]] ===
            form[Function[{a, b}, Cup[chi, CupHomotopy[{1, -1, 1}, 3][Coboundary[a], b]]]],
          Map[Function[mat, Total[Abs[Flatten[mat]]]], {plain, first, second}],
          Max[Abs[broken . First[closed]]]
        }
      ]
    ]
  ],
  {{108, 108}, True, True, True, True, {864, 1112, 1112}, 6},
  TestID -> "Villain-chern-simons-maxwell-kernel"
]

(* Wilson loops in position space (reference/csposition_reference.py),
   beta = 0.2, k = 2.  With one cup product, on 4 x 4 x 6 with the surface of
   Villain-chern-simons-maxwell-framing-identity, the value is that of the
   form in momentum space.  On 4 x 4 x 8: with chi = 1 for 4 <= t < 8 (the
   layers of reference/cslayer_reference.py), rectangles 2 x 4 in the (y, t)
   and (x, t) planes and the same surface; with chi = 1/2 at t = 4 (a rise
   over two layers, reference/csramp_reference.py); and with chi = 1 on a
   box of 2 x 2 x 2 sites and the sign of the direction 3 changed, a chi
   that depends on all three coordinates.  The numbers are those of the
   reference, which agrees with the references in momentum space in the
   first three cases *)

VerificationTest[
  With[{small = {4, 4, 6}, dims = {4, 4, 8}},
    With[{
        twist = Association[
          {
            {{0, 0, 0}, {1, 2}} -> 1, {{1, 0, 0}, {2, 3}} -> 1,
            {{1, 0, 1}, {1, 2}} -> -1, {{1, 1, 1}, {1, 3}} -> 1
          }
        ],
        step = PeriodicCochain[0, dims,
          Association[Flatten[Table[{{i, j, t}, {}} -> 1, {i, 0, 3}, {j, 0, 3}, {t, 4, 7}]]]
        ],
        ramp = PeriodicCochain[0, dims,
          Association[Flatten[Table[{{i, j, t}, {}} -> If[t === 4, 1 / 2, 1], {i, 0, 3}, {j, 0, 3}, {t, 4, 7}]]]
        ],
        box = PeriodicCochain[0, dims,
          Association[Flatten[Table[{{i, j, t}, {}} -> 1, {i, 1, 2}, {j, 1, 2}, {t, 3, 4}]]]
        ],
        ry = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1, 1 + i, 2 + j}, {2, 3}} -> 1, {i, 0, 1}, {j, 0, 3}]]]
        ],
        rx = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1 + i, 1, 2 + j}, {1, 3}} -> 1, {i, 0, 1}, {j, 0, 3}]]]
        ],
        logw = Function[{surface, product, lattice},
          Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, surface, product, lattice]]
        ],
        near = Function[{value, re, im}, Abs[value - (re + I * im)] < 10^-9]
      },
      {
        AllTrue[
          {{1, 1, 1}, {-1, 1, 1}, {1, -1, -1}},
          Function[sg,
            Abs[
              logw[PeriodicCochain[2, small, twist], DisplacedCup[sg], small] -
                Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, PeriodicCochain[2, small, twist], sg, small]]
            ] < 10^-10
          ]
        ],
        near[logw[PeriodicCochain[2, small, twist], Cup, small], -5.897167983156, -0.893789228983],
        near[logw[ry, InterpolatedCup[step, {1, 1, 1}, 1], dims], -5.859206854648, -0.104904090076],
        near[logw[rx, InterpolatedCup[step, {1, 1, 1}, 1], dims], -5.771080388930, 0.259980185403],
        near[logw[PeriodicCochain[2, dims, twist], InterpolatedCup[step, {1, 1, 1}, 1], dims], -5.920945914712, -0.521840888267],
        near[logw[ry, InterpolatedCup[ramp, {1, 1, 1}, 1], dims], -5.900490265260, -0.094351694625],
        near[logw[rx, InterpolatedCup[ramp, {1, 1, 1}, 1], dims], -5.848532746189, 0.245844849301],
        near[logw[ry, InterpolatedCup[box, {1, 1, 1}, 3], dims], -5.598826566821, 0.344438773815],
        near[logw[rx, InterpolatedCup[box, {1, 1, 1}, 3], dims], -5.598826566821, -0.344438773815],
        near[logw[PeriodicCochain[2, dims, twist], InterpolatedCup[box, {1, 1, 1}, 3], dims], -5.897252303131, -0.893354536057]
      }
    ]
  ],
  {True, True, True, True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-position-space"
]

(* the rates of the phases for a slow change of the cup product
   (reference/csslow_reference.py), with the numbers of the reference: a
   16 x 16 lattice with the width 6 at beta / k = 0.1, and a 12 x 16 lattice
   with the width 5 at beta / k = 0.03.  The rates are the same at chi and
   at 1 - chi, and for k and -k.  Their sum is the same on 16 x 16 and on
   32 x 32 to 10^-7.  Simpson's rule with 8 intervals for the integral of the
   sum over chi: the number of the reference, which is 10^-6 from the value
   0.1604284 of the sum x + y of the two phases in
   reference/csadiabatic_reference.py *)

VerificationTest[
  With[{
      near = Function[{pair, rx, ry}, Max[Abs[pair - {rx, ry}]] < 10^-10],
      simpson = Total[
        {1, 4, 2, 4, 2, 4, 2, 4, 1} *
          Table[Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, j / 8, {16, 16}, 6]], {j, 0, 8}]
      ] / 24
    },
    {
      near[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0.3, {16, 16}, 6], 0.073199341573, 0.084177956559],
      near[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0.7, {16, 16}, 6], 0.073199341573, 0.084177956559],
      near[ChernSimonsMaxwellSlowChangeRate[0.2, -2, 0.3, {16, 16}, 6], 0.073199341573, 0.084177956559],
      near[ChernSimonsMaxwellSlowChangeRate[0.06, 2, 0.25, {12, 16}, 5], 0.576927614407, 0.589394722073],
      Abs[
        Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0.3, {16, 16}, 6]] -
          Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0.3, {32, 32}, 6]]
      ] < 10^-7,
      Abs[simpson - 0.160427395013] < 10^-10,
      Abs[simpson - 0.1604284] < 2 * 10^-6
    }
  ],
  {True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-slow-change-rate"
]

(* the sum of the two rates is the overlap of the flux of a static line with
   itself (reference/csslow_reference.py).  At chi = 0 and at chi = 1 the
   flux is the sum of ChernSimonsMaxwellFramingWeights over the third
   direction, for the cup products displaced along {1, 1, 1} and {-1, 1, 1}:
   a function that was derived in another way, from the weights of
   Eq. (7.7) of arXiv:2410.11034.  16 x 16, k = 2; beta = 0.2 with the width
   6 and beta = 1 / 32 with the width 8, where the overlap is larger than 1 *)

VerificationTest[
  With[{
      overlap = Function[{coupling, sg, width},
        With[{flux = Map[Total, ChernSimonsMaxwellFramingWeights[coupling, 2, sg, {16, 16, 4}], {2}]},
          Total[flux * (flux - RotateLeft[flux, {width, 0}] / 2 - RotateLeft[flux, {0, width}] / 2), Infinity]
        ]
      ]
    },
    {
      Abs[Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 0, {16, 16}, 6]] - overlap[0.2, {1, 1, 1}, 6]] < 10^-12,
      Abs[Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 1, {16, 16}, 6]] - overlap[0.2, {-1, 1, 1}, 6]] < 10^-12,
      Abs[Total[ChernSimonsMaxwellSlowChangeRate[1 / 32, 2, 0, {16, 16}, 8]] - overlap[1 / 32, {1, 1, 1}, 8]] < 10^-10,
      Abs[Total[ChernSimonsMaxwellSlowChangeRate[1 / 32, 2, 1, {16, 16}, 8]] - overlap[1 / 32, {-1, 1, 1}, 8]] < 10^-10,
      Abs[overlap[0.2, {1, 1, 1}, 6] - 0.171575975631] < 10^-10,
      Abs[overlap[1 / 32, {1, 1, 1}, 8] - 2.376113222863] < 10^-9
    }
  ],
  {True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-slow-change-overlap"
]

(* the phases of two Wilson loops across one layer where the cup product
   changes (reference/cschain_reference.py), with the numbers of the
   reference: 16 x 16 with the width 6 at beta / k = 0.1, the same for -k,
   and 12 x 16 with the width 5 at beta / k = 0.03.  On 32 x 32 with the
   width 14, x - y is the difference 0.26484 of the flux of a static line
   between two quadrants (reference/csframing_reference.py).  The sum x + y
   is 0.150098, smaller than the rate of a slow change at chi = 1/2 (0.1535) *)

VerificationTest[
  With[{
      near = Function[{pair, px, py}, Max[Abs[pair - {px, py}]] < 10^-10],
      wide = ChernSimonsMaxwellLayerPhases[0.2, 2, {32, 32}, 14]
    },
    {
      near[ChernSimonsMaxwellLayerPhases[0.2, 2, {16, 16}, 6], 0.207470755927, -0.057296490104],
      near[ChernSimonsMaxwellLayerPhases[0.2, -2, {16, 16}, 6], 0.207470755927, -0.057296490104],
      near[ChernSimonsMaxwellLayerPhases[0.06, 2, {12, 16}, 5], 0.692345200071, 0.035338658387],
      near[wide, 0.207469053993, -0.057370894733],
      Abs[wide[[1]] - wide[[2]] - 0.26483995] < 10^-7,
      Abs[Total[wide] - 0.150098] < 10^-5,
      Total[wide] < Total[ChernSimonsMaxwellSlowChangeRate[0.2, 2, 1 / 2, {32, 32}, 14]]
    }
  ],
  {True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-layer-phases"
]

(* the same phases from the Gaussian integral in position space, with the
   product of the layer Lattice: a 4 x 4 x 16 lattice, chi = 1 on the sites
   with 8 <= t < 16, rectangles 2 x 8 in the (x, t) and (y, t) planes from
   t = 4, beta = 0.2, k = 2.  The values of log W are those of
   reference/cschain_reference.py (10^-9), and the phases agree with
   ChernSimonsMaxwellLayerPhases, which is for a lattice that is infinite in
   t, to 4 x 10^-4 *)

VerificationTest[
  With[{dims = {4, 4, 16}},
    With[{
        chi = PeriodicCochain[0, dims,
          Association[Flatten[Table[{{i, j, t}, {}} -> 1, {i, 0, 3}, {j, 0, 3}, {t, 8, 15}]]]
        ],
        rx = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1 + i, 1, 4 + j}, {1, 3}} -> 1, {i, 0, 1}, {j, 0, 7}]]]
        ],
        ry = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1, 1 + i, 4 + j}, {2, 3}} -> 1, {i, 0, 1}, {j, 0, 7}]]]
        ],
        chain = ChernSimonsMaxwellLayerPhases[0.2, 2, {4, 4}, 2]
      },
      With[{
          logs = Map[
            Function[surface,
              Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, surface, InterpolatedCup[chi, {1, 1, 1}, 1], dims]]
            ],
            {rx, ry}
          ]
        },
        {
          Abs[logs[[1]] - (-10.015273511068 + 0.271241814764 * I)] < 10^-9,
          Abs[logs[[2]] - (-10.095984437041 - 0.105256554306 * I)] < 10^-9,
          Max[Abs[chain - {0.173017154852, -0.067394512900}]] < 10^-10,
          Max[Abs[(2 / Pi) * Im[logs] - chain]] < 10^-3,
          Max[Abs[(2 / Pi) * Im[logs] - chain]] > 10^-4
        }
      ]
    ]
  ],
  {True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-layer-position"
]

(* a profile of chi over several layers (reference/csprofile_reference.py):
   with an empty list ChernSimonsMaxwellLayerPhases is the change on one
   layer; the numbers of the reference for the lists {1/2}, {1/4, 1/2, 3/4}
   and {0.2, 0.9}; the same for -k; x - y on 32 x 32 with the width 14 does
   not depend on the list (0.26484); x + y grows from one layer (0.150098)
   over {1/2} (0.155779) towards the value of a slow change (0.160426) *)

VerificationTest[
  With[{
      near = Function[{pair, px, py}, Max[Abs[pair - {px, py}]] < 10^-10],
      one = ChernSimonsMaxwellLayerPhases[0.2, 2, {32, 32}, 14],
      two = ChernSimonsMaxwellLayerPhases[0.2, 2, {1 / 2}, {32, 32}, 14]
    },
    {
      Max[Abs[ChernSimonsMaxwellLayerPhases[0.2, 2, {}, {16, 16}, 6] - ChernSimonsMaxwellLayerPhases[0.2, 2, {16, 16}, 6]]] < 10^-12,
      near[ChernSimonsMaxwellLayerPhases[0.2, 2, {1 / 2}, {16, 16}, 6], 0.210311884183, -0.054510623427],
      near[ChernSimonsMaxwellLayerPhases[0.2, -2, {1 / 2}, {16, 16}, 6], 0.210311884183, -0.054510623427],
      near[ChernSimonsMaxwellLayerPhases[0.2, 2, {1 / 4, 1 / 2, 3 / 4}, {16, 16}, 6], 0.211824506971, -0.053010580514],
      near[ChernSimonsMaxwellLayerPhases[0.06, 2, {0.2, 0.9}, {12, 16}, 5], 0.781897059235, 0.123268623401],
      near[two, 0.210309635297, -0.054530313552],
      Abs[(two[[1]] - two[[2]]) - (one[[1]] - one[[2]])] < 10^-9,
      Abs[two[[1]] - two[[2]] - 0.26483995] < 10^-7,
      Total[one] < Total[two] < 0.160426,
      Abs[Total[two] - 0.155779] < 10^-5
    }
  ],
  {True, True, True, True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-profile-phases"
]

(* the same from the Gaussian integral in position space, with the product
   of the layer Lattice: a 4 x 4 x 16 lattice, chi = 1/2 on the sites with
   t = 8 and 1 on those with 9 <= t < 16, rectangles 2 x 8 in the (x, t) and
   (y, t) planes from t = 4, beta = 0.2, k = 2.  The values of log W are
   those of reference/csprofile_reference.py (10^-9), and the phases agree
   with ChernSimonsMaxwellLayerPhases for the list {1/2}, which is for a
   lattice that is infinite in t, to 7 x 10^-4 *)

VerificationTest[
  With[{dims = {4, 4, 16}},
    With[{
        chi = PeriodicCochain[0, dims,
          Association[Flatten[Table[{{i, j, t}, {}} -> If[t === 8, 1 / 2, 1], {i, 0, 3}, {j, 0, 3}, {t, 8, 15}]]]
        ],
        rx = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1 + i, 1, 4 + j}, {1, 3}} -> 1, {i, 0, 1}, {j, 0, 7}]]]
        ],
        ry = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1, 1 + i, 4 + j}, {2, 3}} -> 1, {i, 0, 1}, {j, 0, 7}]]]
        ],
        chain = ChernSimonsMaxwellLayerPhases[0.2, 2, {1 / 2}, {4, 4}, 2]
      },
      With[{
          logs = Map[
            Function[surface,
              Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, surface, InterpolatedCup[chi, {1, 1, 1}, 1], dims]]
            ],
            {rx, ry}
          ]
        },
        {
          Abs[logs[[1]] - (-10.085751093513 + 0.274342634042 * I)] < 10^-9,
          Abs[logs[[2]] - (-10.134578349989 - 0.097676785002 * I)] < 10^-9,
          Max[Abs[chain - {0.175271940110, -0.062676951858}]] < 10^-10,
          Max[Abs[(2 / Pi) * Im[logs] - chain]] < 10^-3,
          Max[Abs[(2 / Pi) * Im[logs] - chain]] > 10^-4
        }
      ]
    ]
  ],
  {True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-profile-position"
]

(* the cycle of four changes of the cup product as one chain
   (reference/cscycle_reference.py): the numbers of the reference for the
   changes on four consecutive slices, with three layers between them and
   for ramps of two layers; the same for -k; X = Y on a square lattice; X
   grows with the layers between the changes and stays below twice the sum
   of the two phases of one change *)

VerificationTest[
  With[{
      near = Function[{pair, px, py}, Max[Abs[pair - {px, py}]] < 10^-10],
      tight = ChernSimonsMaxwellCyclePhases[0.2, 2, {16, 16}, 6],
      loose = ChernSimonsMaxwellCyclePhases[0.2, 2, {1, 3}, {16, 16}, 6]
    },
    {
      near[tight, 0.284088026112, 0.284088026112],
      Max[Abs[ChernSimonsMaxwellCyclePhases[0.2, 2, {1, 1}, {16, 16}, 6] - tight]] < 10^-13,
      near[ChernSimonsMaxwellCyclePhases[0.2, -2, {16, 16}, 6], 0.284088026112, 0.284088026112],
      near[loose, 0.298609909961, 0.298609909961],
      near[ChernSimonsMaxwellCyclePhases[0.2, 2, {2, 2}, {16, 16}, 6], 0.308783023538, 0.308783023538],
      near[ChernSimonsMaxwellCyclePhases[0.06, 2, {12, 16}, 5], 1.146085520249, 1.146108887335],
      Abs[tight[[1]] - tight[[2]]] < 10^-12,
      tight[[1]] < loose[[1]] < 2 * Total[ChernSimonsMaxwellLayerPhases[0.2, 2, {16, 16}, 6]]
    }
  ],
  {True, True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-cycle-phases"
]

(* the same from the Gaussian integral in position space, with the products
   of the layer Lattice: a 4 x 4 x 20 lattice, four functions chi that are 1
   on the sites with t >= 8, 9, 10 and 11, and the product
   InterpolatedCup[chi1, {1, 1, 1}, 1] plus, for the other three changes,
   InterpolatedCup minus the DisplacedCup before the change; rectangles 2 x 11
   in the (x, t) and (y, t) planes from t = 4, beta = 0.2, k = 2.  The values
   of log W are those of reference/cscycle_reference.py (10^-9), and the
   phases agree with ChernSimonsMaxwellCyclePhases, which is for a lattice
   that is infinite in t, to 3 x 10^-5.  (On the periodic lattice the four
   functions fall back to 0 at t = 0, where the four terms of the homotopies
   add up to the square of the flux through a plaquette) *)

VerificationTest[
  With[{dims = {4, 4, 20}},
    With[{
        chis = Map[
          Function[start,
            PeriodicCochain[0, dims,
              Association[Flatten[Table[{{i, j, t}, {}} -> 1, {i, 0, 3}, {j, 0, 3}, {t, start, 19}]]]
            ]
          ],
          {8, 9, 10, 11}
        ],
        rx = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1 + i, 1, 4 + j}, {1, 3}} -> 1, {i, 0, 1}, {j, 0, 10}]]]
        ],
        ry = PeriodicCochain[2, dims,
          Association[Flatten[Table[{{1, 1 + i, 4 + j}, {2, 3}} -> 1, {i, 0, 1}, {j, 0, 10}]]]
        ],
        chain = ChernSimonsMaxwellCyclePhases[0.2, 2, {4, 4}, 2]
      },
      With[{
          product = Function[{a, b},
            InterpolatedCup[chis[[1]], {1, 1, 1}, 1][a, b] +
              InterpolatedCup[chis[[2]], {-1, 1, 1}, 2][a, b] - DisplacedCup[{-1, 1, 1}][a, b] +
              InterpolatedCup[chis[[3]], {-1, -1, 1}, 1][a, b] - DisplacedCup[{-1, -1, 1}][a, b] +
              InterpolatedCup[chis[[4]], {1, -1, 1}, 2][a, b] - DisplacedCup[{1, -1, 1}][a, b]
          ]
        },
        With[{
            logs = Map[
              Function[surface, Log[ChernSimonsMaxwellWilsonLoop[0.2, 2, surface, product, dims]]],
              {rx, ry}
            ]
          },
          {
            Abs[logs[[1]] - (-13.271659553769 + 0.303014370762 * I)] < 10^-9,
            Abs[logs[[2]] - (-13.271659556917 + 0.303014372445 * I)] < 10^-9,
            Max[Abs[chain - {0.192882318677, 0.192882318677}]] < 10^-10,
            Max[Abs[(2 / Pi) * Im[logs] - chain]] < 10^-4,
            Max[Abs[(2 / Pi) * Im[logs] - chain]] > 10^-6
          }
        ]
      ]
    ]
  ],
  {True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-cycle-position"
]

(* the sense of the turn (reference/cssense_reference.py): the cycle in the
   other sense has the phases of the cycle with the two directions exchanged
   and with the opposite sign (12 x 16 against 16 x 12), and the numbers of
   the reference; {1, 1, 1} is {1, 1}.  The phases of the cycle are positive:
   the net flux of a static line goes around the line against the turn of
   the displacement of the cup product *)

VerificationTest[
  With[{
      turn = ChernSimonsMaxwellCyclePhases[0.06, 2, {1, 1}, {12, 16}, 5],
      other = ChernSimonsMaxwellCyclePhases[0.06, 2, {1, 1, -1}, {16, 12}, 5]
    },
    {
      Max[Abs[ChernSimonsMaxwellCyclePhases[0.06, 2, {1, 1, 1}, {12, 16}, 5] - turn]] < 10^-13,
      Max[Abs[other + Reverse[turn]]] < 10^-12,
      Max[Abs[other - {-1.146108887335, -1.146085520249}]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellCyclePhases[0.2, 2, {1, 1, -1}, {16, 16}, 6] + {0.284088026112, 0.284088026112}]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellCyclePhases[0.2, 2, {2, 2, -1}, {16, 16}, 6] + {0.308783023538, 0.308783023538}]] < 10^-10,
      Min[turn] > 0 && Max[other] < 0
    }
  ],
  {True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-cycle-sense"
]

(* the integrals over chi of the rates of a slow change, in closed form
   (reference/csconstant_reference.py): the numbers of the reference; k and
   -k; Simpson's rule with 32 intervals for ChernSimonsMaxwellSlowChangeRate
   (2 x 10^-9 from the closed form); and the cycle of four changes with ramps
   of 8 and 16 layers, whose phase, extrapolated in the inverse square of the
   number of layers, is twice the sum of the two integrals (3 x 10^-5) *)

VerificationTest[
  With[{
      slow = ChernSimonsMaxwellSlowChangePhases[0.2, 2, {16, 16}, 6],
      simpson = Total[
        Join[{1}, Flatten[Table[{4, 2}, {15}]], {4, 1}] *
          Table[ChernSimonsMaxwellSlowChangeRate[0.2, 2, j / 32, {16, 16}, 6], {j, 0, 32}]
      ] / 96,
      c8 = First[ChernSimonsMaxwellCyclePhases[0.2, 2, {8, 1}, {16, 16}, 6]],
      c16 = First[ChernSimonsMaxwellCyclePhases[0.2, 2, {16, 1}, {16, 16}, 6]]
    },
    {
      Max[Abs[slow - {0.074723229165, 0.085705188836}]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellSlowChangePhases[0.06, 2, {12, 16}, 5] - {0.560601684811, 0.569514844686}]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellSlowChangePhases[0.2, -2, {16, 16}, 6] - slow]] < 10^-13,
      Max[Abs[simpson - slow]] < 10^-8,
      Max[Abs[simpson - {0.074723227134, 0.085705186849}]] < 10^-10,
      Abs[c8 - 0.319123734944] < 10^-10 && Abs[c16 - 0.320401789572] < 10^-10,
      Abs[(4 * c16 - c8) / 3 - 2 * Total[slow]] < 5 * 10^-5
    }
  ],
  {True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-slow-change-phases"
]

(* the flux of a static line across the half planes, by the distance from the
   line (reference/cscrossing_reference.py): the numbers of the reference;
   the phases of ChernSimonsMaxwellLayerPhases are -2 times the sums over the
   distance, for a ramp and for one layer (there against the closed form of
   the function with four arguments); k and -k; the limit of a slow change,
   whose sums give ChernSimonsMaxwellSlowChangePhases, and which ramps of 8
   and 16 layers reach when extrapolated in the inverse square of the number
   of layers (5 x 10^-6) *)

VerificationTest[
  With[{
      ramp = ChernSimonsMaxwellHalfPlaneFlux[0.2, 2, {1 / 4, 1 / 2, 3 / 4}, {16, 16}, 6],
      one = ChernSimonsMaxwellHalfPlaneFlux[0.2, 2, {}, {16, 16}, 6],
      slow = ChernSimonsMaxwellHalfPlaneFlux[0.2, 2, Infinity, {16, 16}, 6],
      c8 = ChernSimonsMaxwellHalfPlaneFlux[0.2, 2, Range[7] / 8, {16, 16}, 6],
      c16 = ChernSimonsMaxwellHalfPlaneFlux[0.2, 2, Range[15] / 16, {16, 16}, 6]
    },
    {
      Max[Abs[ramp - {
        {-0.070149918281, -0.027274968484, -0.006887155515, -0.001364372774, -0.000213041280, -0.000022797152},
        {0.036122111548, -0.006583469256, -0.002477194724, -0.000490724172, -0.000063539411, -0.000001893727}
      }]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellHalfPlaneFlux[1 / 32, 2, {1 / 2}, {12, 16}, 4] - {
        {-0.533328660186, -0.137902853626, 0.000777771899, -0.006315154533},
        {-0.317391282492, -0.058132251486, 0.141925461884, -0.074730364706}
      }]] < 10^-10,
      Max[Abs[-2 * Map[Total, ramp] - ChernSimonsMaxwellLayerPhases[0.2, 2, {1 / 4, 1 / 2, 3 / 4}, {16, 16}, 6]]] < 10^-12,
      Max[Abs[-2 * Map[Total, one] - ChernSimonsMaxwellLayerPhases[0.2, 2, {16, 16}, 6]]] < 10^-10,
      Max[Abs[ChernSimonsMaxwellHalfPlaneFlux[0.2, -2, {1 / 4, 1 / 2, 3 / 4}, {16, 16}, 6] - ramp]] < 10^-12,
      Max[Abs[slow - {
        {-0.070416375167, -0.027369085391, -0.006913799660, -0.001375205357, -0.000217675687, -0.000024411080},
        {0.035364545439, -0.006201947384, -0.002429452969, -0.000533604173, -0.000087837879, -0.000009359692}
      }]] < 10^-10,
      Abs[-2 * Total[slow, 2] - Total[ChernSimonsMaxwellSlowChangePhases[0.2, 2, {16, 16}, 6]]] < 10^-12,
      Max[Abs[(4 * c16 - c8) / 3 - slow]] < 2 * 10^-5
    }
  ],
  {True, True, True, True, True, True, True, True},
  TestID -> "Villain-chern-simons-maxwell-half-plane-flux"
]
