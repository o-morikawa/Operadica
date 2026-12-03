(* Lattice: cochains on the hypercubic lattice, coboundary, cup, higher cup.

   Generic cochains Cochain[p, f] with f an undefined symbol have independent
   symbolic values f[x, s].  Identities are tested at a symbolic base point,
   which proves them for every hypercubic lattice of that dimension.

   The expected component formulas are those of Appendix A of
   Jacobson-Sulejmanpasic, arXiv:2303.06160 (which follow Chen-Tata,
   arXiv:2106.05274). *)

(* ---------------------------------------------------------------------- *)
(* cells and evaluation                                                   *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  {Length[LCells[{2, 3}, 0]], Length[LCells[{2, 3}, 1]], Length[LCells[{2, 3}, 2]], Length[LCells[{2, 2, 2, 2}, 2]]},
  {6, 12, 6, 96},
  TestID -> "Lattice-cells-count"
]

VerificationTest[
  {
    CochainValue[Cochain[2, bb], {x1, x2}, {1, 2}],
    CochainValue[Cochain[2, bb], {x1, x2}, {2, 1}],
    CochainValue[Cochain[2, bb], {x1, x2}, {1, 1}],
    CochainValue[Cochain[2, bb], {x1, x2}, {1}],
    CochainValue[Cochain[2, bb], LCell[{x1, x2}, {1, 2}]]
  },
  {bb[{x1, x2}, {1, 2}], -bb[{x1, x2}, {1, 2}], 0, 0, bb[{x1, x2}, {1, 2}]},
  TestID -> "Lattice-value-antisymmetry"
]

VerificationTest[
  {
    CochainDegree[Coboundary[Cochain[1, aa]]],
    CochainDegree[Cup[Cochain[1, aa], Cochain[2, bb]]],
    CochainDegree[HigherCup[1][Cochain[2, aa], Cochain[3, bb]]],
    CochainDegree[2 Cup[Cochain[1, aa], Cochain[1, bb]] - Coboundary[Cochain[1, aa]]]
  },
  {2, 3, 4, 2},
  TestID -> "Lattice-degree"
]

VerificationTest[
  {CochainQ[Cochain[1, aa]], CochainQ[3 Coboundary[Cochain[1, aa]]], CochainQ[aa], CochainQ[Cochain[1, aa] Cochain[1, bb]]},
  {True, True, False, False},
  TestID -> "Lattice-CochainQ"
]

(* ---------------------------------------------------------------------- *)
(* coboundary                                                             *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  CochainValue[Coboundary[Cochain[0, phi]], {x1, x2}, {2}],
  phi[{x1, 1 + x2}, {}] - phi[{x1, x2}, {}],
  TestID -> "Lattice-d-gradient"
]

(* the plaquette *)

VerificationTest[
  Expand[
    CochainValue[Coboundary[Cochain[1, aa]], {x1, x2}, {1, 2}] -
      (aa[{x1, x2}, {1}] + aa[{1 + x1, x2}, {2}] - aa[{x1, 1 + x2}, {1}] - aa[{x1, x2}, {2}])
  ],
  0,
  TestID -> "Lattice-d-plaquette"
]

VerificationTest[
  AllTrue[Range[0, 2], CochainZeroQ[Coboundary[Coboundary[Cochain[#, ff]]], 4] &],
  True,
  TestID -> "Lattice-d-squared-zero-d4"
]

(* ---------------------------------------------------------------------- *)
(* cup product                                                            *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[Cup[Cochain[1, al], Cochain[1, be]], x, {1, 2}] -
        (al[x, {1}] be[x + {1, 0}, {2}] - al[x, {2}] be[x + {0, 1}, {1}])
    ]
  ],
  0,
  TestID -> "Lattice-cup-1-1"
]

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[Cup[Cochain[2, be], Cochain[0, al]], x, {1, 2}] -
        be[x, {1, 2}] al[x + {1, 1}, {}]
    ]
  ],
  0,
  TestID -> "Lattice-cup-2-0"
]

VerificationTest[
  With[{x = {x1, x2, x3}},
    Expand[
      CochainValue[Cup[Cochain[1, al], Cochain[2, be]], x, {1, 2, 3}] -
        (al[x, {1}] be[x + {1, 0, 0}, {2, 3}] - al[x, {2}] be[x + {0, 1, 0}, {1, 3}] +
          al[x, {3}] be[x + {0, 0, 1}, {1, 2}])
    ]
  ],
  0,
  TestID -> "Lattice-cup-1-2"
]

VerificationTest[
  With[{x = {x1, x2, x3}},
    Expand[
      CochainValue[Cup[Cochain[2, be], Cochain[1, al]], x, {1, 2, 3}] -
        (be[x, {2, 3}] al[x + {0, 1, 1}, {1}] - be[x, {1, 3}] al[x + {1, 0, 1}, {2}] +
          be[x, {1, 2}] al[x + {1, 1, 0}, {3}])
    ]
  ],
  0,
  TestID -> "Lattice-cup-2-1"
]

(* Leibniz rule: d(a u b) = da u b + (-1)^p a u db *)

VerificationTest[
  AllTrue[
    Select[Tuples[Range[0, 3], 2], Total[#] <= 3 &],
    Function[pq,
      With[{a = Cochain[pq[[1]], fa], b = Cochain[pq[[2]], fb]},
        CochainEqualQ[
          Coboundary[Cup[a, b]],
          Cup[Coboundary[a], b] + (-1)^(pq[[1]]) Cup[a, Coboundary[b]],
          4
        ]
      ]
    ]
  ],
  True,
  TestID -> "Lattice-Leibniz-d4"
]

(* associativity: (C^*, d, u) is a dg associative algebra *)

VerificationTest[
  AllTrue[
    Select[Tuples[Range[0, 4], 3], Total[#] <= 4 &],
    Function[pqr,
      With[{a = Cochain[pqr[[1]], fa], b = Cochain[pqr[[2]], fb], c = Cochain[pqr[[3]], fc]},
        CochainEqualQ[Cup[Cup[a, b], c], Cup[a, Cup[b, c]], 4]
      ]
    ]
  ],
  True,
  TestID -> "Lattice-cup-associative-d4"
]

(* the same statement through the operad layer: the cup product makes
   generic cochains an algebra over the associative operad *)

VerificationTest[
  OpAlgebraCheck[
    {OpAssociativityRelation[m]},
    {m -> Cup},
    {{Cochain[1, fa], Cochain[1, fb], Cochain[1, fc]}, {Cochain[0, fa], Cochain[2, fb], Cochain[1, fc]}},
    "Equal" -> Function[{u, v}, CochainEqualQ[u, v, 3]]
  ]["Passed"],
  True,
  TestID -> "Lattice-cup-algebra-over-As"
]

VerificationTest[
  With[{a = Cochain[1, fa], b = Cochain[1, fb], c = Cochain[1, fc]},
    CochainEqualQ[Cup[a, b, c], Cup[Cup[a, b], c], 3]
  ],
  True,
  TestID -> "Lattice-cup-nary"
]

(* the cup product is not graded commutative on cochains *)

VerificationTest[
  CochainEqualQ[
    Cup[Cochain[1, fa], Cochain[1, fb]],
    -Cup[Cochain[1, fb], Cochain[1, fa]],
    2
  ],
  False,
  TestID -> "Lattice-cup-not-commutative"
]

(* ---------------------------------------------------------------------- *)
(* higher cup products                                                    *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  AllTrue[
    Select[Tuples[Range[0, 4], 2], Total[#] <= 4 &],
    Function[pq,
      With[{a = Cochain[pq[[1]], fa], b = Cochain[pq[[2]], fb]},
        CochainEqualQ[HigherCup[0][a, b], Cup[a, b], 4]
      ]
    ]
  ],
  True,
  TestID -> "Lattice-cup0-is-cup"
]

(* component formulas, arXiv:2303.06160 Appendix A, one and two dimensions *)

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[HigherCup[1][Cochain[1, al], Cochain[1, be]], x, {1}] -
        al[x, {1}] be[x, {1}]
    ]
  ],
  0,
  TestID -> "Lattice-cup1-1-1"
]

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[HigherCup[1][Cochain[1, al], Cochain[2, be]], x, {1, 2}] +
        (al[x, {2}] + al[x + {0, 1}, {1}]) be[x, {1, 2}]
    ]
  ],
  0,
  TestID -> "Lattice-cup1-1-2"
]

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[HigherCup[1][Cochain[2, be], Cochain[1, al]], x, {1, 2}] -
        be[x, {1, 2}] (al[x, {1}] + al[x + {1, 0}, {2}])
    ]
  ],
  0,
  TestID -> "Lattice-cup1-2-1"
]

VerificationTest[
  With[{x = {x1, x2}},
    Expand[
      CochainValue[HigherCup[2][Cochain[2, al], Cochain[2, be]], x, {1, 2}] -
        al[x, {1, 2}] be[x, {1, 2}]
    ]
  ],
  0,
  TestID -> "Lattice-cup2-2-2"
]

(* three dimensions *)

VerificationTest[
  With[{x = {x1, x2, x3}, s = {1, 2, 3}},
    Expand[
      CochainValue[HigherCup[1][Cochain[1, al], Cochain[3, be]], x, s] -
        (al[x, {3}] + al[x + {0, 0, 1}, {2}] + al[x + {0, 1, 1}, {1}]) be[x, s]
    ]
  ],
  0,
  TestID -> "Lattice-cup1-1-3"
]

VerificationTest[
  With[{x = {x1, x2, x3}, s = {1, 2, 3}},
    Expand[
      CochainValue[HigherCup[1][Cochain[3, be], Cochain[1, al]], x, s] -
        be[x, s] (al[x, {1}] + al[x + {1, 0, 0}, {2}] + al[x + {1, 1, 0}, {3}])
    ]
  ],
  0,
  TestID -> "Lattice-cup1-3-1"
]

VerificationTest[
  With[{x = {x1, x2, x3}, e1 = {1, 0, 0}, e2 = {0, 1, 0}, e3 = {0, 0, 1}},
    Expand[
      CochainValue[HigherCup[1][Cochain[2, al], Cochain[2, be]], x, {1, 2, 3}] -
        (
          al[x, {2, 3}] (be[x, {1, 2}] + be[x + e2, {1, 3}]) +
          al[x + e2, {1, 3}] be[x, {1, 2}] -
          al[x, {1, 3}] be[x + e1, {2, 3}] -
          al[x + e3, {1, 2}] (be[x, {1, 3}] + be[x + e1, {2, 3}])
        )
    ]
  ],
  0,
  TestID -> "Lattice-cup1-2-2"
]

VerificationTest[
  With[{x = {x1, x2, x3}, s = {1, 2, 3}},
    Expand[
      CochainValue[HigherCup[2][Cochain[2, al], Cochain[3, be]], x, s] -
        (al[x, {1, 2}] + al[x, {2, 3}] + al[x + {0, 1, 0}, {1, 3}]) be[x, s]
    ]
  ],
  0,
  TestID -> "Lattice-cup2-2-3"
]

VerificationTest[
  With[{x = {x1, x2, x3}, s = {1, 2, 3}},
    Expand[
      CochainValue[HigherCup[2][Cochain[3, be], Cochain[2, al]], x, s] -
        be[x, s] (al[x, {1, 3}] + al[x + {1, 0, 0}, {2, 3}] + al[x + {0, 0, 1}, {1, 2}])
    ]
  ],
  0,
  TestID -> "Lattice-cup2-3-2"
]

VerificationTest[
  With[{x = {x1, x2, x3}, s = {1, 2, 3}},
    Expand[
      CochainValue[HigherCup[3][Cochain[3, al], Cochain[3, be]], x, s] -
        al[x, s] be[x, s]
    ]
  ],
  0,
  TestID -> "Lattice-cup3-3-3"
]

(* the relation between cup_i and cup_{i+1}, arXiv:2303.06160 eq. (A3):
     a u_i b - (-1)^(pq+i) b u_i a
       = (-1)^(p+q+1+i) [ d(a u_{i+1} b) - da u_{i+1} b - (-1)^p a u_{i+1} db ]
   for all degrees in four dimensions *)

VerificationTest[
  AllTrue[
    Flatten[Table[{p, q, i}, {p, 0, 4}, {q, 0, 4}, {i, 0, Min[p, q]}], 2],
    Function[pqi,
      With[{p = pqi[[1]], q = pqi[[2]], i = pqi[[3]]},
        With[{a = Cochain[p, fa], b = Cochain[q, fb]},
          CochainEqualQ[
            HigherCup[i][a, b] - (-1)^(p q + i) HigherCup[i][b, a],
            (-1)^(p + q + 1 + i) (
              Coboundary[HigherCup[i + 1][a, b]] -
              HigherCup[i + 1][Coboundary[a], b] -
              (-1)^p HigherCup[i + 1][a, Coboundary[b]]
            ),
            4
          ]
        ]
      ]
    ]
  ],
  True,
  TestID -> "Lattice-cup-i-relation-d4"
]

(* Steenrod's original convention:
     d(a u_i b) = (-1)^i da u_i b + (-1)^(i+p) a u_i db
                  - (-1)^i a u_{i-1} b - (-1)^(pq) b u_{i-1} a *)

VerificationTest[
  Module[{st},
    st[i_, u_, v_] := SteenrodCupSign[CochainDegree[u], CochainDegree[v], i] HigherCup[i][u, v];
    AllTrue[
      {{1, 1, 1}, {1, 1, 2}, {1, 2, 1}, {2, 1, 1}, {2, 2, 1}, {2, 2, 2}, {2, 3, 2}, {3, 2, 2}},
      Function[pqi,
        With[{p = pqi[[1]], q = pqi[[2]], i = pqi[[3]]},
          With[{a = Cochain[p, fa], b = Cochain[q, fb]},
            CochainEqualQ[
              Coboundary[st[i, a, b]],
              (-1)^i st[i, Coboundary[a], b] + (-1)^(i + p) st[i, a, Coboundary[b]] -
                (-1)^i st[i - 1, a, b] - (-1)^(p q) st[i - 1, b, a],
              4
            ]
          ]
        ]
      ]
    ]
  ],
  True,
  TestID -> "Lattice-Steenrod-convention"
]

(* modulo 2 the signs disappear: a u b + b u a = d(a u_1 b) + da u_1 b + a u_1 db *)

VerificationTest[
  With[{a = Cochain[1, fa], b = Cochain[1, fb]},
    With[{lhs = Cup[a, b] + Cup[b, a],
        rhs = Coboundary[HigherCup[1][a, b]] + HigherCup[1][Coboundary[a], b] + HigherCup[1][a, Coboundary[b]]},
      {CochainEqualQ[lhs, rhs, 3, Modulus -> 2], CochainEqualQ[lhs, rhs, 3]}
    ]
  ],
  {True, False},
  TestID -> "Lattice-commutativity-mod-2"
]

VerificationTest[
  CochainEqualQ[SteenrodSquare[2][Cochain[2, fb]], Cup[Cochain[2, fb], Cochain[2, fb]], 4],
  True,
  TestID -> "Lattice-Sq-top"
]

(* ---------------------------------------------------------------------- *)
(* Pontryagin square                                                      *)
(* ---------------------------------------------------------------------- *)

(* d P(B) = 2 dB u B - dB u_1 dB, hence P(B) is closed modulo 2N when
   dB = 0 modulo N and N is even.  A five-dimensional identity. *)

VerificationTest[
  With[{b = Cochain[2, bb]},
    CochainEqualQ[
      Coboundary[PontryaginSquare[b]],
      2 Cup[Coboundary[b], b] - HigherCup[1][Coboundary[b], Coboundary[b]],
      5
    ]
  ],
  True,
  TestID -> "Lattice-Pontryagin-coboundary-d5"
]

(* 't Hooft flux on the four-torus: the integral of P(B) is twice the
   Pfaffian z12 z34 - z13 z24 + z14 z23 *)

VerificationTest[
  With[{z = {{0, 1, 2, -1}, {-1, 0, 3, 5}, {-2, -3, 0, 7}, {1, -5, -7, 0}}},
    Table[
      With[{b = THooftFluxCochain[z, dims]},
        {CochainZeroQ[Coboundary[b], dims], CochainIntegrate[PontryaginSquare[b], dims]}
      ],
      {dims, {{2, 2, 2, 2}, {3, 2, 3, 2}}}
    ]
  ],
  {{True, -12}, {True, -12}},
  TestID -> "Lattice-tHooft-flux"
]

(* ---------------------------------------------------------------------- *)
(* concrete fields on a periodic lattice                                  *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  With[{c = PeriodicCochain[1, {2, 2}, <|{{0, 0}, {1}} -> 5, {{1, 0}, {2}} -> -2|>]},
    {
      CochainValue[c, {0, 0}, {1}],
      CochainValue[c, {2, 2}, {1}],
      CochainValue[c, {1, 0}, {2}],
      CochainValue[c, {1, 1}, {2}],
      CochainValue[Coboundary[c], {0, 0}, {1, 2}]
    }
  ],
  {5, 5, -2, 0, 3},
  TestID -> "Lattice-periodic-cochain"
]

(* Stokes: the integral of an exact top form over the torus vanishes *)

VerificationTest[
  (
    SeedRandom[20261122];
    With[{c = RandomCochain[2, {3, 3, 3}]},
      CochainIntegrate[Coboundary[c], {3, 3, 3}]
    ]
  ),
  0,
  TestID -> "Lattice-Stokes"
]

(* the Leibniz rule on a concrete random configuration *)

VerificationTest[
  (
    SeedRandom[7];
    With[{a = RandomCochain[1, {3, 3, 3}], b = RandomCochain[1, {3, 3, 3}]},
      CochainEqualQ[
        Coboundary[Cup[a, b]],
        Cup[Coboundary[a], b] - Cup[a, Coboundary[b]],
        {3, 3, 3}
      ]
    ]
  ),
  True,
  TestID -> "Lattice-Leibniz-numeric"
]

(* ---------------------------------------------------------------------- *)
(* cup_1 is not a derivation of the cup product                           *)
(* ---------------------------------------------------------------------- *)

(* For simplicial cochains (a u b) u_1 c = a u (b u_1 c) +- (a u_1 c) u b
   (the Hirsch formula).  For the cubical cup_1 it fails for every choice of
   signs, on either side.  For 1-cochains in two dimensions the defect is
   -a(x; 2) b(x + e_2; 1) (dc)(x; 12): it vanishes when c is closed.
   Checked in reference/cubical_reference.py, part (6). *)

VerificationTest[
  With[{a = Cochain[1, al], b = Cochain[1, be], c = Cochain[1, ga], x = {x1, x2}},
    {
      AnyTrue[
        Tuples[{1, -1}, 2],
        Function[e,
          CochainEqualQ[
            HigherCup[1][Cup[a, b], c],
            e[[1]] Cup[a, HigherCup[1][b, c]] + e[[2]] Cup[HigherCup[1][a, c], b],
            2
          ]
        ]
      ],
      AnyTrue[
        Tuples[{1, -1}, 2],
        Function[e,
          CochainEqualQ[
            HigherCup[1][a, Cup[b, c]],
            e[[1]] Cup[HigherCup[1][a, b], c] + e[[2]] Cup[b, HigherCup[1][a, c]],
            2
          ]
        ]
      ],
      Expand[
        CochainValue[
          HigherCup[1][Cup[a, b], c] - Cup[a, HigherCup[1][b, c]] - Cup[HigherCup[1][a, c], b],
          x, {1, 2}
        ] +
          al[x, {2}] be[x + {0, 1}, {1}] CochainValue[Coboundary[c], x, {1, 2}]
      ]
    }
  ],
  {False, False, 0},
  TestID -> "Lattice-Hirsch-defect"
]

(* with c exact the Hirsch formula holds, here in three dimensions *)

VerificationTest[
  With[{c = Coboundary[Cochain[0, ph]]},
    Table[
      With[{a = Cochain[pq[[1]], al], b = Cochain[pq[[2]], be]},
        CochainEqualQ[
          HigherCup[1][Cup[a, b], c],
          Cup[a, HigherCup[1][b, c]] + Cup[HigherCup[1][a, c], b],
          3
        ]
      ],
      {pq, {{1, 1}, {1, 2}, {2, 1}}}
    ]
  ],
  {True, True, True},
  TestID -> "Lattice-Hirsch-closed"
]


(* ---------------------------------------------------------------------- *)
(* local multilinear operations                                           *)
(* ---------------------------------------------------------------------- *)

(* a term is {coefficient, rows}: a row has an entry for each direction of the
   cell, 2 = extends, 1 = shifted by one step, 0 = neither.  Here: the cup
   product of two 1-cochains on a plaquette, written as a LocalOperation *)

VerificationTest[
  With[{
      a = Cochain[1, al], b = Cochain[1, be],
      f = Function[n, If[n === 2, {{1, {{2, 0}, {1, 2}}}, {-1, {{0, 2}, {2, 1}}}}, {}]]
    },
    {
      CochainQ[LocalOperation[f, 0][a, b]],
      CochainDegree[LocalOperation[f, 0][a, b]],
      CochainDegree[LocalOperation[f, 1][a, Coboundary[b]]],
      CochainValue[LocalOperation[f, 0][a, b], {x1, x2}, {1, 2}],
      CochainEqualQ[LocalOperation[f, 0][a, b], Cup[a, b], 2],
      CochainEqualQ[Coboundary[LocalOperation[f, 0][a, b]], Coboundary[Cup[a, b]], 3],
      (* terms whose rows do not have the degrees of the arguments do not contribute *)
      CochainValue[LocalOperation[f, 0][Cochain[2, al], Cochain[0, be]], {x1, x2}, {1, 2}]
    }
  ],
  {
    True,
    2,
    2,
    al[{x1, x2}, {1}] be[{1 + x1, x2}, {2}] - al[{x1, x2}, {2}] be[{x1, 1 + x2}, {1}],
    True,
    True,
    0
  },
  TestID -> "Lattice-local-operation"
]

(* ---------------------------------------------------------------------- *)
(* Steenrod squares: Sq^k x = x cup_(p-k) x                               *)
(*   expected values: reference/steenrod_reference.py                     *)
(* ---------------------------------------------------------------------- *)

(* Sq^0 x has the squares of the values of x; outside 0 <= k <= p it is 0 *)

VerificationTest[
  {
    Table[
      With[{x = {x1, x2, x3}, s = Range[p]},
        Expand[CochainValue[SteenrodSquare[0][Cochain[p, al]], x, s] - al[x, s]^2]
      ],
      {p, 0, 3}
    ],
    SteenrodSquare[3][Cochain[2, al]],
    SteenrodSquare[-1][Cochain[2, al]],
    CochainDegree[SteenrodSquare[1][Cochain[2, al]]]
  },
  {{0, 0, 0, 0}, 0, 0, 3},
  TestID -> "Lattice-Steenrod-square-zero"
]

(* d(Sq^k x) = (-1)^(p-k) (1 + (-1)^k) Sq^(k+1) x + dx cup_(p-k) x + (-1)^p x cup_(p-k) dx.
   If dx is even, Sq^k x is a cocycle modulo 2, and for even k the Bockstein
   of Sq^k x is Sq^(k+1) x *)

VerificationTest[
  Table[
    With[{p = pk[[1]], k = pk[[2]]},
      With[{x = Cochain[p, al]},
        CochainEqualQ[
          Coboundary[SteenrodSquare[k][x]],
          (-1)^(p - k) (1 + (-1)^k) SteenrodSquare[k + 1][x] +
            HigherCup[p - k][Coboundary[x], x] + (-1)^p HigherCup[p - k][x, Coboundary[x]],
          p + k + 1
        ]
      ]
    ],
    {pk, {{0, 0}, {1, 0}, {1, 1}, {2, 0}, {2, 1}, {3, 0}}}
  ],
  {True, True, True, True, True, True},
  TestID -> "Lattice-Steenrod-coboundary"
]

(* the fluxes of a closed 2-cochain on a torus: THooftFlux inverts
   THooftFluxCochain, and an exact cochain has no flux *)

VerificationTest[
  With[{
      dims = {2, 3, 4}, z = {{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}},
      dims4 = {2, 2, 2, 2}, z4 = {{0, 1, 2, -1}, {-1, 0, 3, 5}, {-2, -3, 0, 7}, {1, -5, -7, 0}}
    },
    With[{
        m = PeriodicCochain[1, dims,
          Association[
            Map[
              Function[c, {c[[1]], c[[2]]} -> Mod[c[[1, 1]] + 2 c[[1, 2]] c[[2, 1]] + c[[1, 3]], 3] - 1],
              LCells[dims, 1]
            ]
          ]
        ],
        m4 = PeriodicCochain[1, dims4,
          Association[
            Map[
              Function[c, {c[[1]], c[[2]]} -> Mod[c[[1, 1]] + c[[1, 2]] c[[1, 4]] + c[[2, 1]] c[[1, 3]], 2]],
              LCells[dims4, 1]
            ]
          ]
        ]
      },
      {
        THooftFlux[THooftFluxCochain[z, dims], dims],
        THooftFlux[THooftFluxCochain[z, dims] + Coboundary[m], dims] === z,
        THooftFlux[Coboundary[m], dims],
        THooftFlux[THooftFluxCochain[z4, dims4] + Coboundary[m4], dims4] === z4
      }
    ]
  ],
  {{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, True, {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, True},
  TestID -> "Lattice-tHooft-flux-inverse"
]

(* ---------------------------------------------------------------------- *)
(* evaluation on arrays                                                   *)
(*   expected values: reference/array_reference.py                        *)
(* ---------------------------------------------------------------------- *)

(* CochainArray evaluates a cochain expression on all cells of a periodic
   lattice at once; the values are those of CochainValue.  A lattice with
   unequal sides, every kind of expression *)

VerificationTest[
  With[{dims = {2, 3, 4}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          ee = field[0, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + y[[1]] y[[3]], 5] - 2]],
          aa = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (1 + y[[2]]) + y[[1]], 7] - 3]],
          bb = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]]^2 + s[[1]] y[[3]], 5] - 2]],
          cc = field[2,
            Function[{y, s}, Mod[y[[1]] + y[[2]] + y[[3]] y[[1]] + s[[1]] + 2 s[[2]] + s[[2]] y[[2]], 6] - 2]
          ],
          agree = Function[u,
            With[{arr = CochainArray[u, dims]},
              Head[arr] === ArrayCochain &&
                AllTrue[LCells[dims, CochainDegree[u]],
                  Function[c, CochainValue[arr, c[[1]], c[[2]]] === CochainValue[u, c[[1]], c[[2]]]]
                ]
            ]
          ]
        },
        With[{whole = CochainArray[cc, dims]},
          {
            {Head[whole], CochainQ[whole], CochainDegree[whole], Keys[whole[[3]]], Map[Dimensions, Values[whole[[3]]]]},
            {
              CochainValue[whole, {1, 2, 3}, {1, 3}],
              CochainValue[whole, {3, 5, 7}, {1, 3}],
              CochainValue[whole, {1, 2, 3}, {3, 1}],
              CochainValue[CochainArray[Coboundary[cc], dims], {1, 2, 3}, {1, 2, 3}],
              CochainValue[Coboundary[whole], {1, 2, 3}, {1, 2, 3}]
            },
            Map[agree,
              {
                ee, aa, cc,
                Coboundary[ee], Coboundary[aa], Coboundary[cc],
                Cup[ee, cc], Cup[aa, bb], Cup[aa, cc], Cup[cc, aa], Cup[aa, bb, aa]
              }
            ],
            Map[agree,
              {
                HigherCup[1][aa, bb], HigherCup[1][aa, cc], HigherCup[1][cc, aa], HigherCup[1][cc, cc],
                HigherCup[2][cc, cc], HigherCup[2][Coboundary[cc], cc], HigherCup[1][Coboundary[cc], aa],
                HigherCup[3][Coboundary[cc], Coboundary[cc]], HigherCup[2][aa, cc]
              }
            ],
            Map[agree,
              {
                3 aa - 2 Coboundary[ee] + HigherCup[1][bb, aa],
                Cup[aa, Coboundary[bb]] - (1 / 2) HigherCup[1][Coboundary[aa], Coboundary[bb]],
                PontryaginSquare[cc],
                Cup[whole, aa] + 2 Cup[aa, whole]
              }
            ]
          }
        ]
      ]
    ]
  ],
  {
    {ArrayCochain, True, 2, {{1, 2}, {1, 3}, {2, 3}}, {{2, 3, 4}, {2, 3, 4}, {2, 3, 4}}},
    {-1, -1, 1, -5, -5},
    {True, True, True, True, True, True, True, True, True, True, True},
    {True, True, True, True, True, True, True, True, True},
    {True, True, True, True}
  },
  TestID -> "Lattice-array-operations"
]

(* the sum over the top cells.  An expression that contains an ArrayCochain is
   evaluated on arrays; the results are those of the sum cell by cell.  With
   generic cochains the entries are symbolic: Stokes' theorem and the Leibniz
   rule on a 2 x 3 torus.  Four dimensions: the Pontryagin square *)

VerificationTest[
  With[{dims = {2, 3, 4}, dims4 = {2, 3, 2, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          aa = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (1 + y[[2]]) + y[[1]], 7] - 3]],
          bb = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]]^2 + s[[1]] y[[3]], 5] - 2]],
          cc = field[2,
            Function[{y, s}, Mod[y[[1]] + y[[2]] + y[[3]] y[[1]] + s[[1]] + 2 s[[2]] + s[[2]] y[[2]], 6] - 2]
          ],
          (* in CochainArray a formula is tabulated on 0 <= x < dims *)
          a4 = CochainArray[
            Cochain[1,
              Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (1 + y[[2]]) + y[[1]] + y[[4]] s[[1]], 7] - 3]
            ],
            dims4
          ],
          c4 = CochainArray[
            Cochain[2,
              Function[{y, s},
                Mod[y[[1]] + y[[2]] + y[[3]] y[[1]] + s[[1]] + 2 s[[2]] + s[[2]] y[[2]] + y[[4]] y[[2]], 6] - 2
              ]
            ],
            dims4
          ],
          g = Cochain[1, gg], h = Cochain[0, hh]
        },
        With[{ar = CochainArray[aa, dims], cw = CochainArray[cc, dims]},
          {
            {
              CochainIntegrate[CochainArray[Cup[aa, cc], dims], dims],
              CochainIntegrate[Cup[ar, Coboundary[bb]], dims],
              CochainIntegrate[HigherCup[1][cc, cw], dims],
              CochainIntegrate[HigherCup[2][Coboundary[cw], cc], dims],
              CochainIntegrate[Cup[aa, bb, ar], dims],
              CochainIntegrate[Cup[ar, Coboundary[bb]] - (1 / 2) HigherCup[1][Coboundary[aa], Coboundary[bb]], dims]
            },
            {
              CochainIntegrate[Cup[aa, cc], dims],
              CochainIntegrate[Cup[aa, Coboundary[bb]], dims],
              CochainIntegrate[HigherCup[1][cc, cc], dims],
              CochainIntegrate[HigherCup[2][Coboundary[cc], cc], dims],
              CochainIntegrate[Cup[aa, bb, aa], dims],
              CochainIntegrate[Cup[aa, Coboundary[bb]] - (1 / 2) HigherCup[1][Coboundary[aa], Coboundary[bb]], dims]
            },
            {
              CochainIntegrate[cw, dims],
              CochainIntegrate[Coboundary[cw], dims],
              Quiet[CochainArray[ar, {2, 3, 5}]],
              Quiet[CochainIntegrate[Cup[ar, cc], {2, 3, 5}]]
            },
            {
              CochainValue[CochainArray[Coboundary[h], {2, 2}], {1, 1}, {2}],
              CochainIntegrate[CochainArray[Coboundary[g], {2, 3}], {2, 3}],
              Expand[
                CochainIntegrate[CochainArray[Cup[Coboundary[h], g] + Cup[h, Coboundary[g]], {2, 3}], {2, 3}]
              ]
            },
            {
              CochainIntegrate[Cup[c4, c4], dims4],
              CochainIntegrate[HigherCup[1][c4, Coboundary[c4]], dims4],
              CochainIntegrate[HigherCup[2][Coboundary[c4], Cup[a4, c4]], dims4],
              CochainIntegrate[Cup[a4, Coboundary[c4]], dims4],
              CochainIntegrate[PontryaginSquare[c4], dims4]
            }
          }
        ]
      ]
    ]
  ],
  {
    {-9, 34, 18, 138, -12, 207 / 2},
    {-9, 34, 18, 138, -12, 207 / 2},
    {0, 0, $Failed, $Failed},
    {hh[{1, 0}, {}] - hh[{1, 1}, {}], 0, 0},
    {101, -303, -70, -199, 404}
  },
  TestID -> "Lattice-array-integrate"
]

(* local multilinear operations on arrays: the cup product of two 1-cochains
   on a plaquette as a LocalOperation (see Lattice-local-operation); terms
   whose rows do not have the degrees of the arguments do not contribute *)

VerificationTest[
  With[{
      dims = {2, 3},
      f = Function[n, If[n === 2, {{1, {{2, 0}, {1, 2}}}, {-1, {{0, 2}, {2, 1}}}}, {}]]
    },
    With[{
        a = Cochain[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + s[[1]] y[[1]], 5] - 2]],
        b = Cochain[1, Function[{y, s}, Mod[2 y[[1]] y[[2]] + s[[1]] + y[[2]], 4] - 1]],
        e = Cochain[0, Function[{y, s}, Mod[y[[1]] + y[[2]]^2, 3]]],
        c = Cochain[2, Function[{y, s}, y[[1]] - y[[2]]]]
      },
      {
        CochainArray[LocalOperation[f, 0][a, b], dims] === CochainArray[Cup[a, b], dims],
        CochainArray[LocalOperation[f, 0][Coboundary[e], b], dims] === CochainArray[Cup[Coboundary[e], b], dims],
        CochainArray[LocalOperation[f, 0][a, b], dims][[3]],
        CochainArray[LocalOperation[f, 0][c, e], dims][[3]],
        CochainIntegrate[CochainArray[LocalOperation[f, 0][a, b], dims], dims]
      }
    ]
  ],
  {
    True,
    True,
    <|{1, 2} -> {{0, 0, -2}, {1, 8, 1}}|>,
    <|{1, 2} -> {{0, 0, 0}, {0, 0, 0}}|>,
    8
  },
  TestID -> "Lattice-array-local-operation"
]

(* an ArrayCochain assembled by hand, and the test of its shape *)

VerificationTest[
  With[{dims = {2, 3}},
    With[{
        links = ArrayCochain[1, dims, <|{1} -> {{1, 2, 3}, {4, 5, 6}}, {2} -> {{0, 1, 0}, {-1, 0, 2}}|>]
      },
      {
        ArrayCochainQ[links],
        ArrayCochainQ[CochainArray[Coboundary[links], dims]],
        CochainArray[Coboundary[links], dims][[3]],
        CochainValue[links, {1, 2}, {1}],
        ArrayCochainQ[ArrayCochain[1, dims, <|{2} -> {{0, 1, 0}, {-1, 0, 2}}, {1} -> {{1, 2, 3}, {4, 5, 6}}|>]],
        ArrayCochainQ[ArrayCochain[1, dims, <|{1} -> {{1, 2, 3}, {4, 5, 6}}|>]],
        ArrayCochainQ[ArrayCochain[1, dims, <|{1} -> {{1, 2, 3}, {4, 5, 6}}, {2} -> {{0, 1}, {-1, 0}}|>]],
        ArrayCochainQ[ArrayCochain[2, dims, <|{1} -> {{1, 2, 3}, {4, 5, 6}}, {2} -> {{0, 1, 0}, {-1, 0, 2}}|>]],
        ArrayCochainQ[Cochain[1, f]]
      }
    ]
  ],
  {
    True,
    True,
    <|{1, 2} -> {{-2, -2, 4}, {0, 0, 0}}|>,
    6,
    True,
    False,
    False,
    False,
    False
  },
  TestID -> "Lattice-array-cochain-q"
]

(* ---------------------------------------------------------------------- *)
(* cup products with other conventions                                    *)
(* (reference/cupconvention_reference.py; Sec. 7.2 and Fig. 21 of         *)
(* arXiv:2410.11034)                                                      *)
(* ---------------------------------------------------------------------- *)

(* the cup product with the plaquette displaced from the link by
   (-1, 1, 1) / 2, on a cube (Fig. 21a of the paper); the convention with all
   signs 1 is Cup, and with all signs -1 it is (-1)^(p q) times the cup
   product in the other order; the Leibniz rule for the eight conventions *)

VerificationTest[
  With[{a0 = Cochain[0, ff], a1 = Cochain[1, aa], a2 = Cochain[2, bb], b1 = Cochain[1, gg]},
    {
      CochainValue[DisplacedCup[{-1, 1, 1}][a1, a2], {x1, x2, x3}, {1, 2, 3}],
      CochainEqualQ[DisplacedCup[{1, 1, 1}][a1, a2], Cup[a1, a2], 3],
      CochainEqualQ[DisplacedCup[{-1, -1, -1}][a1, a2], Cup[a2, a1], 3],
      CochainEqualQ[DisplacedCup[{-1, -1, -1}][a1, b1], -Cup[b1, a1], 3],
      AllTrue[Tuples[{1, -1}, 3],
        Function[eps,
          AllTrue[{{a0, a1}, {a1, b1}, {a0, a2}, {a2, a0}},
            Function[pair,
              CochainEqualQ[
                Coboundary[DisplacedCup[eps][pair[[1]], pair[[2]]]],
                DisplacedCup[eps][Coboundary[pair[[1]]], pair[[2]]] +
                  (-1)^CochainDegree[pair[[1]]] * DisplacedCup[eps][pair[[1]], Coboundary[pair[[2]]]],
                3
              ]
            ]
          ]
        ]
      ],
      AllTrue[{{-1, 1, 1, 1}, {1, -1, 1, -1}},
        Function[eps,
          CochainEqualQ[
            Coboundary[DisplacedCup[eps][a1, a2]],
            DisplacedCup[eps][Coboundary[a1], a2] - DisplacedCup[eps][a1, Coboundary[a2]],
            4
          ]
        ]
      ]
    }
  ],
  {
    aa[{x1, x2, x3}, {1}] * bb[{x1, x2, x3}, {2, 3}] -
      aa[{1 + x1, x2, x3}, {2}] * bb[{x1, 1 + x2, x3}, {1, 3}] +
      aa[{1 + x1, x2, x3}, {3}] * bb[{x1, x2, 1 + x3}, {1, 2}],
    True,
    True,
    True,
    True,
    True
  },
  TestID -> "Lattice-displaced-cup"
]

(* the homotopy between two conventions that differ in one direction: its
   value on a plaquette; m2(a, b) - m(a, b) = d H(a, b) + H(da, b) +
   (-1)^p H(a, db) for all conventions and directions; and the sum of the
   three homotopies from (1, 1, 1) to (-1, -1, -1), changing the directions
   3, 2, 1 in this order, is (-1)^(p + q) times the cup-1 product *)

VerificationTest[
  With[{a1 = Cochain[1, aa], a2 = Cochain[2, bb], b1 = Cochain[1, gg], b2 = Cochain[2, hh]},
    {
      CochainValue[CupHomotopy[{1, 1, 1}, 1][a1, a2], {x1, x2, x3}, {1, 2}],
      CochainValue[CupHomotopy[{1, 1, 1}, 1][a1, a2], {x1, x2, x3}, {2, 3}],
      CochainValue[CupHomotopy[{1, 1, -1}, 2][a2, b1], {x1, x2, x3}, {2, 3}],
      AllTrue[Tuples[{1, -1}, 3],
        Function[eps,
          AllTrue[{1, 2, 3},
            Function[mu,
              AllTrue[{{a1, b1}, {a1, a2}, {a2, a1}},
                Function[pair,
                  CochainEqualQ[
                    DisplacedCup[ReplacePart[eps, mu -> -eps[[mu]]]][pair[[1]], pair[[2]]] -
                      DisplacedCup[eps][pair[[1]], pair[[2]]],
                    Coboundary[CupHomotopy[eps, mu][pair[[1]], pair[[2]]]] +
                      CupHomotopy[eps, mu][Coboundary[pair[[1]]], pair[[2]]] +
                      (-1)^CochainDegree[pair[[1]]] * CupHomotopy[eps, mu][pair[[1]], Coboundary[pair[[2]]]],
                    3
                  ]
                ]
              ]
            ]
          ]
        ]
      ],
      AllTrue[{{a1, b1}, {a1, a2}, {a2, a1}, {a2, b2}},
        Function[pair,
          CochainEqualQ[
            CupHomotopy[{1, 1, 1}, 3][pair[[1]], pair[[2]]] +
              CupHomotopy[{1, 1, -1}, 2][pair[[1]], pair[[2]]] +
              CupHomotopy[{1, -1, -1}, 1][pair[[1]], pair[[2]]],
            (-1)^(CochainDegree[pair[[1]]] + CochainDegree[pair[[2]]]) * HigherCup[1][pair[[1]], pair[[2]]],
            3
          ]
        ]
      ]
    }
  ],
  {
    aa[{x1, x2, x3}, {1}] * bb[{x1, x2, x3}, {1, 2}],
    0,
    -bb[{x1, x2, x3}, {2, 3}] * gg[{x1, x2, x3}, {2}],
    True,
    True
  },
  TestID -> "Lattice-cup-homotopy"
]

(* the cup product that changes from place to place: the Leibniz rule for a
   generic 0-cochain chi (three conventions in three dimensions, one in
   four); the form m(a, b) + d(chi H(a, b)) + chi H(da, b) - chi H(a, db) for
   a 1-cochain a.  Then chi = 0 for x3 <= 0 and 1 for x3 >= 1: on a cube
   below the layer the product is Cup, on a cube of the layer it is Cup plus
   a(o + e3; 1) b(o + e3; 1 2), and above the layer it is the convention
   (-1, 1, 1).  The last entry compares with the rule of Fig. 21b of
   arXiv:2410.11034 on a cube of the layer, as read from the figure with the
   signs that keep the gauge invariance: it is this product plus
   da(o; 1 3) b(o + e3; 1 2) plus g(o) - g(o + e1) with
   g(v) = a(v; 3) b(v - e1 + e3; 1 2) *)

VerificationTest[
  With[{
      chi = Cochain[0, ww], a0 = Cochain[0, ff], a1 = Cochain[1, aa], a2 = Cochain[2, bb], b1 = Cochain[1, gg],
      step = Cochain[0, Function[{x, s}, If[x[[3]] >= 1, 1, 0]]],
      corner = {x1, x2, 0}
    },
    {
      AllTrue[{{{1, 1, 1}, 1}, {{-1, 1, 1}, 2}, {{1, -1, 1}, 3}},
        Function[conv,
          AllTrue[{{a0, a1}, {a1, b1}, {a0, a2}, {a2, a0}},
            Function[pair,
              With[{m = InterpolatedCup[chi, conv[[1]], conv[[2]]]},
                CochainEqualQ[
                  Coboundary[m[pair[[1]], pair[[2]]]],
                  m[Coboundary[pair[[1]]], pair[[2]]] +
                    (-1)^CochainDegree[pair[[1]]] * m[pair[[1]], Coboundary[pair[[2]]]],
                  3
                ]
              ]
            ]
          ]
        ]
      ],
      With[{m = InterpolatedCup[chi, {1, 1, 1, 1}, 2]},
        CochainEqualQ[Coboundary[m[a1, a2]], m[Coboundary[a1], a2] - m[a1, Coboundary[a2]], 4]
      ],
      CochainEqualQ[
        InterpolatedCup[chi, {1, 1, 1}, 1][a1, a2],
        Cup[a1, a2] + Coboundary[Cup[chi, CupHomotopy[{1, 1, 1}, 1][a1, a2]]] +
          Cup[chi, CupHomotopy[{1, 1, 1}, 1][Coboundary[a1], a2]] -
          Cup[chi, CupHomotopy[{1, 1, 1}, 1][a1, Coboundary[a2]]],
        3
      ],
      Expand[
        CochainValue[InterpolatedCup[step, {1, 1, 1}, 1][a1, a2], {x1, x2, -1}, {1, 2, 3}] -
          CochainValue[Cup[a1, a2], {x1, x2, -1}, {1, 2, 3}]
      ],
      Expand[
        CochainValue[InterpolatedCup[step, {1, 1, 1}, 1][a1, a2], corner, {1, 2, 3}] -
          CochainValue[Cup[a1, a2], corner, {1, 2, 3}]
      ],
      Expand[
        CochainValue[InterpolatedCup[step, {1, 1, 1}, 1][a1, a2], {x1, x2, 1}, {1, 2, 3}] -
          CochainValue[DisplacedCup[{-1, 1, 1}][a1, a2], {x1, x2, 1}, {1, 2, 3}]
      ],
      Expand[
        (
          aa[corner, {1}] * bb[corner + {1, 0, 0}, {2, 3}] -
            aa[corner, {2}] * bb[corner + {0, 1, 0}, {1, 3}] +
            aa[corner, {3}] * bb[corner + {-1, 0, 1}, {1, 2}] +
            aa[corner, {1}] * bb[corner + {0, 0, 1}, {1, 2}]
        ) -
          CochainValue[InterpolatedCup[step, {1, 1, 1}, 1][a1, a2], corner, {1, 2, 3}] -
          CochainValue[Coboundary[a1], corner, {1, 3}] * bb[corner + {0, 0, 1}, {1, 2}] -
          (
            aa[corner, {3}] * bb[corner + {-1, 0, 1}, {1, 2}] -
              aa[corner + {1, 0, 0}, {3}] * bb[corner + {0, 0, 1}, {1, 2}]
          )
      ]
    }
  ],
  {
    True,
    True,
    True,
    0,
    aa[{x1, x2, 1}, {1}] * bb[{x1, x2, 1}, {1, 2}],
    0,
    0
  },
  TestID -> "Lattice-interpolated-cup"
]

(* the action sum of F(A, dA) over the cubes of the 4 x 4 x 4 lattice, with
   chi = 1 on the vertices with x3 = 1, 2 (reference/cupconvention_reference.py):
   for the convention (1, 1, 1) changed in the direction 1, and for
   (-1, 1, 1) changed in the direction 2: the action, the action after
   A -> A + d phi, the action with chi = 0, and the sum of chi H(dA, dA),
   which is the difference *)

VerificationTest[
  With[{dims = {4, 4, 4}},
    With[{
        gauge = PeriodicCochain[1, dims,
          Association[
            Map[
              Function[cell,
                {cell[[1]], cell[[2]]} ->
                  Mod[
                    3 * cell[[1, 1]] + 5 * cell[[1, 2]] + 7 * cell[[1, 3]] + 2 * cell[[2, 1]] +
                      cell[[1, 1]] * cell[[1, 2]] * cell[[2, 1]],
                    7
                  ] - 3
              ],
              LCells[dims, 1]
            ]
          ]
        ],
        phi = PeriodicCochain[0, dims,
          Association[
            Map[
              Function[cell,
                {cell[[1]], cell[[2]]} -> Mod[2 * cell[[1, 1]] + 3 * cell[[1, 2]] * cell[[1, 3]] + cell[[1, 3]], 5] - 2
              ],
              LCells[dims, 0]
            ]
          ]
        ],
        slab = PeriodicCochain[0, dims,
          Association[
            Map[Function[cell, {cell[[1]], cell[[2]]} -> If[1 <= cell[[1, 3]] <= 2, 1, 0]], LCells[dims, 0]]
          ]
        ]
      },
      With[{
          action = Function[{field, eps, mu},
            CochainIntegrate[InterpolatedCup[slab, eps, mu][field, Coboundary[field]], dims]
          ]
        },
        {
          action[gauge, {1, 1, 1}, 1],
          action[gauge + Coboundary[phi], {1, 1, 1}, 1],
          CochainIntegrate[Cup[gauge, Coboundary[gauge]], dims],
          CochainIntegrate[Cup[slab, CupHomotopy[{1, 1, 1}, 1][Coboundary[gauge], Coboundary[gauge]]], dims],
          action[gauge, {-1, 1, 1}, 2],
          action[gauge + Coboundary[phi], {-1, 1, 1}, 2],
          CochainIntegrate[DisplacedCup[{-1, 1, 1}][gauge, Coboundary[gauge]], dims],
          CochainIntegrate[Cup[slab, CupHomotopy[{-1, 1, 1}, 2][Coboundary[gauge], Coboundary[gauge]]], dims]
        }
      ]
    ]
  ],
  {-70, -70, -68, -2, -70, -70, -72, 2},
  TestID -> "Lattice-interpolated-cup-action"
]

(* the homotopy on two 2-cochains (reference/csquadrant_reference.py): its
   value on a cube for the convention (1, 1, 1) changed in the direction 1,
   and for (-1, 1, 1) changed in the direction 2.  For a 1-cochain a, a
   generic 0-cochain chi, all conventions and all directions the product of
   a and da that changes from place to place is the product with one
   convention plus d(chi H(a, da)) plus chi H(da, da): changing the
   convention in a region adds a term of the field strength in the region *)

VerificationTest[
  With[{chi = Cochain[0, ww], a1 = Cochain[1, aa], f2 = Cochain[2, ff], g2 = Cochain[2, gg]},
    {
      CochainValue[CupHomotopy[{1, 1, 1}, 1][f2, g2], {x1, x2, x3}, {1, 2, 3}],
      CochainValue[CupHomotopy[{-1, 1, 1}, 2][f2, g2], {x1, x2, x3}, {1, 2, 3}],
      AllTrue[Tuples[{1, -1}, 3],
        Function[eps,
          AllTrue[{1, 2, 3},
            Function[mu,
              CochainEqualQ[
                InterpolatedCup[chi, eps, mu][a1, Coboundary[a1]],
                DisplacedCup[eps][a1, Coboundary[a1]] +
                  Coboundary[Cup[chi, CupHomotopy[eps, mu][a1, Coboundary[a1]]]] +
                  Cup[chi, CupHomotopy[eps, mu][Coboundary[a1], Coboundary[a1]]],
                3
              ]
            ]
          ]
        ]
      ]
    }
  ],
  {
    ff[{x1, x2, x3}, {1, 3}] * gg[{x1, x2, x3 + 1}, {1, 2}] -
      ff[{x1, x2, x3}, {1, 2}] * gg[{x1, x2 + 1, x3}, {1, 3}],
    ff[{x1 + 1, x2, x3}, {2, 3}] * gg[{x1, x2, x3 + 1}, {1, 2}] -
      ff[{x1, x2, x3}, {1, 2}] * gg[{x1, x2, x3}, {2, 3}],
    True
  },
  TestID -> "Lattice-cup-homotopy-field-strength"
]
