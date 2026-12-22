(* Villain: U(1) gauge fields in the modified Villain form and their
   Deligne-Beilinson product.
   The expected values are those of reference/villain_reference.py and,
   for the last test, of reference/fhs_reference.py. *)

(* ---------------------------------------------------------------------- *)
(* fields, curvature, gauge transformations                               *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  With[{aa = VillainField[Cochain[1, fa], Cochain[2, fn]], lam = Cochain[0, fl], m = Cochain[1, fm]},
    {
      VillainDegree[aa],
      VillainConnection[aa],
      VillainFlux[aa],
      VillainConnection[VillainLargeGaugeTransform[aa, m]],
      CochainEqualQ[VillainCurvature[VillainGaugeTransform[aa, lam]], VillainCurvature[aa], 2],
      CochainEqualQ[VillainCurvature[VillainLargeGaugeTransform[aa, m]], VillainCurvature[aa], 2],
      SimplexCochainEqualQ[VillainCurvature[VillainLargeGaugeTransform[aa, m]], VillainCurvature[aa]],
      CochainDegree[VillainConnection[DeligneProduct[aa, aa]]],
      CochainDegree[VillainFlux[DeligneProduct[aa, aa]]]
    }
  ],
  {
    1,
    Cochain[1, fa],
    Cochain[2, fn],
    Cochain[1, fa] + 2 Pi Cochain[1, fm],
    True,
    True,
    True,
    3,
    4
  },
  TestID -> "Villain-field"
]

(* ---------------------------------------------------------------------- *)
(* the Deligne-Beilinson product                                          *)
(*   A = (a, n) of degree p, B = (b, n2) of degree q; each identity is a   *)
(*   pair {left side, right side}                                          *)
(* ---------------------------------------------------------------------- *)

(* the curvature of the product: F_A cup F_B / 2 Pi, up to terms with dn *)

VerificationTest[
  With[{
      curv = Function[{p, q},
        With[{a = Cochain[p, fa], n = Cochain[p + 1, fn], b = Cochain[q, fb], n2 = Cochain[q + 1, fn2]},
          {
            VillainCurvature[DeligneProduct[VillainField[a, n], VillainField[b, n2]]],
            (1 / (2 Pi)) Cup[VillainCurvature[VillainField[a, n]], VillainCurvature[VillainField[b, n2]]] +
              (-1)^p (Cup[Coboundary[n], b] - Cup[a, Coboundary[n2]])
          }
        ]
      ]
    },
    {
      CochainEqualQ[curv[1, 1][[1]], curv[1, 1][[2]], 4],
      Table[SimplexCochainEqualQ[curv[p, q][[1]], curv[p, q][[2]]], {p, 1, 2}, {q, 1, 2}],
      CochainEqualQ[
        curv[1, 1][[1]],
        (1 / (2 Pi)) Cup[VillainCurvature[VillainField[Cochain[1, fa], Cochain[2, fn]]],
          VillainCurvature[VillainField[Cochain[1, fb], Cochain[2, fn2]]]],
        4
      ]
    }
  ],
  {True, {{True, True}, {True, True}}, False},
  TestID -> "Villain-Deligne-product-curvature"
]

(* gauge transformations of A or of B change the product by gauge
   transformations, up to terms with dn: the product of flat fields is
   defined on gauge classes *)

VerificationTest[
  With[{
      ids = Function[{p, q},
        With[{
            a = Cochain[p, fa], n = Cochain[p + 1, fn], b = Cochain[q, fb], n2 = Cochain[q + 1, fn2],
            lam = Cochain[p - 1, fl], mu = Cochain[q - 1, fmu], m = Cochain[p, fm], l = Cochain[q, fl2]
          },
          With[{
              aa = VillainField[a, n], bb = VillainField[b, n2],
              conn = VillainConnection[DeligneProduct[VillainField[a, n], VillainField[b, n2]]],
              flux = VillainFlux[DeligneProduct[VillainField[a, n], VillainField[b, n2]]]
            },
            {
              (* gauge transformation of A *)
              {
                VillainConnection[DeligneProduct[VillainGaugeTransform[aa, lam], bb]],
                conn + (1 / (2 Pi)) Coboundary[Cup[lam, VillainCurvature[bb]]] +
                  (-1)^(p - 1) Cup[lam, Coboundary[n2]]
              },
              (* gauge transformation of B *)
              {
                VillainConnection[DeligneProduct[aa, VillainGaugeTransform[bb, mu]]],
                conn - Coboundary[Cup[n, mu]] + Cup[Coboundary[n], mu]
              },
              (* large gauge transformation of A *)
              {
                VillainConnection[DeligneProduct[VillainLargeGaugeTransform[aa, m], bb]],
                conn - 2 Pi Cup[m, n2] + (-1)^p Coboundary[Cup[m, b]]
              },
              {
                VillainFlux[DeligneProduct[VillainLargeGaugeTransform[aa, m], bb]],
                flux - Coboundary[Cup[m, n2]] + (-1)^p Cup[m, Coboundary[n2]]
              },
              (* large gauge transformation of B *)
              {
                VillainConnection[DeligneProduct[aa, VillainLargeGaugeTransform[bb, l]]],
                conn + 2 Pi (-1)^p Cup[n, l]
              },
              {
                VillainFlux[DeligneProduct[aa, VillainLargeGaugeTransform[bb, l]]],
                flux + (-1)^p (Coboundary[Cup[n, l]] - Cup[Coboundary[n], l])
              }
            }
          ]
        ]
      ]
    },
    {
      (* cubes: all identities for (1, 1); those of degree 4 for (1, 2), (2, 1) *)
      Map[Function[id, CochainEqualQ[id[[1]], id[[2]], CochainDegree[id[[1]]]]], ids[1, 1]],
      Table[
        Map[
          Function[id, CochainEqualQ[id[[1]], id[[2]], 4]],
          Select[ids[pq[[1]], pq[[2]]], Function[id, CochainDegree[id[[1]]] === 4]]
        ],
        {pq, {{1, 2}, {2, 1}}}
      ],
      (* simplices: all identities *)
      Table[
        AllTrue[ids[p, q], Function[id, SimplexCochainEqualQ[id[[1]], id[[2]]]]],
        {p, 1, 2}, {q, 1, 2}
      ]
    }
  ],
  {
    {True, True, True, True, True, True},
    {{True, True, True, True}, {True, True, True, True}},
    {{True, True}, {True, True}}
  },
  TestID -> "Villain-Deligne-product-gauge"
]

(* ---------------------------------------------------------------------- *)
(* actions                                                                *)
(* ---------------------------------------------------------------------- *)

(* BF theory is the product of two fields, Chern-Simons theory half of the
   square with a cup-1 correction: the Lagrangian of arXiv:2303.06160 *)

VerificationTest[
  With[{a = Cochain[1, fa], n = Cochain[2, fn], b = Cochain[1, fb], n2 = Cochain[2, fn2], phi = Cochain[0, fp]},
    {
      CochainEqualQ[
        VillainConnection[DeligneProduct[VillainField[a, n], VillainField[b, n2]]],
        (1 / (2 Pi)) Cup[a, Coboundary[b]] - Cup[a, n2] - Cup[n, b],
        3
      ],
      CochainEqualQ[VillainChernSimons[kk][VillainField[a, n], phi], ModifiedVillainCS[kk][a, n, phi], 3],
      SimplexCochainEqualQ[VillainChernSimons[kk][VillainField[a, n], phi], ModifiedVillainCS[kk][a, n, phi]],
      CochainEqualQ[
        VillainChernSimons[kk][VillainField[a, n], phi],
        (kk / 2) VillainConnection[DeligneProduct[VillainField[a, n], VillainField[a, n]]] +
          Cup[phi, Coboundary[n]],
        3
      ]
    }
  ],
  {True, True, True, False},
  TestID -> "Villain-Chern-Simons"
]

(* ---------------------------------------------------------------------- *)
(* graded commutativity of the product                                    *)
(*   A * B and (-1)^((p+1)(q+1)) B * A differ by the gauge transformation  *)
(*   DeligneSwapGauge[A, B] = {lam, m}, by the gauge invariant term        *)
(*   DeligneSwapDefect[A, B], and by terms with dn, dn2                    *)
(* ---------------------------------------------------------------------- *)

VerificationTest[
  With[{
      ids = Function[{p, q},
        With[{a = Cochain[p, fa], n = Cochain[p + 1, fn], b = Cochain[q, fb], n2 = Cochain[q + 1, fn2]},
          With[{
              aa = VillainField[a, n], bb = VillainField[b, n2],
              eps = (-1)^((p + 1) (q + 1)),
              gauge = DeligneSwapGauge[VillainField[a, n], VillainField[b, n2]]
            },
            {
              {
                VillainConnection[DeligneProduct[aa, bb]] - eps VillainConnection[DeligneProduct[bb, aa]],
                Coboundary[gauge[[1]]] + 2 Pi gauge[[2]] + DeligneSwapDefect[aa, bb] +
                  (-1)^q (HigherCup[1][a, Coboundary[n2]] - HigherCup[1][Coboundary[n], b])
              },
              {
                VillainFlux[DeligneProduct[aa, bb]] - eps VillainFlux[DeligneProduct[bb, aa]],
                Coboundary[gauge[[2]]] -
                  (-1)^(p + q) (HigherCup[1][Coboundary[n], n2] - (-1)^p HigherCup[1][n, Coboundary[n2]])
              }
            }
          ]
        ]
      ]
    },
    {
      (* cubes: both identities for (1, 1); that of degree 4 for (1, 2), (2, 1) *)
      Map[Function[id, CochainEqualQ[id[[1]], id[[2]], CochainDegree[id[[1]]]]], ids[1, 1]],
      Table[
        Map[
          Function[id, CochainEqualQ[id[[1]], id[[2]], 4]],
          Select[ids[pq[[1]], pq[[2]]], Function[id, CochainDegree[id[[1]]] === 4]]
        ],
        {pq, {{1, 2}, {2, 1}}}
      ],
      (* simplices: both identities *)
      Table[
        AllTrue[ids[p, q], Function[id, SimplexCochainEqualQ[id[[1]], id[[2]]]]],
        {p, 1, 2}, {q, 1, 2}
      ]
    }
  ],
  {
    {True, True},
    {{True}, {True}},
    {{True, True}, {True, True}}
  },
  TestID -> "Villain-Deligne-product-commutativity"
]

(* the term with F_A cup_1 F_B is needed, and it vanishes if A has no
   curvature: the two BF Lagrangians a db and b da then differ by a gauge
   transformation *)

VerificationTest[
  With[{a = Cochain[1, fa], n = Cochain[2, fn], b = Cochain[1, fb], n2 = Cochain[2, fn2]},
    With[{
        aa = VillainField[a, n], bb = VillainField[b, n2],
        flat = VillainField[Coboundary[Cochain[0, fl]] + 2 Pi Cochain[1, fm], Coboundary[Cochain[1, fm]]],
        gauge = DeligneSwapGauge[VillainField[a, n], VillainField[b, n2]]
      },
      {
        CochainDegree[gauge[[1]]],
        CochainDegree[gauge[[2]]],
        CochainDegree[DeligneSwapDefect[aa, bb]],
        CochainEqualQ[
          VillainConnection[DeligneProduct[aa, bb]] - VillainConnection[DeligneProduct[bb, aa]],
          Coboundary[gauge[[1]]] + 2 Pi gauge[[2]] -
            (HigherCup[1][a, Coboundary[n2]] - HigherCup[1][Coboundary[n], b]),
          3
        ],
        CochainZeroQ[DeligneSwapDefect[aa, bb], 3],
        CochainZeroQ[VillainCurvature[flat], 2],
        CochainZeroQ[DeligneSwapDefect[flat, bb], 3],
        SimplexCochainZeroQ[DeligneSwapDefect[flat, bb]]
      }
    ]
  ],
  {2, 3, 3, False, False, True, True, True},
  TestID -> "Villain-Deligne-swap-defect"
]

(* ---------------------------------------------------------------------- *)
(* the theta term                                                         *)
(* ---------------------------------------------------------------------- *)

(* (theta / 8 Pi^2) F cup F is (theta / 4 Pi) times the curvature of A * A,
   plus the coupling of a to the monopole current dn; the gauge variation
   of that coupling is the one of an electric charge theta / 2 Pi *)

VerificationTest[
  With[{
      ids = Function[p,
        With[{a = Cochain[p, fa], n = Cochain[p + 1, fn], lam = Cochain[p - 1, fl]},
          With[{aa = VillainField[a, n]},
            {
              {
                VillainThetaTerm[th][aa],
                (th / (4 Pi)) VillainCurvature[DeligneProduct[aa, aa]] + VillainWittenTerm[th][aa]
              },
              {
                VillainThetaTerm[th][aa],
                (th / (4 Pi)) Coboundary[VillainConnection[DeligneProduct[aa, aa]]] + (th / 2) Cup[n, n] +
                  VillainWittenTerm[th][aa]
              },
              {
                VillainThetaTerm[th][VillainGaugeTransform[aa, lam]],
                VillainThetaTerm[th][aa]
              },
              {
                VillainWittenTerm[th][VillainGaugeTransform[aa, lam]] - VillainWittenTerm[th][aa],
                -(th / (4 Pi)) Coboundary[Cup[Coboundary[n], lam] - (-1)^p Cup[lam, Coboundary[n]]]
              }
            }
          ]
        ]
      ]
    },
    {
      Map[Function[id, CochainEqualQ[id[[1]], id[[2]], 4]], ids[1]],
      Table[Map[Function[id, SimplexCochainEqualQ[id[[1]], id[[2]]]], ids[p]], {p, 1, 2}],
      CochainZeroQ[VillainWittenTerm[th][VillainField[Cochain[1, fa], Cochain[2, fn]]], 4],
      CochainDegree[VillainThetaTerm[th][VillainField[Cochain[2, fa], Cochain[3, fn]]]]
    }
  ],
  {
    {True, True, True, True},
    {{True, True, True, True}, {True, True, True, True}},
    False,
    6
  },
  TestID -> "Villain-theta-term"
]

(* on the four-torus with the flux z, the topological charge
   (1 / 8 Pi^2) sum of F cup F is the Pfaffian z12 z34 - z13 z24 + z14 z23,
   for any connection a *)

VerificationTest[
  (
    SeedRandom[20261123];
    With[{z = {{0, 1, 2, -1}, {-1, 0, 3, 5}, {-2, -3, 0, 7}, {1, -5, -7, 0}}, dims = {2, 2, 2, 2}},
      With[{
          a = (1 / 3) RandomCochain[1, dims],
          n = THooftFluxCochain[z, dims] + Coboundary[RandomCochain[1, dims]]
        },
        {
          CochainZeroQ[Coboundary[n], dims],
          Expand[CochainIntegrate[VillainThetaTerm[1][VillainField[a, n]], dims]],
          CochainIntegrate[Cup[n, n], dims] / 2,
          Expand[CochainIntegrate[VillainWittenTerm[1][VillainField[a, n]], dims]]
        }
      ]
    ]
  ),
  {True, -6, -6, 0},
  TestID -> "Villain-topological-charge"
]

(* ---------------------------------------------------------------------- *)
(* differential cochains                                                  *)
(*   x = (c, h, w) of degree k: an integer k-cochain, a real (k-1)-cochain *)
(*   and a real k-cochain; identities are pairs of lists of components     *)
(* ---------------------------------------------------------------------- *)

(* d d = 0, the Leibniz rule and associativity, for generic components *)

VerificationTest[
  With[{
      gen = Function[{deg, uc, uh, uw},
        DifferentialCochain[Cochain[deg, uc], Cochain[deg - 1, uh], Cochain[deg, uw]]],
      comps = DifferentialComponents
    },
    With[{
        leibniz = Function[{k1, k2},
          With[{x = gen[k1, fc1, fh1, fw1], y = gen[k2, fc2, fh2, fw2]},
            {
              comps[DifferentialCoboundary[DifferentialProduct[x, y]]],
              comps[DifferentialProduct[DifferentialCoboundary[x], y]] +
                (-1)^k1 comps[DifferentialProduct[x, DifferentialCoboundary[y]]]
            }
          ]
        ],
        assoc = Function[{k1, k2, k3},
          With[{x = gen[k1, fc1, fh1, fw1], y = gen[k2, fc2, fh2, fw2], z = gen[k3, fc3, fh3, fw3]},
            {
              comps[DifferentialProduct[DifferentialProduct[x, y], z]],
              comps[DifferentialProduct[x, DifferentialProduct[y, z]]]
            }
          ]
        ],
        ddx = comps[DifferentialCoboundary[DifferentialCoboundary[gen[2, fc1, fh1, fw1]]]]
      },
      {
        DifferentialDegree[gen[2, fc1, fh1, fw1]],
        AllTrue[ddx, Function[u, CochainZeroQ[u, 4]]],
        AllTrue[ddx, SimplexCochainZeroQ],
        Table[
          DifferentialCochainEqualQ[leibniz[pr[[1]], pr[[2]]][[1]], leibniz[pr[[1]], pr[[2]]][[2]], pr[[1]] + pr[[2]] + 1],
          {pr, {{1, 1}, {1, 2}, {2, 1}, {2, 2}}}
        ],
        Table[And @@ MapThread[SimplexCochainEqualQ, leibniz[i1, i2]], {i1, 2, 3}, {i2, 2, 3}],
        DifferentialCochainEqualQ[assoc[1, 1, 1][[1]], assoc[1, 1, 1][[2]], 3],
        Table[And @@ MapThread[SimplexCochainEqualQ, assoc[2, i2, 2]], {i2, 2, 3}]
      }
    ]
  ],
  {2, True, True, {True, True, True, True}, {{True, True}, {True, True}}, True, {True, True}},
  TestID -> "Villain-differential-cochains"
]

(* Villain fields are differential cochains: the definition of the
   curvature is the vanishing of the middle component of the coboundary,
   gauge transformations add coboundaries, and the Deligne-Beilinson
   product is the product of differential cochains *)

VerificationTest[
  With[{
      a = Cochain[1, fa], n = Cochain[2, fn], b = Cochain[1, fb], n2 = Cochain[2, fn2],
      lam = Cochain[0, fl], m = Cochain[1, fm], comps = DifferentialComponents
    },
    With[{
        aa = VillainField[a, n], bb = VillainField[b, n2],
        ta = VillainDifferentialCochain[VillainField[a, n]],
        tb = VillainDifferentialCochain[VillainField[b, n2]],
        xi = DifferentialCochain[-m, -(1 / (2 Pi)) lam, Cochain[1, Function[{pt, dirs}, 0]]]
      },
      With[{
          prod = comps[DifferentialProduct[ta, tb]],
          dprod = comps[DifferentialCoboundary[DifferentialProduct[ta, tb]]],
          tprod = comps[VillainDifferentialCochain[DeligneProduct[aa, bb]]]
        },
        {
          DifferentialDegree[ta],
          (* the coboundary of a Villain field is (-dn, 0, -dn) *)
          DifferentialCochainEqualQ[
            DifferentialCoboundary[ta],
            {-Coboundary[n], Cochain[2, Function[{pt, dirs}, 0]], -Coboundary[n]},
            3
          ],
          (* gauge and large gauge transformations add the coboundary of (-m, -lam / 2 Pi, 0) *)
          DifferentialCochainEqualQ[
            VillainDifferentialCochain[VillainLargeGaugeTransform[VillainGaugeTransform[aa, lam], m]],
            comps[ta] + comps[DifferentialCoboundary[xi]],
            2
          ],
          (* the product: the first two components agree *)
          CochainEqualQ[prod[[1]], tprod[[1]], 4],
          CochainEqualQ[prod[[2]], tprod[[2]], 3],
          SimplexCochainEqualQ[prod[[1]], tprod[[1]]],
          SimplexCochainEqualQ[prod[[2]], tprod[[2]]],
          (* the third components differ by the middle component of the coboundary of the product *)
          CochainEqualQ[tprod[[3]], prod[[3]] - dprod[[2]], 4],
          CochainEqualQ[tprod[[3]], prod[[3]], 4]
        }
      ]
    ]
  ],
  {2, True, True, True, True, True, True, True, False},
  TestID -> "Villain-fields-as-differential-cochains"
]

(* the product is graded commutative up to the homotopy H; on Villain
   fields H is the gauge transformation and the defect of DeligneSwapGauge *)

VerificationTest[
  With[{
      gen = Function[{deg, uc, uh, uw},
        DifferentialCochain[Cochain[deg, uc], Cochain[deg - 1, uh], Cochain[deg, uw]]],
      comps = DifferentialComponents
    },
    With[{
        swap = Function[{k1, k2},
          With[{x = gen[k1, fc1, fh1, fw1], y = gen[k2, fc2, fh2, fw2]},
            {
              comps[DifferentialProduct[x, y]] - (-1)^(k1 k2) comps[DifferentialProduct[y, x]],
              comps[DifferentialCoboundary[DifferentialSwapHomotopy[x, y]]] +
                comps[DifferentialSwapHomotopy[DifferentialCoboundary[x], y]] +
                (-1)^k1 comps[DifferentialSwapHomotopy[x, DifferentialCoboundary[y]]]
            }
          ]
        ],
        aa = VillainField[Cochain[1, fa], Cochain[2, fn]],
        bb = VillainField[Cochain[1, fb], Cochain[2, fn2]]
      },
      {
        DifferentialCochainEqualQ[swap[2, 2][[1]], swap[2, 2][[2]], 4],
        Table[And @@ MapThread[SimplexCochainEqualQ, swap[i1, i2]], {i1, 2, 3}, {i2, 2, 3}],
        DifferentialCochainEqualQ[
          DifferentialSwapHomotopy[VillainDifferentialCochain[aa], VillainDifferentialCochain[bb]],
          {
            -DeligneSwapGauge[aa, bb][[2]],
            -(1 / (2 Pi)) DeligneSwapGauge[aa, bb][[1]],
            (1 / (2 Pi)) DeligneSwapDefect[aa, bb]
          },
          3
        ]
      }
    ]
  ],
  {True, {{True, True}, {True, True}}, True},
  TestID -> "Villain-differential-swap-homotopy"
]

(* ---------------------------------------------------------------------- *)
(* towards the quantum theory                                             *)
(* ---------------------------------------------------------------------- *)

(* zero modes of sum of a cup da on three-tori, beyond the closed
   1-cochains: two for each momentum with p1 + p2 + p3 = Pi (the staggered
   modes), none if all sides are odd *)

VerificationTest[
  {
    Map[ChernSimonsZeroModeCount, {{2, 2, 2}, {3, 3, 3}, {2, 3, 3}, {2, 2, 3}, {2, 3, 4}}],
    Map[StaggeredMomentumCount, {{2, 2, 2}, {3, 3, 3}, {2, 3, 3}, {2, 2, 3}, {2, 3, 4}, {4, 4, 4}, {3, 4, 5}, {6, 4, 2}}],
    Map[StaggeredMomentumCount, {{4, 6}, {3, 5}, {2, 2}}]
  },
  {{8, 0, 6, 4, 4}, {4, 0, 3, 2, 2, 16, 1, 4}, {2, 0, 2}},
  TestID -> "Villain-Chern-Simons-zero-modes"
]

(* large gauge transformations: the boundary term B(m; a) = -(k/2) m cup a
   of the variation composes up to k Pi m cup m2; the symmetric part of
   m cup m2 is a cup-1 expression, the obstruction at odd level *)

VerificationTest[
  With[{
      a = Cochain[1, fa], m = Cochain[1, fm], m2 = Cochain[1, fm2],
      bt = Function[{u, v}, -(kk / 2) Cup[u, v]]
    },
    With[{
        lhs = bt[m + m2, a] - bt[m, a + 2 Pi m2] - bt[m2, a],
        sym = Cup[m, m2] + Cup[m2, m],
        cup1 = -Coboundary[HigherCup[1][m, m2]] + HigherCup[1][Coboundary[m], m2] -
          HigherCup[1][m, Coboundary[m2]]
      },
      {
        CochainEqualQ[lhs, kk Pi Cup[m, m2], 2],
        SimplexCochainEqualQ[lhs, kk Pi Cup[m, m2]],
        CochainEqualQ[sym, cup1, 2],
        SimplexCochainEqualQ[sym, cup1],
        CochainZeroQ[sym, 2]
      }
    ]
  ],
  {True, True, True, True, False},
  TestID -> "Villain-large-gauge-algebra"
]

(* ---------------------------------------------------------------------- *)
(* odd level                                                              *)
(* ---------------------------------------------------------------------- *)

(* in four dimensions the Chern-Simons Lagrangian L is a primitive of the
   theta term at theta = 2 Pi k up to k Pi Q(n):
     dL = (k / 4 Pi) Q(F) - k Pi Q(n) + (k a + d phi) cup dn,   Q(x) = x cup x + x cup_1 dx.
   Q is the Pontryagin square plus 2 x cup_1 dx, and its change under
   n -> n + dm is the coboundary of the anomaly q(m, n), up to 2 m cup dn *)

VerificationTest[
  With[{
      a = Cochain[1, fa], n = Cochain[2, fn], phi = Cochain[0, fp], m = Cochain[1, fm],
      qq = Function[u, Cup[u, u] + HigherCup[1][u, Coboundary[u]]]
    },
    With[{aa = VillainField[a, n], curv = Coboundary[a] - 2 Pi n},
      With[{
          lhs = Coboundary[VillainChernSimons[kk][aa, phi]],
          tail = Cup[kk a + Coboundary[phi], Coboundary[n]],
          rhs = (kk / (4 Pi)) qq[curv] - kk Pi qq[n],
          rhsP = (kk / (4 Pi)) PontryaginSquare[curv] - kk Pi PontryaginSquare[n],
          descent = {
            qq[n + Coboundary[m]] - qq[n],
            Coboundary[ChernSimonsLargeGaugeAnomaly[m, n]] + 2 Cup[m, Coboundary[n]]
          }
        },
        {
          CochainEqualQ[lhs, rhs + tail, 4],
          SimplexCochainEqualQ[lhs, rhs + tail],
          CochainEqualQ[
            (kk / (4 Pi)) qq[curv],
            VillainThetaTerm[2 Pi kk][aa] + (kk / (4 Pi)) HigherCup[1][curv, Coboundary[curv]],
            4
          ],
          CochainEqualQ[lhs, rhsP + tail - kk HigherCup[1][Coboundary[a], Coboundary[n]], 4],
          CochainEqualQ[lhs, rhsP + tail, 4],
          CochainEqualQ[qq[n], PontryaginSquare[n], 4, Modulus -> 2],
          CochainEqualQ[descent[[1]], descent[[2]], 4],
          SimplexCochainEqualQ[descent[[1]], descent[[2]]]
        }
      ]
    ]
  ],
  {True, True, True, True, False, True, True, True},
  TestID -> "Villain-odd-level-inflow"
]

(* in three dimensions: under a large gauge transformation the Lagrangian
   changes by -(k/2) d(m cup a) - k Pi q(m, n).  q is a cocycle of the group
   of the m, and modulo 2 and up to a coboundary it is m cup dm + dm cup_1 n.
   The theory at level k is the theory at level 4k with half-integer fluxes *)

VerificationTest[
  With[{
      a = Cochain[1, fa], n = Cochain[2, fn], phi = Cochain[0, fp],
      m = Cochain[1, fm], m2 = Cochain[1, fm2],
      q = ChernSimonsLargeGaugeAnomaly
    },
    With[{
        aa = VillainField[a, n],
        large = {
          VillainChernSimons[kk][VillainLargeGaugeTransform[VillainField[a, n], m], phi] -
            VillainChernSimons[kk][VillainField[a, n], phi],
          -(kk / 2) Coboundary[Cup[m, a]] - kk Pi q[m, n]
        },
        cocycle = {q[m, n] + q[m2, n + Coboundary[m]] - q[m + m2, n], -Coboundary[Cup[m2, m]]},
        guwen = Cup[m, Coboundary[m]] + HigherCup[1][Coboundary[m], n] +
          Coboundary[Cup[m, m] + HigherCup[1][m, n]],
        even = 2 (Cup[n, m] + HigherCup[1][m, Coboundary[n]] - HigherCup[1][Coboundary[m], n])
      },
      {
        CochainEqualQ[large[[1]], large[[2]], 3],
        SimplexCochainEqualQ[large[[1]], large[[2]]],
        CochainEqualQ[cocycle[[1]], cocycle[[2]], 3],
        SimplexCochainEqualQ[cocycle[[1]], cocycle[[2]]],
        CochainEqualQ[q[m, n], guwen + even, 3],
        SimplexCochainEqualQ[q[m, n], guwen + even],
        CochainEqualQ[q[m, n], guwen, 3, Modulus -> 2],
        CochainZeroQ[q[m, n], 3, Modulus -> 2],
        CochainEqualQ[
          VillainChernSimons[kk][aa, phi],
          VillainChernSimons[4 kk][VillainField[a / 2, n / 2], 2 phi],
          3
        ]
      }
    ]
  ],
  {True, True, True, True, True, True, True, False, True},
  TestID -> "Villain-odd-level-anomaly"
]

(* on a three-torus the sum of the anomaly can be odd, so that exp(i S) is
   not invariant at odd level: m = 1 on two links that meet at a corner is
   the smallest example.  A closed m does not see the anomaly *)

VerificationTest[
  With[{dims = {3, 3, 3}, q = ChernSimonsLargeGaugeAnomaly},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          zero = PeriodicCochain[2, dims, <||>],
          one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
          two = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1|>],
          m1 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          mu0 = field[0, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + y[[2]], 3]]],
          wall = field[1, Function[{y, s}, Boole[s === {3} && y[[3]] === 0]]],
          flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims]
        },
        With[{n1 = flux + Coboundary[m1]},
          {
            CochainZeroQ[Coboundary[n1], dims],
            CochainIntegrate[q[one, zero], dims],
            CochainIntegrate[q[two, zero], dims],
            CochainIntegrate[q[m2, n1], dims],
            CochainZeroQ[Coboundary[Coboundary[mu0] + wall], dims],
            Mod[CochainIntegrate[q[Coboundary[mu0] + wall, n1], dims], 2]
          }
        ]
      ]
    ]
  ],
  {True, 0, 1, 17, True, 0},
  TestID -> "Villain-odd-level-obstruction"
]

(* the signs that cancel the anomaly on a three-torus:
     z(n + dm) = z(n) (-1)^(sum of q(m, n)),
     z(n + n') = z(n) z(n') (-1)^(sum of n cup_1 n').
   The eight choices are labelled by the signs of the three unit fluxes, and
   two of them differ by (-1)^(sum of alpha cup n) with alpha flat.  The
   flux dm of the two links above has the sign -1 for every choice *)

VerificationTest[
  With[{dims = {3, 3, 3}, q = ChernSimonsLargeGaugeAnomaly},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        unit = Function[c,
          THooftFluxCochain[{{0, c[[1]], c[[2]]}, {-c[[1]], 0, c[[3]]}, {-c[[2]], -c[[3]], 0}}, dims]
        ],
        sg = Function[sig, SpinStructureSign[dims, sig]]
      },
      With[{
          zero = PeriodicCochain[2, dims, <||>],
          one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
          two = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1|>],
          m1 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          wall = field[1, Function[{y, s}, Boole[s === {3} && y[[3]] === 0]]],
          flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims]
        },
        With[{n1 = flux + Coboundary[m1], n2 = unit[{1, 1, 0}] + Coboundary[m2]},
          {
            sg[{1, 1, 1}][zero],
            Map[
              Function[c, sg[{-1, 1, -1}][unit[c]]],
              {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 0}, {1, 1, 1}}
            ],
            {sg[{1, 1, 1}][Coboundary[two]], sg[{-1, -1, -1}][Coboundary[two]], sg[{1, 1, 1}][Coboundary[one]]},
            Map[
              Function[st,
                sg[st][n1 + Coboundary[m2]] sg[st][n1] === (-1)^CochainIntegrate[q[m2, n1], dims]
              ],
              {{1, 1, 1}, {-1, 1, -1}}
            ],
            Map[
              Function[st,
                sg[st][n1 + n2] sg[st][n1] sg[st][n2] ===
                  (-1)^CochainIntegrate[HigherCup[1][n1, n2], dims]
              ],
              {{1, 1, 1}, {-1, 1, -1}}
            ],
            sg[{1, 1, 1}][n1] sg[{-1, 1, 1}][n1] === (-1)^CochainIntegrate[Cup[wall, n1], dims],
            {sg[{1, 1, 1}][n1], sg[{1, 1, 1}][n2], sg[{1, 1, 1}][n1 + n2], sg[{-1, 1, -1}][n1], sg[{-1, 1, -1}][n2]},
            {CochainIntegrate[HigherCup[1][n1, n2], dims], CochainIntegrate[Cup[wall, n1], dims]},
            sg[{1, 1, 1}][PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1|>]]
          }
        ]
      ]
    ]
  ],
  {1, {-1, 1, -1, 1, -1}, {-1, -1, 1}, {True, True}, {True, True}, True, {-1, -1, -1, -1, 1}, {15, 1}, $Failed},
  TestID -> "Villain-spin-structure-sign"
]

(* fluxes in a coordinate plane.  For m along the direction rho and n on the
   plaquettes that contain rho, m cup n + n cup m + dm cup m vanishes, so
   the anomaly q(m, n) reduces to m cup_1 dn, which is zero for closed n:
   planar deformations do not change the sign z *)

VerificationTest[
  With[{
      line = Function[{rho, f}, Cochain[1, Function[{x, s}, If[s === {rho}, f[x, s], 0]]]],
      sheet = Function[{rho, f}, Cochain[2, Function[{x, s}, If[MemberQ[s, rho], f[x, s], 0]]]],
      part = Function[{u, v}, Cup[u, v] + Cup[v, u] + Cup[Coboundary[u], u]]
    },
    {
      Table[CochainZeroQ[part[line[dir, fm], sheet[dir, fn]], 3], {dir, 1, 3}],
      Table[
        CochainEqualQ[
          ChernSimonsLargeGaugeAnomaly[line[dir, fm], sheet[dir, fn]],
          HigherCup[1][line[dir, fm], Coboundary[sheet[dir, fn]]],
          3
        ],
        {dir, 1, 3}
      ],
      CochainZeroQ[part[line[1, fm], Cochain[2, fn]], 3],
      CochainZeroQ[part[Cochain[1, fm], sheet[1, fn]], 3]
    }
  ],
  {{True, True, True}, {True, True, True}, False, False},
  TestID -> "Villain-odd-level-planar"
]

(* on the fluxes in a coordinate plane the sign z depends only on the class
   (wa, wb) of the dual curve in the plane: z = sa^wa sb^wb (-1)^(wa wb).
   It is 1 on contractible curves and minus the holonomy otherwise: the
   quadratic form of a spin structure on the two-torus.  Below: the plane
   x1 = 1 with the classes 0, (line along 3), (line along 2), (both), and
   the plane x3 = 0 with 0, (line along 2), (line along 1), (both) *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        sg = Function[sig, SpinStructureSign[dims, sig]]
      },
      With[{
          tube = Function[{pl, pos},
            field[2,
              Function[{y, s}, Boole[s === pl && y[[pl[[1]]]] === pos[[1]] && y[[pl[[2]]]] === pos[[2]]]]
            ]
          ],
          mp1 = field[1, Function[{y, s}, If[s === {1} && y[[1]] === 1, Mod[y[[2]] y[[3]] + y[[2]] + 1, 2], 0]]],
          mp3 = field[1, Function[{y, s}, If[s === {3} && y[[3]] === 0, Mod[y[[1]] + y[[1]] y[[2]], 2], 0]]]
        },
        With[{
            plane1 = {
              Coboundary[mp1],
              tube[{1, 2}, {1, 0}] + Coboundary[mp1],
              tube[{1, 3}, {1, 2}] + Coboundary[mp1],
              tube[{1, 2}, {1, 0}] + tube[{1, 3}, {1, 2}] + Coboundary[mp1]
            },
            plane3 = {
              Coboundary[mp3],
              tube[{1, 3}, {2, 0}] + Coboundary[mp3],
              tube[{2, 3}, {1, 0}] + Coboundary[mp3],
              tube[{1, 3}, {2, 0}] + tube[{2, 3}, {1, 0}] + Coboundary[mp3]
            },
            all = {{1, 1, 1}, {-1, 1, 1}, {-1, -1, 1}, {1, -1, -1}}
          },
          {
            Map[Function[st, {Map[sg[st], plane1], Map[sg[st], plane3]}], all],
            Map[SpinStructureHolonomy, all],
            Map[
              Function[st,
                Map[sg[st], plane1] ===
                  {1, -SpinStructureHolonomy[st][[3]], -SpinStructureHolonomy[st][[2]],
                    -SpinStructureHolonomy[st][[3]] SpinStructureHolonomy[st][[2]]}
              ],
              all
            ]
          }
        ]
      ]
    ]
  ],
  {
    {
      {{1, 1, 1, -1}, {1, 1, 1, -1}},
      {{1, -1, 1, 1}, {1, 1, 1, -1}},
      {{1, -1, -1, -1}, {1, -1, 1, 1}},
      {{1, 1, -1, 1}, {1, -1, -1, -1}}
    },
    {{-1, -1, -1}, {-1, -1, 1}, {-1, 1, 1}, {1, 1, -1}},
    {True, True, True, True}
  },
  TestID -> "Villain-spin-structure-planar"
]

(* ---------------------------------------------------------------------- *)
(* the sign as a Grassmann integral                                        *)
(* ---------------------------------------------------------------------- *)

(* the Grassmann integral of the Gu-Wen type on the cubic lattice: -1 on the
   straight flux tubes (for every length), +1 on the boundary of a link, -1
   on the two links that meet at a corner, no value if n is not closed
   modulo 2.  It changes by (-1)^(sum q) under a large gauge transformation
   (here sum q = 17), and with the boundary conditions h = SpinStructureHolonomy[s]
   it is the sign SpinStructureSign[dims, s], for all 8 spin structures *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        tubes = Function[d,
          Map[
            Function[z, GuWenGrassmannSign[d][THooftFluxCochain[z, d]]],
            {{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 0}, {-1, 0, 0}}, {{0, 0, 0}, {0, 0, 1}, {0, -1, 0}}}
          ]
        ],
        one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
        two = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1|>]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          loop = field[2, Function[{y, s}, CochainValue[Coboundary[two], y, s]]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              n3 = field[2, Function[{y, s}, CochainValue[n + Coboundary[m2], y, s]]]
            },
            {
              {tubes[{3, 3, 3}], tubes[{4, 4, 4}], tubes[{3, 4, 4}]},
              {GuWenGrassmannSign[dims][Coboundary[one]], GuWenGrassmannSign[dims][loop]},
              GuWenGrassmannSign[dims][PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1|>]],
              {
                GuWenGrassmannSign[dims][n], GuWenGrassmannSign[dims][n3],
                CochainIntegrate[ChernSimonsLargeGaugeAnomaly[m2, n], dims]
              },
              Map[
                Function[signs,
                  {
                    GuWenGrassmannSign[dims, SpinStructureHolonomy[signs]][n],
                    GuWenGrassmannSign[dims, SpinStructureHolonomy[signs]][n3]
                  }
                ],
                Tuples[{1, -1}, 3]
              ],
              AllTrue[Tuples[{1, -1}, 3],
                Function[signs,
                  AllTrue[{n, n3, loop},
                    Function[u,
                      GuWenGrassmannSign[dims, SpinStructureHolonomy[signs]][u] === SpinStructureSign[dims, signs][u]
                    ]
                  ]
                ]
              ]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {{-1, -1, -1}, {-1, -1, -1}, {-1, -1, -1}},
    {1, -1},
    $Failed,
    {-1, 1, 17},
    {{-1, 1}, {1, -1}, {-1, 1}, {1, -1}, {1, -1}, {-1, 1}, {1, -1}, {-1, 1}},
    True
  },
  TestID -> "Villain-Gu-Wen-sign"
]

(* ---------------------------------------------------------------------- *)
(* framed Wilson loops (arXiv:2303.06160, section IV)                      *)
(* ---------------------------------------------------------------------- *)

(* the framed Wilson loop is the response of the Chern-Simons Lagrangian to
   a background flux n - b / k; the loop of charge k is the shift of n by b.
   For closed b it is invariant under gauge transformations, and it changes
   by 2 Pi times an integer and a total derivative under large ones *)

VerificationTest[
  With[{
      a = Cochain[1, fa], n = Cochain[2, fn], b = Cochain[2, fb], phi = Cochain[0, fp],
      lam = Cochain[0, fl], m = Cochain[1, fm]
    },
    With[{aa = VillainField[a, n], w = VillainFramedWilsonLoop[b]},
      {
        CochainZeroQ[
          VillainChernSimons[kk][VillainField[a, n - b / kk], phi] - Pi HigherCup[1][b, n] -
            VillainChernSimons[kk][aa, phi] -
            (w[aa] + (1 / 2) HigherCup[1][a, Coboundary[b]] - (1 / kk) Cup[phi, Coboundary[b]]),
          3
        ],
        CochainZeroQ[
          VillainChernSimons[kk][VillainField[a, n - b], phi] - kk Pi HigherCup[1][b, n] -
            VillainChernSimons[kk][aa, phi] -
            (VillainFramedWilsonLoop[kk b][aa] + (kk / 2) HigherCup[1][a, Coboundary[b]] - Cup[phi, Coboundary[b]]),
          3
        ],
        CochainZeroQ[
          w[VillainGaugeTransform[aa, lam]] - w[aa] -
            ((1 / 2) Coboundary[Cup[lam, b] + Cup[b, lam]] -
              (1 / 2) (Cup[lam, Coboundary[b]] + Cup[Coboundary[b], lam])),
          3
        ],
        CochainZeroQ[
          w[VillainLargeGaugeTransform[aa, m]] - w[aa] -
            (2 Pi Cup[b, m] - Pi Coboundary[HigherCup[1][b, m]] + Pi HigherCup[1][Coboundary[b], m]),
          3
        ]
      }
    ]
  ],
  {True, True, True, True},
  TestID -> "Villain-framed-Wilson-loop"
]

(* moving the curve, b -> b + dv with a -> a - (2 Pi / k) v, changes the sum
   of the Lagrangian and the loop by - (Pi / k) sum q(v, b) + 2 Pi sum v cup n
   (q the anomaly of large gauge transformations): the phase of the spin
   1 / (2 k).  sum q(v, 0) is 0 for one link and for four links around a
   point, 1 for the two links that meet at a corner (a twist), and
   sum q(v, b) is 2 for the four links around a straight tube b (linking
   number 1).  At odd level the loop of charge k is the fermion, and its
   value is the Grassmann sign of its world line *)

VerificationTest[
  With[{dims = {3, 3, 3}, q = ChernSimonsLargeGaugeAnomaly},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        tube = THooftFluxCochain[{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, dims],
        zero = PeriodicCochain[2, dims, <||>],
        phi = PeriodicCochain[0, dims, <||>],
        one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
        two = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1|>],
        around = PeriodicCochain[1, dims,
          <|{{2, 2, 0}, {3}} -> 1, {{0, 2, 0}, {3}} -> 1, {{2, 0, 0}, {3}} -> 1, {{0, 0, 0}, {3}} -> 1|>
        ]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              aa = VillainField[a, n],
              moved = field[2, Function[{y, s}, CochainValue[n - tube, y, s]]]
            },
            {
              {
                CochainIntegrate[q[one, zero], dims], CochainIntegrate[q[two, zero], dims],
                CochainIntegrate[q[around, zero], dims], CochainIntegrate[q[around, tube], dims]
              },
              {CochainIntegrate[Cup[around, tube], dims], CochainIntegrate[Cup[tube, around], dims]},
              {CochainIntegrate[q[m2, tube], dims], CochainIntegrate[Cup[m2, n], dims]},
              Table[
                Expand[
                  CochainIntegrate[
                    VillainChernSimons[k][VillainField[a - (2 Pi / k) m2, n], phi] +
                      VillainFramedWilsonLoop[tube + Coboundary[m2]][VillainField[a - (2 Pi / k) m2, n]] -
                      VillainChernSimons[k][aa, phi] - VillainFramedWilsonLoop[tube][aa],
                    dims
                  ]
                ],
                {k, 1, 3}
              ],
              GuWenGrassmannSign[dims][n] GuWenGrassmannSign[dims][moved] *
                  (-1)^CochainIntegrate[HigherCup[1][tube, n], dims] === GuWenGrassmannSign[dims][tube],
              {
                GuWenGrassmannSign[dims][Coboundary[one]], GuWenGrassmannSign[dims][Coboundary[two]],
                GuWenGrassmannSign[dims][Coboundary[around]]
              },
              Table[
                TopologicalSpin[ChernSimonsAnyons[k], {c}] ===
                  Mod[c^2 CochainIntegrate[q[two, zero], dims] / (2 k), 1],
                {k, 1, 4}, {c, 0, k - 1}
              ]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {0, 1, 0, 2},
    {1, 1},
    {2, 15},
    {28 Pi, 29 Pi, 88 Pi / 3},
    True,
    {1, -1, 1},
    {{True}, {True, True}, {True, True, True}, {True, True, True, True}}
  },
  TestID -> "Villain-framed-Wilson-loop-spin"
]

(* ---------------------------------------------------------------------- *)
(* a flat Villain field as a Cech-de Rham cocycle (the form of the lattice *)
(* Deligne-Beilinson cohomology of arXiv:2601.15939)                       *)
(* ---------------------------------------------------------------------- *)

(* the cover of the three-torus by the unit cubes: A_p = a / 2 Pi - m_p with
   d m_p = n on the cube p, A_q - A_p = d Lambda_pq, and
   Lambda_qr - Lambda_pr + Lambda_pq = - N_pqr.  The Chern numbers of the
   Cech cocycle N are the fluxes of n, and the coboundary of A_p is the
   curvature over 2 Pi *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              aa = VillainField[a, n],
              m = VillainPatchPrimitive[n, dims]
            },
            With[{
                conn = CechDeRhamConnection[aa, dims],
                lam = CechDeRhamTransition[aa, dims],
                nn = CechDeRhamChern[aa, dims]
              },
              {
                CechDeRhamCocycleQ[aa, dims],
                CechDeRhamChernNumbers[aa, dims],
                THooftFlux[n, dims],
                CechDeRhamChernNumbers[VillainLargeGaugeTransform[aa, e0], dims],
                {m[{0, 0, 0}, {1, 0, 0}, 2], m[{0, 0, 0}, {1, 1, 0}, 3], m[{2, 2, 2}, {0, 0, 2}, 3]},
                {lam[{0, 0, 0}, {1, 0, 0}, {1, 1, 0}], lam[{0, 0, 0}, {0, 1, 0}, {1, 1, 1}]},
                {nn[{0, 0, 0}, {1, 0, 0}, {1, 1, 0}], nn[{2, 2, 2}, {0, 2, 2}, {0, 0, 2}],
                  nn[{0, 0, 0}, {0, 1, 0}, {1, 1, 0}]},
                AllTrue[{{1, 2, 3}, {1, 3, 2}, {2, 3, 1}},
                  Function[pl,
                    AllTrue[{0, 1},
                      Function[t,
                        With[{
                            p = {2, 1, 0}, mu = pl[[1]], nu = pl[[2]],
                            x = Mod[{2, 1, 0} + t UnitVector[3, pl[[3]]], dims]
                          },
                          Expand[
                              conn[p, Mod[x + UnitVector[3, mu], dims], nu] - conn[p, x, nu] -
                                conn[p, Mod[x + UnitVector[3, nu], dims], mu] + conn[p, x, mu]
                            ] ===
                            Expand[CochainValue[VillainCurvature[aa], x, {mu, nu}] / (2 Pi)]
                        ]
                      ]
                    ]
                  ]
                ],
                {m[{0, 0, 0}, {2, 0, 0}, 2], lam[{0, 0, 0}, {1, 0, 0}, {0, 0, 0}],
                  nn[{0, 0, 0}, {1, 0, 0}, {2, 0, 0}]}
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    {True, True, True},
    {{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}},
    {{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}},
    {{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}},
    {-1, 0, 4},
    {-1, 3},
    {1, 1, 0},
    True,
    {$Failed, $Failed, $Failed}
  },
  TestID -> "Villain-Cech-de-Rham-cocycle"
]

(* ---------------------------------------------------------------------- *)
(* the star product and its integral on the Cech-de Rham cocycle           *)
(* ---------------------------------------------------------------------- *)

(* the chain of the integral: 1 + 3 + 6 + 6 terms for every site, the last
   cube of a term is the cube based at the base point of its cell *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{cyc = CechDeRhamFundamentalCycle[dims]},
      {
        Map[Function[key, Length[Lookup[cyc, key]]], {3, 2, 1, 0}],
        Union[Flatten[Map[Function[key, Map[First, Lookup[cyc, key]]], {3, 2, 1, 0}]]],
        AllTrue[{3, 2, 1, 0},
          Function[key,
            AllTrue[Lookup[cyc, key],
              Function[term,
                Length[term[[3]]] === key && Length[term[[4]]] === 4 - key && Last[term[[4]]] === term[[2]] &&
                  DuplicateFreeQ[term[[4]]]
              ]
            ]
          ]
        ],
        Select[Lookup[cyc, 2], Function[term, term[[2]] === {1, 1, 1}]],
        Select[Lookup[cyc, 1], Function[term, term[[2]] === {1, 1, 1}]],
        Select[Lookup[cyc, 0], Function[term, term[[2]] === {1, 1, 1}]]
      }
    ]
  ],
  {
    {27, 81, 162, 162},
    {-1, 1},
    True,
    {
      {1, {1, 1, 1}, {2, 3}, {{0, 1, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {1, 3}, {{1, 0, 1}, {1, 1, 1}}},
      {1, {1, 1, 1}, {1, 2}, {{1, 1, 0}, {1, 1, 1}}}
    },
    {
      {1, {1, 1, 1}, {1}, {{1, 0, 0}, {1, 1, 0}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {1}, {{1, 0, 0}, {1, 0, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {2}, {{0, 1, 0}, {1, 1, 0}, {1, 1, 1}}},
      {1, {1, 1, 1}, {2}, {{0, 1, 0}, {0, 1, 1}, {1, 1, 1}}},
      {1, {1, 1, 1}, {3}, {{0, 0, 1}, {1, 0, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {3}, {{0, 0, 1}, {0, 1, 1}, {1, 1, 1}}}
    },
    {
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {}, {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {1, 1, 1}}},
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}}},
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 1, 1}}}
    }
  },
  TestID -> "Villain-Cech-de-Rham-cycle"
]

(* for the cocycles of two flat Villain fields the four contributions are
   the sum of a cup F_B / (2 Pi)^2, 0, minus the sum of n cup b / (2 Pi), 0:
   the integral of the star product is the sum of the connection of
   DeligneProduct over 2 Pi, and for the square it is the sum of the
   Chern-Simons Lagrangian at level 2 over 2 Pi.  The two orders differ by
   cup_1 terms *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]],
          b = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (y[[1]] + 1), 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{aa = VillainField[a, n], bb = VillainField[b, n2]},
            With[{
                self = CechDeRhamStarIntegral[aa, aa, dims],
                pair = CechDeRhamStarIntegral[aa, bb, dims],
                swap = CechDeRhamStarIntegral[bb, aa, dims]
              },
              {
                Expand[self - {20 / (2 Pi) + 20 / (2 Pi)^2, 0, 3 / (2 Pi), 0}],
                Expand[pair - {3 / (2 Pi) + 33 / (2 Pi)^2, 0, 10 / (2 Pi), 0}],
                Expand[swap - {10 / (2 Pi) - 33 / (2 Pi)^2, 0, -8 / (2 Pi), 0}],
                Expand[
                  pair - {
                      CochainIntegrate[Cup[a, VillainCurvature[bb]], dims] / (2 Pi)^2, 0,
                      -CochainIntegrate[Cup[n, b], dims] / (2 Pi), 0
                    }
                ],
                Expand[Total[pair] - CochainIntegrate[VillainConnection[DeligneProduct[aa, bb]], dims] / (2 Pi)],
                Expand[
                  Total[self] -
                    CochainIntegrate[VillainChernSimons[2][aa, PeriodicCochain[0, dims, <||>]], dims] / (2 Pi)
                ],
                Expand[
                  Total[pair] - Total[swap] +
                    CochainIntegrate[HigherCup[1][VillainCurvature[aa], VillainCurvature[bb]], dims] / (2 Pi)^2
                ],
                CochainIntegrate[HigherCup[1][n, n2], dims]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, 0, 0, 1, 1},
  TestID -> "Villain-Cech-de-Rham-star"
]

(* the integral is defined modulo 1: a gauge transformation of the cocycle
   with xi alone moves the value between the four contributions and leaves
   the total; with mm the total changes by an integer.  The large gauge
   transformation of the Villain field changes the integral of the square
   by minus the sum of q(m, n), here the odd number 17: half of the
   integral is not defined modulo 1 *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims],
        xi = Function[{p, x},
          With[{r = Mod[x - p, dims]},
            (Mod[2 p[[1]] + p[[2]] p[[3]] + 3 r[[1]] + r[[2]] (1 + p[[3]]) + 2 r[[3]] p[[1]], 7] - 3) / 5
          ]
        ],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ],
        none = Function[{p, q}, 0]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]],
          b = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (y[[1]] + 1), 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              aa = VillainField[a, n],
              big = VillainField[
                field[1, Function[{y, s}, CochainValue[a + 2 Pi m2, y, s]]],
                field[2, Function[{y, s}, CochainValue[n + Coboundary[m2], y, s]]]
              ]
            },
            With[{
                t1 = CechDeRhamTriple[aa, dims],
                t2 = CechDeRhamTriple[VillainField[b, n2], dims]
              },
              With[{
                  x1 = CechDeRhamGaugeTransform[t1, xi, none, dims],
                  g1 = CechDeRhamGaugeTransform[t1, xi, mm, dims],
                  g2 = CechDeRhamGaugeTransform[t2, xi, mm, dims]
                },
                With[{
                    s11 = CechDeRhamStarIntegral[t1, t1, dims],
                    s12 = CechDeRhamStarIntegral[t1, t2, dims],
                    sxx = CechDeRhamStarIntegral[x1, x1, dims],
                    sgg = CechDeRhamStarIntegral[g1, g1, dims],
                    sg2 = CechDeRhamStarIntegral[g1, t2, dims],
                    s1g = CechDeRhamStarIntegral[t1, g2, dims]
                  },
                  {
                    Expand[
                      sxx - {46 / 5 + (234 / 5) / (2 Pi) + 20 / (2 Pi)^2, -46 / 5 - (134 / 5) / (2 Pi),
                          16 / 5 + 3 / (2 Pi), -16 / 5}
                    ],
                    Expand[
                      sgg - {46 / 5 + (234 / 5) / (2 Pi) + 20 / (2 Pi)^2, -91 / 5 - (109 / 5) / (2 Pi),
                          -2 / (2 Pi), 15}
                    ],
                    Expand[
                      sg2 - {-1 / 5 - (8 / 5) / (2 Pi) + 33 / (2 Pi)^2, 16 / 5 + (28 / 5) / (2 Pi), 9 / (2 Pi), 0}
                    ],
                    Expand[s1g - {3 / (2 Pi) + 33 / (2 Pi)^2, 0, 16 / 5 + 10 / (2 Pi), 59 / 5}],
                    Expand[{Total[sxx], Total[sgg]} - Total[s11]],
                    Expand[{Total[sg2], Total[s1g]} - Total[s12]],
                    Expand[Total[CechDeRhamStarIntegral[big, big, dims]] - Total[s11]],
                    CochainIntegrate[ChernSimonsLargeGaugeAnomaly[m2, n], dims]
                  }
                ]
              ]
            ]
          ]
        ]
      ]
    ]
  ],
  {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 6}, {3, 15}, -17, 17},
  TestID -> "Villain-Cech-de-Rham-star-gauge"
]

(* the anomaly on the Cech side: the integral of a square changes by minus
   the pairing of m cup N + N cup m + dm cup m (Cech cup product) with the
   sites of the chain.  The large gauge transformation of the Villain field
   by the lattice 1-cochain m2 is a gauge transformation of the cocycle, and
   for it the pairing is the sum of q(m2, n) = 17 *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        xi = Function[{p, x},
          With[{r = Mod[x - p, dims]},
            (Mod[2 p[[1]] + p[[2]] p[[3]] + 3 r[[1]] + r[[2]] (1 + p[[3]]) + 2 r[[3]] p[[1]], 7] - 3) / 5
          ]
        ],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ],
        cyc = CechDeRhamFundamentalCycle[dims]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              t1 = CechDeRhamTriple[VillainField[a, n], dims],
              big = CechDeRhamTriple[
                VillainField[
                  field[1, Function[{y, s}, CochainValue[a + 2 Pi m2, y, s]]],
                  field[2, Function[{y, s}, CochainValue[n + Coboundary[m2], y, s]]]
                ],
                dims
              ],
              lg = CechDeRhamLargeGauge[m2, dims]
            },
            With[{
                g1 = CechDeRhamGaugeTransform[t1, xi, mm, dims],
                moved = CechDeRhamGaugeTransform[t1, lg[[1]], lg[[2]], dims]
              },
              {
                CechDeRhamAnomaly[mm, t1[[3]], dims],
                Expand[Total[CechDeRhamStarIntegral[g1, g1, dims]] - Total[CechDeRhamStarIntegral[t1, t1, dims]]],
                CechDeRhamAnomaly[lg[[2]], t1[[3]], dims],
                CochainIntegrate[ChernSimonsLargeGaugeAnomaly[m2, n], dims],
                AllTrue[Lookup[cyc, 3],
                  Function[term,
                    AllTrue[Tuples[{0, 1}, 3],
                      Function[r,
                        AllTrue[Select[{1, 2, 3}, Function[dir, r[[dir]] === 0]],
                          Function[dir,
                            With[{p = term[[2]], y = Mod[term[[2]] + r, dims]},
                              Expand[moved[[1]][p, y, dir] - big[[1]][p, y, dir]] === 0
                            ]
                          ]
                        ]
                      ]
                    ]
                  ]
                ],
                AllTrue[Lookup[cyc, 2],
                  Function[term,
                    moved[[2]][term[[4, 1]], term[[4, 2]], term[[2]]] === big[[2]][term[[4, 1]], term[[4, 2]], term[[2]]]
                  ]
                ],
                AllTrue[Lookup[cyc, 0],
                  Function[term,
                    moved[[3]][term[[4, 1]], term[[4, 2]], term[[4, 3]]] ===
                        big[[3]][term[[4, 1]], term[[4, 2]], term[[4, 3]]] &&
                      moved[[2]][term[[4, 3]], term[[4, 4]], term[[2]]] ===
                        big[[2]][term[[4, 3]], term[[4, 4]], term[[2]]]
                  ]
                ]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {-6, 6, 17, 17, True, True, True},
  TestID -> "Villain-Cech-de-Rham-anomaly"
]

(* the sites of the chain are the tetrahedra of the triangulation of the
   dual lattice with six tetrahedra in a dual cube, a closed 3-manifold.  On
   its cocycles there is a sign that extends SpinStructureSign: it changes by
   (-1)^(the anomaly) under the coboundary of a function on the edges, and
   it is a quadratic refinement of the cup-1 pairing of Steenrod *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims],
        one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ],
        tets = Lookup[CechDeRhamFundamentalCycle[dims], 0],
        down = Function[{x, mus}, Mod[x - Total[Map[Function[dir, UnitVector[3, dir]], mus]], dims]]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          lg = CechDeRhamLargeGauge[one, dims][[2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              n3 = field[2, Function[{y, s}, CochainValue[n + Coboundary[m2], y, s]]],
              nna = CechDeRhamTriple[VillainField[0, n], dims][[3]],
              nnb = CechDeRhamTriple[VillainField[0, n2], dims][[3]],
              odd = Function[{p, q}, mm[p, q] + lg[p, q]]
            },
            With[{
                z = CechDeRhamSpinStructureSign[dims, {1, 1, 1}],
                z2 = CechDeRhamSpinStructureSign[dims, {-1, 1, -1}],
                nnc = CechDeRhamTriple[VillainField[0, n3], dims][[3]]
              },
              {
                Sort[Map[Function[term, {term[[1]], term[[4]]}], tets]] ===
                  Sort[
                    Flatten[
                      Table[
                        {Signature[perm], {down[site, perm], down[site, Rest[perm]], down[site, {Last[perm]}], site}},
                        {site, Tuples[{0, 1, 2}, 3]}, {perm, Permutations[{1, 2, 3}]}
                      ],
                      1
                    ]
                  ],
                With[{faces = Flatten[Map[Function[term, Subsets[term[[4]], {3}]], tets], 1]},
                  {Length[Union[faces]], Union[Values[Counts[faces]]]}
                ],
                With[{va = z[nna], vc = z[nnc], wa = z2[nna]},
                  {
                    {va, vc, z[nnb], z[Function[{p, q, r}, nna[p, q, r] + nnb[p, q, r]]]},
                    {wa, z2[nnb]},
                    {
                      va === SpinStructureSign[dims, {1, 1, 1}][n],
                      vc === SpinStructureSign[dims, {1, 1, 1}][n3],
                      wa === SpinStructureSign[dims, {-1, 1, -1}][n]
                    }
                  }
                ],
                {CechDeRhamAnomaly[mm, nna, dims], CechDeRhamAnomaly[odd, nna, dims]},
                {
                  z[Function[{p, q, r}, nna[p, q, r] + mm[q, r] - mm[p, r] + mm[p, q]]],
                  z[Function[{p, q, r}, nna[p, q, r] + odd[q, r] - odd[p, r] + odd[p, q]]]
                },
                {
                  CechDeRhamCupOnePairing[nna, nnb, dims],
                  Mod[CochainIntegrate[HigherCup[1][n, n2], dims], 2]
                },
                z[Function[{p, q, r}, nna[p, q, r] + Boole[{p, q, r} === {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}]]]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    True,
    {324, {2}},
    {{-1, 1, 1, 1}, {-1, -1}, {True, True, True}},
    {-6, -7},
    {-1, 1},
    {1, 1},
    $Failed
  },
  TestID -> "Villain-Cech-de-Rham-spin-structure"
]

(* the Grassmann integral of Gu and Wen on the triangulation: it changes by
   the anomaly and by the sum of m over all edges (the chain of the second
   Stiefel-Whitney class); the triangles {p, p + e_mu, p + e_1 + e_2 + e_3}
   have that chain as their boundary, and with them and the boundary
   conditions the integral is the sign of the spin structure *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims],
        one = PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ],
        edge = Function[{p, q},
          Boole[{p, q} === {{0, 0, 0}, {1, 0, 0}}] - Boole[{q, p} === {{0, 0, 0}, {1, 0, 0}}]
        ],
        tets = Map[Function[term, term[[4]]], Lookup[CechDeRhamFundamentalCycle[dims], 0]],
        sg = CechDeRhamGrassmannSign[dims]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          m2 = field[1, Function[{y, s}, Mod[s[[1]] y[[1]] + y[[2]] y[[3]] + 2 s[[1]] y[[3]] + y[[1]] + s[[1]], 2]]],
          lg = CechDeRhamLargeGauge[one, dims][[2]],
          edges = Union[Flatten[Map[Function[t, Subsets[t, {2}]], tets], 1]],
          chain = Flatten[
            Map[
              Function[p, Map[Function[dir, {p, Mod[p + UnitVector[3, dir], dims], Mod[p + {1, 1, 1}, dims]}], {1, 2, 3}]],
              Tuples[{0, 1, 2}, 3]
            ],
            1
          ]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              n3 = field[2, Function[{y, s}, CochainValue[n + Coboundary[m2], y, s]]],
              nna = CechDeRhamTriple[VillainField[0, n], dims][[3]],
              nnb = CechDeRhamTriple[VillainField[0, n2], dims][[3]],
              odd = Function[{p, q}, mm[p, q] + lg[p, q]],
              shift = Function[{coc, gau}, Function[{p, q, r}, coc[p, q, r] + gau[q, r] - gau[p, r] + gau[p, q]]]
            },
            With[{nnc = CechDeRhamTriple[VillainField[0, n3], dims][[3]], va = sg[nna]},
              {
                {va, sg[nnc], sg[nnb]},
                Map[
                  Function[m,
                    {
                      Mod[Total[Map[Function[e, m[e[[1]], e[[2]]]], edges]], 2],
                      CechDeRhamAnomaly[m, nna, dims],
                      sg[shift[nna, m]]
                    }
                  ],
                  {mm, odd, edge}
                ],
                AllTrue[edges,
                  Function[e, OddQ[Count[Flatten[Map[Function[f, Subsets[f, {2}]], chain], 1], e]]]
                ],
                Map[
                  Function[signs,
                    Map[
                      Function[u, CechDeRhamGrassmannSign[dims, SpinStructureHolonomy[signs]][u]],
                      {nna, nnc, nnb, Function[{p, q, r}, nna[p, q, r] + nnb[p, q, r]]}
                    ]
                  ],
                  {{1, 1, 1}, {-1, 1, -1}}
                ],
                CechDeRhamGrassmannSign[dims, SpinStructureHolonomy[{1, 1, 1}]][shift[nna, odd]] ===
                  CechDeRhamSpinStructureSign[dims, {1, 1, 1}][shift[nna, odd]],
                Map[
                  Function[z,
                    CechDeRhamGrassmannSign[dims, {1, 1, 1}][CechDeRhamChern[VillainField[0, THooftFluxCochain[z, dims]], dims]]
                  ],
                  {{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 0}, {-1, 0, 0}}, {{0, 0, 0}, {0, 0, 1}, {0, -1, 0}}}
                ],
                sg[Function[{p, q, r}, nna[p, q, r] + Boole[{p, q, r} === {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}]]]
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    {-1, 1, 1},
    {{0, -6, -1}, {0, -7, 1}, {1, 0, 1}},
    True,
    {{-1, 1, 1, 1}, {-1, 1, -1, -1}},
    True,
    {-1, -1, -1},
    $Failed
  },
  TestID -> "Villain-Cech-de-Rham-Grassmann"
]

(* ---------------------------------------------------------------------- *)
(* the formulas of arXiv:2601.15939, taken literally                       *)
(* ---------------------------------------------------------------------- *)

(* the lattice DB cycle of that paper, eqs. (7.36)-(7.43), with the part on
   the sites taken with the sign that satisfies the cycle condition.  Its
   tetrahedra triangulate the dual cubes (a closed 3-manifold), with four
   tetrahedra around the body diagonal from x_(+--) to x_(-++); none of them
   is a tetrahedron of CechDeRhamFundamentalCycle *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{cyc = LatticeDBCycle[dims], own = CechDeRhamFundamentalCycle[dims]},
      With[{
          tets = Map[Function[term, Sort[term[[4]]]], Lookup[cyc, 0]],
          kuhn = Map[Function[term, Sort[term[[4]]]], Lookup[own, 0]],
          here = Select[Lookup[cyc, 0], Function[term, term[[2]] === {1, 1, 1}]]
        },
        {
          Map[Function[key, Length[Lookup[cyc, key]]], {3, 2, 1, 0}],
          Select[Lookup[cyc, 2], Function[term, term[[2]] === {1, 1, 1}]],
          here,
          With[{faces = Flatten[Map[Function[t, Subsets[t, {3}]], tets], 1]},
            {Length[Union[tets]], Length[Union[faces]], Union[Values[Counts[faces]]]}
          ],
          Length[Intersection[tets, kuhn]],
          Length[Select[here, Function[term, SubsetQ[term[[4]], {{1, 0, 0}, {0, 1, 1}}]]]]
        }
      ]
    ]
  ],
  {
    {27, 81, 162, 162},
    {
      {-1, {1, 1, 1}, {2, 3}, {{1, 1, 1}, {0, 1, 1}}},
      {-1, {1, 1, 1}, {1, 3}, {{1, 0, 1}, {1, 1, 1}}},
      {-1, {1, 1, 1}, {1, 2}, {{1, 1, 1}, {1, 1, 0}}}
    },
    {
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 1, 1}, {1, 1, 0}, {0, 1, 0}}},
      {-1, {1, 1, 1}, {}, {{1, 1, 1}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1}}},
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 1}}},
      {-1, {1, 1, 1}, {}, {{1, 1, 1}, {0, 1, 1}, {0, 0, 1}, {1, 0, 0}}},
      {1, {1, 1, 1}, {}, {{0, 0, 0}, {0, 0, 1}, {1, 0, 0}, {0, 1, 1}}},
      {-1, {1, 1, 1}, {}, {{1, 1, 1}, {1, 1, 0}, {0, 1, 1}, {1, 0, 0}}}
    },
    {162, 324, {2}},
    0,
    4
  },
  TestID -> "Villain-lattice-DB-cycle"
]

(* the integral computed as in that paper (its cycle, the patches sorted by
   a total order) agrees with CechDeRhamStarIntegral modulo 1.  It does not
   change under a gauge transformation with xi alone; with the part on the
   sites as printed in eq. (7.43) it would change (here by -6/5).  Under a
   gauge transformation with mm the integral of the square changes by an
   integer *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims],
        xi = Function[{p, x},
          With[{r = Mod[x - p, dims]},
            (Mod[2 p[[1]] + p[[2]] p[[3]] + 3 r[[1]] + r[[2]] (1 + p[[3]]) + 2 r[[3]] p[[1]], 7] - 3) / 5
          ]
        ],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ],
        none = Function[{p, q}, 0]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]],
          b = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (y[[1]] + 1), 5] - 2]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{
              t1 = CechDeRhamTriple[VillainField[a, n], dims],
              t2 = CechDeRhamTriple[VillainField[b, n2], dims]
            },
            With[{
                x1 = CechDeRhamGaugeTransform[t1, xi, none, dims],
                x2 = CechDeRhamGaugeTransform[t2, xi, none, dims],
                g1 = CechDeRhamGaugeTransform[t1, xi, mm, dims]
              },
              With[{
                  l12 = LatticeDBStarIntegral[t1, t2, dims],
                  lxx = LatticeDBStarIntegral[x1, x2, dims]
                },
                {
                  Expand[l12 - {3 / (2 Pi) + 33 / (2 Pi)^2, 0, -3 + 10 / (2 Pi), 2}],
                  Expand[Total[l12] - Total[CechDeRhamStarIntegral[t1, t2, dims]]],
                  Expand[Total[lxx] - Total[l12]],
                  Expand[(Total[lxx] - 2 lxx[[4]]) - (Total[l12] - 2 l12[[4]])],
                  Expand[
                    Total[LatticeDBStarIntegral[g1, g1, dims]] - Total[LatticeDBStarIntegral[t1, t1, dims]]
                  ]
                }
              ]
            ]
          ]
        ]
      ]
    ]
  ],
  {{0, 0, 0, 0}, -1, 0, -6 / 5, -7},
  TestID -> "Villain-lattice-DB-star"
]

(* the half-integer integral, eq. (7.53) of that paper: half of the two
   orders of the star integral plus the cup-1 pairing.  It changes by
   integers under gauge transformations (half of the two orders alone
   changes by 3/2).  In the Villain form it is the star integral in one
   order minus half of the cup-1 product of the curvatures, and against the
   dual of a curve it is the framed Wilson loop of arXiv:2303.06160 *)

VerificationTest[
  With[{dims = {3, 3, 3}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ],
        flux = THooftFluxCochain[{{0, 1, -2}, {-1, 0, 3}, {2, -3, 0}}, dims],
        n2 = THooftFluxCochain[{{0, 2, 0}, {-2, 0, -1}, {0, 1, 0}}, dims],
        tube = THooftFluxCochain[{{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}, dims],
        zero = PeriodicCochain[1, dims, <||>],
        xi = Function[{p, x},
          With[{r = Mod[x - p, dims]},
            (Mod[2 p[[1]] + p[[2]] p[[3]] + 3 r[[1]] + r[[2]] (1 + p[[3]]) + 2 r[[3]] p[[1]], 7] - 3) / 5
          ]
        ],
        mm = Function[{p, q},
          With[{
              w = Mod[q - p, dims, -1] . {1, 2, 4},
              g = Function[c, Mod[c[[1]] + 2 c[[2]] c[[3]] + c[[3]] + c[[1]] c[[2]], 3]]
            },
            If[w === 0, 0, Sign[w] (Mod[g[p] + g[q] + Abs[w], 3] - 1)]
          ]
        ]
      },
      With[{
          e0 = field[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]] + y[[3]]), 3] - 1]],
          a = field[1, Function[{y, s}, Mod[2 y[[1]] + y[[2]] y[[3]] + s[[1]] y[[2]] + s[[1]], 5] - 2]],
          b = field[1, Function[{y, s}, Mod[y[[1]] y[[2]] + 2 y[[3]] + s[[1]] (y[[1]] + 1), 5] - 2]],
          opposite = field[2, Function[{y, s}, -CochainValue[tube, y, s]]]
        },
        With[{
            n = field[2, Function[{y, s}, CochainValue[flux + Coboundary[e0], y, s]]]
          },
          With[{aa = VillainField[a, n], bb = VillainField[b, n2]},
            With[{
                t1 = CechDeRhamTriple[aa, dims],
                t2 = CechDeRhamTriple[bb, dims],
                dual = CechDeRhamTriple[VillainField[zero, opposite], dims],
                both = Function[{u, v},
                  Total[CechDeRhamStarIntegral[u, v, dims]] + Total[CechDeRhamStarIntegral[v, u, dims]]
                ]
              },
              With[{
                  g1 = CechDeRhamGaugeTransform[t1, xi, mm, dims],
                  g2 = CechDeRhamGaugeTransform[t2, xi, mm, dims],
                  h12 = CechDeRhamHalfIntegral[t1, t2, dims]
                },
                {
                  Expand[h12 - (1 / 2 + (15 / 2) / (2 Pi))],
                  Expand[{CechDeRhamHalfIntegral[g1, t2, dims], CechDeRhamHalfIntegral[t1, g2, dims]} - h12],
                  Expand[(both[g1, t2] - both[t1, t2]) / 2],
                  Expand[
                    h12 - (
                        Total[CechDeRhamStarIntegral[t2, t1, dims]] -
                          CochainIntegrate[HigherCup[1][VillainCurvature[aa], VillainCurvature[bb]], dims] /
                            (2 (2 Pi)^2)
                      )
                  ],
                  Expand[
                    CechDeRhamHalfIntegral[t1, dual, dims] -
                      CochainIntegrate[VillainFramedWilsonLoop[tube][aa], dims] / (2 Pi)
                  ],
                  Expand[CechDeRhamHalfIntegral[t1, t1, dims] - Total[CechDeRhamStarIntegral[t1, t1, dims]]]
                }
              ]
            ]
          ]
        ]
      ]
    ]
  ],
  {0, {1, 3}, 3 / 2, 1, 0, 0},
  TestID -> "Villain-Cech-de-Rham-half-integral"
]

(* ---------------------------------------------------------------------- *)
(* compact U(1) link variables                                             *)
(* ---------------------------------------------------------------------- *)

(* the Villain field of a link configuration: a uniform flux with small
   fluctuations is admissible, so its flux is closed; the fluxes are minus
   the Chern numbers, also after the descent to a Cech cocycle.  A gauge
   transformation of the links is a gauge transformation and a large gauge
   transformation of the Villain field.  A rough configuration has
   monopoles, of total charge 0 *)

VerificationTest[
  With[{dims = {3, 3, 3}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          noise = field[1,
            Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
          ],
          lam = field[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]],
          rough = field[1,
            Function[{y, s}, 2 Pi Mod[y[[1]] + 3 y[[2]] y[[3]] + 2 s[[1]] y[[1]] + s[[1]]^2 y[[2]], 5] / 5]
          ]
        },
        With[{theta = UniformFluxLinks[zz, dims] + noise},
          With[{
              aa = VillainFromLinks[theta, dims],
              bb = VillainFromLinks[theta + Coboundary[lam], dims],
              rr = VillainFromLinks[rough, dims]
            },
            With[{
                m = field[1,
                  Function[{y, s},
                    Expand[
                      CochainValue[VillainConnection[bb] - VillainConnection[aa] - Coboundary[lam], y, s] / (2 Pi)
                    ]
                  ]
                ],
                mono = VillainMonopoles[rr, dims]
              },
              {
                VillainAdmissibleQ[aa, dims],
                VillainMonopoles[aa, dims],
                THooftFlux[VillainFlux[aa], dims] === -zz,
                CechDeRhamChernNumbers[aa, dims] === -zz,
                AllTrue[LCells[dims, 2],
                  Function[c,
                    Expand[CochainValue[VillainCurvature[bb] - VillainCurvature[aa], c[[1]], c[[2]]]] === 0
                  ]
                ],
                AllTrue[LCells[dims, 1], Function[c, IntegerQ[CochainValue[m, c[[1]], c[[2]]]]]],
                Length[Select[LCells[dims, 1], Function[c, CochainValue[m, c[[1]], c[[2]]] =!= 0]]],
                AllTrue[LCells[dims, 2],
                  Function[c,
                    CochainValue[VillainFlux[bb] - VillainFlux[aa] - Coboundary[m], c[[1]], c[[2]]] === 0
                  ]
                ],
                {VillainAdmissibleQ[rr, dims], Length[mono], Total[Map[Last, mono]], Take[mono, 3]}
              }
            ]
          ]
        ]
      ]
    ]
  ],
  {
    True,
    {},
    True,
    True,
    True,
    True,
    64,
    True,
    {False, 12, 0, {{{0, 0, 0}, {1, 2, 3}} -> -1, {{0, 0, 2}, {1, 2, 3}} -> -1, {{0, 1, 1}, {1, 2, 3}} -> 1}}
  },
  TestID -> "Villain-from-links"
]

(* four dimensions: for an admissible link configuration the topological
   charge, the sum of F cup F / (8 Pi^2), is an integer, half of the sum of
   n cup n, and the Pfaffian of the Chern numbers *)

VerificationTest[
  With[{dims = {3, 3, 3, 3}, zz = {{0, 1, 1, 0}, {-1, 0, 0, 1}, {-1, 0, 0, -1}, {0, -1, 1, 0}}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          noise = field[1,
            Function[{y, s},
              2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]) + y[[4]], 7] - 3) / 252
            ]
          ],
          lam = field[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]] + y[[4]] y[[1]], 11] / 3]]
        },
        With[{aa = VillainFromLinks[UniformFluxLinks[zz, dims] + noise + Coboundary[lam], dims]},
          {
            VillainAdmissibleQ[aa, dims],
            VillainMonopoles[aa, dims],
            Expand[CochainIntegrate[VillainThetaTerm[1][aa], dims]],
            CochainIntegrate[Cup[VillainFlux[aa], VillainFlux[aa]], dims] / 2,
            zz[[1, 2]] zz[[3, 4]] - zz[[1, 3]] zz[[2, 4]] + zz[[1, 4]] zz[[2, 3]],
            THooftFlux[VillainFlux[aa], dims] === -zz
          }
        ]
      ]
    ]
  ],
  {True, {}, -2, -2, -2, True},
  TestID -> "Villain-links-topological-charge"
]

(* three dimensions: the phase of the Chern-Simons weight of an admissible
   link configuration, with the sign of the spin structure at odd level, is
   invariant under gauge transformations of the links (here the sign changes
   from -1 to 1, and the phases at levels 1 and 3 would change by 1/2 without
   it) and under the Z_k 1-form symmetry.  With monopoles there is no value *)

VerificationTest[
  With[{dims = {3, 3, 3}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
    With[{
        field = Function[{p, f},
          PeriodicCochain[p, dims,
            Association[Map[Function[c, {c[[1]], c[[2]]} -> f[c[[1]], c[[2]]]], LCells[dims, p]]]
          ]
        ]
      },
      With[{
          noise = field[1,
            Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
          ],
          lam = field[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]],
          rough = field[1,
            Function[{y, s}, 2 Pi Mod[y[[1]] + 3 y[[2]] y[[3]] + 2 s[[1]] y[[1]] + s[[1]]^2 y[[2]], 5] / 5]
          ],
          wall = field[1, Function[{y, s}, Boole[s === {2} && y[[2]] === 0]]]
        },
        With[{theta = UniformFluxLinks[zz, dims] + noise},
          With[{
              aa = VillainFromLinks[theta, dims],
              bb = VillainFromLinks[theta + Coboundary[lam], dims]
            },
            {
              Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][aa], {k, 1, 3}],
              Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][bb], {k, 1, 3}],
              Table[VillainChernSimonsPhase[k, dims, {-1, 1, -1}][aa], {k, 1, 3}],
              Table[VillainChernSimonsPhase[k, dims, {-1, 1, -1}][bb], {k, 1, 3}],
              {GuWenGrassmannSign[dims][VillainFlux[aa]], GuWenGrassmannSign[dims][VillainFlux[bb]]},
              VillainChernSimonsPhase[2, dims][bb],
              Table[
                VillainChernSimonsPhase[k, dims, {1, 1, 1}][VillainFromLinks[theta + (2 Pi / k) wall, dims]],
                {k, 2, 3}
              ],
              VillainChernSimonsPhase[2, dims][VillainFromLinks[rough, dims]]
            }
          ]
        ]
      ]
    ]
  ],
  {
    {2363 / 4704, 11 / 2352, 795 / 1568},
    {2363 / 4704, 11 / 2352, 795 / 1568},
    {11 / 4704, 11 / 2352, 11 / 1568},
    {11 / 4704, 11 / 2352, 11 / 1568},
    {-1, 1},
    11 / 2352,
    {11 / 2352, 795 / 1568},
    $Failed
  },
  TestID -> "Villain-links-Chern-Simons-phase"
]

(* the same on arrays (CochainArray): link angles given as an ArrayCochain give
   the Villain field as ArrayCochain, with the values of the field tabulated
   cell by cell; admissibility, monopoles and the phase of the Chern-Simons
   weight are computed on arrays.  The configurations of the tests above
   (expected values: reference/array_reference.py) *)

VerificationTest[
  With[{dims = {3, 3, 3}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
    With[{
        noise = Cochain[1,
          Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
        ],
        lam = Cochain[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]],
        rough = Cochain[1,
          Function[{y, s}, 2 Pi Mod[y[[1]] + 3 y[[2]] y[[3]] + 2 s[[1]] y[[1]] + s[[1]]^2 y[[2]], 5] / 5]
        ]
      },
      With[{
          theta = CochainArray[UniformFluxLinks[zz, dims] + noise, dims],
          coarse = CochainArray[rough, dims]
        },
        With[{
            aa = VillainFromLinks[theta, dims],
            (* the field tabulated cell by cell, from the same angles *)
            ac = VillainFromLinks[Cochain[1, Function[{x, s}, CochainValue[theta, x, s]]], dims],
            bb = VillainFromLinks[CochainArray[theta + Coboundary[lam], dims], dims],
            rr = VillainFromLinks[coarse, dims],
            rc = VillainFromLinks[Cochain[1, Function[{x, s}, CochainValue[coarse, x, s]]], dims]
          },
          {
            {Head[theta], Head[VillainConnection[aa]], Head[VillainFlux[aa]], Head[VillainConnection[ac]]},
            AllTrue[LCells[dims, 1],
              Function[c,
                CochainValue[VillainConnection[aa], c[[1]], c[[2]]] === CochainValue[VillainConnection[ac], c[[1]], c[[2]]]
              ]
            ],
            AllTrue[LCells[dims, 2],
              Function[c, CochainValue[VillainFlux[aa], c[[1]], c[[2]]] === CochainValue[VillainFlux[ac], c[[1]], c[[2]]]]
            ],
            {VillainAdmissibleQ[aa, dims], VillainMonopoles[aa, dims], THooftFlux[VillainFlux[aa], dims] === -zz},
            Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][aa], {k, 1, 3}],
            Table[VillainChernSimonsPhase[k, dims, {-1, 1, -1}][aa], {k, 1, 3}],
            Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][bb], {k, 1, 3}],
            {
              VillainAdmissibleQ[rr, dims],
              VillainMonopoles[rr, dims] === VillainMonopoles[rc, dims],
              Length[VillainMonopoles[rr, dims]],
              Take[VillainMonopoles[rr, dims], 3]
            },
            VillainChernSimonsPhase[2, dims][rr]
          }
        ]
      ]
    ]
  ],
  {
    {ArrayCochain, ArrayCochain, ArrayCochain, Cochain},
    True,
    True,
    {True, {}, True},
    {2363 / 4704, 11 / 2352, 795 / 1568},
    {11 / 4704, 11 / 2352, 11 / 1568},
    {2363 / 4704, 11 / 2352, 795 / 1568},
    {False, True, 12, {{{0, 0, 0}, {1, 2, 3}} -> -1, {{0, 0, 2}, {1, 2, 3}} -> -1, {{0, 1, 1}, {1, 2, 3}} -> 1}},
    $Failed
  },
  TestID -> "Villain-links-arrays"
]

(* larger lattices, on arrays.  Four dimensions, 6^4 sites: the topological
   charge of an admissible configuration is the Pfaffian of its Chern numbers;
   the largest plaquette angle is 19 Pi / 126.  Three dimensions, 6^3 sites:
   the phase of the Chern-Simons weight is invariant under a gauge
   transformation of the links, which changes the sign of the spin structure *)

VerificationTest[
  {
    With[{dims = {6, 6, 6, 6}, zz = {{0, 1, 1, 0}, {-1, 0, 0, 1}, {-1, 0, 0, -1}, {0, -1, 1, 0}}},
      With[{
          noise = Cochain[1,
            Function[{y, s},
              2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]) + y[[4]], 7] - 3) / 252
            ]
          ],
          lam = Cochain[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]] + y[[4]] y[[1]], 11] / 3]]
        },
        With[{aa = VillainFromLinks[CochainArray[UniformFluxLinks[zz, dims] + noise + Coboundary[lam], dims], dims]},
          {
            VillainAdmissibleQ[aa, dims],
            VillainMonopoles[aa, dims],
            Expand[CochainIntegrate[VillainThetaTerm[1][aa], dims]],
            CochainIntegrate[Cup[VillainFlux[aa], VillainFlux[aa]], dims] / 2,
            Max[Abs[Values[CochainArray[VillainCurvature[aa], dims][[3]]]]],
            THooftFlux[VillainFlux[aa], dims] === -zz
          }
        ]
      ]
    ],
    With[{dims = {6, 6, 6}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
      With[{
          noise = Cochain[1,
            Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
          ],
          lam = Cochain[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]]
        },
        With[{theta = CochainArray[UniformFluxLinks[zz, dims] + noise, dims]},
          With[{
              aa = VillainFromLinks[theta, dims],
              bb = VillainFromLinks[CochainArray[theta + Coboundary[lam], dims], dims]
            },
            {
              {VillainAdmissibleQ[aa, dims], VillainMonopoles[aa, dims]},
              Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][aa], {k, 1, 3}],
              Table[VillainChernSimonsPhase[k, dims, {1, 1, 1}][bb], {k, 1, 3}],
              {GuWenGrassmannSign[dims][VillainFlux[aa]], GuWenGrassmannSign[dims][VillainFlux[bb]]},
              VillainChernSimonsPhase[4, dims][aa]
            }
          ]
        ]
      ]
    ]
  },
  {
    {True, {}, -2, -2, 19 Pi / 126, True},
    {
      {True, {}},
      {21113 / 42336, 21113 / 21168, 7001 / 14112},
      {21113 / 42336, 21113 / 21168, 7001 / 14112},
      {-1, 1},
      10529 / 10584
    }
  },
  TestID -> "Villain-links-arrays-large"
]

(* observables of the link variables (expected values:
   reference/observables_reference.py).  The sum of the angles along a path:
   around a plaquette it is the coboundary, around a 1 x 2 rectangle the sum
   over its two plaquettes, and along a path of a pure gauge field the
   difference of the gauge function between the end points *)

VerificationTest[
  With[{a = Cochain[1, link], lam = Cochain[0, gauge]},
    {
      LinkPathAngle[a, {x1, x2}, {1, 2, -1, -2}] === CochainValue[Coboundary[a], {x1, x2}, {1, 2}],
      LinkPathAngle[a, {x1, x2, x3}, {3, 1, -3, -1}] === CochainValue[Coboundary[a], {x1, x2, x3}, {3, 1}],
      LinkPathAngle[a, {0, 0}, {1, 1, 2}],
      LinkPathAngle[a, {0, 0}, {-2}],
      LinkPathAngle[a, {x1, x2}, {}],
      LinkPathAngle[a, {x1, x2}, {1, 2, 2, -1, -2, -2}] ===
        CochainValue[Coboundary[a], {x1, x2}, {1, 2}] + CochainValue[Coboundary[a], {x1, x2 + 1}, {1, 2}],
      LinkPathAngle[a, {x1, x2}, {1, 2, -2, -1}],
      LinkPathAngle[Coboundary[lam], {0, 0}, {1, 2, 2, -1}],
      Head[LinkPathAngle[a, {0, 0}, {3}]]
    }
  ],
  {
    True,
    True,
    link[{0, 0}, {1}] + link[{1, 0}, {1}] + link[{2, 0}, {2}],
    -link[{0, -1}, {2}],
    0,
    True,
    0,
    gauge[{0, 2}, {}] - gauge[{0, 0}, {}],
    LinkPathAngle
  },
  TestID -> "Villain-link-path"
]

(* rectangular Wilson loops on arrays: the angles are the sums along the
   paths (also when a side is as long as the lattice or longer), the 1 x 1
   loops are the plaquette angles, the angles do not change under a gauge
   transformation of the links, and they differ from the sum of the curvature
   of the Villain field over the rectangle by multiples of 2 Pi.  With
   constant curvature the r x t loop in the (mu, nu) plane is
   Exp[2 Pi I r t z / (L_mu L_nu)] *)

VerificationTest[
  With[{dims = {3, 4, 5}, cube = {4, 4, 4}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
    With[{
        noise = Cochain[1,
          Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
        ],
        lam = Cochain[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]]
      },
      With[{
          theta = CochainArray[UniformFluxLinks[zz, dims] + noise + Coboundary[lam], dims],
          bare = CochainArray[UniformFluxLinks[zz, dims] + noise, dims],
          flat = UniformFluxLinks[zz, cube],
          around = Function[{mu, r, nu, t},
            Join[ConstantArray[mu, r], ConstantArray[nu, t], ConstantArray[-mu, r], ConstantArray[-nu, t]]
          ],
          points = Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        },
        With[{
            aa = VillainFromLinks[theta, dims],
            plaq = Lookup[CochainArray[Coboundary[theta], dims][[3]], Key[{1, 2}]]
          },
          {
            Map[
              Function[c,
                With[{w = WilsonLoopAngles[theta, {c[[1]], c[[2]]}, {c[[3]], c[[4]]}, dims]},
                  Dimensions[w] === dims &&
                    AllTrue[points,
                      Function[x, Extract[w, x + 1] === LinkPathAngle[theta, x, around[c[[1]], c[[2]], c[[3]], c[[4]]]]]
                    ]
                ]
              ],
              {{1, 1, 2, 1}, {1, 2, 3, 3}, {3, 2, 1, 2}, {2, 4, 3, 1}, {1, 4, 2, 2}}
            ],
            {
              WilsonLoopAngles[theta, {1, 1}, {2, 1}, dims] === plaq,
              WilsonLoopAngles[theta, {2, 1}, {1, 1}, dims] === -plaq,
              WilsonLoopAngles[theta, {1, 2}, {3, 3}, dims] === WilsonLoopAngles[bare, {1, 2}, {3, 3}, dims]
            },
            {
              WilsonLoopAngles[theta, {1, 2}, {3, 3}, dims][[2, 3, 4]] / (2 Pi),
              WilsonLoopAngles[theta, {1, 2}, {3, 3}, dims][[1, 1, 1]] / (2 Pi),
              WilsonLoopAngles[theta, {2, 4}, {3, 1}, dims][[2, 3, 4]] / (2 Pi)
            },
            {
              VillainAdmissibleQ[aa, dims],
              With[{f12 = Lookup[CochainArray[VillainCurvature[aa], dims][[3]], Key[{1, 2}]]},
                Union[
                  Flatten[
                    (WilsonLoopAngles[theta, {1, 2}, {2, 2}, dims] -
                        Total[Flatten[Table[RotateLeft[f12, {i, j, 0}], {i, 0, 1}, {j, 0, 1}], 1]]) / (2 Pi)
                  ]
                ]
              ]
            },
            {
              WilsonLoopAverage[flat, 2, 2, cube],
              WilsonLoopAverage[flat, 2, 4, cube],
              WilsonLoopAverage[flat, 4, 4, cube],
              Simplify[WilsonLoopAverage[flat, 1, 1, cube] - (1 + 2 Cos[Pi / 8]) / 3],
              Simplify[WilsonLoopAverage[flat, 1, 2, cube] - (1 + Sqrt[2]) / 3],
              WilsonLoopAverage[flat + Coboundary[lam], 2, 2, cube],
              WilsonLoopAverage[Cochain[2, link], 1, 1, cube]
            }
          }
        ]
      ]
    ]
  ],
  {
    {True, True, True, True, True},
    {True, True, True},
    {781 / 1260, -529 / 1260, 1 / 126},
    {True, {-1, 0}},
    {1 / 3, -1 / 3, 1, 0, 0, 1 / 3, $Failed}
  },
  TestID -> "Villain-Wilson-loops"
]

(* Polyakov loops: the sums around a direction of the torus.  They do not
   change under a gauge transformation of the links; a closed integer
   1-cochain that winds once around the direction 2, times 2 Pi / 3, adds
   2 Pi / 3 to the loops in that direction and changes neither the other
   Polyakov loops nor the rectangular loops (the Z_3 1-form symmetry).  With
   constant curvature the loops around the direction nu turn by
   2 Pi z / L_mu from one site to the next in the direction mu *)

VerificationTest[
  With[{dims = {3, 4, 5}, cube = {4, 4, 4}, zz = {{0, 1, -1}, {-1, 0, 0}, {1, 0, 0}}},
    With[{
        noise = Cochain[1,
          Function[{y, s}, 2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]), 7] - 3) / 252]
        ],
        lam = Cochain[0, Function[{y, s}, 2 Pi Mod[2 y[[1]] + y[[2]] y[[3]] + 3 y[[2]], 11] / 3]],
        wall = Cochain[1, Function[{y, s}, Boole[s === {2} && y[[2]] === 0]]]
      },
      With[{
          theta = CochainArray[UniformFluxLinks[zz, dims] + noise + Coboundary[lam], dims],
          bare = CochainArray[UniformFluxLinks[zz, dims] + noise, dims],
          points = Tuples[Map[Function[len, Range[0, len - 1]], dims]]
        },
        With[{pol = PolyakovLoopAngles[theta, 2, dims], shifted = theta + (2 Pi / 3) wall},
          {
            Dimensions[pol],
            pol / (2 Pi),
            AllTrue[points, Function[x, Extract[pol, Delete[x, 2] + 1] === LinkPathAngle[theta, x, {2, 2, 2, 2}]]],
            pol === PolyakovLoopAngles[bare, 2, dims],
            {
              PolyakovLoopAngles[shifted, 2, dims] - pol === ConstantArray[2 Pi / 3, {3, 5}],
              PolyakovLoopAngles[shifted, 1, dims] === PolyakovLoopAngles[theta, 1, dims],
              WilsonLoopAngles[shifted, {2, 2}, {3, 2}, dims] === WilsonLoopAngles[theta, {2, 2}, {3, 2}, dims]
            },
            Mod[PolyakovLoopAngles[UniformFluxLinks[zz, cube], 2, cube] / (2 Pi), 1],
            Mod[PolyakovLoopAngles[UniformFluxLinks[zz, cube], 1, cube] / (2 Pi), 1]
          }
        ]
      ]
    ]
  ],
  {
    {3, 5},
    {
      {1 / 252, -1 / 252, -1 / 84, 1 / 126, 0},
      {20 / 63, 85 / 252, 83 / 252, 22 / 63, 43 / 126},
      {83 / 126, 19 / 28, 9 / 14, 29 / 42, 55 / 84}
    },
    True,
    True,
    {True, True, True},
    {{0, 0, 0, 0}, {1 / 4, 1 / 4, 1 / 4, 1 / 4}, {1 / 2, 1 / 2, 1 / 2, 1 / 2}, {3 / 4, 3 / 4, 3 / 4, 3 / 4}},
    {{0, 1 / 4, 1 / 2, 3 / 4}, {3 / 4, 0, 1 / 4, 1 / 2}, {1 / 2, 3 / 4, 0, 1 / 4}, {1 / 4, 1 / 2, 3 / 4, 0}}
  },
  TestID -> "Villain-Polyakov-loops"
]

(* the Villain weight (expected values: reference/duality_reference.py): the
   sum over n of Exp[-(beta/2) (x - 2 Pi n)^2], its Fourier coefficients
   (Poisson summation), and its restriction to Z_n in U(1): the Fourier
   transform is the Villain weight at n^2 / (4 Pi^2 beta).  Machine numbers;
   the two sums run over ranges in which no term underflows (the terms left
   out are below Exp[-280]) *)

VerificationTest[
  With[{beta = 0.7, xs = {0., 0.3, 2.5, -1.2, 7.}},
    {
      Max[
        Abs[
          Map[
            Function[x, VillainWeight[beta][x] - Total[Table[Exp[-(beta / 2) (x - 2 Pi k)^2], {k, -5, 5}]]],
            xs
          ]
        ]
      ] < 10^-12,
      Max[
        Abs[
          Map[
            Function[x, VillainWeight[beta][x] - Total[Table[VillainCharacter[beta][m] Exp[I m x], {m, -20, 20}]]],
            xs
          ]
        ]
      ] < 10^-12,
      Abs[VillainWeight[beta][0.3 + 2 Pi] - VillainWeight[beta][0.3]] < 10^-12,
      Map[
        Function[c,
          Max[
            Abs[
              ZNDualWeights[ZNVillainWeights[c[[1]], c[[2]]]] -
                (c[[2]] / Sqrt[2 Pi c[[1]]]) ZNVillainWeights[c[[2]]^2 / (4 Pi^2 c[[1]]), c[[2]]]
            ]
          ] < 10^-10
        ],
        {{0.7, 3}, {1.3, 4}, {0.4, 5}, {3., 2}}
      ],
      VillainCharacter[2][1]
    }
  ],
  {True, True, True, {True, True, True, True}, Exp[-1 / 4] / (2 Sqrt[Pi])},
  TestID -> "Villain-weight"
]

(* Z_n models of cochains with generic weights: the partition functions are
   polynomials in the weights.  The Ising model and the Z_3 clock model on
   small tori, the Z_2 gauge theory in two dimensions; the transfer matrix in
   one dimension; the gauge theory in two dimensions is the sum of the powers
   of the dual weights; the closed 1-cochains are the four twisted sectors of
   the spin model, and one sector alone does not give their sum *)

VerificationTest[
  {
    ZNDualWeights[{w0, w1}],
    ZNDualWeights[{w0, w1, w1}],
    ZNDualWeights[{w0, w1, w2, w1}],
    Expand[ZNPartitionFunction[{w0, w1}, 0, {2, 2}]],
    Expand[ZNPartitionFunction[{w0, w1}, 0, {2, 3}]],
    Expand[ZNPartitionFunction[{w0, w1, w1}, 0, {2, 2}]],
    Expand[ZNPartitionFunction[{w0, w1}, 1, {2, 2}]],
    Expand[ZNPartitionFunction[{w0, w1, w1}, 0, {5}] - Total[ZNDualWeights[{w0, w1, w1}]^5]],
    Expand[ZNPartitionFunction[{w0, w1, w1}, 1, {2, 3}] - 3^6 Total[ZNDualWeights[{w0, w1, w1}]^6]],
    With[{
        dims = {2, 3},
        u = {u0, u1},
        wall = Function[mu, Cochain[1, Function[{y, s}, Boole[s === {mu} && y[[mu]] === 0]]]]
      },
      {
        Expand[
          ZNClosedCochainSum[u, 1, dims] -
            (1 / 2) Total[
              Flatten[Table[ZNPartitionFunction[u, 0, dims, k1 wall[1] + k2 wall[2]], {k1, 0, 1}, {k2, 0, 1}]]
            ]
        ],
        Expand[ZNClosedCochainSum[u, 1, dims] - 2 ZNPartitionFunction[u, 0, dims]] === 0
      }
    ]
  },
  {
    {w0 + w1, w0 - w1},
    {w0 + 2 w1, w0 - w1, w0 - w1},
    {w0 + 2 w1 + w2, w0 - w2, w0 - 2 w1 + w2, w0 - w2},
    2 w0^8 + 12 w0^4 w1^4 + 2 w1^8,
    2 w0^12 + 18 w0^8 w1^4 + 26 w0^6 w1^6 + 12 w0^4 w1^8 + 6 w0^2 w1^10,
    3 w0^8 + 36 w0^4 w1^4 + 24 w0^2 w1^6 + 18 w1^8,
    32 w0^4 + 192 w0^2 w1^2 + 32 w1^4,
    0,
    0,
    {0, False}
  },
  TestID -> "Villain-ZN-partition-function"
]

(* duality as Poisson summation on the cochain complex, for generic even
   weights: the model of p-cochains is the model of (d-p-2)-cochains with the
   Fourier-transformed weights, summed over twisted boundary conditions.  One
   dimension (the transfer matrix), two (Kramers-Wannier on a torus, for
   Z_2, Z_3, Z_4; the gauge theory), three (the Z_2 gauge theory and the Ising
   model, in both directions; the model of 2-cochains) *)

VerificationTest[
  {
    {ZNDualityQ[2, 0, {4}], ZNDualityQ[3, 0, {5}], ZNDualityQ[4, 0, {4}]},
    {
      ZNDualityQ[2, 0, {2, 3}], ZNDualityQ[3, 0, {2, 3}], ZNDualityQ[4, 0, {2, 3}],
      ZNDualityQ[2, 0, {3, 3}], ZNDualityQ[3, 1, {2, 3}]
    },
    {ZNDualityQ[2, 1, {2, 2, 2}], ZNDualityQ[2, 0, {2, 2, 2}], ZNDualityQ[2, 2, {2, 2, 2}]}
  },
  {{True, True, True}, {True, True, True, True, True}, {True, True, True}},
  TestID -> "Villain-ZN-duality"
]

(* the modified Villain theory as a free field (expected values:
   reference/expectation_reference.py).  VillainSelfEnergy is the squared
   length of the exact part of a cochain, an exact rational number: rectangles
   in two, three and four dimensions (the plaquette of a lattice with equal
   sides has 2 (V - 1) / (d V)), single links (p = 0), and the properties:
   |db|^2 on coboundaries, 0 on constants, quadratic, independent of the
   orientation *)

VerificationTest[
  {
    {
      VillainSelfEnergy[RectangleSurface[{1, 1}, {2, 1}, {3, 4}], {3, 4}],
      VillainSelfEnergy[RectangleSurface[{1, 2}, {2, 3}, {3, 4}], {3, 4}]
    },
    {
      VillainSelfEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}],
      VillainSelfEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {2}} -> 1|>], {3, 4}]
    },
    Map[
      Function[c, VillainSelfEnergy[RectangleSurface[{1, c[[1]]}, {2, c[[2]]}, {4, 4, 4}], {4, 4, 4}]],
      {{1, 1}, {1, 2}, {2, 2}, {4, 1}}
    ],
    {
      VillainSelfEnergy[RectangleSurface[{1, 1}, {2, 1}, {3, 4, 5}], {3, 4, 5}],
      VillainSelfEnergy[RectangleSurface[{1, 2}, {3, 3}, {3, 4, 5}], {3, 4, 5}]
    },
    {
      VillainSelfEnergy[RectangleSurface[{1, 1}, {2, 1}, {3, 3, 3, 3}], {3, 3, 3, 3}],
      VillainSelfEnergy[RectangleSurface[{1, 2}, {2, 2}, {3, 3, 3, 3}], {3, 3, 3, 3}]
    },
    With[{dims = {2, 3, 4}},
      With[{
          b = CochainArray[Cochain[1, Function[{y, s}, Mod[y[[1]] + 2 y[[2]] y[[3]] + s[[1]], 5] - 2]], dims],
          const = Cochain[2, Function[{y, s}, Boole[s === {1, 3}]]],
          rect = RectangleSurface[{2, 1}, {3, 2}, dims]
        },
        {
          VillainSelfEnergy[Coboundary[b], dims] ===
            Total[Map[Function[c, CochainValue[Coboundary[b], c[[1]], c[[2]]]^2], LCells[dims, 2]]],
          VillainSelfEnergy[const, dims],
          VillainSelfEnergy[5 rect, dims] === 25 VillainSelfEnergy[rect, dims],
          VillainSelfEnergy[RectangleSurface[{3, 2}, {2, 1}, dims], dims] === VillainSelfEnergy[rect, dims],
          VillainSelfEnergy[rect + Coboundary[b], dims] ===
            VillainSelfEnergy[rect, dims] + VillainSelfEnergy[Coboundary[b], dims] +
              2 Total[
                Map[
                  Function[c, CochainValue[rect, c[[1]], c[[2]]] CochainValue[Coboundary[b], c[[1]], c[[2]]]],
                  LCells[dims, 2]
                ]
              ]
        }
      ]
    ]
  },
  {
    {11 / 12, 3},
    {46 / 105, 67 / 140},
    {21 / 32, 93 / 80, 15 / 8, 15 / 8},
    {857336351 / 1326995340, 298844998 / 133462175},
    {40 / 81, 92 / 81},
    {True, 0, True, True, True}
  },
  TestID -> "Villain-self-energy"
]

(* exact expectation values of Wilson loops in the modified Villain U(1)
   theory: Exp[-G / (2 beta)] times the theta functions of the flux sectors.
   In two dimensions the result is the character expansion (the ranges of the
   sums are chosen so that no term underflows); values in three and four
   dimensions.  Machine numbers *)

VerificationTest[
  {
    With[{beta = 2., dims = {3, 4}},
      Map[
        Function[c,
          Abs[
            VillainWilsonLoopExpectation[beta, c[[1]], {1, c[[2]]}, {2, c[[3]]}, dims] -
              Total[
                Table[
                  VillainCharacter[beta][m]^(12 - c[[2]] c[[3]]) VillainCharacter[beta][m + c[[1]]]^(c[[2]] c[[3]]),
                  {m, -8, 8}
                ]
              ] / Total[Table[VillainCharacter[beta][m]^12, {m, -8, 8}]]
          ] < 10^-12
        ],
        {{1, 1, 1}, {1, 2, 3}, {2, 1, 2}, {3, 2, 2}}
      ]
    ],
    {
      Abs[VillainWilsonLoopExpectation[2., 1, {1, 2}, {2, 3}, {3, 4}] - 0.40684978060445676] < 10^-10,
      Abs[VillainWilsonLoopExpectation[1., 1, {1, 1}, {2, 1}, {4, 4, 4}] - 0.7194955352157355] < 10^-10,
      Abs[VillainWilsonLoopExpectation[1., 1, {1, 2}, {2, 2}, {4, 4, 4}] - 0.3860527301076143] < 10^-10,
      Abs[VillainWilsonLoopExpectation[1., 2, {1, 1}, {2, 1}, {4, 4, 4}] - 0.2680285369062771] < 10^-10,
      Abs[VillainFluxFactor[1., RectangleSurface[{1, 2}, {2, 2}, {4, 4, 4}], {4, 4, 4}] - 0.9858201818592163] < 10^-10,
      Abs[VillainWilsonLoopExpectation[2., 1, {1, 2}, {3, 3}, {3, 4, 5}] - 0.571271698545205] < 10^-10,
      Abs[VillainWilsonLoopExpectation[0.5, 1, {1, 1}, {2, 1}, {3, 3, 3, 3}] - 0.6102714870196476] < 10^-10,
      Abs[N[VillainWilsonLoopExpectation[1 / 2, 1, {1, 1}, {2, 1}, {3, 3, 3, 3}]] - 0.6102714870196476] < 10^-10
    },
    {
      VillainWilsonLoopExpectation[2., 0, {1, 1}, {2, 1}, {3, 4}],
      VillainFluxFactor[1 / 2, Cochain[2, Function[{y, s}, 0]], {3, 4}],
      VillainExpectation[1., Cochain[3, Function[{y, s}, 1]], {3, 4}]
    }
  },
  {
    {True, True, True, True},
    {True, True, True, True, True, True, True, True},
    {1, 1, $Failed}
  },
  TestID -> "Villain-expectation"
]

(* the lattices of integer coboundaries (expected values:
   reference/monopole_reference.py): the number of spanning trees of the
   periodic lattice (double links for a side 2, loops for a side 1), and the
   determinants D_k of the lattices d C^(k-1)(Z).  The last entry computes
   the determinant independently, from a basis of the lattice generated by the
   coboundaries of the basis cochains (Hermite normal form): the rank and the
   agreement with CoboundaryLatticeDeterminant *)

VerificationTest[
  {
    Map[
      TorusSpanningTreeCount,
      {{3}, {2, 2}, {3, 3}, {2, 2, 2}, {3, 4}, {2, 3, 4}, {3, 3, 3}, {2, 2, 2, 2}, {1, 1}, {2, 1}}
    ],
    Table[CoboundaryLatticeDeterminant[k, {7}], {k, 0, 1}],
    Table[CoboundaryLatticeDeterminant[k, {3, 4}], {k, 0, 2}],
    Table[CoboundaryLatticeDeterminant[k, {2, 3, 4}], {k, 0, 3}],
    Table[CoboundaryLatticeDeterminant[k, {2, 2, 2, 2}], {k, 0, 4}],
    Map[
      Function[c,
        With[{dims = c[[1]], deg = c[[2]]},
          With[{
              gens = Map[
                Function[cell,
                  With[{db = Coboundary[PeriodicCochain[deg - 1, dims, <|{cell[[1]], cell[[2]]} -> 1|>]]},
                    Map[Function[r, CochainValue[db, r[[1]], r[[2]]]], LCells[dims, deg]]
                  ]
                ],
                LCells[dims, deg - 1]
              ]
            },
            With[{basis = DeleteCases[Last[HermiteDecomposition[gens]], {0 ..}]},
              {Length[basis], Det[basis . Transpose[basis]] === CoboundaryLatticeDeterminant[deg, dims]}
            ]
          ]
        ]
      ],
      {{{2, 2, 2}, 2}, {{3, 3}, 2}, {{2, 3}, 1}, {{2, 2, 2}, 3}}
    ]
  },
  {
    {3, 32, 11664, 49152, 367500, 8234387773920000, 2529990231179046912, 1391569403904, 1, 2},
    {1, 7},
    {1, 367500, 12},
    {1, 8234387773920000, 197625306574080000, 24},
    {1, 1391569403904, 30983446494107742247059456, 356241767399424, 16},
    {{14, True}, {8, True}, {5, True}, {7, True}}
  },
  TestID -> "Villain-lattice-determinants"
]

(* the partition function of the modified Villain theory in closed form.
   The duality Z_p(beta) = VillainDualityFactor Z_(d-p-2)(1 / (4 Pi^2 beta)),
   with exact couplings and 30 digits (p = -1 is the sum over the constant
   integers); p = d - 1 against the character expansion; logarithms for
   machine couplings, where the theta functions are summed directly
   (reference/monopole_reference.py) *)

VerificationTest[
  {
    Map[
      Function[c,
        With[{beta = c[[1]], p = c[[2]], dims = c[[3]]},
          Abs[
            N[
              VillainPartitionFunction[beta, p, dims] / (
                VillainDualityFactor[beta, p, dims] *
                  VillainPartitionFunction[VillainDualCoupling[beta], Length[dims] - p - 2, dims]
              ),
              30
            ] - 1
          ] < 10^-20
        ]
      ],
      {
        {1, 0, {5}}, {3 / 5, -1, {3, 4}}, {3 / 5, 0, {3, 4}}, {3 / 5, 1, {3, 4}}, {1 / 2, 0, {2, 3, 4}},
        {1 / 2, 1, {2, 3, 4}}, {1 / 2, 2, {2, 3, 4}}, {3 / 10, 1, {2, 2, 2, 2}}, {2, 0, {2, 2, 2, 2}}
      }
    ],
    {
      Abs[
        N[
          VillainPartitionFunction[1, 0, {5}] / ((2 Pi)^5 Total[Table[VillainCharacter[1][m]^5, {m, -8, 8}]]),
          30
        ] - 1
      ] < 10^-20,
      Abs[
        N[
          VillainPartitionFunction[3 / 5, 1, {3, 4}] /
            ((2 Pi)^24 Total[Table[VillainCharacter[3 / 5][m]^12, {m, -6, 6}]]),
          30
        ] - 1
      ] < 10^-20,
      Abs[
        N[
          VillainPartitionFunction[1 / 2, 2, {2, 3, 4}] /
            ((2 Pi)^72 Total[Table[VillainCharacter[1 / 2][m]^24, {m, -6, 6}]]),
          30
        ] - 1
      ] < 10^-20
    },
    MapThread[
      Function[{p, value}, Abs[Log[VillainPartitionFunction[0.6, p, {3, 4}]] - value] < 10^-9],
      {{-1, 0, 1}, {0., 8.348780355849794, 36.146831733701625}}
    ],
    MapThread[
      Function[{p, value}, Abs[Log[VillainPartitionFunction[0.5, p, {2, 3, 4}]] - value] < 10^-9],
      {{-1, 0, 1, 2}, {0., 12.621108944846002, 86.46523165647072, 118.59039015135556}}
    ],
    MapThread[
      Function[{p, value}, Abs[Log[VillainPartitionFunction[0.3, p, {2, 2, 2, 2}]] - value] < 10^-9],
      {{-1, 0, 1, 2, 3}, {0., 10.671024450481648, 74.04561844253439, 146.93498544299942, 112.55289815353608}}
    ],
    {VillainDualCoupling[VillainDualCoupling[coupling]], VillainDualityFactor[coupling, 1, {2, 3, 4}]}
  },
  {
    {True, True, True, True, True, True, True, True, True},
    {True, True, True},
    {True, True, True},
    {True, True, True, True},
    {True, True, True, True, True},
    {coupling, (2 Pi)^48 / (2 Pi coupling)^36}
  },
  TestID -> "Villain-partition-function"
]

(* the monopole sectors of the original Villain model
   (reference/monopole_reference.py, where the decomposition is compared with
   the integer dual model by enumeration).  VillainMonopoleEnergy is the
   squared length of the coexact part: single links and plaquettes; exact,
   harmonic and coexact parts add up to the sum of the squares (the harmonic
   part of the cochain below is 19 / 24); 0 on coboundaries and in the top
   degree.  VillainSectorWeight for machine and for exact couplings.  On the
   lattice 2 x 1 the sum of the weights over the monopoles is
   theta_3(0, Exp[-2 Pi^2 beta])^2 / theta_3(0, Exp[-4 Pi^2 beta]); on 3 x 1
   the partition function of the modified theory times the sum of the weights
   is the character expansion of the original model *)

VerificationTest[
  {
    {
      VillainMonopoleEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}],
      VillainMonopoleEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {2}} -> 1|>], {3, 4}],
      VillainMonopoleEnergy[
        2 PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>] - 3 PeriodicCochain[1, {3, 4}, <|{{1, 2}, {2}} -> 1|>],
        {3, 4}
      ]
    },
    Join[
      Map[
        Function[s, VillainMonopoleEnergy[PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, s} -> 1|>], {2, 3, 4}]],
        {{1, 2}, {1, 3}, {2, 3}}
      ],
      {VillainMonopoleEnergy[PeriodicCochain[1, {2, 3, 4}, <|{{0, 0, 0}, {3}} -> 1|>], {2, 3, 4}]}
    ],
    {
      VillainMonopoleEnergy[PeriodicCochain[2, {2, 2, 2, 2}, <|{{0, 0, 0, 0}, {1, 2}} -> 1|>], {2, 2, 2, 2}],
      VillainMonopoleEnergy[PeriodicCochain[3, {2, 2, 2, 2}, <|{{0, 0, 0, 0}, {1, 2, 3}} -> 1|>], {2, 2, 2, 2}],
      VillainMonopoleEnergy[PeriodicCochain[1, {2, 1}, <|{{0, 0}, {2}} -> 1|>], {2, 1}]
    },
    With[{dims = {2, 3, 4}},
      With[{
          field = PeriodicCochain[2, dims,
            <|{{0, 0, 0}, {1, 2}} -> 2, {{1, 2, 3}, {1, 3}} -> -3, {{1, 0, 2}, {2, 3}} -> 1, {{0, 1, 1}, {1, 2}} -> 1|>],
          gauge = PeriodicCochain[1, dims, <|{{1, 1, 2}, {2}} -> 3, {{0, 2, 1}, {3}} -> -1|>]
        },
        {
          VillainSelfEnergy[field, dims],
          VillainMonopoleEnergy[field, dims],
          VillainSelfEnergy[field, dims] + VillainMonopoleEnergy[field, dims] + 19 / 24,
          VillainMonopoleEnergy[Coboundary[gauge], dims],
          VillainMonopoleEnergy[field + Coboundary[gauge], dims] === VillainMonopoleEnergy[field, dims],
          VillainMonopoleEnergy[PeriodicCochain[3, dims, <|{{0, 0, 0}, {1, 2, 3}} -> 5|>], dims]
        }
      ]
    ],
    {
      Abs[
        VillainSectorWeight[0.6, PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}] /
          0.001288133184491661 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.6, PeriodicCochain[1, {3, 4}, <|{{0, 0}, {2}} -> 1|>], {3, 4}] /
          0.0021867211194724198 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.6, 2 PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}] /
          (5.498278295111872 / 10^12) - 1
      ] < 10^-9,
      Abs[
        N[VillainSectorWeight[3 / 5, PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}]] /
          0.001288133184491661 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.5, PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, {1, 2}} -> 1|>], {2, 3, 4}] /
          0.02058027047817082 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.5, PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, {1, 3}} -> 1|>], {2, 3, 4}] /
          0.030524587084149696 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.5, PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, {2, 3}} -> 1|>], {2, 3, 4}] /
          0.06889176622923741 - 1
      ] < 10^-9,
      Abs[
        N[VillainSectorWeight[1 / 2, PeriodicCochain[2, {2, 3, 4}, <|{{0, 0, 0}, {2, 3}} -> 1|>], {2, 3, 4}]] /
          0.06889176622923741 - 1
      ] < 10^-9,
      Abs[
        VillainSectorWeight[0.3, PeriodicCochain[2, {2, 2, 2, 2}, <|{{0, 0, 0, 0}, {1, 2}} -> 1|>], {2, 2, 2, 2}] /
          0.04501887173866796 - 1
      ] < 10^-9
    },
    With[{link = PeriodicCochain[1, {2, 1}, <|{{0, 0}, {2}} -> 1|>]},
      {
        Abs[
          N[
            (1 + 2 Total[Table[VillainSectorWeight[1 / 5, m * link, {2, 1}], {m, 1, 6}]]) / (
              EllipticTheta[3, 0, Exp[-2 Pi^2 / 5]]^2 / EllipticTheta[3, 0, Exp[-4 Pi^2 / 5]]
            ),
            30
          ] - 1
        ] < 10^-20,
        Abs[
          (1 + 2 Total[Table[VillainSectorWeight[0.2, m * link, {2, 1}], {m, 1, 6}]]) /
            N[EllipticTheta[3, 0, Exp[-2 Pi^2 / 5]]^2 / EllipticTheta[3, 0, Exp[-4 Pi^2 / 5]]] - 1
        ] < 10^-12
      }
    ],
    With[{dims = {3, 1}, beta = 3 / 10},
      With[{
          first = PeriodicCochain[1, dims, <|{{0, 0}, {2}} -> 1|>],
          second = PeriodicCochain[1, dims, <|{{1, 0}, {2}} -> 1|>]
        },
        Abs[
          N[
            VillainPartitionFunction[beta, 0, dims] * (
              1 + Total[
                Flatten[
                  Table[
                    If[i == 0 && j == 0, 0, VillainSectorWeight[beta, i * first + j * second, dims]],
                    {i, -4, 4}, {j, -4, 4}
                  ]
                ]
              ]
            ) / (
              (2 Pi)^3 * (2 Pi beta)^-3 * EllipticTheta[3, 0, Exp[-3 / (2 beta)]] *
                EllipticTheta[3, 0, Exp[-1 / (2 beta)]]^3
            ),
            30
          ] - 1
        ] < 10^-20
      ]
    ],
    {
      VillainMonopoleEnergy[Cochain[3, Function[{y, s}, 1]], {3, 4}],
      VillainSectorWeight[1., Cochain[3, Function[{y, s}, 1]], {3, 4}],
      VillainSectorWeight[2, Cochain[2, Function[{y, s}, 1]], {3, 4}]
    }
  },
  {
    {67 / 140, 46 / 105, 31 / 5},
    {59083 / 166320, 1154 / 3465, 8983 / 33264, 100307 / 166320},
    {15 / 32, 15 / 64, 1 / 2},
    {253801 / 27720, 70027 / 13860, 15, 0, True, 0},
    {True, True, True, True, True, True, True, True, True},
    {True, True},
    True,
    {$Failed, $Failed, 1}
  },
  TestID -> "Villain-monopole-sectors"
]

(* the flux of the Coulomb field of monopoles through a cochain, and the
   constructors of monopole sectors (expected values:
   reference/gas_reference.py).  VillainMonopoleFlux is the pairing with the
   coexact part: plaquettes and a 2 x 2 rectangle against plaquettes; it is
   symmetric and bilinear, and on the diagonal it is VillainMonopoleEnergy.
   VillainMonopoleField: the coboundary is the given charge (three and two
   dimensions), the number of cells of the strings, the energy and the fluxes.
   VillainMonopolePairs: the number of sectors (cubes that share two
   plaquettes on a side of length 2 are counted once) and their energies *)

VerificationTest[
  With[{dims = {2, 3, 4}, charge = <|{1, 2, 3} -> 1, {0, 1, 0} -> -2, {1, 0, 2} -> 1|>},
    With[{
        p12 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1|>],
        p13 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 3}} -> 1|>],
        p23 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {2, 3}} -> 1|>],
        other = PeriodicCochain[2, dims, <|{{1, 1, 2}, {1, 2}} -> 1|>],
        rect = RectangleSurface[{2, 2}, {3, 2}, dims],
        field = VillainMonopoleField[charge, dims],
        vortex = VillainMonopoleField[<|{1, 2} -> 1, {2, 0} -> -1|>, {3, 4}]
      },
      {
        {
          VillainMonopoleFlux[p12, other, dims], VillainMonopoleFlux[p12, p13, dims],
          VillainMonopoleFlux[p12, p23, dims], VillainMonopoleFlux[rect, p23, dims],
          VillainMonopoleFlux[rect, p12, dims]
        },
        {
          VillainMonopoleFlux[p13, p12, dims] === VillainMonopoleFlux[p12, p13, dims],
          VillainMonopoleFlux[rect, rect, dims] === VillainMonopoleEnergy[rect, dims],
          VillainMonopoleEnergy[2 rect - 3 other, dims] ===
            4 VillainMonopoleEnergy[rect, dims] + 9 VillainMonopoleEnergy[other, dims] -
              12 VillainMonopoleFlux[rect, other, dims],
          VillainMonopoleFlux[rect, Coboundary[PeriodicCochain[1, dims, <|{{1, 1, 2}, {2}} -> 3|>]], dims]
        },
        {
          Map[Function[c, CochainValue[Coboundary[field], c[[1]], c[[2]]]], LCells[dims, 3]] ===
            Map[Function[c, Lookup[charge, Key[c[[1]]], 0]], LCells[dims, 3]],
          Count[Map[Function[c, CochainValue[field, c[[1]], c[[2]]]], LCells[dims, 2]], Except[0]],
          VillainMonopoleEnergy[field, dims],
          VillainMonopoleFlux[p23, field, dims],
          VillainMonopoleFlux[rect, field, dims]
        },
        {
          Map[Function[c, CochainValue[Coboundary[vortex], c[[1]], c[[2]]]], LCells[{3, 4}, 2]] ===
            Map[Function[c, Lookup[<|{1, 2} -> 1, {2, 0} -> -1|>, Key[c[[1]]], 0]], LCells[{3, 4}, 2]],
          VillainMonopoleEnergy[vortex, {3, 4}],
          VillainMonopoleField[<|{0, 0, 0} -> 1|>, dims],
          VillainMonopoleFlux[p12, vortex, dims]
        },
        {
          Map[
            Function[c, Length[VillainMonopolePairs[c[[1]], c[[2]]]]],
            {{0, {3, 4}}, {1, {2, 2, 2}}, {1, {2, 3, 4}}, {0, {2, 3, 4}}, {0, {2, 1}}, {1, {3, 4}}}
          ],
          Union[Map[Function[sector, VillainMonopoleEnergy[sector, {2, 2, 2}]], VillainMonopolePairs[1, {2, 2, 2}]]],
          Union[Map[Function[sector, VillainMonopoleEnergy[sector, dims]], VillainMonopolePairs[1, dims]]],
          Union[Map[Function[sector, VillainMonopoleEnergy[sector, {3, 4}]], VillainMonopolePairs[0, {3, 4}]]]
        }
      }
    ]
  ],
  {
    {-4751 / 166320, -472 / 3465, 551 / 4752, 137 / 378, 4 / 27},
    {True, True, True, 0},
    {True, 9, 225091 / 166320, 1781 / 33264, 26 / 63},
    {True, 67 / 105, $Failed, $Failed},
    {{24, 12, 60, 72, 1, 0}, {7 / 24}, {8983 / 33264, 1154 / 3465, 59083 / 166320}, {46 / 105, 67 / 140}}
  },
  TestID -> "Villain-monopole-flux"
]

(* expectation values in the original Villain model as a sum over monopole
   sectors (reference/gas_reference.py, where the sum over all sectors is
   compared with the integer dual model).  VillainSectorExpectation: complex
   values for machine couplings, and the exact form against them.
   VillainMonopoleGasExpectation with the smallest sectors: a plaquette and a
   rectangle in three dimensions, a link and a path of two links in the XY
   model, with one more sector, and with no sector.  On the lattice 3 x 1,
   for s = 1/2 on a loop link, the sum over all sectors is
   theta_2(0, Exp[-1 / (2 beta)]) / theta_3(0, Exp[-1 / (2 beta)]) *)

VerificationTest[
  {
    With[{dims = {2, 3, 4}},
      With[{
          p13 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 3}} -> 1|>],
          p23 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {2, 3}} -> 1|>],
          shifted = PeriodicCochain[2, dims, <|{{1, 0, 0}, {2, 3}} -> 1|>],
          rect = RectangleSurface[{2, 2}, {3, 2}, dims],
          field = VillainMonopoleField[<|{1, 2, 3} -> 1, {0, 1, 0} -> -2, {1, 0, 2} -> 1|>, dims],
          pairs = VillainMonopolePairs[1, dims]
        },
        {
          Abs[VillainSectorExpectation[0.5, p23, shifted, dims] - (-0.06039381876490897 + 0.4768204155608673 I)] < 10^-10,
          Abs[VillainSectorExpectation[0.5, p23, p13, dims] - (0.3644789000475359 + 0.31727206299589683 I)] < 10^-10,
          Abs[VillainSectorExpectation[0.5, rect, shifted, dims] - (-0.044030190103492184 + 0.05159613012370649 I)] < 10^-10,
          Abs[VillainSectorExpectation[0.5, p23, field, dims] - (0.4561381897934988 - 0.1595129535474913 I)] < 10^-10,
          Abs[N[VillainSectorExpectation[1 / 2, p23, shifted, dims]] - (-0.06039381876490897 + 0.4768204155608673 I)] < 10^-10,
          Abs[N[VillainSectorExpectation[1 / 2, rect, shifted, dims]] - (-0.044030190103492184 + 0.05159613012370649 I)] < 10^-10,
          Abs[VillainSectorExpectation[0.5, p23, -shifted, dims] - (-0.06039381876490897 - 0.4768204155608673 I)] < 10^-10,
          Abs[VillainSectorWeight[0.5, field, dims] / (1.0843689017501242 / 10^6) - 1] < 10^-9,
          Abs[VillainMonopoleGasExpectation[0.5, p23, pairs, dims] - 0.4559564925571839] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.8, p23, pairs, dims] - 0.6196196011456343] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.8, rect, pairs, dims] - 0.20728868685042742] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.5, p23, Append[pairs, field], dims] - 0.45595649263435195] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.5, p23, {}, dims] - 0.483225030950937] < 10^-10,
          VillainMonopoleGasExpectation[1 / 2, p23, {}, dims] === VillainExpectation[1 / 2, p23, dims]
        }
      ]
    ],
    With[{dims = {3, 4}},
      With[{
          link = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1|>],
          path = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1, {{1, 0}, {2}} -> 1|>],
          pairs = VillainMonopolePairs[0, dims]
        },
        {
          Abs[VillainExpectation[0.6, link, dims] - 0.6941412693794206] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.6, link, pairs, dims] - 0.6812787590019792] < 10^-10,
          Abs[VillainExpectation[0.6, path, dims] - 0.6197416792651474] < 10^-10,
          Abs[VillainMonopoleGasExpectation[0.6, path, pairs, dims] - 0.6004187833520744] < 10^-10
        }
      ]
    ],
    Abs[
      VillainMonopoleGasExpectation[
        0.9, PeriodicCochain[2, {2, 2, 2}, <|{{0, 0, 0}, {1, 2}} -> 1|>], VillainMonopolePairs[1, {2, 2, 2}], {2, 2, 2}
      ] - 0.717624080808296
    ] < 10^-10,
    With[{dims = {3, 1}, beta = 3 / 10},
      With[{
          first = PeriodicCochain[1, dims, <|{{0, 0}, {2}} -> 1|>],
          second = PeriodicCochain[1, dims, <|{{1, 0}, {2}} -> 1|>]
        },
        Abs[
          N[
            VillainMonopoleGasExpectation[
              beta,
              first / 2,
              Flatten[Table[If[i > 0 || j > 0, i * first + j * second, Nothing], {i, 0, 4}, {j, -4, 4}]],
              dims
            ] / (EllipticTheta[2, 0, Exp[-1 / (2 beta)]] / EllipticTheta[3, 0, Exp[-1 / (2 beta)]]),
            30
          ] - 1
        ] < 10^-20
      ]
    ],
    {
      VillainSectorExpectation[1., Cochain[2, Function[{y, s}, 1]], Cochain[1, Function[{y, s}, 1]], {3, 4}],
      VillainMonopoleGasExpectation[1., Cochain[2, Function[{y, s}, 1]], {Cochain[1, Function[{y, s}, 1]]}, {3, 4}],
      VillainSectorWeight[2, VillainMonopoleField[<||>, {2, 3, 4}], {2, 3, 4}]
    }
  },
  {
    {True, True, True, True, True, True, True, True, True, True, True, True, True, True},
    {True, True, True, True},
    True,
    True,
    {$Failed, $Failed, 1}
  },
  TestID -> "Villain-monopole-gas"
]

(* Method -> "Fourier" (machine numbers, by Fourier transformation) against
   the exact method on small lattices: the three parts of a cochain, the flux,
   expectation values without monopoles, in a sector and with a list of
   sectors; a link in the XY model, a plaquette and a cube in four dimensions,
   the top degree; VillainLogPartitionFunction against the exact partition
   function (reference/fourier_reference.py) *)

VerificationTest[
  {
    With[{dims = {2, 3, 4}},
      With[{
          rect = RectangleSurface[{2, 2}, {3, 2}, dims],
          p12 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1|>],
          p23 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {2, 3}} -> 1|>],
          shifted = PeriodicCochain[2, dims, <|{{1, 0, 0}, {2, 3}} -> 1|>],
          field = VillainMonopoleField[<|{1, 2, 3} -> 1, {0, 1, 0} -> -2, {1, 0, 2} -> 1|>, dims],
          link = PeriodicCochain[1, dims, <|{{0, 0, 0}, {3}} -> 1|>],
          pairs = VillainMonopolePairs[1, dims]
        },
        {
          Abs[VillainSelfEnergy[rect, dims, Method -> "Fourier"] - VillainSelfEnergy[rect, dims]] < 10^-11,
          Abs[VillainSelfEnergy[link, dims, Method -> "Fourier"] - VillainSelfEnergy[link, dims]] < 10^-11,
          Abs[VillainMonopoleEnergy[field, dims, Method -> "Fourier"] - 225091 / 166320] < 10^-11,
          Abs[VillainMonopoleEnergy[link, dims, Method -> "Fourier"] - 100307 / 166320] < 10^-11,
          Abs[VillainMonopoleFlux[rect, field, dims, Method -> "Fourier"] - 26 / 63] < 10^-11,
          Abs[VillainMonopoleFlux[p12, p23, dims, Method -> "Fourier"] - 551 / 4752] < 10^-11,
          Abs[VillainExpectation[0.5, p23, dims, Method -> "Fourier"] - VillainExpectation[0.5, p23, dims]] < 10^-11,
          Abs[VillainExpectation[4 / 5, rect, dims, Method -> "Fourier"] - 0.24996983655572888] < 10^-11,
          Abs[
            VillainWilsonLoopExpectation[0.8, 1, {2, 2}, {3, 2}, dims, Method -> "Fourier"] - 0.24996983655572888
          ] < 10^-11,
          Abs[VillainSectorWeight[0.5, field, dims, Method -> "Fourier"] / (1.0843689017501242 / 10^6) - 1] < 10^-9,
          Abs[
            VillainSectorExpectation[0.5, rect, shifted, dims, Method -> "Fourier"] -
              (-0.044030190103492184 + 0.05159613012370649 I)
          ] < 10^-11,
          Abs[
            VillainSectorExpectation[0.5, p23, field, dims, Method -> "Fourier"] -
              (0.4561381897934988 - 0.1595129535474913 I)
          ] < 10^-11,
          Abs[VillainMonopoleGasExpectation[0.5, p23, pairs, dims, Method -> "Fourier"] - 0.4559564925571839] < 10^-11,
          Abs[
            VillainMonopoleGasExpectation[0.8, rect, Append[pairs, field], dims, Method -> "Fourier"] -
              VillainMonopoleGasExpectation[0.8, rect, Append[pairs, field], dims]
          ] < 10^-11,
          Abs[VillainMonopoleGasExpectation[0.5, p23, {}, dims, Method -> "Fourier"] - 0.483225030950937] < 10^-11,
          VillainSelfEnergy[rect, dims, Method -> "Exact"] === VillainSelfEnergy[rect, dims],
          VillainMonopoleFlux[rect, field, dims, Method -> "Exact"]
        }
      ]
    ],
    {
      Abs[VillainSelfEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}, Method -> "Fourier"] - 46 / 105] < 10^-11,
      Abs[VillainMonopoleEnergy[PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}, Method -> "Fourier"] - 67 / 140] < 10^-11,
      Abs[
        VillainMonopoleEnergy[
          PeriodicCochain[2, {2, 2, 2, 2}, <|{{0, 0, 0, 0}, {1, 2}} -> 1|>], {2, 2, 2, 2}, Method -> "Fourier"
        ] - 15 / 32
      ] < 10^-11,
      Abs[
        VillainMonopoleEnergy[
          PeriodicCochain[3, {2, 2, 2, 2}, <|{{0, 0, 0, 0}, {1, 2, 3}} -> 1|>], {2, 2, 2, 2}, Method -> "Fourier"
        ] - 15 / 64
      ] < 10^-11,
      Abs[VillainSelfEnergy[PeriodicCochain[2, {3, 4}, <|{{0, 0}, {1, 2}} -> 1|>], {3, 4}, Method -> "Fourier"] - 11 / 12] < 10^-11,
      VillainMonopoleEnergy[PeriodicCochain[2, {3, 4}, <|{{0, 0}, {1, 2}} -> 1|>], {3, 4}, Method -> "Fourier"],
      Abs[VillainSelfEnergy[PeriodicCochain[1, {5}, <|{{2}, {1}} -> 3|>], {5}, Method -> "Fourier"] - 36 / 5] < 10^-11
    },
    MapThread[
      Function[{p, value}, Abs[VillainLogPartitionFunction[0.6, p, {3, 4}] - value] < 10^-9],
      {{-1, 0, 1}, {0., 8.348780355849794, 36.146831733701625}}
    ],
    MapThread[
      Function[{p, value}, Abs[VillainLogPartitionFunction[3 / 10, p, {2, 2, 2, 2}] - value] < 10^-9],
      {{-1, 0, 1, 2, 3}, {0., 10.671024450481648, 74.04561844253439, 146.93498544299942, 112.55289815353608}}
    ],
    {
      VillainSelfEnergy[Cochain[3, Function[{y, s}, 1]], {3, 4}, Method -> "Fourier"],
      VillainMonopoleFlux[
        Cochain[2, Function[{y, s}, 1]], Cochain[1, Function[{y, s}, 1]], {3, 4}, Method -> "Fourier"
      ],
      VillainMonopoleGasExpectation[
        1., Cochain[2, Function[{y, s}, 1]], {Cochain[1, Function[{y, s}, 1]]}, {3, 4}, Method -> "Fourier"
      ],
      VillainWilsonLoopExpectation[0.7, 0, {1, 2}, {2, 2}, {3, 4}, Method -> "Fourier"]
    }
  },
  {
    {True, True, True, True, True, True, True, True, True, True, True, True, True, True, True, True, 26 / 63},
    {True, True, True, True, True, 0, True},
    {True, True, True},
    {True, True, True, True, True},
    {$Failed, $Failed, $Failed, 1}
  },
  TestID -> "Villain-fourier-small"
]

(* Method -> "Fourier" on lattices that are out of reach of the exact method
   (reference/fourier_reference.py): 16^3 (the plaquette has 2 (V - 1) / (d V),
   Wilson loops up to 4 x 8, the flux of a 4 x 4 loop through monopole pairs,
   a sector and three sectors, the logarithm of the partition function), 8^4,
   and the XY model on 32 x 32 (the correlation function along 8 links) *)

VerificationTest[
  {
    With[{dims = {16, 16, 16}, sizes = {{1, 1}, {2, 2}, {4, 4}, {4, 8}}},
      With[{
          near = PeriodicCochain[2, dims, <|{{2, 2, 1}, {1, 2}} -> 1|>],
          far = PeriodicCochain[2, dims, <|{{9, 9, 9}, {1, 2}} -> 1|>],
          side = PeriodicCochain[2, dims, <|{{1, 1, 1}, {1, 3}} -> 1|>],
          loop = RectangleSurface[{1, 4}, {2, 4}, dims]
        },
        {
          MapThread[
            Function[{size, value},
              Abs[
                VillainSelfEnergy[RectangleSurface[{1, size[[1]]}, {2, size[[2]]}, dims], dims, Method -> "Fourier"] -
                  value
              ] < 10^-10
            ],
            {sizes, {1365 / 2048, 2.0771678101374738, 5.766489377976818, 9.592591138885187}}
          ],
          MapThread[
            Function[{size, value},
              Abs[
                VillainWilsonLoopExpectation[1., 1, {1, size[[1]]}, {2, size[[2]]}, dims, Method -> "Fourier"] - value
              ] < 10^-10
            ],
            {sizes, {0.7165030940143079, 0.3532723574895801, 0.054251174715737226, 0.007303180812842858}}
          ],
          Abs[VillainWilsonLoopExpectation[1, 2, {1, 2}, {2, 2}, dims, Method -> "Fourier"] - 0.01557539966655878] < 10^-10,
          Abs[VillainMonopoleEnergy[near, dims, Method -> "Fourier"] - 1365 / 4096] < 10^-10,
          MapThread[
            Function[{sector, value}, Abs[VillainMonopoleFlux[loop, sector, dims, Method -> "Fourier"] - value] < 10^-10],
            {{near, far, side}, {-0.16041348959313273, -0.0013474183479432675, -0.037010998918342086}}
          ],
          Abs[VillainSectorWeight[1., near, dims, Method -> "Fourier"] / 0.0013903761948599004 - 1] < 10^-9,
          Abs[
            VillainSectorExpectation[1., loop, near, dims, Method -> "Fourier"] -
              (0.028963158946955316 + 0.04587115278979929 I)
          ] < 10^-10,
          Abs[VillainExpectation[0.7, loop, dims, Method -> "Fourier"] - 0.01555244224331243] < 10^-10,
          Abs[
            VillainMonopoleGasExpectation[0.7, loop, {near, far, side}, dims, Method -> "Fourier"] - 0.015407618708495736
          ] < 10^-10,
          MapThread[
            Function[{p, value}, Abs[VillainLogPartitionFunction[1., p, dims] - value] < 10^-6],
            {{-1, 0, 1, 2}, {0., 339.90605406874647, 11629.98688512221, 18819.861160031694}}
          ]
        }
      ]
    ],
    With[{dims = {8, 8, 8, 8}},
      With[{loop = PeriodicCochain[2, dims, <|{{1, 2, 3, 4}, {1, 2}} -> 1|>]},
        {
          Abs[VillainSelfEnergy[RectangleSurface[{1, 1}, {2, 1}, dims], dims, Method -> "Fourier"] - 4095 / 8192] < 10^-10,
          Abs[VillainSelfEnergy[RectangleSurface[{2, 2}, {4, 3}, dims], dims, Method -> "Fourier"] - 1.8059340722959254] < 10^-10,
          Abs[VillainWilsonLoopExpectation[1., 1, {1, 1}, {2, 1}, dims, Method -> "Fourier"] - 0.7788483187294798] < 10^-10,
          Abs[VillainWilsonLoopExpectation[1., 1, {2, 2}, {4, 3}, dims, Method -> "Fourier"] - 0.40536514030740484] < 10^-10,
          Abs[VillainMonopoleEnergy[loop, dims, Method -> "Fourier"] - 4095 / 8192] < 10^-10,
          Abs[VillainSectorWeight[0.9, loop, dims, Method -> "Fourier"] / 0.00013847613340952614 - 1] < 10^-9
        }
      ]
    ],
    With[{dims = {32, 32}},
      With[{
          link = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1|>],
          path = PeriodicCochain[1, dims, Association[Table[{{i, 0}, {1}} -> 1, {i, 0, 7}]]],
          vortex = PeriodicCochain[1, dims, <|{{3, 0}, {2}} -> 1|>]
        },
        {
          Abs[VillainSelfEnergy[link, dims, Method -> "Fourier"] - 1023 / 2048] < 10^-10,
          Abs[VillainSelfEnergy[path, dims, Method -> "Fourier"] - 1.143940622869347] < 10^-10,
          Abs[VillainExpectation[1.2, link, dims, Method -> "Fourier"] - 0.8121015518265525] < 10^-10,
          Abs[VillainExpectation[1.2, path, dims, Method -> "Fourier"] - 0.6208648048541603] < 10^-10,
          Abs[VillainSectorWeight[1.2, vortex, dims, Method -> "Fourier"] / (7.1023046795939246 / 10^6) - 1] < 10^-9,
          Abs[
            VillainSectorExpectation[1.2, path, vortex, dims, Method -> "Fourier"] -
              (0.620308972609097 + 0.026265650710404178 I)
          ] < 10^-10
        }
      ]
    ]
  },
  {
    {
      {True, True, True, True}, {True, True, True, True}, True, True, {True, True, True}, True, True, True, True,
      {True, True, True, True}
    },
    {True, True, True, True, True, True},
    {True, True, True, True, True, True}
  },
  TestID -> "Villain-fourier-large"
]

(* Method -> "Translations": the sum over all translates of a few sectors
   (reference/translations_reference.py).  With VillainMonopoleShapes it is
   the sum over VillainMonopolePairs (compared with the exact method): a side
   of length 2, where the negative of a pair is a translate of it; the XY
   model; 2 x 2 x 2.  A row of plaquettes (translations that do not change the
   sector), shapes listed twice or translated, two kinds of shapes, no
   monopoles in two dimensions; then 16^3 (24576 sectors), 8^4 and 32 x 32 *)

VerificationTest[
  {
    With[{dims = {2, 3, 4}},
      With[{
          rect = RectangleSurface[{2, 2}, {3, 2}, dims],
          p23 = PeriodicCochain[2, dims, <|{{0, 0, 0}, {2, 3}} -> 1|>],
          shapes = VillainMonopoleShapes[1, dims],
          row = PeriodicCochain[2, dims, Association[Table[{{0, i, 0}, {1, 2}} -> 1, {i, 0, 2}]]]
        },
        {
          Length[shapes],
          Abs[VillainMonopoleGasExpectation[0.5, p23, shapes, dims, Method -> "Translations"] - 0.4559564925571839] < 10^-11,
          Abs[
            VillainMonopoleGasExpectation[0.8, rect, shapes, dims, Method -> "Translations"] -
              VillainMonopoleGasExpectation[0.8, rect, VillainMonopolePairs[1, dims], dims]
          ] < 10^-11,
          Abs[VillainMonopoleGasExpectation[1 / 2, rect, shapes, dims, Method -> "Translations"] - 0.06304505105026902] < 10^-11,
          Abs[VillainMonopoleGasExpectation[0.5, rect, {row}, dims, Method -> "Translations"] - 0.08819161743451684] < 10^-11,
          Abs[
            VillainMonopoleGasExpectation[
              0.5,
              rect,
              Join[
                shapes,
                {
                  PeriodicCochain[2, dims, <|{{1, 2, 3}, {1, 2}} -> 1|>],
                  -PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 3}} -> 1|>]
                }
              ],
              dims,
              Method -> "Translations"
            ] - 0.06304505105026902
          ] < 10^-11,
          Abs[
            VillainMonopoleGasExpectation[0.5, rect, {}, dims, Method -> "Translations"] -
              VillainExpectation[0.5, rect, dims]
          ] < 10^-11
        }
      ]
    ],
    With[{dims = {3, 4}},
      With[{
          link = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1|>],
          path = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1, {{1, 0}, {2}} -> 1|>],
          top = PeriodicCochain[2, dims, <|{{0, 0}, {1, 2}} -> 1|>],
          shapes = VillainMonopoleShapes[0, dims]
        },
        {
          Length[shapes],
          Abs[VillainMonopoleGasExpectation[0.6, link, shapes, dims, Method -> "Translations"] - 0.6812787590019792] < 10^-11,
          Abs[VillainMonopoleGasExpectation[0.6, path, shapes, dims, Method -> "Translations"] - 0.6004187833520744] < 10^-11,
          Abs[
            VillainMonopoleGasExpectation[0.5, top, VillainMonopoleShapes[1, dims], dims, Method -> "Translations"] -
              VillainExpectation[0.5, top, dims]
          ] < 10^-11,
          VillainMonopoleGasExpectation[0.5, top, shapes, dims, Method -> "Translations"]
        }
      ]
    ],
    {
      Abs[
        VillainMonopoleGasExpectation[
          0.9, PeriodicCochain[2, {2, 2, 2}, <|{{0, 0, 0}, {1, 2}} -> 1|>], VillainMonopoleShapes[1, {2, 2, 2}],
          {2, 2, 2}, Method -> "Translations"
        ] - 0.717624080808296
      ] < 10^-11,
      Abs[
        VillainMonopoleGasExpectation[
          0.7,
          RectangleSurface[{1, 2}, {2, 1}, {3, 3, 3}],
          Append[
            VillainMonopoleShapes[1, {3, 3, 3}],
            PeriodicCochain[2, {3, 3, 3}, <|{{0, 0, 0}, {1, 2}} -> 1, {{1, 1, 0}, {1, 2}} -> -1|>]
          ],
          {3, 3, 3},
          Method -> "Translations"
        ] - 0.40559215981914704
      ] < 10^-11
    },
    With[{dims = {16, 16, 16}},
      With[{shapes = VillainMonopoleShapes[1, dims], loop = RectangleSurface[{1, 4}, {2, 4}, dims]},
        {
          Abs[VillainMonopoleGasExpectation[0.7, loop, shapes, dims, Method -> "Translations"] - 0.0154375751561262] < 10^-10,
          Abs[VillainMonopoleGasExpectation[1., loop, shapes, dims, Method -> "Translations"] - 0.05385993975071449] < 10^-10,
          Abs[
            VillainMonopoleGasExpectation[
              0.7, RectangleSurface[{1, 1}, {2, 1}, dims], shapes, dims, Method -> "Translations"
            ] - 0.6208232173217426
          ] < 10^-10
        }
      ]
    ],
    {
      Abs[
        VillainMonopoleGasExpectation[
          0.9, RectangleSurface[{1, 1}, {2, 1}, {8, 8, 8, 8}], VillainMonopoleShapes[1, {8, 8, 8, 8}], {8, 8, 8, 8},
          Method -> "Translations"
        ] - 0.7573341571814493
      ] < 10^-10,
      Abs[
        VillainMonopoleGasExpectation[
          0.9,
          PeriodicCochain[1, {32, 32}, Association[Table[{{i, 0}, {1}} -> 1, {i, 0, 7}]]],
          VillainMonopoleShapes[0, {32, 32}],
          {32, 32},
          Method -> "Translations"
        ] - 0.5277488667753449
      ] < 10^-10
    }
  },
  {
    {3, True, True, True, True, True, True},
    {2, True, True, True, $Failed},
    {True, True},
    {True, True, True},
    {True, True}
  },
  TestID -> "Villain-monopole-translations"
]

(* all pairs of a monopole and an antimonopole (reference/pairs_reference.py):
   the five entries on 3 x 4 (the XY model) and 2 x 3 x 4; the average over
   the sectors against the explicit list of all 276 pairs on 2 x 3 x 4; 16^3,
   where the pair weight is 14 at beta = 1.5 and 0.003 at beta = 2.5; the XY
   model on 32 x 32 *)

VerificationTest[
  With[{
      near = Function[{result, values, tol},
        MapThread[
          Function[{key, value}, Abs[Lookup[result, key] / value - 1] < tol],
          {{"Free", "PairWeight", "Ratio", "FirstOrder", "Exponentiated"}, values}
        ]
      ]
    },
    {
      near[
        VillainMonopolePairExpectation[
          0.6, PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1, {{1, 0}, {2}} -> 1|>], {3, 4}
        ],
        {0.6197416792651474, 0.091809330436548, 0.5977138986940682, 0.5956915429088341, 0.5961522179412335},
        10^-10
      ],
      With[{dims = {2, 3, 4}},
        With[{
            two = PeriodicCochain[2, dims, <|{{0, 0, 0}, {2, 3}} -> 1, {{0, 1, 0}, {2, 3}} -> 1|>],
            cubes = Map[First, LCells[dims, 3]]
          },
          {
            near[
              VillainMonopolePairExpectation[4 / 5, two, dims],
              {0.4401119123468899, 0.7443038526402433, 0.3987066063164239, 0.3678884775181998, 0.37350321398636244},
              10^-10
            ],
            Abs[
              Lookup[VillainMonopolePairExpectation[0.8, two, dims], "Ratio"] -
                VillainMonopoleGasExpectation[
                  0.8,
                  two,
                  Map[
                    Function[pair, VillainMonopoleField[Association[pair[[1]] -> -1, pair[[2]] -> 1], dims]],
                    Subsets[cubes, {2}]
                  ],
                  dims,
                  Method -> "Fourier"
                ]
            ] < 10^-10
          }
        ]
      ],
      With[{dims = {16, 16, 16}},
        With[{loop = RectangleSurface[{1, 4}, {2, 4}, dims]},
          {
            near[
              VillainMonopolePairExpectation[1.5, loop, dims],
              {0.14358992806698562, 13.858940250315339, 0.13808060019863772, 0.0617271544518069, 0.0811944181639496},
              10^-8
            ],
            near[
              VillainMonopolePairExpectation[2.5, loop, dims],
              {0.3135791044212046, 0.0028599368640257372, 0.31356121364292555, 0.3135611624764292, 0.3135611629897084},
              10^-8
            ]
          }
        ]
      ],
      near[
        VillainMonopolePairExpectation[
          1.5, PeriodicCochain[1, {32, 32}, Association[Table[{{i, 0}, {1}} -> 1, {i, 0, 7}]]], {32, 32}
        ],
        {0.6829637189481677, 0.00153044238054765, 0.6829530781779709, 0.6829530618928852, 0.6829530619760318},
        10^-8
      ],
      {
        VillainMonopolePairExpectation[1., PeriodicCochain[1, {2, 3, 4}, <|{{0, 0, 0}, {1}} -> 1|>], {2, 3, 4}],
        Keys[VillainMonopolePairExpectation[1., PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1|>], {3, 4}]]
      }
    }
  ],
  {
    {True, True, True, True, True},
    {{True, True, True, True, True}, True},
    {{True, True, True, True, True}, {True, True, True, True, True}},
    {True, True, True, True, True},
    {$Failed, {"Free", "PairWeight", "Ratio", "FirstOrder", "Exponentiated"}}
  },
  TestID -> "Villain-monopole-pair-expectation"
]

(* the dual cochain (reference/thooft_reference.py): its cells and signs on
   2 x 3 x 4; the integral of the cup product with the dual is the sum of the
   products; the sum of the squares; applied twice (the sign is -1 for a
   1-cochain in two dimensions); the exact and the coexact parts are
   exchanged *)

VerificationTest[
  With[{dims = {2, 3, 4}},
    With[{
        c = PeriodicCochain[2, dims,
          <|{{0, 0, 0}, {1, 2}} -> 1, {{1, 2, 3}, {1, 3}} -> -2, {{0, 1, 2}, {2, 3}} -> 3|>],
        b = PeriodicCochain[2, dims,
          <|{{0, 0, 0}, {1, 2}} -> 4, {{1, 2, 3}, {1, 3}} -> 1, {{1, 1, 1}, {2, 3}} -> 6|>],
        e = PeriodicCochain[1, {3, 4}, <|{{0, 0}, {1}} -> 1, {{2, 3}, {2}} -> 5|>]
      },
      With[{star = VillainDualCochain[c, dims]},
        With[{
            twice = VillainDualCochain[star, dims],
            back = VillainDualCochain[VillainDualCochain[e, {3, 4}], {3, 4}]
          },
          {
            CochainDegree[star],
            Map[
              Function[cell, CochainValue[star, cell[[1]], cell[[2]]]],
              {{{1, 1, 0}, {3}}, {{0, 2, 0}, {2}}, {{0, 2, 3}, {1}}, {{0, 0, 0}, {3}}}
            ],
            CochainIntegrate[Cup[b, star], dims],
            Total[Map[Function[cell, CochainValue[star, cell[[1]], cell[[2]]]^2], LCells[dims, 1]]],
            AllTrue[
              LCells[dims, 2],
              Function[cell, CochainValue[twice, cell[[1]] + 1, cell[[2]]] === CochainValue[c, cell[[1]], cell[[2]]]]
            ],
            {CochainValue[back, {1, 1}, {1}], CochainValue[back, {0, 0}, {2}], CochainValue[back, {0, 0}, {1}]},
            {
              VillainMonopoleEnergy[c, dims], VillainSelfEnergy[star, dims],
              VillainSelfEnergy[c, dims], VillainMonopoleEnergy[star, dims]
            },
            CochainValue[
              VillainDualCochain[RectangleSurface[{1, 1}, {2, 1}, {2, 2, 2, 2}], {2, 2, 2, 2}],
              {1, 1, 0, 0},
              {3, 4}
            ],
            VillainDualCochain[Cochain[3, Function[{y, s}, 1]], {2, 3}]
          }
        ]
      ]
    ]
  ],
  {
    1,
    {1, 2, 3, 0},
    2,
    14,
    True,
    {-1, -5, 0},
    {176809 / 41580, 176809 / 41580, 95264 / 10395, 95264 / 10395},
    1,
    $Failed
  },
  TestID -> "Villain-dual-cochain"
]

(* the 't Hooft operator together with the Wilson operator, and the duality
   that exchanges them (reference/thooft_reference.py).  On 2 x 2 x 3 the
   gauge theory against the scalar at the dual coupling: with exact couplings
   to 25 digits, and with machine numbers; the 't Hooft operator alone against
   the Wilson operator of the dual cochain; a Wilson operator of the charge
   1/2 whose surface crosses the Dirac sheet once, where the two sides differ
   by the sign Exp[-2 Pi I / 2].  The XY-type model on 3 x 3.  Four dimensions
   at the self-dual coupling 1 / (2 Pi), where the 't Hooft operator of the
   dual of a plaquette equals the Wilson loop of the plaquette *)

VerificationTest[
  {
    With[{dims = {2, 2, 3}},
      With[{
          s = RectangleSurface[{1, 1}, {2, 2}, dims],
          n = PeriodicCochain[2, dims, <|{{0, 0, 1}, {1, 2}} -> 1, {{1, 0, 0}, {1, 3}} -> -1|>],
          m = PeriodicCochain[2, dims, <|{{0, 0, 0}, {1, 2}} -> 1, {{1, 0, 0}, {1, 3}} -> -1|>],
          dual = Function[{beta, u, v},
            VillainTHooftExpectation[
              VillainDualCoupling[beta], VillainDualCochain[v, dims], -VillainDualCochain[u, dims], dims
            ]
          ]
        },
        {
          Abs[N[VillainTHooftExpectation[1 / 2, s, n, dims], 30] - N[dual[1 / 2, s, n], 30]] < 10^-25,
          Abs[
            N[VillainTHooftExpectation[1 / 2, s, n, dims], 30] -
              (0.0004558726173105576 + 0.00021953668190612214 I)
          ] < 10^-14,
          Abs[
            N[VillainTHooftExpectation[1 / 2, n, dims], 30] -
              N[VillainExpectation[VillainDualCoupling[1 / 2], VillainDualCochain[n, dims], dims], 30]
          ] < 10^-25,
          Abs[N[VillainTHooftExpectation[1 / 2, n, dims], 30] - 0.001225140562106116] < 10^-14,
          Abs[VillainTHooftExpectation[0.37, s, n, dims] / dual[0.37, s, n] - 1] < 10^-10,
          Abs[
            VillainTHooftExpectation[0.37, s, n, dims] - (0.002037532201585291 + 0.0009812237932865014 I)
          ] < 10^-13,
          Abs[VillainTHooftExpectation[0.37, n, dims] - 0.00821926215351906] < 10^-13,
          Abs[N[VillainTHooftExpectation[1 / 2, s / 2, m, dims], 30] + N[dual[1 / 2, s / 2, m], 30]] < 10^-25,
          Abs[
            N[VillainTHooftExpectation[1 / 2, s / 2, m, dims], 30] -
              (-0.00012111600371818132 - 0.0003177176572707163 I)
          ] < 10^-14,
          VillainTHooftExpectation[1 / 2, PeriodicCochain[1, dims, <|{{0, 0, 0}, {1}} -> 1|>], n, dims]
        }
      ]
    ],
    With[{dims = {3, 3}},
      With[{
          s = PeriodicCochain[1, dims, <|{{0, 0}, {1}} -> 1, {{1, 0}, {2}} -> 1|>],
          n = PeriodicCochain[1, dims, <|{{2, 1}, {2}} -> 1|>]
        },
        With[{value = N[VillainTHooftExpectation[1 / 4, s, n, dims], 30]},
          {
            Abs[
              value -
                N[
                  VillainTHooftExpectation[
                    VillainDualCoupling[1 / 4], VillainDualCochain[n, dims], -VillainDualCochain[s, dims], dims
                  ],
                  30
                ]
            ] < 10^-25,
            Abs[value - (0.01855157945071093 - 0.0031145828663275105 I)] < 10^-14
          }
        ]
      ]
    ],
    With[{dims = {2, 2, 2, 2}, beta = 1 / (2 Pi)},
      With[{
          s = RectangleSurface[{1, 1}, {2, 1}, dims],
          n = PeriodicCochain[2, dims, <|{{0, 0, 0, 0}, {3, 4}} -> 1, {{1, 0, 1, 0}, {1, 3}} -> 1|>]
        },
        With[{value = N[VillainTHooftExpectation[beta, s, n, dims], 30]},
          {
            VillainDualCoupling[beta] == beta,
            Abs[
              value -
                N[
                  VillainTHooftExpectation[beta, VillainDualCochain[n, dims], -VillainDualCochain[s, dims], dims],
                  30
                ]
            ] < 10^-25,
            Abs[value - (0.010324430624168383 - 0.0010168676610380273 I)] < 10^-14,
            Abs[
              N[VillainTHooftExpectation[beta, VillainDualCochain[s, dims], dims], 30] -
                N[VillainExpectation[beta, s, dims], 30]
            ] < 10^-25,
            Abs[N[VillainExpectation[beta, s, dims], 30] - 0.2110774711362464] < 10^-14
          }
        ]
      ]
    ]
  },
  {
    {True, True, True, True, True, True, True, True, True, $Failed},
    {True, True},
    {True, True, True, True, True}
  },
  TestID -> "Villain-thooft-duality"
]

(* the same on large lattices, by Fourier transformation
   (reference/thooft_reference.py): the correlation function of a vortex and
   an antivortex on 32 x 32 against the correlation function of the two ends
   of the path at the dual coupling, and its values at beta = 2 / Pi; a
   monopole and an antimonopole on 16^3 against the dual scalar, and a Wilson
   loop together with such a pair against its dual; on 8^4 at the self-dual
   coupling the 't Hooft loop equals the Wilson loop *)

VerificationTest[
  {
    With[{dims = {32, 32}},
      With[{
          string = Function[r,
            VillainDualCochain[
              PeriodicCochain[1, dims, Association[Table[{{i, 0}, {1}} -> 1, {i, 0, r - 1}]]], dims
            ]
          ],
          line = PeriodicCochain[1, dims, Association[Table[{{i, 0}, {1}} -> 1, {i, 0, 7}]]]
        },
        {
          Abs[
            VillainTHooftExpectation[0.8, string[8], dims, Method -> "Fourier"] /
              VillainExpectation[VillainDualCoupling[0.8], line, dims, Method -> "Fourier"] - 1
          ] < 10^-9,
          Abs[
            VillainTHooftExpectation[0.8, string[8], dims, Method -> "Fourier"] / (5.324352712751716*^-9) - 1
          ] < 10^-8,
          MapThread[
            Function[{r, value},
              Abs[VillainTHooftExpectation[2 / Pi, string[r], dims, Method -> "Fourier"] / value - 1] < 10^-8
            ],
            {
              {1, 2, 4, 8, 16},
              {
                0.0018560235311012455, 0.00010545375120502086, 5.640530565955208*^-6,
                2.610063088370661*^-7, 1.2118821177680378*^-8
              }
            }
          ]
        }
      ]
    ],
    With[{dims = {16, 16, 16}},
      With[{
          sheet = VillainMonopoleField[<|{0, 0, 0} -> -1, {4, 0, 0} -> 1|>, dims],
          inside = VillainMonopoleField[<|{0, 1, 1} -> -1, {4, 1, 1} -> 1|>, dims],
          loop = RectangleSurface[{2, 4}, {3, 4}, dims]
        },
        With[{
            pair = VillainTHooftExpectation[1., sheet, dims, Method -> "Fourier"],
            both = VillainTHooftExpectation[1., loop, inside, dims, Method -> "Fourier"]
          },
          {
            Abs[pair / 0.00010631987842940851 - 1] < 10^-8,
            Abs[
              pair / VillainExpectation[
                VillainDualCoupling[1.], VillainDualCochain[sheet, dims], dims, Method -> "Fourier"
              ] - 1
            ] < 10^-9,
            Abs[both / (-2.511815132123262*^-6 - 5.190006158908168*^-6 I) - 1] < 10^-7,
            Abs[
              both / VillainTHooftExpectation[
                VillainDualCoupling[1.], VillainDualCochain[inside, dims], -VillainDualCochain[loop, dims], dims,
                Method -> "Fourier"
              ] - 1
            ] < 10^-8
          }
        ]
      ]
    ],
    With[{dims = {8, 8, 8, 8}},
      With[{rect = RectangleSurface[{1, 2}, {2, 2}, dims]},
        With[{
            thooft = VillainTHooftExpectation[
              1 / (2 Pi), VillainDualCochain[rect, dims], dims, Method -> "Fourier"
            ],
            wilson = VillainExpectation[1 / (2 Pi), rect, dims, Method -> "Fourier"]
          },
          {Abs[thooft / wilson - 1] < 10^-9, Abs[wilson / 0.013555141260585397 - 1] < 10^-8}
        ]
      ]
    ]
  },
  {
    {True, True, {True, True, True, True, True}},
    {True, True, True, True},
    {True, True}
  },
  TestID -> "Villain-thooft-large"
]

(* the theta term on the torus with four directions
   (reference/theta_reference.py): Z(beta, theta) / Z(beta, 0) and its period;
   on lattices with equal sides it does not depend on the side length; the
   dual coupling; Z (2 Pi beta)^(3 V / 2) does not change under
   theta -> theta + 2 Pi and under tau -> -1 / tau *)

VerificationTest[
  With[{
      invariant = Function[{b, t, lat},
        VillainLogPartitionFunction[b, 1, lat] + Log[VillainThetaFactor[b, t, lat]] +
          (3 / 2) * Apply[Times, lat] * Log[2 Pi b]
      ]
    },
    {
      MapThread[
        Function[{theta, value}, Abs[VillainThetaFactor[1 / 4, theta, {2, 2, 2, 2}] / value - 1] < 10^-10],
        {{1, Pi, 2 Pi - 1, 2 Pi}, {0.9997227349630876, 0.998794083409988, 0.9997227349630876, 1.}}
      ],
      MapThread[
        Function[{theta, value}, Abs[VillainThetaFactor[0.3, theta, {2, 2, 2, 3}] / value - 1] < 10^-10],
        {{1, Pi}, {0.9999857804415461, 0.9999381375278212}}
      ],
      MapThread[
        Function[{b, value}, Abs[VillainThetaFactor[b, Pi, {8, 8, 8, 8}] / value - 1] < 10^-10],
        {{0.1, 1 / (2 Pi), 0.3}, {0.7426151649992363, 0.9625076434204559, 0.9998294055690857}}
      ],
      VillainThetaFactor[0.1, Pi, {3, 3, 3, 3}] == VillainThetaFactor[0.1, Pi, {8, 8, 8, 8}],
      VillainThetaDualCoupling[3 / 10, 0] == {VillainDualCoupling[3 / 10], 0},
      VillainThetaDualCoupling[1 / (2 Pi), 0] == {1 / (2 Pi), 0},
      Max[Abs[VillainThetaDualCoupling[0.2, 1.5] - {0.1222396850460818, -0.9167976378456135}]] < 10^-13,
      Map[
        Function[pair,
          With[{sides = First[pair], dual = VillainThetaDualCoupling[0.2, 1.5]},
            With[{base = invariant[0.2, 1.5, sides]},
              {
                Abs[base - Last[pair]] < 10^-8,
                Abs[invariant[0.2, 1.5 + 2 Pi, sides] - base] < 10^-8,
                Abs[invariant[First[dual], Last[dual], sides] - base] < 10^-8,
                Abs[invariant[First[dual], Last[dual] + 2 Pi, sides] - base] < 10^-8
              }
            ]
          ]
        ],
        {{{2, 2, 2, 3}, 132.22720934838785}, {{4, 4, 4, 4}, 1372.6566558944546}}
      ]
    }
  ],
  {
    {True, True, True, True},
    {True, True},
    {True, True, True},
    True,
    True,
    True,
    True,
    {{True, True, True, True}, {True, True, True, True}}
  },
  TestID -> "Villain-theta-factor"
]

(* Wilson operators with the theta term (reference/theta_reference.py): on
   2 x 2 x 2 x 3 three plaquettes, two of them in complementary planes, with
   the exact self energy and by Fourier transformation; the value at theta = 0
   is VillainExpectation, and the values are even in theta with the period
   2 Pi; on 4^4 a 2 x 2 loop, and two loops in complementary planes *)

VerificationTest[
  {
    With[{dims = {2, 2, 2, 3}},
      With[{
          s = PeriodicCochain[2, dims,
            <|{{0, 0, 0, 0}, {1, 2}} -> 1, {{1, 0, 1, 2}, {3, 4}} -> 1, {{0, 1, 0, 1}, {1, 3}} -> -1|>]
        },
        {
          MapThread[
            Function[{theta, value}, Abs[VillainThetaExpectation[0.3, theta, s, dims] / value - 1] < 10^-9],
            {
              {0, 1.3, Pi, -1.3, 1.3 + 2 Pi},
              {0.09038934710660156, 0.09039071248609434, 0.09039307510443527, 0.09039071248609434, 0.09039071248609434}
            }
          ],
          Abs[VillainThetaExpectation[0.3, 0, s, dims] - VillainExpectation[0.3, s, dims]] < 10^-12,
          Abs[
            VillainThetaExpectation[0.3, 1.3, s, dims, Method -> "Fourier"] /
              VillainThetaExpectation[0.3, 1.3, s, dims] - 1
          ] < 10^-10,
          VillainThetaExpectation[0.3, 1., PeriodicCochain[1, dims, <|{{0, 0, 0, 0}, {1}} -> 1|>], dims]
        }
      ]
    ],
    With[{dims = {4, 4, 4, 4}},
      With[{rect = RectangleSurface[{1, 2}, {2, 2}, dims], other = RectangleSurface[{3, 2}, {4, 2}, dims]},
        {
          MapThread[
            Function[{theta, value},
              Abs[VillainThetaExpectation[0.3, theta, rect, dims, Method -> "Fourier"] / value - 1] < 10^-9
            ],
            {{0, Pi}, {0.11159861671813923, 0.11160496347413702}}
          ],
          MapThread[
            Function[{theta, value},
              Abs[VillainThetaExpectation[0.3, theta, rect + other, dims, Method -> "Fourier"] / value - 1] < 10^-9
            ],
            {{0, Pi, Pi / 2, -Pi / 2}, {0.012454251253402146, 0.012454959542592145, 0.012454605387954381, 0.012454605387954381}}
          ],
          Abs[
            VillainThetaExpectation[0.3, 0, rect, dims, Method -> "Fourier"] -
              VillainExpectation[0.3, rect, dims, Method -> "Fourier"]
          ] < 10^-12
        }
      ]
    ]
  },
  {
    {{True, True, True, True, True}, True, True, $Failed},
    {{True, True}, {True, True, True, True}, True}
  },
  TestID -> "Villain-theta-expectation"
]

(* the surface that the theta term attaches to a 't Hooft operator
   (reference/dyon_reference.py): its cells on 2 x 2 x 2 x 3, the sum of the
   squares, the sum of n cup n, the pairing with s, and the identity
   sum of (s cup u + u cup s) = 2 <s, B u> *)

VerificationTest[
  With[{dims = {2, 2, 2, 3}},
    With[{
        n = PeriodicCochain[2, dims, <|{{0, 0, 0, 0}, {1, 2}} -> 1, {{1, 1, 0, 0}, {3, 4}} -> 1|>],
        s = PeriodicCochain[2, dims, <|{{0, 0, 0, 0}, {1, 2}} -> 1, {{1, 1, 0, 2}, {2, 4}} -> 1|>],
        u = PeriodicCochain[2, dims,
          <|{{1, 1, 0, 0}, {3, 4}} -> 3, {{0, 1, 0, 1}, {1, 3}} -> 2, {{1, 0, 1, 2}, {2, 4}} -> -1|>]
      },
      With[{
          surface = VillainWittenSurface[n, dims],
          other = VillainWittenSurface[u, dims],
          pairing = Function[{f, h},
            Total[
              Map[
                Function[cell, CochainValue[f, cell[[1]], cell[[2]]] * CochainValue[h, cell[[1]], cell[[2]]]],
                LCells[dims, 2]
              ]
            ]
          ]
        },
        {
          Map[
            Function[cell, CochainValue[surface, cell[[1]], cell[[2]]]],
            {
              {{0, 0, 0, 0}, {1, 2}}, {{0, 0, 1, 2}, {3, 4}}, {{1, 1, 0, 0}, {3, 4}}, {{1, 1, 1, 1}, {1, 2}},
              {{0, 0, 0, 0}, {3, 4}}
            }
          ],
          pairing[surface, surface],
          CochainIntegrate[Cup[n, n], dims],
          pairing[s, surface],
          {CochainIntegrate[Cup[s, u] + Cup[u, s], dims], 2 * pairing[s, other]},
          pairing[s, other] === pairing[VillainWittenSurface[s, dims], u],
          VillainWittenSurface[PeriodicCochain[1, dims, <|{{0, 0, 0, 0}, {1}} -> 1|>], dims]
        }
      ]
    ]
  ],
  {{1 / 2, 1 / 2, 1 / 2, 1 / 2, 0}, 1, 1, 1 / 2, {3, 3}, True, $Failed},
  TestID -> "Villain-witten-surface"
]

(* 't Hooft operators with the theta term (reference/dyon_reference.py): on
   2 x 2 x 2 x 3 with a Wilson operator and alone; theta = 0 gives
   VillainTHooftExpectation; under theta -> theta + 2 Pi the value becomes
   minus the value with the surface s - B n (the sum of n cup n is 1).  On 4^4
   the 't Hooft loop around a 2 x 2 rectangle of the dual lattice, alone and
   with a Wilson loop; its monopole energy and the self energy of B n *)

VerificationTest[
  {
    With[{dims = {2, 2, 2, 3}},
      With[{
          n = PeriodicCochain[2, dims, <|{{0, 0, 0, 0}, {1, 2}} -> 1, {{1, 1, 0, 0}, {3, 4}} -> 1|>],
          s = PeriodicCochain[2, dims, <|{{0, 0, 0, 0}, {1, 2}} -> 1, {{1, 1, 0, 2}, {2, 4}} -> 1|>]
        },
        {
          MapThread[
            Function[{theta, both, alone},
              {
                Abs[VillainDyonExpectation[0.6, theta, s, n, dims] / both - 1] < 10^-8,
                Abs[VillainDyonExpectation[0.6, theta, n, dims] / alone - 1] < 10^-8
              }
            ],
            {
              {0, 1.3, Pi},
              {
                -1.9506101296775487*^-6 + 7.056951264028805*^-7 I,
                -2.104666854118414*^-6 + 6.442200654522618*^-7 I,
                -2.2029987235945553*^-6 + 5.058820931699138*^-7 I
              },
              {
                4.467760715514298*^-6,
                4.387882311483776*^-6 + 2.1999326096736864*^-7 I,
                4.020938484327284*^-6 + 4.905916948009625*^-7 I
              }
            }
          ],
          Abs[
            VillainDyonExpectation[0.6, 0, s, n, dims] /
              VillainTHooftExpectation[0.6, s, n, dims, Method -> "Fourier"] - 1
          ] < 10^-10,
          Abs[
            VillainDyonExpectation[0.6, 1.3 + 2 Pi, s, n, dims] /
              VillainDyonExpectation[0.6, 1.3, s - VillainWittenSurface[n, dims], n, dims] + 1
          ] < 10^-9,
          VillainDyonExpectation[0.6, 1., PeriodicCochain[1, dims, <|{{0, 0, 0, 0}, {1}} -> 1|>], n, dims]
        }
      ]
    ],
    With[{dims = {4, 4, 4, 4}},
      With[{
          loop = VillainDualCochain[RectangleSurface[{1, 2}, {2, 2}, dims], dims],
          wilson = RectangleSurface[{3, 2}, {4, 2}, dims]
        },
        {
          MapThread[
            Function[{theta, value}, Abs[VillainDyonExpectation[0.3, theta, loop, dims] / value - 1] < 10^-8],
            {
              {0, Pi / 2, Pi, 2 Pi},
              {0.0003044021913140814, 0.0002841407960928459, 0.000231142258053469, 0.00010141826474726065}
            }
          ],
          MapThread[
            Function[{theta, value},
              Abs[VillainDyonExpectation[0.3, theta, wilson, loop, dims] / value - 1] < 10^-8
            ],
            {
              {0, Pi / 2},
              {
                3.0205600061899983*^-5 + 1.2023818471058394*^-5 I,
                2.8200556831603323*^-5 + 1.1220840868629201*^-5 I
              }
            }
          ],
          Abs[VillainMonopoleEnergy[loop, dims, Method -> "Fourier"] - 1.3125] < 10^-10,
          Abs[VillainSelfEnergy[VillainWittenSurface[loop, dims], dims, Method -> "Fourier"] - 0.65625] < 10^-10
        }
      ]
    ]
  },
  {
    {{{True, True}, {True, True}, {True, True}}, True, True, $Failed},
    {{True, True, True, True}, {True, True}, True, True}
  },
  TestID -> "Villain-dyon-expectation"
]

(* the nonzero eigenvalues of d^T d and the Reidemeister torsion of
   Eq. (5.12) of arXiv:2410.11034 (reference/xuchen_reference.py): the
   product of the nonzero eigenvalues from the characteristic polynomial of
   the matrix of the coboundary, on 2 x 3 and 2 x 2 x 2, against
   (V tau)^Binomial[d - 1, k]; det'(d_2) = det'(d_0) with three directions;
   the torsion is 1 for two or more directions *)

VerificationTest[
  With[{
      direct = Function[{k, dims},
        With[{cells = LCells[dims, k], faces = LCells[dims, k + 1]},
          With[{
              matrix = Transpose[
                Map[
                  Function[cell,
                    With[{db = Coboundary[PeriodicCochain[k, dims, <|{cell[[1]], cell[[2]]} -> 1|>]]},
                      Map[Function[face, CochainValue[db, face[[1]], face[[2]]]], faces]
                    ]
                  ],
                  cells
                ]
              ]
            },
            Abs[First[DeleteCases[CoefficientList[CharacteristicPolynomial[Transpose[matrix] . matrix, t], t], 0]]]
          ]
        ]
      ]
    },
    {
      Map[Function[k, direct[k, {2, 3}]], {0, 1}],
      Map[Function[k, direct[k, {2, 2, 2}]], {0, 1, 2}],
      Map[Function[k, CoboundaryPseudoDeterminant[k, {2, 3}]], {0, 1}],
      Map[Function[k, CoboundaryPseudoDeterminant[k, {2, 2, 2}]], {0, 1, 2}],
      Map[Function[k, CoboundaryPseudoDeterminant[k, {2, 2, 3}]], {0, 1, 2}],
      CoboundaryPseudoDeterminant[0, {2, 2, 2}] === 8 * TorusSpanningTreeCount[{2, 2, 2}],
      Map[TorusReidemeisterTorsion, {{2, 2, 2}, {2, 2, 3}, {3, 4, 5}, {2, 3}, {2, 2, 2, 2}, {5}}],
      CoboundaryPseudoDeterminant[3, {2, 2, 2}]
    }
  ],
  {
    {1764, 1764},
    {393216, 154618822656, 393216},
    {1764, 1764},
    {393216, 154618822656, 393216},
    {334680192, 112010830917156864, 334680192},
    True,
    {1, 1, 1, 1, 1, 5},
    $Failed
  },
  TestID -> "Villain-reidemeister-torsion"
]

(* the Grassmann integral of Chen and Tata, Eqs. (51), (52) of
   arXiv:2106.05274 (reference/chentata_reference.py): with the weight 1 for
   theta-bar theta it is GuWenGrassmannSign; with the weight 1 for
   theta theta-bar it is GuWenGrassmannSign with the boundary conditions
   (-1)^L.  The fields are the eight flux classes and the same with the
   coboundary of four links added *)

VerificationTest[
  Map[
    Function[dims,
      With[{
          tabulate = Function[c,
            PeriodicCochain[2, dims,
              Association[
                Map[
                  Function[cell, {cell[[1]], cell[[2]]} -> CochainValue[c, cell[[1]], cell[[2]]]],
                  LCells[dims, 2]
                ]
              ]
            ]
          ],
          fluxes = Map[
            Function[bits,
              THooftFluxCochain[
                {{0, bits[[1]], bits[[2]]}, {-bits[[1]], 0, bits[[3]]}, {-bits[[2]], -bits[[3]], 0}}, dims
              ]
            ],
            Tuples[{0, 1}, 3]
          ],
          twist = Coboundary[
            PeriodicCochain[1, dims,
              <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1, {{1, 1, 2}, {3}} -> 1, {{0, 1, 1}, {2}} -> 1|>]
          ],
          signs = Map[Function[len, (-1)^len], dims]
        },
        With[{moved = Map[Function[f, tabulate[f + twist]], fluxes]},
          With[{fields = Join[fluxes, moved]},
            {
              Map[Function[f, ChenTataGrassmannSign[dims][f]], fields] ===
                Map[Function[f, GuWenGrassmannSign[dims][f]], fields],
              Map[Function[f, ChenTataGrassmannSign[dims, "ThetaThetaBar"][f]], fields] ===
                Map[Function[f, GuWenGrassmannSign[dims, signs][f]], fields],
              Map[Function[f, ChenTataGrassmannSign[dims][f]], fluxes],
              Map[Function[f, ChenTataGrassmannSign[dims][f]], moved],
              ChenTataGrassmannSign[dims][tabulate[twist]]
            }
          ]
        ]
      ]
    ],
    {{3, 3, 3}, {3, 3, 4}, {4, 4, 4}}
  ],
  {
    {True, True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1, 1, -1, 1, -1, 1, 1}, -1},
    {True, True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1, 1, -1, 1, -1, 1, 1}, -1},
    {True, True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1, 1, -1, 1, -1, 1, 1}, -1}
  },
  TestID -> "Villain-chen-tata-grassmann"
]

(* the Chern-Simons term of Xu and Chen, Eq. (2.6) of arXiv:2410.11034, and
   its change (2.8), (2.9) under the 1-form gauge transformation
   (reference/xuchen_reference.py): their s is the integer field n here, their
   n is the m of VillainLargeGaugeTransform, their Lagrange multiplier is phi *)

VerificationTest[
  With[{a = Cochain[1, fa], n = Cochain[2, fn], m = Cochain[1, fm], phi = Cochain[0, fp]},
    With[{
        lagrangian = Function[{conn, flux},
          (kk / (4 Pi)) (Cup[conn, Coboundary[conn]] - Cup[conn, 2 Pi flux] - Cup[2 Pi flux, conn])
        ]
      },
      {
        CochainEqualQ[
          VillainChernSimons[kk][VillainField[a, n], phi],
          lagrangian[a, n] - (kk / 2) HigherCup[1][a, Coboundary[n]] + Cup[phi, Coboundary[n]],
          3
        ],
        CochainEqualQ[
          lagrangian[a + 2 Pi m, n + Coboundary[m]] - lagrangian[a, n],
          -(kk / 2) Coboundary[Cup[m, a]] - kk Pi (Cup[m, n] + Cup[n, m] + Cup[Coboundary[m], m]),
          3
        ],
        CochainEqualQ[
          ChernSimonsLargeGaugeAnomaly[m, n] - HigherCup[1][m, Coboundary[n]],
          Cup[m, n] + Cup[n, m] + Cup[Coboundary[m], m],
          3
        ]
      }
    ]
  ],
  {True, True, True},
  TestID -> "Villain-xu-chen-action"
]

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

(* the fermion path integral of J.-Y. Chen, Eqs. (82), (83) of
   arXiv:1902.06756 (reference/chentata_reference.py): it equals
   GuWenGrassmannSign on the eight flux classes and on the same with the
   coboundary of four links added; on that coboundary dm it is
   (-1)^(sum of dm cup m), which cancels the change of the Chern-Simons term
   at odd level *)

VerificationTest[
  Map[
    Function[dims,
      With[{
          tabulate = Function[c,
            PeriodicCochain[2, dims,
              Association[
                Map[
                  Function[cell, {cell[[1]], cell[[2]]} -> CochainValue[c, cell[[1]], cell[[2]]]],
                  LCells[dims, 2]
                ]
              ]
            ]
          ],
          fluxes = Map[
            Function[bits,
              THooftFluxCochain[
                {{0, bits[[1]], bits[[2]]}, {-bits[[1]], 0, bits[[3]]}, {-bits[[2]], -bits[[3]], 0}}, dims
              ]
            ],
            Tuples[{0, 1}, 3]
          ],
          links = PeriodicCochain[1, dims,
            <|{{0, 0, 0}, {1}} -> 1, {{1, 0, 0}, {2}} -> 1, {{1, 1, 2}, {3}} -> 1, {{0, 1, 1}, {2}} -> 1|>]
        },
        With[{twist = tabulate[Coboundary[links]]},
          With[{fields = Join[fluxes, Map[Function[f, tabulate[f + twist]], fluxes]]},
            {
              Map[Function[f, ChenFermionSign[dims][f]], fields] ===
                Map[Function[f, GuWenGrassmannSign[dims][f]], fields],
              Map[Function[f, ChenFermionSign[dims][f]], fluxes],
              {ChenFermionSign[dims][twist], (-1)^CochainIntegrate[Cup[Coboundary[links], links], dims]}
            }
          ]
        ]
      ]
    ],
    {{3, 3, 3}, {3, 3, 4}, {4, 4, 4}}
  ],
  {
    {True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1}},
    {True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1}},
    {True, {1, -1, -1, -1, -1, -1, -1, 1}, {-1, -1}}
  },
  TestID -> "Villain-chen-fermion-sign"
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

(* ---------------------------------------------------------------------- *)
(* background fields of the 1-form symmetry                               *)
(* ---------------------------------------------------------------------- *)

(* the level k is the level k N^2 with fluxes in Z / N.  With the flux
   n + b / N the inflow term k Pi Q(n) becomes
   k Pi (Q(n) + X(n, b) / N + Q(b) / N^2); the cross term X is, for closed n
   and db a multiple of N, a coboundary plus N times an even cochain *)

VerificationTest[
  With[{
      a = Cochain[1, fa], n = Cochain[2, fn], phi = Cochain[0, fp], b = Cochain[2, fb],
      qq = Function[u, Cup[u, u] + HigherCup[1][u, Coboundary[u]]]
    },
    With[{
        cross = Cup[n, b] + Cup[b, n] + HigherCup[1][n, Coboundary[b]] + HigherCup[1][b, Coboundary[n]],
        shifted = n + b / 3
      },
      With[{
          lhs = Coboundary[VillainChernSimons[kk][VillainField[a, shifted], phi]],
          rhs = (kk / (4 Pi)) qq[Coboundary[a] - 2 Pi shifted] -
            kk Pi (qq[n] + cross / 3 + qq[b] / 9) +
            Cup[kk a + Coboundary[phi], Coboundary[shifted]]
        },
        {
          Table[
            CochainEqualQ[
              VillainChernSimons[kk][VillainField[a, n], phi],
              VillainChernSimons[kk num^2][VillainField[a / num, n / num], num phi],
              3
            ],
            {num, {2, 3}}
          ],
          CochainEqualQ[qq[shifted], qq[n] + cross / 3 + qq[b] / 9, 4],
          CochainEqualQ[
            cross,
            2 Cup[b, n] - Coboundary[HigherCup[1][n, b]] + HigherCup[1][Coboundary[n], b] +
              2 HigherCup[1][n, Coboundary[b]] + HigherCup[1][b, Coboundary[n]],
            4
          ],
          SimplexCochainEqualQ[
            cross,
            2 Cup[b, n] - Coboundary[HigherCup[1][n, b]] + HigherCup[1][Coboundary[n], b] +
              2 HigherCup[1][n, Coboundary[b]] + HigherCup[1][b, Coboundary[n]]
          ],
          CochainEqualQ[lhs, rhs, 4],
          SimplexCochainEqualQ[lhs, rhs]
        }
      ]
    ]
  ],
  {{True, True}, True, True, True, True, True},
  TestID -> "Villain-background-field"
]

(* ---------------------------------------------------------------------- *)
(* the Chern number of a band on a mesh of the Brillouin zone              *)
(* ---------------------------------------------------------------------- *)

(* the lattice Chern number of Fukui, Hatsugai and Suzuki
   (arXiv:cond-mat/0503172, Eqs. (7)-(9); reference/fhs_reference.py): the
   link angles are the phases of the overlaps of the states of a band at
   neighboring points of the mesh, and the Chern number is minus the flux of
   VillainFromLinks (Eq. (12) of that paper, with the other sign of the
   integers).  First the lower band of d.sigma with
   d = (sin kx, sin ky, m - cos kx - cos ky) for m = -1.94, -1.5, 0.1, 1 on
   the meshes L = 5 and 6.  The Chern number of the band is -1, -1, 1, 1; the
   mesh L = 5 gives other numbers for the first and the third m
   (reference/meshcondition_reference.py).  The curvature is below Pi on every
   plaquette in all eight cases (Eq. (14) of that paper).  Then the middle
   band of the 3 x 3 Hamiltonian of that paper with the flux 1/3: -2 on the
   3 x 9 mesh; and with the next nearest neighbor hopping t' of
   arXiv:cond-mat/0507466 on the 15 x 45 mesh, -2 at t' = 0.267 and 1 at
   t' = 0.268 *)

VerificationTest[
  With[{
      number = Function[{state, dims},
        With[{
            table = Association[
              Map[Function[x, x -> state[x]], Tuples[Map[Function[len, Range[0, len - 1]], dims]]]
            ]
          },
          With[{
              aa = VillainFromLinks[
                PeriodicCochain[1, dims,
                  Association[
                    Map[
                      Function[c,
                        {c[[1]], c[[2]]} -> Arg[
                          Conjugate[Lookup[table, Key[c[[1]]]]] .
                            Lookup[table, Key[Mod[c[[1]] + UnitVector[2, c[[2, 1]]], dims]]]
                        ]
                      ],
                      LCells[dims, 1]
                    ]
                  ]
                ],
                dims
              ]
            },
            {-THooftFlux[VillainFlux[aa], dims][[1, 2]], VillainAdmissibleQ[aa, dims, Pi]}
          ]
        ]
      ],
      lower = Function[{m, mesh},
        Function[x,
          With[{k = 2. * Pi * x / mesh},
            With[{d = {Sin[k[[1]]], Sin[k[[2]]], m - Cos[k[[1]]] - Cos[k[[2]]]}},
              Normalize[
                (IdentityMatrix[2] -
                    (d[[1]] * PauliMatrix[1] + d[[2]] * PauliMatrix[2] + d[[3]] * PauliMatrix[3]) / Norm[d]) .
                  {1., 0.4 + 0.3 * I}
              ]
            ]
          ]
        ]
      ],
      middle = Function[{hopping, cells},
        Function[x,
          With[{kx = 2. * Pi * x[[1]] / (3 * cells), ky = 2. * Pi * x[[2]] / (3 * cells)},
            With[{
                b = Table[1 + 2 * hopping * Cos[ky - 2. * Pi * (j + 1 / 2) / 3], {j, 1, 3}],
                onsite = Table[-2 * Cos[ky - 2. * Pi * j / 3], {j, 1, 3}]
              },
              With[{
                  es = Eigensystem[
                    {
                      {onsite[[1]], -b[[1]], -b[[3]] * Exp[-3 * I * kx]},
                      {-b[[1]], onsite[[2]], -b[[2]]},
                      {-b[[3]] * Exp[3 * I * kx], -b[[2]], onsite[[3]]}
                    }
                  ]
                },
                es[[2]][[Ordering[Re[es[[1]]]][[2]]]]
              ]
            ]
          ]
        ]
      ]
    },
    {
      Map[
        Function[size, Map[Function[mass, number[lower[mass, size], {size, size}]], {-1.94, -1.5, 0.1, 1.}]],
        {5, 6}
      ],
      number[middle[0., 3], {3, 9}][[1]],
      Map[Function[amplitude, number[middle[amplitude, 15], {15, 45}][[1]]], {0.267, 0.268}]
    }
  ],
  {
    {
      {{0, True}, {-1, True}, {-1, True}, {1, True}},
      {{-1, True}, {-1, True}, {1, True}, {1, True}}
    },
    -2,
    {-2, 1}
  },
  TestID -> "Villain-band-chern-number"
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

(* the U(1) formulas of Sec. 2.2 of J.-Y. Chen, arXiv:2406.06673, in the
   conventions of this layer (reference/su2abelian_reference.py).  The flux
   f = da + 2 Pi s of the paper is the curvature of VillainField[a, n] with
   s = -n.  For ds = 0: the Chern-Simons density C of Eq. (25) is the
   connection of the Deligne product of the field with itself; the density
   I = (f cup f) / (2 Pi)^2 of Eq. (24), which is VillainThetaTerm[2], is
   dC / 2 Pi + s cup s (Eq. (25)); its sum over the four-torus is the sum of
   s cup s, an even integer (Eq. (26)), here twice the Pfaffian of the flux
   z.  The cup product is one of 16 conventions (DisplacedCup): on a closed
   2-cochain they give 8 different values on a hypercube, and their mean is
   the cup product plus the coboundary of a 3-cochain made of the means and
   the differences of the parallel plaquettes of a cube (an identity on any
   lattice) *)

VerificationTest[
  (
    SeedRandom[20261222];
    With[{
        z = {{0, 1, 2, -1}, {-1, 0, 3, 5}, {-2, -3, 0, 7}, {1, -5, -7, 0}},
        dims = {2, 2, 2, 2},
        top = {1, 2, 3, 4},
        closed = Coboundary[Cochain[1, fa]],
        half = Function[{c, x, plane, third},
          (CochainValue[c, x, plane] + CochainValue[c, x + UnitVector[4, third], plane]) / 2
        ],
        step = Function[{c, x, plane, third},
          CochainValue[c, x + UnitVector[4, third], plane] - CochainValue[c, x, plane]
        ]
      },
      With[{
          a = (1 / 3) RandomCochain[1, dims],
          n = THooftFluxCochain[z, dims] + Coboundary[RandomCochain[1, dims]],
          cups = Map[Function[eps, DisplacedCup[eps][closed, closed]], Tuples[{1, -1}, 4]],
          between = Cochain[3,
            Function[{x, s},
              (
                -half[closed, x, {s[[1]], s[[2]]}, s[[3]]] * step[closed, x, {s[[1]], s[[3]]}, s[[2]]] +
                  half[closed, x, {s[[1]], s[[3]]}, s[[2]]] * step[closed, x, {s[[1]], s[[2]]}, s[[3]]] +
                  half[closed, x, {s[[2]], s[[3]]}, s[[1]]] * step[closed, x, {s[[1]], s[[2]]}, s[[3]]]
              ) / 2
            ]
          ]
        },
        With[{
            sflux = -n,
            field = VillainField[a, n]
          },
          With[{
              chern = (1 / (2 Pi)) (Cup[a, Coboundary[a]] + Cup[a, 2 Pi sflux] + Cup[2 Pi sflux, a]),
              density = (1 / (4 Pi^2)) Cup[VillainCurvature[field], VillainCurvature[field]]
            },
            {
              CochainZeroQ[Coboundary[sflux], dims],
              CochainEqualQ[chern, VillainConnection[DeligneProduct[field, field]], dims],
              CochainEqualQ[density, (1 / (2 Pi)) Coboundary[chern] + Cup[sflux, sflux], dims],
              CochainEqualQ[density, VillainThetaTerm[2][field], dims],
              Expand[CochainIntegrate[density, dims]],
              CochainIntegrate[Cup[sflux, sflux], dims],
              Length[Union[Map[Function[c, Expand[CochainValue[c, {0, 0, 0, 0}, top]]], cups]]],
              CochainEqualQ[(1 / 16) Total[cups], Cup[closed, closed] + Coboundary[between], 4]
            }
          ]
        ]
      ]
    ]
  ),
  {True, True, True, True, -12, -12, 8, True},
  TestID -> "Villain-Chen-abelian-instanton-number"
]
