#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Timings of the evaluation on arrays (CochainArray), for compact U(1) link
   variables in four dimensions: the Villain field of a link configuration,
   the admissibility test, the monopoles, the topological charge, the 2 x 2
   Wilson loops and the Polyakov loops.  The configuration has constant
   curvature with the Chern numbers zz (charge -2) plus random noise, in
   machine numbers.

     wolframscript -file Scripts/Benchmark.wls            sides 4, 8, 12, 16
     wolframscript -file Scripts/Benchmark.wls 6 24       the given sides

   For the first side the same quantities are also computed cell by cell, and
   on arrays in exact arithmetic.  This script only prints timings; it is not
   a test. *)

scriptFile = Which[
  StringQ[$InputFileName] && $InputFileName =!= "", $InputFileName,
  ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 0, First[$ScriptCommandLine],
  True, FileNameJoin[{Directory[], "Scripts", "Benchmark.wls"}]
];

root = DirectoryName[ExpandFileName[scriptFile], 2];

sides = If[ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 1,
  Map[ToExpression, Rest[$ScriptCommandLine]],
  {4, 8, 12, 16}
];

Print["Operadica root:   ", root];
Print["Wolfram Language: ", $Version];

PacletDirectoryLoad[root];
Needs["Operadica`"];

If[! MemberQ[$Packages, "Operadica`"],
  Print["Needs could not load the paclet; reading Kernel/Operadica.wl directly."];
  Get[FileNameJoin[{root, "Kernel", "Operadica.wl"}]]
];

zz = {{0, 1, 1, 0}, {-1, 0, 0, 1}, {-1, 0, 0, -1}, {0, -1, 1, 0}};

SeedRandom[20261201];

seconds[t_] := ToString[NumberForm[t, {8, 3}]];

(* link angles in machine numbers: constant curvature plus noise *)
machineLinks[dims_List] :=
  With[{flux = CochainArray[UniformFluxLinks[zz, dims], dims]},
    ArrayCochain[1, dims,
      Association[
        Map[
          Function[mu, {mu} -> N[Lookup[flux[[3]], Key[{mu}]]] + RandomReal[{-0.1, 0.1}, dims]],
          Range[Length[dims]]
        ]
      ]
    ]
  ];

(* link angles in exact numbers: the configuration of the tests *)
exactLinks[dims_List] :=
  CochainArray[
    UniformFluxLinks[zz, dims] +
      Cochain[1,
        Function[{y, s},
          2 Pi (Mod[y[[1]] + 2 y[[2]] + 3 y[[3]] + s[[1]] (1 + y[[1]] y[[2]]) + y[[4]], 7] - 3) / 252
        ]
      ],
    dims
  ];

(* field, admissibility, monopoles, charge: the timings and the results *)
measure[theta_, dims_List] :=
  Module[{field, tField, adm, tAdm, mono, tMono, charge, tCharge},
    {tField, field} = AbsoluteTiming[VillainFromLinks[theta, dims]];
    {tAdm, adm} = AbsoluteTiming[VillainAdmissibleQ[field, dims]];
    {tMono, mono} = AbsoluteTiming[VillainMonopoles[field, dims]];
    {tCharge, charge} = AbsoluteTiming[Expand[CochainIntegrate[VillainThetaTerm[1][field], dims]]];
    Print[
      "    field ", seconds[tField], " s   admissible ", seconds[tAdm], " s   monopoles ", seconds[tMono],
      " s   charge ", seconds[tCharge], " s   total ", seconds[tField + tAdm + tMono + tCharge], " s"
    ];
    Print["    admissible: ", adm, "   monopoles: ", Length[mono], "   charge: ", charge];
  ];

(* the mean of the cosine of the 2 x 2 Wilson loops, and the mean Polyakov
   loop in the direction 4 *)
loops[theta_, dims_List] :=
  Module[{wilson, tWilson, polyakov, tPolyakov},
    {tWilson, wilson} = AbsoluteTiming[WilsonLoopAverage[theta, 2, 2, dims]];
    {tPolyakov, polyakov} = AbsoluteTiming[Mean[Flatten[Exp[I PolyakovLoopAngles[theta, 4, dims]]]]];
    Print["    Wilson loops 2 x 2 ", seconds[tWilson], " s   Polyakov loops ", seconds[tPolyakov], " s"];
    Print["    mean cosine of the 2 x 2 loops: ", wilson, "   mean Polyakov loop: ", polyakov];
  ];

Print[];
Print["on arrays, machine numbers"];
Do[
  With[{dims = ConstantArray[len, 4]},
    With[{theta = machineLinks[dims]},
      Print["  side ", len, "  (", len^4, " sites)"];
      measure[theta, dims];
      loops[theta, dims]
    ]
  ],
  {len, sides}
];

With[{dims = ConstantArray[First[sides], 4]},
  Print[];
  Print["side ", First[sides], ", on arrays, exact numbers"];
  measure[exactLinks[dims], dims];
  Print[];
  Print["side ", First[sides], ", cell by cell, exact numbers"];
  With[{theta = exactLinks[dims]},
    measure[Cochain[1, Function[{x, s}, CochainValue[theta, x, s]]], dims]
  ];
];

Print[];
Print["BENCHMARK DONE"];
