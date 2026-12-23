#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Evaluate the input cells of the notebooks in Examples/ and Templates/ in a
   plain kernel, in order, and report the cells that produce messages or that
   do not give the value written in the text after them.

     wolframscript -file Scripts/RunExamples.wls                   all notebooks
     wolframscript -file Scripts/RunExamples.wls Operadica-Tour    only that one

   This checks that the code of the notebooks runs against the current
   package.  It is not a rendering: graphics and Manipulate are constructed
   but not displayed, and a cell that calls NotebookDirectory (the cell that
   loads the package from the notebook's folder) is skipped, since the package
   is loaded here.  When the text cell after an input cell begins with a value
   (numbers, True, False, lists and associations of them), the result of the
   last expression of the input cell has to be that value, within the digits
   that are written; a text that begins with a word is not compared.  The
   exit code is 0 if no cell produces a message or differs from a value, and
   1 otherwise. *)

scriptFile = Which[
  StringQ[$InputFileName] && $InputFileName =!= "", $InputFileName,
  ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 0, First[$ScriptCommandLine],
  True, FileNameJoin[{Directory[], "Scripts", "RunExamples.wls"}]
];
root = DirectoryName[ExpandFileName[scriptFile], 2];

selected = If[ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 1,
  Rest[$ScriptCommandLine],
  {}
];

Print["Operadica root:   ", root];
Print["Wolfram Language: ", $Version];

PacletDirectoryLoad[root];
Needs["Operadica`"];
If[! MemberQ[$Packages, "Operadica`"],
  Get[FileNameJoin[{root, "Kernel", "Operadica.wl"}]]
];
If[! MemberQ[$Packages, "Operadica`"],
  Print["FATAL: the package did not load."];
  Exit[2]
];

(* the text of the content of a cell.  A cell holds a string (the notebooks
   as they were first written) or boxes (after the front end has saved the
   notebook).  RowBox joins what was typed; boxes with a two-dimensional
   layout are read by the parser and written in InputForm.  The same
   definitions are in Scripts/ExtractTemplates.wls *)
boxText[s_String] := s;
boxText[list_List] := StringJoin[Map[boxText, list]];
boxText[(BoxData | TextData | RowBox)[b_]] := boxText[b];
boxText[(StyleBox | FormBox | TagBox | InterpretationBox | ButtonBox | Cell)[b_, ___]] := boxText[b];
boxText[boxes_] :=
  Quiet[
    Check[
      ToExpression[boxes, StandardForm, Function[e, ToString[Unevaluated[e], InputForm], HoldAll]],
      "(* boxes that could not be read *)"
    ]
  ];

(* the input cells of a notebook file, as strings *)
inputCells[file_String] :=
  Cases[
    Get[file],
    Cell[content_, "Input" | "Code", ___] :>
      StringReplace[boxText[content], {"\[IndentingNewLine]" -> "\n", "\r\n" -> "\n", "\r" -> "\n"}],
    Infinity
  ];

(* for every input cell of a notebook file, the text of the text cell that
   follows it, or "" *)
followingTexts[file_String] :=
  With[{cells = Cases[
        Get[file],
        Cell[content_, style : ("Input" | "Code" | "Text"), ___] :> {style, boxText[content]},
        Infinity
      ]},
    Map[
      Function[i, If[i < Length[cells] && cells[[i + 1, 1]] === "Text", cells[[i + 1, 2]], ""]],
      Select[Range[Length[cells]], Function[i, cells[[i, 1]] =!= "Text"]]
    ]
  ];

(* The value that a text gives for a result: the longest beginning of the text
   that is written with digits, brackets, the signs of arithmetic, strings and
   the words True, False, Infinity, Pi, I and $Failed only, and that ends where
   the text ends or before ":", ";", ",", ". " or " to rounding".  A text that
   begins with a word gives no value.  valueOfText gives {Hold[value],
   tolerance, the beginning as a string}, or None.  The tolerance is 0.6 of the
   last digit that is written, of the number with the fewest digits after the
   point ("4." counts as six significant digits); it is 0 for a value without
   a decimal point.  The same definitions are in
   Scripts/RunGuides.wls *)
valueCandidates[text_String] :=
  With[{t = StringTrim[text]},
    With[{cuts = Union[
          Map[First, StringPosition[t, {":", ";", ",", " to rounding", ". "}]],
          If[StringEndsQ[t, "."], {StringLength[t]}, {}]
        ]},
      DeleteCases[
        Prepend[Map[Function[cut, StringTrim[StringTake[t, cut - 1]]], Reverse[cuts]], t],
        ""
      ]
    ]
  ];

valueTextQ[c_String] :=
  With[{rest = StringReplace[c, {
          RegularExpression["\"[^\"]*\""] -> "",
          RegularExpression["\\b(?:True|False|Infinity|Pi|I)\\b"] -> "",
          "$Failed" -> ""
        }]},
    StringMatchQ[rest, RegularExpression["[0-9\\s{}\\[\\]()<>|+\\-*/^.,]*"]] &&
      StringContainsQ[c, RegularExpression["[0-9{]|True|False|Failed"]]
  ];

valueTolerance[c_String] :=
  With[{reals = StringCases[
          StringReplace[c, RegularExpression["\"[^\"]*\""] -> ""],
          (whole : (DigitCharacter ...)) ~~ "." ~~ (decimals : (DigitCharacter ...)) :> {whole, decimals}
        ]},
    Max[
      Append[
        Map[
          Function[parts,
            Which[
              StringLength[parts[[2]]] > 0, 6 * 10.^(-StringLength[parts[[2]]] - 1),
              StringLength[parts[[1]]] > 0, 5 * 10.^-6 * Max[1, ToExpression[parts[[1]]]],
              True, 0
            ]
          ],
          reals
        ],
        0
      ]
    ]
  ];

valueOfText[text_String] :=
  Module[{found = None, held},
    Scan[
      Function[c,
        If[found === None && valueTextQ[c],
          held = Quiet[Check[ToExpression[c, InputForm, Hold], $Failed]];
          If[MatchQ[held, Hold[_]], found = {held, valueTolerance[c], c}]
        ]
      ],
      valueCandidates[text]
    ];
    found
  ];

(* whether a result is the value of the text: lists, associations and rules
   part by part, everything else identical, numbers within the tolerance.
   The real and the imaginary part are compared separately, and digits
   beyond the ninth significant one are not compared.  A number of a value
   without a decimal point has to be the same, up to 10^-9 when the result
   is a machine number *)
valuesAgreeQ[e_List, a_List, tol_] :=
  Length[e] === Length[a] &&
    AllTrue[Range[Length[e]], Function[i, valuesAgreeQ[e[[i]], a[[i]], tol]]];
valuesAgreeQ[e_Association, a_Association, tol_] :=
  Sort[Keys[e]] === Sort[Keys[a]] &&
    AllTrue[Keys[e], Function[key, valuesAgreeQ[Lookup[e, Key[key]], Lookup[a, Key[key]], tol]]];
valuesAgreeQ[e_Rule, a_Rule, tol_] :=
  First[e] === First[a] && valuesAgreeQ[Last[e], Last[a], tol];
valuesAgreeQ[e_?NumericQ, a_?NumericQ, tol_] :=
  e === a ||
    With[{d = N[e - a], scale = Abs[N[e]]},
      TrueQ[
        Max[Abs[Re[d]], Abs[Im[d]]] <=
          If[tol > 0, Max[tol, 10.^-9 * scale], 10.^-9 * Max[1, scale]]
      ]
    ];
valuesAgreeQ[e_, a_, tol_] := e === a;

(* evaluate the expressions of one cell, one after the other, and compare the
   result of the last one, if it is not Null, with the value at the beginning
   of the text cell after the input cell, if that text gives one.  The result
   is {status, messages, seconds, number of results compared, differences};
   status is "ok", "skipped", "messages", "values", "syntax" or "timeout", and
   a difference is {the value in the text, the result in InputForm}.
   VerificationTest records the messages *)
runCell[code_String, text_String] :=
  If[StringContainsQ[code, "NotebookDirectory"],
    {"skipped", {}, 0., 0, {}},
    Module[{stream = StringToStream[code], expr, status = "ok", test, time, value = Null, given,
        compared = 0, differ = {}},
      {time, test} = AbsoluteTiming[
        VerificationTest[
          TimeConstrained[
            While[
              status === "ok" && (expr = Read[stream, Hold[Expression]]) =!= EndOfFile,
              If[Head[expr] === Hold, value = ReleaseHold[expr], status = "syntax"]
            ];
            If[status === "ok" && value =!= Null,
              given = Quiet[valueOfText[StringReplace[text, RegularExpression["\\s+"] -> " "]]];
              If[ListQ[given],
                compared = 1;
                If[! TrueQ[Quiet[valuesAgreeQ[ReleaseHold[given[[1]]], value, given[[2]]]]],
                  differ = {{given[[3]], Quiet[ToString[value, InputForm]]}}
                ]
              ]
            ],
            300,
            status = "timeout"
          ];
          status,
          "ok"
        ]
      ];
      Close[stream];
      {
        Which[
          status =!= "ok", status,
          Quiet[test["Outcome"]] =!= "Success", "messages",
          differ =!= {}, "values",
          True, "ok"
        ],
        Quiet[test["ActualMessages"]],
        time,
        compared,
        differ
      }
    ]
  ];

files = Join[
  Sort[FileNames["*.nb", FileNameJoin[{root, "Examples"}]]],
  Sort[FileNames["*.nb", FileNameJoin[{root, "Templates"}]]]
];
If[selected =!= {},
  files = Select[files, Function[f, MemberQ[selected, FileBaseName[f]]]]
];

allPassed = files =!= {};

Do[
  Module[{cells = inputCells[file], texts = followingTexts[file], results, bad, time},
    If[Length[texts] =!= Length[cells], texts = Table["", {Length[cells]}]];
    results = MapThread[runCell, {cells, texts}];
    bad = Select[Range[Length[cells]], Function[i, ! MemberQ[{"ok", "skipped"}, results[[i, 1]]]]];
    time = Total[Map[Function[r, r[[3]]], results]];
    Print[
      StringPadRight[FileNameTake[file], 24],
      Count[Map[First, results], "ok"], "/", Length[cells], " cells ok, ",
      Count[Map[First, results], "skipped"], " skipped, ",
      Total[Map[Function[r, r[[4]]], results]], " values   (",
      ToString[NumberForm[N[Round[10 time] / 10], {8, 1}]], " s)"
    ];
    If[Length[cells] === 0 || bad =!= {}, allPassed = False];
    Scan[
      Function[i,
        Print["  FAILED  input cell ", i, " (", results[[i, 1]], ")"];
        Print["    code:     ", StringTake[StringReplace[cells[[i]], "\n" -> " "], UpTo[160]]];
        Print["    messages: ", results[[i, 2]]];
        Scan[
          Function[d, Print["    the text says ", d[[1]], ", the result is ", StringTake[d[[2]], UpTo[300]]]],
          results[[i, 5]]
        ]
      ],
      bad
    ]
  ],
  {file, files}
];

Print[If[allPassed, "ALL EXAMPLES RAN", "SOME EXAMPLES FAILED"]];
Exit[If[allPassed, 0, 1]];
