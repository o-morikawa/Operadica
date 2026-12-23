#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Evaluate the code blocks of the guides in docs/guide/ in a plain kernel, in
   order, and report the blocks that produce messages or that do not give
   the values written in their comments.

     wolframscript -file Scripts/RunGuides.wls                all guides
     wolframscript -file Scripts/RunGuides.wls nonabelian     only that one

   A code block is a fenced block that opens with the line ```wolfram.  Fenced
   blocks without that word hold formulas and are not evaluated.  The blocks
   of one guide are evaluated one after the other, each guide in a context of
   its own, so that a block can use what an earlier block of the same guide
   has defined and the guides do not see the symbols of each other.

   This checks that the code of the guides runs against the current package
   and gives the values that the guides state: when the first comment after
   an expression begins with a value (numbers, True, False, lists and
   associations of them), the result has to be that value, within the digits
   that are written.  A comment that begins with a word is not compared, and
   neither is a result with symbols in it.  The exit code is 0 if no block
   produces a message or differs from a value, and 1 otherwise. *)

scriptFile = Which[
  StringQ[$InputFileName] && $InputFileName =!= "", $InputFileName,
  ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 0, First[$ScriptCommandLine],
  True, FileNameJoin[{Directory[], "Scripts", "RunGuides.wls"}]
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

(* the code blocks of a guide, as strings: the text between a line ```wolfram
   and the next line that begins with ``` *)
guideBlocks[file_String] :=
  StringCases[
    "\n" <> StringReplace[ReadString[file], {"\r\n" -> "\n", "\r" -> "\n"}],
    "\n```wolfram\n" ~~ Shortest[code___] ~~ "\n```" :> code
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
   Scripts/RunExamples.wls *)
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

(* the comment that says what an expression of a code block gives: the first
   comment after the expression, on its last line or on the lines before the
   next expression.  code is the block, and the expression was read between
   the positions prev and pos of the stream.  The result is the text of the
   comment on one line, or "" *)
commentRegex = "\\(\\*(?:(?!\\*\\)).)*\\*\\)";

trailingText[s_String] :=
  First[StringCases[s, RegularExpression["(?s)(?:\\s|" <> commentRegex <> ")*$"], 1], ""];

leadingText[s_String] :=
  First[StringCases[s, RegularExpression["(?s)^(?:\\s|" <> commentRegex <> ")*"], 1], ""];

firstCommentText[s_String] :=
  First[StringCases[s, RegularExpression["(?s)\\(\\*((?:(?!\\*\\)).)*)\\*\\)"] -> "$1", 1], None];

textAfter[code_String, prev_Integer, pos_Integer] :=
  With[{
      segment = If[pos > prev, StringTake[code, {prev + 1, pos}], ""],
      later = StringDrop[code, pos]
    },
    With[{comment = firstCommentText[trailingText[segment] <> leadingText[later]]},
      If[StringQ[comment], StringReplace[comment, RegularExpression["\\s+"] -> " "], ""]
    ]
  ];

(* evaluate the expressions of one block, one after the other, with the given
   context as the current one (and without the context of this script on the
   path, so that a block cannot change the variables of the script), and
   compare every result that is not Null with the value of the comment after
   the expression, if that comment gives one.  The result is {status,
   messages, seconds, number of results compared, differences}; status is
   "ok", "messages", "values", "syntax" or "timeout", and a difference is
   {the value in the comment, the result in InputForm}.  VerificationTest
   records the messages.  The positions in the block come from the stream; in
   a block with characters outside ASCII, or if the stream gives no position,
   the values are not compared *)
runBlock[code_String, context_String] :=
  Module[{stream = StringToStream[code], expr, status = "ok", test, time, value, given, prev = 0, pos = 0,
      compared = 0, differ = {}, plain = Max[Append[ToCharacterCode[code], 0]] < 128},
    {time, test} = AbsoluteTiming[
      VerificationTest[
        Block[{$Context = context, $ContextPath = DeleteCases[$ContextPath, "Global`"]},
          TimeConstrained[
            While[
              status === "ok" && (expr = Read[stream, Hold[Expression]]) =!= EndOfFile,
              If[Head[expr] === Hold,
                value = ReleaseHold[expr];
                pos = Quiet[StreamPosition[stream]];
                If[IntegerQ[pos] && prev <= pos <= StringLength[code],
                  If[plain && value =!= Null,
                    given = Quiet[valueOfText[textAfter[code, prev, pos]]];
                    If[ListQ[given],
                      compared = compared + 1;
                      If[! TrueQ[Quiet[valuesAgreeQ[ReleaseHold[given[[1]]], value, given[[2]]]]],
                        differ = Append[differ, {given[[3]], Quiet[ToString[value, InputForm]]}]
                      ]
                    ]
                  ];
                  prev = pos,
                  plain = False
                ],
                status = "syntax"
              ]
            ],
            300,
            status = "timeout"
          ]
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
  ];

files = Sort[FileNames["*.md", FileNameJoin[{root, "docs", "guide"}]]];
If[selected =!= {},
  files = Select[files, Function[f, MemberQ[selected, FileBaseName[f]]]]
];

allPassed = files =!= {};

Do[
  Module[{file = files[[i]], context = "OperadicaGuide" <> ToString[i] <> "`", blocks, results, statuses, bad, time},
    blocks = guideBlocks[file];
    results = Map[Function[code, runBlock[code, context]], blocks];
    statuses = Map[First, results];
    bad = Select[Range[Length[blocks]], Function[j, statuses[[j]] =!= "ok"]];
    time = Total[Map[Function[r, r[[3]]], results]];
    Print[
      StringPadRight[FileNameTake[file], 24],
      Count[statuses, "ok"], "/", Length[blocks], " blocks ok, ",
      Total[Map[Function[r, r[[4]]], results]], " values   (",
      ToString[NumberForm[N[Round[10 time] / 10], {8, 1}]], " s)"
    ];
    If[bad =!= {}, allPassed = False];
    Scan[
      Function[j,
        Print["  FAILED  code block ", j, " (", statuses[[j]], ")"];
        Print["    code:     ", StringTake[StringReplace[blocks[[j]], "\n" -> " "], UpTo[160]]];
        Print["    messages: ", results[[j, 2]]];
        Scan[
          Function[d, Print["    the comment says ", d[[1]], ", the result is ", StringTake[d[[2]], UpTo[300]]]],
          results[[j, 5]]
        ]
      ],
      bad
    ]
  ],
  {i, Length[files]}
];

Print[If[allPassed, "ALL GUIDE BLOCKS RAN", "SOME GUIDE BLOCKS FAILED"]];
Exit[If[allPassed, 0, 1]];
