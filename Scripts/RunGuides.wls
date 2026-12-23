#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Evaluate the code blocks of the guides in docs/guide/ in a plain kernel, in
   order, and report the blocks that produce messages.

     wolframscript -file Scripts/RunGuides.wls                all guides
     wolframscript -file Scripts/RunGuides.wls nonabelian     only that one

   A code block is a fenced block that opens with the line ```wolfram.  Fenced
   blocks without that word hold formulas and are not evaluated.  The blocks
   of one guide are evaluated one after the other, each guide in a context of
   its own, so that a block can use what an earlier block of the same guide
   has defined and the guides do not see the symbols of each other.

   This checks that the code of the guides runs against the current package.
   The values that the guides give in comments are not compared.  The exit
   code is 0 if no block produces a message and 1 otherwise. *)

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

(* evaluate the expressions of one block, one after the other, with the given
   context as the current one (and without the context of this script on the
   path, so that a block cannot change the variables of the script).  The
   result is {status, messages, seconds}; status is "ok", "messages", "syntax"
   or "timeout".  VerificationTest records the messages *)
runBlock[code_String, context_String] :=
  Module[{stream = StringToStream[code], expr, status = "ok", test, time},
    {time, test} = AbsoluteTiming[
      VerificationTest[
        Block[{$Context = context, $ContextPath = DeleteCases[$ContextPath, "Global`"]},
          TimeConstrained[
            While[
              status === "ok" && (expr = Read[stream, Hold[Expression]]) =!= EndOfFile,
              If[Head[expr] === Hold, ReleaseHold[expr], status = "syntax"]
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
        Quiet[test["Outcome"]] === "Success", "ok",
        True, "messages"
      ],
      Quiet[test["ActualMessages"]],
      time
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
    time = Total[Map[Last, results]];
    Print[
      StringPadRight[FileNameTake[file], 24],
      Count[statuses, "ok"], "/", Length[blocks], " blocks ok   (",
      ToString[NumberForm[N[Round[10 time] / 10], {8, 1}]], " s)"
    ];
    If[bad =!= {}, allPassed = False];
    Scan[
      Function[j,
        Print["  FAILED  code block ", j, " (", statuses[[j]], ")"];
        Print["    code:     ", StringTake[StringReplace[blocks[[j]], "\n" -> " "], UpTo[160]]];
        Print["    messages: ", results[[j, 2]]]
      ],
      bad
    ]
  ],
  {i, Length[files]}
];

Print[If[allPassed, "ALL GUIDE BLOCKS RAN", "SOME GUIDE BLOCKS FAILED"]];
Exit[If[allPassed, 0, 1]];
