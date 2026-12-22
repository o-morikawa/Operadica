(* Operadica: the loader.  $OperadicaLayers lists the contexts of the layers
   in the order of their dependencies, and all of them are loaded *)

VerificationTest[
  {
    Length[$OperadicaLayers],
    Complement[$OperadicaLayers, $Packages],
    First[$OperadicaLayers],
    Last[$OperadicaLayers],
    Flatten[
      Map[
        Function[ctx, Position[$OperadicaLayers, ctx]],
        {"Operadica`Lattice`", "Operadica`Villain`", "Operadica`ChernSimonsMaxwell`", "Operadica`NonAbelian`"}
      ]
    ],
    DuplicateFreeQ[$OperadicaLayers]
  },
  {19, {}, "Operadica`Trees`", "Operadica`Bridge`", {11, 14, 15, 16}, True},
  TestID -> "Operadica-layers"
]
