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

(* the public names: the symbols in the context of each layer are the ones
   listed here, 387 in all (all of them have a usage message).  A name that
   is added, removed or changed has to be changed in this list as well *)

VerificationTest[
  With[
    {
      listed = <|
        "Operadica`" -> {
          "$OperadicaLayers"
        },
        "Operadica`Trees`" -> {
          "OpArity", "OpCompose", "OpComposeAll", "OpCorolla", "OpEvaluate", "OpLeaf",
          "OpLeafPositions", "OpPlanarTrees", "OpReplaceSubtree", "OpSubtree", "OpTreePlot",
          "OpTreeQ"
        },
        "Operadica`Operads`" -> {
          "AssociativeOperad", "CommutativeOperad", "EndOperad", "FreeOperad", "OpAlgebraCheck",
          "OpAssociativityRelation", "OperadAxiomCheck", "OperadAxiomsQ", "OperadEquivarianceCheck",
          "OperadEquivariantQ", "PermutationCompose", "WordOperad"
        },
        "Operadica`Rewriting`" -> {
          "OpLocallyConfluentQ", "OpNormalForm", "OpRewriteSteps", "QuotientOperad"
        },
        "Operadica`LittleCubes`" -> {
          "FacetNerve", "GenericLittleCubes", "LittleCubesAct", "LittleCubesCompose",
          "LittleCubesEqualQ", "LittleCubesOperad", "LittleCubesQ", "LittleCubesStabilize",
          "RandomLittleCubes", "SeparationNerve", "SimplicialBetti"
        },
        "Operadica`Loops`" -> {
          "ApproximationMap", "ConfigurationOrder", "ExchangeCount", "GenericLoop",
          "LittleCubesComposeAll", "LoopAction", "LoopBase", "LoopEqualQ", "LoopSamplePoints",
          "PathBraid", "SuspensionPoint", "SuspensionUnit", "SwapHomotopy", "SwapPath"
        },
        "Operadica`Graded`" -> {
          "BilinearExtend", "ChainBetti", "ChainHomology", "DGOperadCheck", "DGOperadQ",
          "FreeGradedOperad", "GradedCompose", "GradedDegree", "IntegerKernel", "LBasis",
          "LinearCollect", "LinearExtend", "LinearTerms", "LinearZeroQ", "ModularBetti",
          "SmithInvariants", "WithDifferential"
        },
        "Operadica`AInfinity`" -> {
          "AInfinityDifferential", "AInfinityOperad", "AssociahedronBetti", "AssociahedronFVector",
          "AssociahedronFaces", "AssociahedronGraph", "OpM", "StasheffRelationsQ"
        },
        "Operadica`Presented`" -> {
          "FreeAlgebraDimensions", "GerstenhaberOperad", "KoszulSeriesQ", "LieOperad", "OpAss",
          "OpAssOp", "OpAssWord", "OpCom", "OpLie", "OperadBasis", "OperadCharacter",
          "OperadDimension", "OperadDimensionsByDegree", "OperadDimensionsByGenerator",
          "OperadIdealBasis", "OperadMorphismImage", "OperadMorphismQ", "OperadReduce",
          "OperadZeroQ", "PoissonOperad", "PresentedAct", "PresentedAssociativeOperad",
          "PresentedCommutativeOperad", "PresentedCompose", "PresentedOperad", "ShuffleNormalize",
          "ShuffleTreeQ", "ShuffleTrees"
        },
        "Operadica`BarrattEccles`" -> {
          "BarrattEcclesAct", "BarrattEcclesBetti", "BarrattEcclesCompose",
          "BarrattEcclesDifferential", "BarrattEcclesElements", "BarrattEcclesFiltration",
          "BarrattEcclesLevel", "BarrattEcclesOperad", "BarrattEcclesOrbitHomology",
          "BarrattEcclesOrbits", "BraidGroupCohomology", "BraidGroupHomology", "CubeCoaction",
          "HigherCupElement", "HirschElement", "IntervalCoaction", "SurjectionDifferential",
          "TableReduction", "TableReductionTables"
        },
        "Operadica`BarConstruction`" -> {
          "BarDegree", "BarDifferential", "BarGenerators", "BarHomology", "BarLevel", "BarProduct",
          "BarSuspension", "BarWord", "CharacteristicClassOrder", "CharacteristicCocycleQ",
          "EMSimplex", "EilenbergMacLaneCocycleQ", "EilenbergMacLaneCycles",
          "EilenbergMacLaneDegeneracy", "EilenbergMacLaneDegenerateQ", "EilenbergMacLaneFace",
          "EilenbergMacLaneHomology", "EilenbergMacLaneHomotopy", "EilenbergMacLaneSimplices",
          "FreeLieDimensions", "KudoArakiDimensions", "LoopSuspensionDimensions"
        },
        "Operadica`Lattice`" -> {
          "ArrayCochain", "ArrayCochainQ", "Coboundary", "Cochain", "CochainArray", "CochainDegree",
          "CochainEqualQ", "CochainIntegrate", "CochainQ", "CochainValue", "CochainZeroQ",
          "CupHomotopy", "DisplacedCup", "HigherCup", "InterpolatedCup", "LCell", "LCells",
          "LocalOperation", "PeriodicCochain", "PontryaginSquare", "RandomCochain",
          "SteenrodCupSign", "SteenrodSquare", "THooftFlux", "THooftFluxCochain"
        },
        "Operadica`Gauge`" -> {
          "CochainExpand", "CochainLinearSolve", "GaugeVariation", "ModifiedVillainCS",
          "TotalDerivativeQ", "ZNFlatQ"
        },
        "Operadica`Simplicial`" -> {
          "SimplexCochainEqualQ", "SimplexCochainZeroQ", "SimplexHigherCupTerms", "SimplexValue"
        },
        "Operadica`Villain`" -> {
          "CechDeRhamAnomaly", "CechDeRhamChern", "CechDeRhamChernNumbers", "CechDeRhamCocycleQ",
          "CechDeRhamConnection", "CechDeRhamCupOnePairing", "CechDeRhamFundamentalCycle",
          "CechDeRhamGaugeTransform", "CechDeRhamGrassmannSign", "CechDeRhamHalfIntegral",
          "CechDeRhamLargeGauge", "CechDeRhamSpinStructureSign", "CechDeRhamStarIntegral",
          "CechDeRhamTransition", "CechDeRhamTriple", "ChenFermionSign", "ChenTataGrassmannSign",
          "ChernSimonsLargeGaugeAnomaly", "ChernSimonsZeroModeCount",
          "CoboundaryLatticeDeterminant", "CoboundaryPseudoDeterminant", "DeligneProduct",
          "DeligneSwapDefect", "DeligneSwapGauge", "DifferentialCoboundary", "DifferentialCochain",
          "DifferentialCochainEqualQ", "DifferentialComponents", "DifferentialDegree",
          "DifferentialProduct", "DifferentialSwapHomotopy", "GuWenGrassmannSign", "LatticeDBCycle",
          "LatticeDBStarIntegral", "LinkPathAngle", "PolyakovLoopAngles", "RectangleSurface",
          "SpinStructureHolonomy", "SpinStructureSign", "StaggeredMomentumCount",
          "TorusReidemeisterTorsion", "TorusSpanningTreeCount", "UniformFluxLinks",
          "VillainAdmissibleQ", "VillainCharacter", "VillainChernSimons", "VillainChernSimonsPhase",
          "VillainConnection", "VillainCurvature", "VillainDegree", "VillainDifferentialCochain",
          "VillainDualCochain", "VillainDualCoupling", "VillainDualityFactor",
          "VillainDyonExpectation", "VillainExpectation", "VillainField", "VillainFlux",
          "VillainFluxFactor", "VillainFramedWilsonLoop", "VillainFromLinks",
          "VillainGaugeTransform", "VillainLargeGaugeTransform", "VillainLogPartitionFunction",
          "VillainMonopoleEnergy", "VillainMonopoleField", "VillainMonopoleFlux",
          "VillainMonopoleGasExpectation", "VillainMonopolePairExpectation", "VillainMonopolePairs",
          "VillainMonopoleShapes", "VillainMonopoles", "VillainPartitionFunction",
          "VillainPatchPrimitive", "VillainSectorExpectation", "VillainSectorWeight",
          "VillainSelfEnergy", "VillainTHooftExpectation", "VillainThetaDualCoupling",
          "VillainThetaExpectation", "VillainThetaFactor", "VillainThetaTerm", "VillainWeight",
          "VillainWilsonLoopExpectation", "VillainWittenSurface", "VillainWittenTerm",
          "WilsonLoopAngles", "WilsonLoopAverage", "ZNClosedCochainSum", "ZNDualWeights",
          "ZNDualityQ", "ZNPartitionFunction", "ZNVillainWeights"
        },
        "Operadica`ChernSimonsMaxwell`" -> {
          "ChernSimonsMaxwellBulkRoot", "ChernSimonsMaxwellCyclePhases",
          "ChernSimonsMaxwellDecayFactor", "ChernSimonsMaxwellDegeneracy",
          "ChernSimonsMaxwellEdgeMode", "ChernSimonsMaxwellEdgePhase",
          "ChernSimonsMaxwellFramingWeights", "ChernSimonsMaxwellHalfPlaneFlux",
          "ChernSimonsMaxwellInversePropagator", "ChernSimonsMaxwellKernel",
          "ChernSimonsMaxwellLayerPhases", "ChernSimonsMaxwellLogPartitionFunction",
          "ChernSimonsMaxwellSlowChangePhases", "ChernSimonsMaxwellSlowChangeRate",
          "ChernSimonsMaxwellWilsonLoop", "DisplacedLinkingNumber"
        },
        "Operadica`NonAbelian`" -> {
          "BandLinks", "BocksteinCochain", "CenterMonopoles", "LiftedFlux", "OccupiedFrame",
          "OverlapLink", "PinLift", "PlaquetteAngle", "SO3CenterFlux", "SO3SpinLift",
          "SU2CubeHolonomy", "SU2CubeInterpolation", "SU2CubeLine", "SU2DirectionInterpolation",
          "SU2HypercubeLine", "SU2InstantonLinks", "SU2PlaquetteInterpolation", "SU2SaddleCharge",
          "SU2SaddleExtrapolation", "SU2SaddleGrid", "SU2SaddlePhase", "SU2SaddleTerms",
          "SUNCenterFlux", "SimplexLiftedFlux", "SimplexStiefelWhitneyFlux",
          "StiefelWhitneyAdmissibleQ", "StiefelWhitneyFlux", "WhitneySumLift"
        },
        "Operadica`EnCategories`" -> {
          "BraidPathPhase", "BraidPhase", "BraidRelationQ", "BraidWord", "CategoryObjects",
          "CategoryTensor", "ChernSimonsAnyons", "ChernSimonsFermionCondensationQ",
          "ChernSimonsSpinSplitQ", "DoubleZN", "EnLevel", "GaugeTransformCategory",
          "GaussMilgramSum", "HexagonQ", "ModularQ", "MugerCenter", "MutualBraiding", "PentagonQ",
          "PointedCategory", "Semion", "SpinTable", "SuperVec", "SymmetricBraidingQ",
          "TopologicalSpin", "ToricCode", "VecZN", "ZNAnyons"
        },
        "Operadica`EInfinity`" -> {
          "EInfinityCompositionQ", "EInfinityEquivarianceQ", "EInfinityHigherCupQ",
          "EInfinityLeibnizQ", "EInfinityOperation", "HirschFormulaQ", "HirschHomotopy"
        },
        "Operadica`Bridge`" -> {
          "ApproximationTheoremModTwoQ", "ApproximationTheoremQ", "BarCoboundaryTable",
          "BarCochainValue", "BarCocycleQ", "BarrattEcclesHomologyQ", "BlockBraidingQ",
          "ChernSimonsDijkgraafWittenQ", "ChernSimonsOneFormAnomalyQ", "ChernSimonsWeight",
          "CupAlgebraOverAsQ", "DeloopingClassificationQ", "DijkgraafWittenAssociatorQ",
          "DijkgraafWittenWeight", "EInfinityArityTwoQ", "EnStructureCount", "FlatFieldCochain",
          "FlatVillainField", "FluxBraidingPhase", "HexagonFromPathsQ", "LittleCubesHomologyQ",
          "MacLaneCoherenceQ", "OpTensor", "PathBraidingPhase", "PontryaginFluxPhase",
          "PontryaginSpinQ", "PontryaginWeight", "ReassociationPhase", "ReassociationSteps",
          "SteenrodBocksteinQ", "SteenrodFermionQ", "SteenrodWeight", "SymmetricFromPathsQ"
        }
      |>
    },
    {
      Keys[listed] === Prepend[$OperadicaLayers, "Operadica`"],
      Total[Map[Length, Values[listed]]],
      Select[
        Map[
          Function[ctx,
            With[{found = Map[Function[name, Last[StringSplit[name, "`"]]], Names[ctx <> "*"]]},
              {ctx, Complement[found, listed[ctx]], Complement[listed[ctx], found]}
            ]
          ],
          Keys[listed]
        ],
        Function[entry, Rest[entry] =!= {{}, {}}]
      ]
    }
  ],
  {True, 387, {}},
  TestID -> "Operadica-public-symbols"
]
