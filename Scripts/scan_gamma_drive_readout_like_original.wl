$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  DirectionCurveM, GammaColor, GammaBarLegend, ReferenceCurvesForPlot,
  PlotGlobalClassicalGammaDirection, RunGammaDriveReadoutScan
];

DirectionCurveM[curve_List] := PositiveDirectionCurve[ExtractDirectionCurve[curve, "m"]]

GammaColor[gam_?NumericQ, gammaList_List] := Module[{gmin, gmax, x},
  gmin = Min[gammaList];
  gmax = Max[gammaList];
  x = If[gmax == gmin, 0.5, (Log[gam] - Log[gmin])/(Log[gmax] - Log[gmin])];
  ColorData["LakeColors"][x]
]

GammaBarLegend[gammaList_List] := BarLegend[
  {"LakeColors", Log /@ {Min[gammaList], Max[gammaList]}},
  Ticks -> ({Log[#], NumberForm[#, {4, 3}]} & /@ gammaList),
  LegendLabel -> Style["\[Gamma]", 16],
  LegendMarkerSize -> {18, 200}
]

ReferenceCurvesForPlot[curves_List, tMax_?NumericQ] := Module[
  {valid, refCurve, midIdx, tRef, yRef, tMin, tSamples, sqlLine, hlLine},
  valid = Select[curves, Length[#] > 0 &];
  If[Length[valid] == 0, Return[{}]];
  refCurve = First[valid];
  midIdx = Ceiling[Length[refCurve]/2];
  {tRef, yRef} = refCurve[[midIdx]];
  tMin = First[refCurve][[1]];
  tSamples = Exp[Subdivide[Log[tMin], Log[tMax], 240]];
  sqlLine = ({#, (yRef/tRef) #} & /@ tSamples);
  hlLine = ({#, (yRef/tRef^2) #^2} & /@ tSamples);
  {sqlLine, hlLine}
]

PlotGlobalClassicalGammaDirection[
    data_List, gammaList_List, title_String, outPath_String] :=
  Module[{globalCurves, classicalCurves, colors, curves, styles, refs,
      basePlt, plt, tMax},
    globalCurves = DirectionCurveM /@ Lookup[data, "GlobalCurve"];
    classicalCurves = DirectionCurveM /@ Lookup[data, "ClassicalCurve"];
    colors = GammaColor[#, gammaList] & /@ gammaList;
    curves = Riffle[globalCurves, classicalCurves];
    styles = Flatten[
      ({Directive[#, Thick], Directive[#, Thick, Dashed]} & /@ colors),
      1
    ];
    tMax = Max[Flatten[globalCurves[[All, All, 1]]]];
    refs = ReferenceCurvesForPlot[Join[globalCurves, classicalCurves], tMax];

    basePlt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        styles,
        {Directive[Dashed, GrayLevel[0.45], Thick],
         Directive[Dotted, GrayLevel[0.45], Thick]}[[;; Length[refs]]]
      ],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        Style["t", 18, Italic],
        Style["F_mm(t)", 18, Italic]
      },
      PlotLabel -> Style[title, 16],
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980
    ];

    plt = Legended[
      basePlt,
      Placed[
        Column[{
          GammaBarLegend[gammaList],
          Spacer[8],
          SwatchLegend[
            {Directive[Thick, GrayLevel[0.15]],
             Directive[Thick, Dashed, GrayLevel[0.15]],
             Directive[Dashed, GrayLevel[0.45]],
             Directive[Dotted, GrayLevel[0.45]]},
            {"Global QFI (solid)", "Classical FI (dashed)",
             "SQL proportional to t", "HL proportional to t^2"},
            LegendFunction -> "Frame",
            LegendLayout -> "Column",
            LegendMarkerSize -> {32, 12}
          ]
        }],
        Right
      ]
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

RunGammaDriveReadoutScan[] := Module[
  {nCell = 64, t1 = 1.0, t2 = 0.8, r0 = 0.5,
   tMax = 500., nStep = 160, gammaList, strategies, outRoot, outDir,
   allData},

  gammaList = {0.01, 0.02, 0.05, 0.1, 0.2};
  strategies = {
    <|
      "Name" -> "original_alternating_all",
      "Label" -> "Original-like: alternating bulk drive, all-site homodyne",
      "Drive" -> "Alternating",
      "Loss" -> "Uniform",
      "Readout" -> "All"
    |>,
    <|
      "Name" -> "alternating_edges",
      "Label" -> "Alternating bulk drive, edge-only homodyne",
      "Drive" -> "Alternating",
      "Loss" -> "Uniform",
      "Readout" -> "Edges"
    |>,
    <|
      "Name" -> "boundary_all",
      "Label" -> "Boundary-site drive, all-site homodyne",
      "Drive" -> "BothBoundarySites",
      "Loss" -> "Uniform",
      "Readout" -> "All"
    |>,
    <|
      "Name" -> "boundary_edges",
      "Label" -> "Boundary-site drive, edge-only homodyne",
      "Drive" -> "BothBoundarySites",
      "Loss" -> "Uniform",
      "Readout" -> "Edges"
    |>
  };

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_drive_readout_like_original"}];
  CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["OBC gamma scan, N=", nCell, ", theta1=", t1, ", theta2=", t2,
    ", r0=", r0, ", tMax=", tMax, ", nStep=", nStep];
  Print["Gamma list: ", gammaList];

  allData = Table[
    Module[{stratData},
      Print["\n===== Strategy: ", strat["Label"], " ====="];
      stratData = Table[
        Module[{global, classical},
          Print["  gamma = ", gam];
          global = ComputeGlobalQFIMCurveStrategy[
            nCell, t1, t2, gam, r0, tMax, nStep, strat
          ];
          classical = ComputeDetectedFICurveStrategy[
            nCell, t1, t2, gam, r0, tMax, nStep, strat, 10^-3
          ];
          <|
            "Gamma" -> gam,
            "GlobalCurve" -> global,
            "ClassicalCurve" -> classical
          |>
        ],
        {gam, gammaList}
      ];

      Put[
        <|
          "Strategy" -> strat,
          "N" -> nCell,
          "Theta1" -> t1,
          "Theta2" -> t2,
          "m" -> t1 - t2,
          "g" -> (t1 + t2)/2,
          "R0" -> r0,
          "BoundaryCondition" -> "OBC",
          "GammaList" -> gammaList,
          "TMax" -> tMax,
          "NStep" -> nStep,
          "Data" -> stratData
        |>,
        FileNameJoin[{outDir, strat["Name"] <> "_gamma_scan_data.wl"}]
      ];

      PlotGlobalClassicalGammaDirection[
        stratData, gammaList,
        "m direction: Global QFI vs Classical FI, " <> strat["Label"],
        FileNameJoin[{outDir, strat["Name"] <> "_gamma_compare_Fmm.png"}]
      ];

      <|"Strategy" -> strat, "Data" -> stratData|>
    ],
    {strat, strategies}
  ];

  Put[
    <|
      "OutputDirectory" -> outDir,
      "N" -> nCell,
      "Theta1" -> t1,
      "Theta2" -> t2,
      "R0" -> r0,
      "BoundaryCondition" -> "OBC",
      "GammaList" -> gammaList,
      "TMax" -> tMax,
      "NStep" -> nStep,
      "Strategies" -> strategies
    |>,
    FileNameJoin[{outDir, "gamma_drive_readout_scan_summary.wl"}]
  ];
  Put[allData, FileNameJoin[{outDir, "gamma_drive_readout_scan_all_data.wl"}]];
  Print["Finished gamma drive/readout scan: ", outDir];
  outDir
]

RunGammaDriveReadoutScan[];
