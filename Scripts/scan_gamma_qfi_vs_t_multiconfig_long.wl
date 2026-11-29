$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  GammaColor, GammaBarLegend, DirectionCurveM, ReferenceCurvesForPlot,
  PlotQFIGammaCurves, RunQFIGammaLongScan
];

DirectionCurveM[curve_List] :=
  PositiveDirectionCurve[ExtractDirectionCurve[curve, "m"], 1.]

GammaColor[gam_?NumericQ, gammaList_List] := Module[{gmin, gmax, x},
  gmin = Min[gammaList];
  gmax = Max[gammaList];
  x = If[gmax == gmin, 0.5,
    (Log[gam] - Log[gmin])/(Log[gmax] - Log[gmin])
  ];
  ColorData["LakeColors"][x]
]

GammaBarLegend[gammaList_List] := BarLegend[
  {"LakeColors", Log /@ {Min[gammaList], Max[gammaList]}},
  Ticks -> ({Log[#], NumberForm[#, {4, 3}]} & /@ gammaList),
  LegendLabel -> Style["\[Gamma]", 16],
  LegendMarkerSize -> {18, 220}
]

ReferenceCurvesForPlot[curves_List] := Module[
  {valid, refCurve, midIdx, tRef, yRef, tSamples, sqlLine, hlLine},
  valid = Select[curves, Length[#] > 0 &];
  If[Length[valid] == 0, Return[{}]];
  refCurve = First[valid];
  midIdx = Ceiling[Length[refCurve]/2];
  {tRef, yRef} = refCurve[[midIdx]];
  tSamples = Exp[Subdivide[Log[1.], Log[1.*^4], 260]];
  sqlLine = ({#, (yRef/tRef) #} & /@ tSamples);
  hlLine = ({#, (yRef/tRef^2) #^2} & /@ tSamples);
  {sqlLine, hlLine}
]

PlotQFIGammaCurves[
    entries_List, gammaList_List, title_String, outPath_String] :=
  Module[{curves, colors, refs, basePlt, plt, styles},
    curves = DirectionCurveM /@ Lookup[entries, "GlobalCurve"];
    colors = GammaColor[#, gammaList] & /@ Lookup[entries, "Gamma"];
    styles = Directive[#, Thick] & /@ colors;
    refs = ReferenceCurvesForPlot[curves];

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
        Style["Q_mm(t)", 18, Italic]
      },
      PlotLabel -> Style[title, 15],
      PlotRange -> {{1., 1.*^4}, All},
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
             Directive[Dashed, GrayLevel[0.45], Thick],
             Directive[Dotted, GrayLevel[0.45], Thick]},
            {"Global QFI", "SQL proportional to t",
             "HL proportional to t^2"},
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

RunQFIGammaLongScan[] := Module[
  {nCell = 32, r0 = 0.5, exactT = 600., nStep = 300,
   tailT = 1.*^4, tailPoints = 110, gammaList, configs,
   outRoot, outDir, allData},

  gammaList = {0.01, 0.0125, 0.015, 0.02, 0.03, 0.04,
    0.05, 0.075, 0.1, 0.15, 0.2};

  configs = {
    <|
      "Name" -> "original_bulk_alternating_uniform",
      "Title" -> "OBC original point: alternating bulk drive, uniform loss",
      "N" -> nCell, "Theta1" -> 1.0, "Theta2" -> 0.8,
      "Strategy" -> <|
        "Name" -> "original_bulk_alternating_uniform",
        "Label" -> "alternating bulk drive, uniform loss",
        "Drive" -> "Alternating",
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>
    |>,
    <|
      "Name" -> "topological_boundary_uniform",
      "Title" -> "OBC topological point: boundary-site drive, uniform loss",
      "N" -> nCell, "Theta1" -> 0.84, "Theta2" -> 0.96,
      "Strategy" -> <|
        "Name" -> "topological_boundary_uniform",
        "Label" -> "boundary-site drive, uniform loss",
        "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform",
        "Readout" -> "Edges"
      |>
    |>,
    <|
      "Name" -> "topological_edge_profile_uniform",
      "Title" -> "OBC topological point: edge-profile drive, uniform loss",
      "N" -> nCell, "Theta1" -> 0.84, "Theta2" -> 0.96,
      "Strategy" -> <|
        "Name" -> "topological_edge_profile_uniform",
        "Label" -> "edge-profile drive, uniform loss",
        "Drive" -> "BothEdges",
        "Loss" -> "Uniform",
        "Readout" -> "EdgeProfile"
      |>
    |>,
    <|
      "Name" -> "topological_random_bulk_uniform",
      "Title" -> "OBC topological point: fixed random bulk drive, uniform loss",
      "N" -> nCell, "Theta1" -> 0.84, "Theta2" -> 0.96,
      "Strategy" -> <|
        "Name" -> "topological_random_bulk_uniform",
        "Label" -> "fixed random bulk drive, uniform loss",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 31415,
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>
    |>
  };

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_qfi_vs_t_multiconfig_long"}];
  CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["QFI gamma scan: N=", nCell, ", exactT=", exactT,
    ", nStep=", nStep, ", tailT=", tailT];
  Print["Gamma list: ", gammaList];

  allData = Table[
    Module[{cfgName = cfg["Name"], t1 = cfg["Theta1"], t2 = cfg["Theta2"],
      strat = cfg["Strategy"], entries},

      Print["\n===== Config: ", cfg["Title"], " ====="];
      entries = Table[
        Module[{exactCurve, rate, curveWithTail},
          Print["  gamma = ", gam];
          exactCurve = ComputeGlobalQFIMCurveStrategy[
            cfg["N"], t1, t2, gam, r0, exactT, nStep, strat
          ];
          rate = ComputeQFIRateStrategy[cfg["N"], t1, t2, gam, r0, strat];
          curveWithTail = AppendAsymptoticTailQFIM[
            exactCurve, rate, tailT, tailPoints
          ];
          <|
            "Gamma" -> gam,
            "GlobalExactCurve" -> exactCurve,
            "GlobalCurve" -> curveWithTail,
            "GlobalRate" -> rate
          |>
        ],
        {gam, gammaList}
      ];

      Put[
        <|
          "Config" -> cfg,
          "N" -> cfg["N"],
          "R0" -> r0,
          "BoundaryCondition" -> "OBC",
          "ExactT" -> exactT,
          "NStep" -> nStep,
          "TailT" -> tailT,
          "TailPoints" -> tailPoints,
          "GammaList" -> gammaList,
          "Note" -> "Exact QFI up to ExactT with dt=2; steady-rate tail to TailT.",
          "Data" -> entries
        |>,
        FileNameJoin[{outDir, cfgName <> "_qfi_gamma_data.wl"}]
      ];

      PlotQFIGammaCurves[
        entries, gammaList,
        cfg["Title"] <> " (exact to t=600, steady-rate tail to 10^4)",
        FileNameJoin[{outDir, cfgName <> "_QFI_Qmm_gamma_vs_t.png"}]
      ];

      <|"Config" -> cfg, "Data" -> entries|>
    ],
    {cfg, configs}
  ];

  Put[
    <|
      "OutputDirectory" -> outDir,
      "N" -> nCell,
      "R0" -> r0,
      "BoundaryCondition" -> "OBC",
      "ExactT" -> exactT,
      "NStep" -> nStep,
      "TailT" -> tailT,
      "TailPoints" -> tailPoints,
      "GammaList" -> gammaList,
      "Configs" -> configs
    |>,
    FileNameJoin[{outDir, "qfi_gamma_multiconfig_summary.wl"}]
  ];
  Put[allData, FileNameJoin[{outDir, "qfi_gamma_multiconfig_all_data.wl"}]];
  Print["Finished QFI gamma multiconfig scan: ", outDir];
  outDir
]

RunQFIGammaLongScan[];
