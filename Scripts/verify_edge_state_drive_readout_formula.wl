$TopologicalStrategyNoAutoRun = True;
$SSHCMRunDemo = False;
$SSHBoundaryCondition = "OBC";

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  PositiveCurve, QmmCurve, FmmCurve, RateRowsForStrategy,
  PlotEdgeFormulaVerification, RunEdgeFormulaVerification
];

PositiveCurve[curve_List] := Select[curve, NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &];

QmmCurve[curve_List] := PositiveCurve[TransformQFIMCurveGM[curve][[All, {1, 3}]]];
FmmCurve[curve_List] := PositiveCurve[TransformQFIMCurveGM[curve][[All, {1, 3}]]];

RateRowsForStrategy[nCell_Integer, g0_?NumericQ, gam_?NumericQ, r0_?NumericQ,
    strategy_Association, mList_List] :=
  Table[
    Module[{ta = g0 + mv/2, tb = g0 - mv/2, global, detected},
      global = ComputeQFIRateStrategy[nCell, ta, tb, gam, r0, strategy];
      detected = ComputeDetectedFIRateStrategy[nCell, ta, tb, gam, r0, strategy];
      Join[
        global,
        <|
          "DetectedJ11" -> detected["J11"],
          "DetectedJ12" -> detected["J12"],
          "DetectedJ22" -> detected["J22"],
          "DetectedJmm" -> (detected["J11"] + detected["J22"] - 2 detected["J12"])/4,
          "DetectedJmmPerPhoton" -> If[global["Ncoh"] > 0,
            ((detected["J11"] + detected["J22"] - 2 detected["J12"])/4)/global["Ncoh"],
            Indeterminate
          ]
        |>
      ]
    ],
    {mv, mList}
  ];

PlotEdgeFormulaVerification[curveData_List, rateData_List, outDir_String] :=
  Module[{labels, colors, qCurves, fCurves, rateGroups, rateColors,
      jSeries, jpSeries, fjSeries, fjpSeries, nSeries, refs, refStyles,
      refLabels, qPlot, fPlot, qExactPlot, fExactPlot, jPlot, jpPlot,
      fjPlot, fjpPlot, nPlot, exactQCurves, exactFCurves},

    labels = Lookup[curveData, "Label"];
    colors = ColorData[97] /@ Range[Length[curveData]];
    qCurves = QmmCurve /@ Lookup[curveData, "GlobalCurve"];
    fCurves = FmmCurve /@ Lookup[curveData, "DetectedCurve"];
    exactQCurves = QmmCurve /@ Lookup[curveData, "ExactGlobalCurve", Lookup[curveData, "GlobalCurve"]];
    exactFCurves = FmmCurve /@ Lookup[curveData, "ExactDetectedCurve", Lookup[curveData, "DetectedCurve"]];
    refs = ReferenceSlopeCurves[qCurves];
    refStyles = {Directive[GrayLevel[0.35], Dashed, Thick],
      Directive[GrayLevel[0.35], Dotted, Thick]};
    refLabels = {"SQL ref, proportional to T", "HL ref, proportional to T^2"};

    qPlot = ListLinePlot[
      Join[qCurves, refs],
      PlotStyle -> Join[(Directive[#, Thick] & /@ colors), refStyles[[;; Length[refs]]]],
      PlotLegends -> Placed[Join[labels, refLabels[[;; Length[refs]]]], Right],
      Frame -> True,
      FrameLabel -> {"T", "Global QFI Q_mm(T)"},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    fPlot = ListLinePlot[
      fCurves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      Frame -> True,
      FrameLabel -> {"T", "detected homodyne FI F_mm(T)"},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    qExactPlot = ListLinePlot[
      exactQCurves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      Frame -> True,
      FrameLabel -> {"T", "Global QFI Q_mm(T), exact finite-time part"},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    fExactPlot = ListLinePlot[
      exactFCurves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      Frame -> True,
      FrameLabel -> {"T", "detected FI F_mm(T), exact finite-time part"},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    rateGroups = GatherBy[rateData, #["Strategy"] &];
    rateColors = ColorData[97] /@ Range[Length[rateGroups]];
    jSeries = SortBy[Select[({#["m"], #["Jmm"]} & /@ #), #[[2]] > 0 &], First] & /@ rateGroups;
    jpSeries = SortBy[Select[({#["m"], #["JmmPerPhoton"]} & /@ #), #[[2]] > 0 &], First] & /@ rateGroups;
    fjSeries = SortBy[Select[({#["m"], #["DetectedJmm"]} & /@ #), NumericQ[#[[2]]] && #[[2]] > 0 &], First] & /@ rateGroups;
    fjpSeries = SortBy[Select[({#["m"], #["DetectedJmmPerPhoton"]} & /@ #), NumericQ[#[[2]]] && #[[2]] > 0 &], First] & /@ rateGroups;
    nSeries = SortBy[Select[({#["m"], #["Ncoh"]} & /@ #), #[[2]] > 0 &], First] & /@ rateGroups;

    jPlot = ListLinePlot[
      jSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "steady Global QFI rate J_mm"},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    jpPlot = ListLinePlot[
      jpSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "J_mm / N_ss"},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    fjPlot = ListLinePlot[
      fjSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "detected FI rate J_mm^env"},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    fjpPlot = ListLinePlot[
      fjpSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "J_mm^env / N_ss"},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    nPlot = ListLinePlot[
      nSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "steady coherent photon number N_ss"},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];

    Export[FileNameJoin[{outDir, "edge_formula_QFI_vs_T_global.png"}], qPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_FI_vs_T_detected.png"}], fPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_QFI_vs_T_global_exact_only.png"}], qExactPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_FI_vs_T_detected_exact_only.png"}], fExactPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_global_Jmm_vs_m.png"}], jPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_global_Jmm_per_photon_vs_m.png"}], jpPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_detected_Jmm_vs_m.png"}], fjPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_detected_Jmm_per_photon_vs_m.png"}], fjpPlot, ImageResolution -> 170];
    Export[FileNameJoin[{outDir, "edge_formula_Nss_vs_m.png"}], nPlot, ImageResolution -> 170];

    <|
      "QFIPlot" -> qPlot,
      "FIPlot" -> fPlot,
      "QFIExactPlot" -> qExactPlot,
      "FIExactPlot" -> fExactPlot,
      "GlobalRatePlot" -> jPlot,
      "GlobalPerPhotonPlot" -> jpPlot,
      "DetectedRatePlot" -> fjPlot,
      "DetectedPerPhotonPlot" -> fjpPlot,
      "PhotonPlot" -> nPlot
    |>
  ];

RunEdgeFormulaVerification[] :=
  Module[{nCell = 64, g0 = 0.9, m0 = -0.08, gam = 0.02, r0 = 0.5,
      t1, t2, tMax = 160., nStep = 70, tailTMax = 5000.,
      tailPoints = 120, mList, strategies, curveStrategies, outRoot, outDir,
      exactCurveData, curveData, rateData, plots, summaryRows},

    t1 = g0 + m0/2;
    t2 = g0 - m0/2;
    mList = Join[
        Range[-0.32, -0.14, 0.03],
        Range[-0.12, -0.04, 0.01],
        Range[-0.035, 0.035, 0.005],
        Range[0.04, 0.12, 0.01],
        Range[0.14, 0.32, 0.03]
      ] // N // DeleteDuplicates // Sort;

    strategies = {
      <|
        "Name" -> "bulk_pi_uniform",
        "Label" -> "bulk pi drive, all ports",
        "Drive" -> "Alternating",
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>,
      <|
        "Name" -> "edge_profile_uniform_collective",
        "Label" -> "edge profile drive, collective edge-mode readout",
        "Drive" -> "BothEdges",
        "Loss" -> "Uniform",
        "Readout" -> "EdgeCollective"
      |>,
      <|
        "Name" -> "edge_profile_prob_local",
        "Label" -> "edge profile drive, |psi|^2 local ports",
        "Drive" -> "BothEdges",
        "Loss" -> "EdgeProfileProb",
        "Readout" -> "EdgeProfileProb",
        "BulkLossFraction" -> 0.02,
        "EdgeLossFactor" -> 1.0
      |>,
      <|
        "Name" -> "edge_profile_prob_weak",
        "Label" -> "edge profile drive, weak |psi|^2 ports",
        "Drive" -> "BothEdges",
        "Loss" -> "EdgeProfileProb",
        "Readout" -> "EdgeProfileProb",
        "BulkLossFraction" -> 0.02,
        "EdgeLossFactor" -> 0.25
      |>,
      <|
        "Name" -> "boundary_sites_collective",
        "Label" -> "boundary-site drive, collective boundary readout",
        "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform",
        "Readout" -> "BoundaryCollectiveSum"
      |>,
      <|
        "Name" -> "uniform_control",
        "Label" -> "uniform drive control, all ports",
        "Drive" -> "Uniform",
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>
    };

    curveStrategies = strategies[[{1, 2, 3, 5}]];

    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "edge_formula_verification"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot, DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["N=", nCell, ", g=", g0, ", m0=", m0, ", gamma=", gam, ", r0=", r0];
    Print["Representative point: theta1=", t1, ", theta2=", t2];

    exactCurveData = Table[
      Module[{global, detected},
        Print["\n--- QFI/FI vs T strategy: ", StrategyLabel[strat], " ---"];
        global = ComputeGlobalQFIMCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat
        ];
        detected = ComputeDetectedFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat, 10^-3
        ];
        <|
          "Strategy" -> StrategyTag[strat],
          "Label" -> StrategyLabel[strat],
          "Parameters" -> strat,
          "GlobalCurve" -> global,
          "DetectedCurve" -> detected
        |>
      ],
      {strat, curveStrategies}
    ];

    curveData = AddLongTimeTailsToCurveData[
      exactCurveData, nCell, t1, t2, gam, r0, tailTMax, tailPoints
    ];

    rateData = Flatten[
      Table[
        Print["Rate scan strategy: ", StrategyLabel[strat]];
        RateRowsForStrategy[nCell, g0, gam, r0, strat, mList],
        {strat, strategies}
      ],
      1
    ];

    plots = PlotEdgeFormulaVerification[curveData, rateData, outDir];

    summaryRows = Join[
      {{"Strategy", "Label", "m", "Jmm", "JmmPerPhoton", "DetectedJmm",
        "DetectedJmmPerPhoton", "Ncoh"}},
      ({#["Strategy"], #["Label"], #["m"], #["Jmm"], #["JmmPerPhoton"],
          #["DetectedJmm"], #["DetectedJmmPerPhoton"], #["Ncoh"]} & /@ rateData)
    ];

    Export[FileNameJoin[{outDir, "edge_formula_rate_data.csv"}], summaryRows, "CSV"];
    Put[exactCurveData, FileNameJoin[{outDir, "curve_data_exact_only.wl"}]];
    Put[curveData, FileNameJoin[{outDir, "curve_data_with_tail.wl"}]];
    Put[rateData, FileNameJoin[{outDir, "rate_data.wl"}]];
    Put[
      <|
        "N" -> nCell,
        "g0" -> g0,
        "m0" -> m0,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "Gamma" -> gam,
        "R0" -> r0,
        "ExactTMax" -> tMax,
        "ExactNStep" -> nStep,
        "TailTMax" -> tailTMax,
        "TailPoints" -> tailPoints,
        "MList" -> mList,
        "Strategies" -> strategies,
        "OutputDirectory" -> outDir,
        "Note" -> "Verifies edge-state formula: compare phase-matched edge-profile drive, |psi|^2 local ports, collective edge-mode readout, boundary-site and bulk controls. QFI/FI curves use exact finite-time data plus steady-rate SQL tails."
      |>,
      FileNameJoin[{outDir, "edge_formula_summary.wl"}]
    ];

    Print["Finished edge formula verification. Output directory: ", outDir];
    outDir
  ];

RunEdgeFormulaVerification[]
