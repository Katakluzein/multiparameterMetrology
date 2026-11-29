(* ::Package:: *)

(* Compare Global QFI, environmental QFI and detected homodyne FI
   for representative drive/loss/readout strategies at fixed N and gamma. *)

$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  ComputeEnvironmentQFICurveStrategy, GMmCurve, PositiveGMmCurve,
  StrategyComparisonTriplePlot, StrategyComparisonOverviewPlot,
  StrategySummaryRecord, ExportStrategySummaryCSV,
  RunFixedN32GQFIEQFIFIComparison
];

ComputeEnvironmentQFICurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, times, dt, rvec, rates0, mrDiag,
          pathFor, phi1p, phi1m, phi2p, phi2m, dphi1, dphi2,
          acc11 = 0., acc12 = 0., acc22 = 0.},
    sigmat = MakeSigma[m];
    times = TimeGrid[tMax, nStep];
    dt = N[tMax/nStep];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    rates0 = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    mrDiag = Join[rates0, rates0]/2.;

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiPathWithR[xmat, sigmat, rvec, tMax, nStep]
    ];

    phi1p = pathFor[t1 + delta, t2];
    phi1m = pathFor[t1 - delta, t2];
    phi2p = pathFor[t1, t2 + delta];
    phi2m = pathFor[t1, t2 - delta];
    dphi1 = (phi1p - phi1m)/(2 delta);
    dphi2 = (phi2p - phi2m)/(2 delta);

    Table[
      If[k > 1,
        acc11 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi1[[k]])];
        acc12 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi2[[k]])];
        acc22 += 4 dt Re[dphi2[[k]] . (mrDiag * dphi2[[k]])];
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, nStep + 1}
    ]
  ]

GMmCurve[curve_List] := TransformQFIMCurveGM[curve][[All, {1, 3}]]

PositiveGMmCurve[curve_List] :=
  PositiveDirectionCurve[GMmCurve[curve]]

StrategyComparisonTriplePlot[entry_Association, outDir_String] :=
  Module[{curves, refs, colors, labels, plt, name},
    curves = PositiveGMmCurve /@
      Lookup[entry, {"GlobalCurve", "EnvironmentCurve", "DetectedCurve"}];
    refs = ReferenceSlopeCurves[{First[curves]}];
    colors = {RGBColor[0.04, 0.29, 0.50], RGBColor[0.00, 0.55, 0.44],
      RGBColor[0.80, 0.29, 0.10]};
    labels = {"GQFI", "EQFI", "homodyne FI"};
    name = entry["Strategy"];
    plt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        {Directive[GrayLevel[0.35], Dashed, Thick],
         Directive[GrayLevel[0.35], Dotted, Thick]}[[;; Length[refs]]]
      ],
      PlotLegends -> Placed[
        Join[labels, {"SQL ref ~ t", "HL ref ~ t^2"}[[;; Length[refs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "m-direction information"},
      PlotLabel -> entry["Label"] <> "  (N=" <> ToString[entry["N"]] <>
        ", gamma=" <> ToString[entry["Gamma"]] <> ")",
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ];
    Export[FileNameJoin[{outDir, name <> "_GQFI_EQFI_FI_vs_t_m.png"}],
      plt, ImageResolution -> 170];
    plt
  ]

StrategyComparisonOverviewPlot[data_List, curveKey_String, yLabel_String,
    outFile_String] :=
  Module[{curves, labels, colors, refs, plt},
    curves = PositiveGMmCurve /@ (#[curveKey] & /@ data);
    labels = Lookup[data, "Label"];
    colors = ColorData[97] /@ Range[Length[curves]];
    refs = ReferenceSlopeCurves[curves];
    plt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        {Directive[GrayLevel[0.35], Dashed, Thick],
         Directive[GrayLevel[0.35], Dotted, Thick]}[[;; Length[refs]]]
      ],
      PlotLegends -> Placed[
        Join[labels, {"SQL ref ~ t", "HL ref ~ t^2"}[[;; Length[refs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", yLabel},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 1080
    ];
    Export[outFile, plt, ImageResolution -> 170];
    plt
  ]

StrategySummaryRecord[entry_Association] :=
  Module[{g = Last[GMmCurve[entry["GlobalCurve"]]][[2]],
          e = Last[GMmCurve[entry["EnvironmentCurve"]]][[2]],
          f = Last[GMmCurve[entry["DetectedCurve"]]][[2]], ncoh},
    ncoh = entry["Ncoh"];
    <|
      "Strategy" -> entry["Strategy"],
      "Label" -> entry["Label"],
      "N" -> entry["N"],
      "Gamma" -> entry["Gamma"],
      "m" -> entry["m"],
      "GQFI_mm_T" -> g,
      "EQFI_mm_T" -> e,
      "FI_mm_T" -> f,
      "FI_over_EQFI" -> If[e > 0, f/e, Indeterminate],
      "EQFI_over_GQFI" -> If[g > 0, e/g, Indeterminate],
      "Ncoh" -> ncoh,
      "GQFI_per_Ncoh" -> If[ncoh > 0, g/ncoh, Indeterminate],
      "EQFI_per_Ncoh" -> If[ncoh > 0, e/ncoh, Indeterminate],
      "FI_per_Ncoh" -> If[ncoh > 0, f/ncoh, Indeterminate]
    |>
  ]

ExportStrategySummaryCSV[records_List, file_String] :=
  Module[{headers},
    headers = Keys[First[records]];
    Export[file, Prepend[(Lookup[#, headers] & /@ records), headers]]
  ]

RunFixedN32GQFIEQFIFIComparison[] :=
  Module[{nCell = 32, g0 = 0.9, m0 = -0.12, t1, t2, gam = 0.02,
          r0 = 0.5, tMax = 2000., nStep = 120, delta = 10^-3,
          strategies, outRoot, outDir, data, records, bestFI, bestEQFI,
          bestPerPhoton, conclusion},
    t1 = g0 + m0/2;
    t2 = g0 - m0/2;
    strategies = {
      <|"Name" -> "bulk_pi_all_ports", "Label" -> "bulk pi drive, all ports",
        "Drive" -> "Alternating", "Loss" -> "Uniform", "Readout" -> "All"|>,
      <|"Name" -> "uniform_all_ports", "Label" -> "uniform drive, all ports",
        "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "All"|>,
      <|"Name" -> "boundary_edges", "Label" -> "boundary-site drive, edge readout",
        "Drive" -> "BothBoundarySites", "Loss" -> "Uniform", "Readout" -> "Edges"|>,
      <|"Name" -> "edge_profile_readout", "Label" -> "edge-profile drive/readout",
        "Drive" -> "BothEdges", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>,
      <|"Name" -> "edge_enhanced_loss", "Label" -> "edge drive, edge-enhanced loss",
        "Drive" -> "BothEdges", "Loss" -> "EdgeEnhanced", "Readout" -> "EdgeProfile",
        "BulkLossFraction" -> 0.12, "EdgeLossFactor" -> 1.|>,
      <|"Name" -> "b_sublattice_dark_uniform", "Label" -> "B-sublattice dark loss, uniform drive",
        "Drive" -> "Uniform", "Loss" -> "BSublatticeDark", "Readout" -> "BSubLattice",
        "ALeakFraction" -> 0.02, "BLossFactor" -> 1.|>
    };

    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "fixed_N32_gqfi_eqfi_fi"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["Fixed scan: N=", nCell, ", gamma=", gam, ", g=", g0,
      ", m=", m0, ", tMax=", tMax, ", nStep=", nStep];

    data = Table[
      Module[{global, environment, detected, rates, xmat, sigmat, rvec, ncoh},
        Print["\n--- ", StrategyLabel[strat], " ---"];
        global = ComputeGlobalQFIMCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat
        ];
        environment = ComputeEnvironmentQFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat, delta
        ];
        detected = ComputeDetectedFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat, delta
        ];
        rates = LossRateProfile[nCell, gam, Join[strat,
          <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
        sigmat = MakeSigma[2 nCell];
        xmat = MakeXWithLossRates[nCell, t1, t2, rates];
        rvec = MakeDriveRByProfile[
          DriveXProfile[nCell, t1, t2, r0, strat]
        ];
        ncoh = PhotonNumberFromRVec[xmat, sigmat, rvec];
        <|
          "Strategy" -> StrategyTag[strat],
          "Label" -> StrategyLabel[strat],
          "Parameters" -> strat,
          "N" -> nCell,
          "Gamma" -> gam,
          "g" -> g0,
          "m" -> m0,
          "Theta1" -> t1,
          "Theta2" -> t2,
          "TMax" -> tMax,
          "NStep" -> nStep,
          "Ncoh" -> ncoh,
          "GlobalCurve" -> global,
          "EnvironmentCurve" -> environment,
          "DetectedCurve" -> detected
        |>
      ],
      {strat, strategies}
    ];

    records = Reverse @ SortBy[StrategySummaryRecord /@ data, #["FI_mm_T"] &];
    bestFI = First[records];
    bestEQFI = First @ Reverse @ SortBy[records, #["EQFI_mm_T"] &];
    bestPerPhoton = First @ Reverse @ SortBy[records, #["FI_per_Ncoh"] &];
    conclusion = StringRiffle[
      {
        "Fixed comparison at N=" <> ToString[nCell] <> ", gamma=" <>
          ToString[gam] <> ", m=" <> ToString[m0] <> ".",
        "Best detected homodyne FI at T=" <> ToString[tMax] <> ": " <>
          bestFI["Label"] <> ".",
        "Best environmental QFI at T=" <> ToString[tMax] <> ": " <>
          bestEQFI["Label"] <> ".",
        "Best detected FI per coherent photon: " <> bestPerPhoton["Label"] <> ".",
        "Interpretation: in this representative fixed-N scan, the B-sublattice dark-loss scheme is competitive only if it appears near the top of the FI/EQFI rankings; otherwise edge-profile or boundary-matched schemes retrieve more usable information at the same gamma and N."
      },
      "\n"
    ];

    Put[data, FileNameJoin[{outDir, "curve_data.wl"}]];
    Put[records, FileNameJoin[{outDir, "summary_records.wl"}]];
    ExportStrategySummaryCSV[records, FileNameJoin[{outDir, "summary_records.csv"}]];
    Export[FileNameJoin[{outDir, "analysis.txt"}], conclusion, "Text"];
    Put[
      <|"N" -> nCell, "Gamma" -> gam, "g0" -> g0, "m0" -> m0,
        "Theta1" -> t1, "Theta2" -> t2, "R0" -> r0, "TMax" -> tMax,
        "NStep" -> nStep, "DeltaTheta" -> delta, "Strategies" -> strategies,
        "OutputDirectory" -> outDir|>,
      FileNameJoin[{outDir, "run_summary.wl"}]
    ];

    Do[StrategyComparisonTriplePlot[entry, outDir], {entry, data}];
    StrategyComparisonOverviewPlot[data, "GlobalCurve", "GQFI Q_mm(t)",
      FileNameJoin[{outDir, "overview_GQFI_vs_t_m.png"}]];
    StrategyComparisonOverviewPlot[data, "EnvironmentCurve", "EQFI Q_mm^E(t)",
      FileNameJoin[{outDir, "overview_EQFI_vs_t_m.png"}]];
    StrategyComparisonOverviewPlot[data, "DetectedCurve", "homodyne FI F_mm(t)",
      FileNameJoin[{outDir, "overview_FI_vs_t_m.png"}]];

    Print[conclusion];
    Print["Finished. Output directory: ", outDir];
    outDir
  ]

RunFixedN32GQFIEQFIFIComparison[]
