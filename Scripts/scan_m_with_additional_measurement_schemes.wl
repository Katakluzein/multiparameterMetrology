(* ::Package:: *)

(* Scan m while comparing additional measurement schemes:
   - uniform measurement
   - A-sublattice-only measurement
   - random measurement strength
   together with a few existing reference schemes. *)

$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  ComputeEnvironmentQFIRateStrategy,
  MakeMScanPlot,
  RunAdditionalMeasurementSchemeScan
];

ComputeEnvironmentQFIRateStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, rvec, rates0, mrDiag,
          phiSSFor, phi1p, phi1m, phi2p, phi2m, dphi1, dphi2,
          j11, j12, j22},
    sigmat = MakeSigma[m];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    rates0 = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    mrDiag = Join[rates0, rates0]/2.;

    phiSSFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiSS[xmat, sigmat, rvec]
    ];

    phi1p = phiSSFor[t1 + delta, t2];
    phi1m = phiSSFor[t1 - delta, t2];
    phi2p = phiSSFor[t1, t2 + delta];
    phi2m = phiSSFor[t1, t2 - delta];
    dphi1 = (phi1p - phi1m)/(2 delta);
    dphi2 = (phi2p - phi2m)/(2 delta);

    j11 = 4 Re[dphi1 . (mrDiag * dphi1)];
    j12 = 4 Re[dphi1 . (mrDiag * dphi2)];
    j22 = 4 Re[dphi2 . (mrDiag * dphi2)];

    <|
      "J11" -> j11,
      "J12" -> j12,
      "J22" -> j22,
      "Jgg" -> j11 + j22 + 2 j12,
      "Jmm" -> (j11 + j22 - 2 j12)/4,
      "Jgm" -> (j11 - j22)/2
    |>
  ]

MakeMScanPlot[data_List, yKey_String, yLabel_String, outFile_String] :=
  Module[{groups, curves, labels, colors, plt},
    groups = GatherBy[data, #["Strategy"] &];
    curves = Table[
      SortBy[
        Select[({#["m"], #[yKey]} & /@ grp),
          NumericQ[#[[2]]] && #[[2]] > 0 &],
        First
      ],
      {grp, groups}
    ];
    labels = First[#]["Label"] & /@ groups;
    colors = ColorData[97] /@ Range[Length[curves]];
    plt = ListLinePlot[
      curves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", yLabel},
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 960
    ];
    Export[outFile, plt, ImageResolution -> 170];
    plt
  ]

RunAdditionalMeasurementSchemeScan[] :=
  Module[{nCell = 32, g0 = 0.9, gam = 0.02, r0 = 0.5, delta = 10^-3,
          mList, strategies, outRoot, outDir, globalRateData,
          detectedRateData, environmentRateData, mergedData},
    mList = Join[
      Range[-0.24, -0.08, 0.02],
      Range[-0.07, 0.07, 0.01],
      Range[0.08, 0.24, 0.02]
    ] // N // DeleteDuplicates // Sort;

    strategies = {
      <|"Name" -> "uniform_measurement_ref", "Label" -> "uniform drive, uniform measurement",
        "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "All"|>,
      <|"Name" -> "uniform_measurement_Asite", "Label" -> "uniform drive, A-site measurement",
        "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "ASubLattice"|>,
      <|"Name" -> "uniform_measurement_Bsite", "Label" -> "uniform drive, B-site measurement",
        "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "BSubLattice"|>,
      <|"Name" -> "uniform_random_measurement", "Label" -> "uniform drive, random measurement strength",
        "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "RandomStrength",
        "ReadoutSeed" -> 6101|>,
      <|"Name" -> "edge_profile_ref", "Label" -> "edge-profile drive/readout",
        "Drive" -> "BothEdges", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>,
      <|"Name" -> "uniform_random_loss_measurement", "Label" -> "uniform drive, random loss + random measurement",
        "Drive" -> "Uniform", "Loss" -> "RandomStrength", "Readout" -> "RandomStrength",
        "LossSeed" -> 5101, "ReadoutSeed" -> 6101|>
    };

    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs", "additional_measurement_scheme_scan"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot, DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["Scan settings: N=", nCell, ", g=", g0, ", gamma=", gam, ", r0=", r0];

    globalRateData = Flatten[
      Table[
        Module[{t1 = g0 + mv/2, t2 = g0 - mv/2, rec},
          rec = ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strat];
          Join[rec, <|"Gamma" -> gam|>]
        ],
        {strat, strategies}, {mv, mList}
      ],
      1
    ];

    detectedRateData = Flatten[
      Table[
        Module[{t1 = g0 + mv/2, t2 = g0 - mv/2, rec0, rec},
          rec0 = ComputeDetectedFIRateStrategy[nCell, t1, t2, gam, r0, strat, delta];
          rec = <|
            "Strategy" -> StrategyTag[strat],
            "Label" -> StrategyLabel[strat],
            "N" -> nCell,
            "Theta1" -> t1,
            "Theta2" -> t2,
            "g" -> g0,
            "m" -> mv,
            "J11" -> rec0["J11"],
            "J12" -> rec0["J12"],
            "J22" -> rec0["J22"],
            "Jgg" -> rec0["J11"] + rec0["J22"] + 2 rec0["J12"],
            "Jmm" -> (rec0["J11"] + rec0["J22"] - 2 rec0["J12"])/4,
            "Jgm" -> (rec0["J11"] - rec0["J22"])/2,
            "Gamma" -> gam
          |>;
          rec
        ],
        {strat, strategies}, {mv, mList}
      ],
      1
    ];

    environmentRateData = Flatten[
      Table[
        Module[{t1 = g0 + mv/2, t2 = g0 - mv/2, rec0, rec},
          rec0 = ComputeEnvironmentQFIRateStrategy[nCell, t1, t2, gam, r0, strat, delta];
          rec = <|
            "Strategy" -> StrategyTag[strat],
            "Label" -> StrategyLabel[strat],
            "N" -> nCell,
            "Theta1" -> t1,
            "Theta2" -> t2,
            "g" -> g0,
            "m" -> mv,
            "J11" -> rec0["J11"],
            "J12" -> rec0["J12"],
            "J22" -> rec0["J22"],
            "Jgg" -> rec0["Jgg"],
            "Jmm" -> rec0["Jmm"],
            "Jgm" -> rec0["Jgm"],
            "Gamma" -> gam
          |>;
          rec
        ],
        {strat, strategies}, {mv, mList}
      ],
      1
    ];

    mergedData = Table[
      Join[
        globalRateData[[k]],
        <|
          "DetectedJmm" -> detectedRateData[[k, "Jmm"]],
          "EnvironmentJmm" -> environmentRateData[[k, "Jmm"]]
        |>
      ],
      {k, 1, Length[globalRateData]}
    ];

    Export[
      FileNameJoin[{outDir, "m_scan_all_data.csv"}],
      Prepend[
        (Lookup[#, {"Strategy", "Label", "N", "Gamma", "Theta1", "Theta2",
          "g", "m", "Jmm", "EnvironmentJmm", "DetectedJmm", "Ncoh",
          "JmmPerPhoton"}] & /@ mergedData),
        {"Strategy", "Label", "N", "Gamma", "Theta1", "Theta2",
          "g", "m", "GlobalJmm", "EnvironmentJmm", "DetectedJmm", "Ncoh",
          "GlobalJmmPerPhoton"}
      ]
    ];

    Put[mergedData, FileNameJoin[{outDir, "m_scan_all_data.wl"}]];

    MakeMScanPlot[
      globalRateData, "Jmm",
      "steady Global QFI rate J_mm",
      FileNameJoin[{outDir, "global_Jmm_vs_m.png"}]
    ];
    MakeMScanPlot[
      environmentRateData, "Jmm",
      "steady Environment QFI rate J_mm",
      FileNameJoin[{outDir, "environment_Jmm_vs_m.png"}]
    ];
    MakeMScanPlot[
      detectedRateData, "Jmm",
      "steady detected FI rate J_mm",
      FileNameJoin[{outDir, "detected_FI_Jmm_vs_m.png"}]
    ];

    Print["Finished. Output directory: ", outDir];
    outDir
  ]

RunAdditionalMeasurementSchemeScan[]
