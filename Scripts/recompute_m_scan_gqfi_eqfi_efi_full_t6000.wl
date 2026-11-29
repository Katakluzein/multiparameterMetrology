(* ::Package:: *)

(* Full recomputation of the six-panel OBC SSH mass scan.
   This script intentionally does not append, rescale, splice, or reuse old
   curve segments.  For every m it computes Global QFI, Environment QFI,
   detected homodyne FI, and photon exposure on one uniform time grid.

   Long run knobs can be overridden before Get[...] in wolframscript:
     $FullMassScanNCell = 64;
     $FullMassScanTMax = 6000.;
     $FullMassScanNStep = 720;
     $FullMassScanSmokeTest = True;
*)

$TopologicalStrategyNoAutoRun = True;

scriptPath = FirstCase[
  Flatten @ {$InputFileName, $ScriptCommandLine},
  s_String /; FileExistsQ[s] && StringEndsQ[ToLowerCase[s], ".wl"] :> s,
  Missing["NotFound"]
];
scriptDir = If[scriptPath === Missing["NotFound"], Directory[], DirectoryName[ExpandFileName[scriptPath]]];
SetDirectory[scriptDir];
scriptDir="D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";
Get[FileNameJoin[{scriptDir, "compare_topological_drive_measurement_strategies.wl"}]];
Needs["MaTeX`"];
SetOptions[MaTeX, "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}];

ClearAll[
  Tex, FullMassScanMList, ComputeEnvironmentQFICurveStrategyFull,
  PhotonExposureCurveStrategyUniform, DirectionMMCurveLocal,
  NormalizeCurveByExposureLocal, PositiveCurves, LogTicksLocal,
  LogSpacedGridLocal, ReferencePowerCurvesLocal, DataYRangeLocal,
  RainbowColors, PlotSixPanelsFullMassScan, RunFullMassScanT6000
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

FullMassScanMList[] := N @ DeleteDuplicates @ Sort @ Join[
  Range[-0.50, -0.22, 0.04],
  Range[-0.20, -0.08, 0.02],
  Range[-0.075, 0.075, 0.005],
  Range[0.08, 0.20, 0.02],
  Range[0.22, 0.50, 0.04]
]

ComputeEnvironmentQFICurveStrategyFull[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, times, dt, rvec, rates0, mrDiag,
          pathFor, phi1p, phi1m, phi2p, phi2m, dphi1, dphi2,
          acc11 = 0., acc12 = 0., acc22 = 0.},
    sigmat = MakeSigma[m];
    times = TimeGrid[tMax, nStep];
    dt = N[tMax/nStep];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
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

PhotonExposureCurveStrategyUniform[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association] :=
  Module[{m = 2 nCell, sigmat, times, dt, rvec, rates, xmat,
          phiPath, nPath, exposure = 0.},
    sigmat = MakeSigma[m];
    times = TimeGrid[tMax, nStep];
    dt = N[tMax/nStep];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    phiPath = ComputePhiPathWithR[xmat, sigmat, rvec, tMax, nStep];
    nPath = Re[(# . #)/2.] & /@ phiPath;
    Table[
      If[k > 1, exposure += dt (nPath[[k - 1]] + nPath[[k]])/2.];
      {times[[k]], exposure},
      {k, 1, nStep + 1}
    ]
  ]

DirectionMMCurveLocal[curve_List] := TransformQFIMCurveGM[curve][[All, {1, 3}]]

NormalizeCurveByExposureLocal[curve_List, exposureCurve_List] :=
  Module[{cleanExposure, expInterp},
    cleanExposure = Select[exposureCurve, #[[1]] >= 0 && NumericQ[#[[2]]] &];
    If[Length[cleanExposure] < 2, Return[{}]];
    expInterp = Interpolation[cleanExposure];
    Select[
      ({#[[1]], #[[2]]/expInterp[#[[1]]]} & /@
        Select[curve,
          #[[1]] >= cleanExposure[[1, 1]] &&
          #[[1]] <= cleanExposure[[-1, 1]] &&
          #[[2]] > 0 && expInterp[#[[1]]] > 0 &]),
      NumericQ[#[[2]]] && #[[2]] > 0 &
    ]
  ]

PositiveCurves[curves_List] :=
  (Select[#, Length[#] >= 2 && #[[1]] > 0 && #[[2]] > 0 &] & /@ curves)

LogTicksLocal[xRange_List] := Module[{majorVals, major, minor},
  majorVals = DeleteDuplicates @ Join[
    Select[10.^Range[Floor[Log10[xRange[[1]]]], Ceiling[Log10[xRange[[2]]]]],
      xRange[[1]] <= # <= xRange[[2]] &],
    {xRange[[2]]}
  ];
  major = ({#, ToString[Round[#]], {0.018, 0}} & /@ majorVals);
  minor = Flatten[
    Table[Table[{k 10.^p, "", {0.009, 0}}, {k, 2, 9}],
      {p, Floor[Log10[xRange[[1]]]], Ceiling[Log10[xRange[[2]]]]}],
    1
  ];
  DeleteDuplicatesBy[
    Select[Join[major, minor], xRange[[1]] <= #[[1]] <= xRange[[2]] &],
    First
  ]
]

LogSpacedGridLocal[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferencePowerCurvesLocal[
    curves_List, powers_List:{1, 2}, xRange_List:{1., 6000.},
    n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, targetT, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    {tMin, tMax} = xRange;
    ref = First[nonempty];
    targetT = Sqrt[tMin tMax];
    idx = First @ Ordering[Abs[ref[[All, 1]] - targetT], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = LogSpacedGridLocal[tMin, tMax, n];
    Table[({#, yRef (#/tRef)^p} & /@ tVals), {p, powers}]
  ]

DataYRangeLocal[curves_List, xRange_List:{1., 6000.}, pad_:0.055] :=
  Module[{pts, ys, logMin, logMax, span},
    pts = Select[
      Flatten[curves, 1],
      Length[#] >= 2 && xRange[[1]] <= #[[1]] <= xRange[[2]] && #[[2]] > 0 &
    ];
    If[Length[pts] == 0, Return[All]];
    ys = pts[[All, 2]];
    logMin = Log10[Min[ys]];
    logMax = Log10[Max[ys]];
    span = Max[logMax - logMin, 0.2];
    {10^(logMin - pad span), 10^(logMax + pad span)}
  ]

RainbowColors[mList_List] := ColorData["Rainbow"] /@ Rescale[mList, {Min[mList], Max[mList]}]

PlotSixPanelsFullMassScan[data_List, outFile_String] :=
  Module[{mList, colors, refStyles, panelCurve, rawG, rawE, rawF,
          normG, normE, normF, grid, panel, meta, title, colorLegend,
          xRange, ticksHere},
    mList = data[[All, "m"]];
    colors = RainbowColors[mList];
    refStyles = {
      Directive[GrayLevel[0.72], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.58], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.44], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.30], Dashed, AbsoluteThickness[0.95]]
    };
    meta = First[data];
    xRange = {8., meta["TMax"]};
    ticksHere = LogTicksLocal[xRange];

    panelCurve[key_String, yTex_String, titleTex_String, powers_List:{1, 2},
        yRange_:Automatic] :=
      Module[{curves, cleanCurves, refs, effectiveYRange},
        curves = (#[key] & /@ data);
        cleanCurves = PositiveCurves[curves];
        refs = ReferencePowerCurvesLocal[
          Select[cleanCurves, Length[#] > 0 &], powers, xRange
        ];
        effectiveYRange =
          If[yRange === Automatic, DataYRangeLocal[cleanCurves, xRange], yRange];
        ListLinePlot[
          Join[cleanCurves, refs],
          PlotStyle -> Join[
            (Directive[#, AbsoluteThickness[1.15]] & /@ colors),
            Take[refStyles, Length[refs]]
          ],
          PlotLegends -> None,
          Frame -> True,
          FrameLabel -> {Tex["t", 1.05], Tex[yTex, 0.85]},
          FrameTicks -> {{Automatic, Automatic}, {ticksHere, ticksHere}},
          PlotRange -> {xRange, effectiveYRange},
          ScalingFunctions -> {"Log", "Log"},
          ImageSize -> 430,
          PlotLabel -> Tex[titleTex, 0.95],
          BaseStyle -> {FontFamily -> "Times", 11}
        ]
      ];

    rawG = panelCurve["GQFI_mm", "Q^{G}_{mm}(t)", "\\text{Global QFI}", {1, 2, 3, 4}];
    rawE = panelCurve["EQFI_mm", "Q^{E}_{mm}(t)", "\\text{Environment QFI}", {1, 2, 3, 4}];
    rawF = panelCurve["EFI_mm", "F^{\\rm hom}_{mm}(t)", "\\text{environment FI}", {1, 2, 3, 4}, {10^-18, All}];
    normG = panelCurve[
      "GQFI_mm_per_exposure",
      "\\frac{Q^{G}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Global QFI per exposure}",
      {0, 1, 3, 4}
    ];
    normE = panelCurve[
      "EQFI_mm_per_exposure",
      "\\frac{Q^{E}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Environment QFI per exposure}",
      {0, 1, 3, 4}
    ];
    normF = panelCurve[
      "EFI_mm_per_exposure",
      "\\frac{F^{\\rm hom}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{environment FI per exposure}",
      {0, 1, 3, 4},
      {10^-18, All}
    ];

    title = Style[
      Row[{"OBC SSH, ",
        Tex["N=" <> ToString[meta["N"]] <> ",\\; \\gamma=" <>
          ToString[NumberForm[meta["Gamma"], {4, 3}]] <> ",\\; g=" <>
          ToString[meta["g"]] <> ",\\; t_{\\max}=" <>
          ToString[NumberForm[meta["TMax"], {7, 0}]], 1.0],
        "   ", meta["StrategyLabel"], "   full recompute, no stitched curves"}],
      13
    ];
    colorLegend = BarLegend[
      {"Rainbow", {Min[mList], Max[mList]}},
      LegendLabel -> Tex["m", 1.0],
      LabelStyle -> Directive[11]
    ];
    grid = Grid[{{rawG, rawE, rawF}, {normG, normE, normF}},
      Spacings -> {0.35, 0.55}];
    panel = Legended[Column[{title, grid}, Spacings -> 0.45],
      Placed[colorLegend, Right]];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]


RunFullMassScanT6000[] :=
  Module[{nCell, g0, gam, r0, tMax, nStep, delta, mList, strategy,
          outRoot, outDir, data = {}, checkpointFile, computeOne,
          summaryRows, finalDataFile, finalPlotFile, summaryFile},

    If[TrueQ[ValueQ[$FullMassScanSmokeTest] && $FullMassScanSmokeTest],
      nCell = 4; g0 = 0.9; gam = 0.02; r0 = 0.2; tMax = 20.; nStep = 10;
      delta = 10^-3; mList = {-0.1, 0.1};,
      nCell = If[ValueQ[$FullMassScanNCell], $FullMassScanNCell, 64];
      g0 = If[ValueQ[$FullMassScanG], $FullMassScanG, 0.9];
      gam = If[ValueQ[$FullMassScanGamma], $FullMassScanGamma, 0.02];
      r0 = If[ValueQ[$FullMassScanR0], $FullMassScanR0, 0.5];
      tMax = If[ValueQ[$FullMassScanTMax], $FullMassScanTMax, 6000.];
      nStep = If[ValueQ[$FullMassScanNStep], $FullMassScanNStep, 720];
      delta = If[ValueQ[$FullMassScanDelta], $FullMassScanDelta, 10^-3];
      mList = If[ValueQ[$FullMassScanMList], N @ $FullMassScanMList,
        FullMassScanMList[]];
    ];

    strategy = <|
      "Name" -> "edge_profile_uniform_loss_edge_readout",
      "Label" -> "edge-profile drive/readout, uniform loss",
      "Drive" -> "BothEdges",
      "Loss" -> "Uniform",
      "Readout" -> "EdgeProfile"
    |>;

    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "m_scan_gqfi_eqfi_efi_panels"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}] <>
      "_full_recompute_t" <> ToString[Round[tMax]]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];
    checkpointFile = FileNameJoin[{outDir, "checkpoint_records.wl"}];

    Print["Output directory: ", outDir];
    Print["Full recompute: N=", nCell, ", gamma=", gam, ", g=", g0,
      ", tMax=", tMax, ", nStep=", nStep, ", dt=", N[tMax/nStep],
      ", number of m points=", Length[mList]];
    Print["Strategy: ", StrategyLabel[strategy]];

    computeOne[mVal_, idx_] := Module[
      {t1, t2, global, environment, detected, exposure, gmm, emm, fmm,
       rates, xmat, sigmat, rvec, ncohSS, rec},
      t1 = g0 + mVal/2.;
      t2 = g0 - mVal/2.;
      Print["\n--- full recompute m=", NumberForm[mVal, {5, 3}],
        " (", idx, "/", Length[mList], "), theta1=", t1,
        ", theta2=", t2, " ---"];

      global = ComputeGlobalQFIMCurveStrategy[
        nCell, t1, t2, gam, r0, tMax, nStep, strategy
      ];
      environment = ComputeEnvironmentQFICurveStrategyFull[
        nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta
      ];
      detected = ComputeDetectedFICurveStrategy[
        nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta
      ];
      exposure = PhotonExposureCurveStrategyUniform[
        nCell, t1, t2, gam, r0, tMax, nStep, strategy
      ];

      gmm = PositiveDirectionCurve[DirectionMMCurveLocal[global]];
      emm = PositiveDirectionCurve[DirectionMMCurveLocal[environment]];
      fmm = PositiveDirectionCurve[DirectionMMCurveLocal[detected]];

      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
      sigmat = MakeSigma[2 nCell];
      xmat = MakeXWithLossRates[nCell, t1, t2, rates];
      rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
      ncohSS = PhotonNumberFromRVec[xmat, sigmat, rvec];

      rec = <|
        "Strategy" -> StrategyTag[strategy],
        "StrategyLabel" -> StrategyLabel[strategy],
        "Parameters" -> strategy,
        "N" -> nCell,
        "Gamma" -> gam,
        "g" -> g0,
        "m" -> mVal,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "R0" -> r0,
        "TMax" -> tMax,
        "NStep" -> nStep,
        "DeltaT" -> N[tMax/nStep],
        "DeltaTheta" -> delta,
        "NcohSS" -> ncohSS,
        "GlobalCurve" -> global,
        "EnvironmentCurve" -> environment,
        "DetectedCurve" -> detected,
        "ExposureCurve" -> exposure,
        "GQFI_mm" -> gmm,
        "EQFI_mm" -> emm,
        "EFI_mm" -> fmm,
        "GQFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[gmm, exposure],
        "EQFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[emm, exposure],
        "EFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[fmm, exposure],
        "NoSpliceNote" -> "All curves in this record were recomputed on the same uniform time grid."
      |>;
      AppendTo[data, rec];
      Put[data, checkpointFile];
      rec
    ];

    Do[computeOne[mList[[i]], i], {i, Length[mList]}];

    summaryRows = Table[
      With[{rec = data[[i]], expT = Last[data[[i]]["ExposureCurve"]][[2]]},
        {rec["m"], rec["Theta1"], rec["Theta2"], rec["Gamma"], rec["NcohSS"],
         expT, Last[rec["GQFI_mm"]][[2]], Last[rec["EQFI_mm"]][[2]],
         Last[rec["EFI_mm"]][[2]],
         If[expT > 0, Last[rec["GQFI_mm"]][[2]]/expT, Indeterminate],
         If[expT > 0, Last[rec["EQFI_mm"]][[2]]/expT, Indeterminate],
         If[expT > 0, Last[rec["EFI_mm"]][[2]]/expT, Indeterminate]}
      ],
      {i, Length[data]}
    ];

    finalDataFile = FileNameJoin[{outDir,
      "m_scan_gqfi_eqfi_efi_data_full_recompute.wl"}];
    summaryFile = FileNameJoin[{outDir,
      "m_scan_gqfi_eqfi_efi_summary_full_recompute.csv"}];
    finalPlotFile = FileNameJoin[{outDir,
      "OBC_N64_gamma002_t6000_m_scan_GQFI_EQFI_EFI_6panels_full_recompute.png"}];

    Put[data, finalDataFile];
    Export[summaryFile, Prepend[summaryRows,
      {"m", "theta1", "theta2", "gamma", "NcohSS", "ExposureT",
       "GQFI_T", "EQFI_T", "EFI_T", "GQFI_per_exposure_T",
       "EQFI_per_exposure_T", "EFI_per_exposure_T"}]];
    Put[<|
      "OutputDirectory" -> outDir,
      "DataFile" -> finalDataFile,
      "SummaryFile" -> summaryFile,
      "PlotFile" -> finalPlotFile,
      "N" -> nCell,
      "Gamma" -> gam,
      "g" -> g0,
      "R0" -> r0,
      "TMax" -> tMax,
      "NStep" -> nStep,
      "DeltaT" -> N[tMax/nStep],
      "MList" -> mList,
      "Strategy" -> strategy,
      "Note" -> "Full recomputation on one uniform time grid; no appended or endpoint-matched segments."
    |>, FileNameJoin[{outDir, "run_summary_full_recompute.wl"}]];

    PlotSixPanelsFullMassScan[data, finalPlotFile];
    Print["Finished. Output directory: ", outDir];
    outDir
  ]


If[!ValueQ[$FullMassScanNoAutoRun] || !TrueQ[$FullMassScanNoAutoRun],
  RunFullMassScanT6000[]
]



