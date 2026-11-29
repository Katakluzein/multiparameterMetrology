(* ::Package:: *)

(* Extend the previous N=64, gamma=0.02 mass scan from t=3000 to t=6000.
   The curves for 0 <= t <= 3000 are copied from the existing dense-early data.
   Only the appended tail t > 3000 is recomputed, with a sparser grid. *)

$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];
Needs["MaTeX`"];
SetOptions[MaTeX, "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}];

ClearAll[
  Tex, AppendTailTimeGrid, MergeCurvesByTime, MergeExposureByTime,
  AppendCumulativeCurve, ComputeEnvironmentQFICurveStrategyLocal,
  ComputeDetectedFICurveStrategyTimes, PhotonExposureCurveStrategyTimes,
  DirectionMMCurveLocal, NormalizeCurveByExposureLocal,
  LogSpacedGridLocal, ReferencePowerCurvesLocal, RainbowColors,
  PlotSixPanelsRainbow, ExtendMassScanTo6000
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

AppendTailTimeGrid[t0_?NumericQ, tMax_?NumericQ] :=
  DeleteDuplicates @ N @ Join[
    {t0},
    Subdivide[t0, 4000., 40],
    Subdivide[4000., tMax, 50]
  ]

MergeCurvesByTime[base_List, tail_List] := Module[{t0, tailOnly},
  t0 = If[Length[base] > 0, Last[base][[1]], -Infinity];
  tailOnly = Select[tail, #[[1]] > t0 &];
  Join[base, tailOnly]
]

MergeExposureByTime[base_List, tail_List] := MergeCurvesByTime[base, tail]

AppendCumulativeCurve[base_List, full_List, t0_?NumericQ, stride_Integer:2] :=
  Module[{base0, full0, fullTail, keepTail},
    If[Length[base] == 0 || Length[full] == 0, Return[base]];
    base0 = Last[base];
    full0 = First @ MinimalBy[full, Abs[#[[1]] - t0] &];
    fullTail = Select[full, #[[1]] > t0 &];
    keepTail = DeleteDuplicates @ Join[
      fullTail[[Range[1, Length[fullTail], Max[1, stride]]]],
      {Last[fullTail]}
    ];
    Join[
      base,
      ({#[[1]], Sequence @@ (#[[2 ;;]] - full0[[2 ;;]] + base0[[2 ;;]])} & /@ keepTail)
    ]
  ]

ComputeEnvironmentQFICurveStrategyLocal[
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

ComputeDetectedFICurveStrategyTimes[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, timesIn_List, strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, times, rvec, baseRates, readoutMatrix,
          pathFor, driftFor, h1p, h1m, h2p, h2m, dh1, dh2,
          acc11 = 0., acc12 = 0., acc22 = 0., dt},
    sigmat = MakeSigma[m];
    times = Sort @ DeleteDuplicates @ N[timesIn];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    baseRates = LossRateProfile[nCell, gam, Join[strategy, <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    readoutMatrix = MakeReadoutMatrix[nCell, t1, t2, baseRates, strategy];
    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy, <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      Table[ComputePhi[xmat, sigmat, rvec, tt], {tt, times}]
    ];
    driftFor[ta_, tb_] := HomodyneDriftPathWithReadout[pathFor[ta, tb], readoutMatrix];
    h1p = driftFor[t1 + delta, t2]; h1m = driftFor[t1 - delta, t2];
    h2p = driftFor[t1, t2 + delta]; h2m = driftFor[t1, t2 - delta];
    dh1 = (h1p - h1m)/(2 delta);
    dh2 = (h2p - h2m)/(2 delta);
    Table[
      If[k > 1,
        dt = times[[k]] - times[[k - 1]];
        acc11 += dt (dh1[[k]] . dh1[[k]]);
        acc12 += dt (dh1[[k]] . dh2[[k]]);
        acc22 += dt (dh2[[k]] . dh2[[k]]);
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, Length[times]}
    ]
  ]

PhotonExposureCurveStrategyTimes[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, timesIn_List, strategy_Association] :=
  Module[{m = 2 nCell, sigmat, times, rvec, rates, xmat, phiPath,
          nPath, exposure = 0., dt},
    sigmat = MakeSigma[m];
    times = Sort @ DeleteDuplicates @ N[timesIn];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    rates = LossRateProfile[nCell, gam, Join[strategy, <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    phiPath = Table[ComputePhi[xmat, sigmat, rvec, tt], {tt, times}];
    nPath = Re[(# . #)/2.] & /@ phiPath;
    Table[
      If[k > 1,
        dt = times[[k]] - times[[k - 1]];
        exposure += dt (nPath[[k - 1]] + nPath[[k]])/2.
      ];
      {times[[k]], exposure},
      {k, 1, Length[times]}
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

LogSpacedGridLocal[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferencePowerCurvesLocal[curves_List, powers_List:{1, 2}, n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, targetT, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    tMin = Min[Flatten[nonempty[[All, All, 1]]]];
    tMax = Max[Flatten[nonempty[[All, All, 1]]]];
    If[tMin <= 0 || tMax <= tMin, Return[{}]];
    ref = First[nonempty];
    targetT = Sqrt[tMin tMax];
    idx = First @ Ordering[Abs[ref[[All, 1]] - targetT], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = LogSpacedGridLocal[tMin, tMax, n];
    Table[({#, yRef (#/tRef)^p} & /@ tVals), {p, powers}]
  ]

RainbowColors[mList_List] :=
  ColorData["Rainbow"] /@ Rescale[mList, {Min[mList], Max[mList]}]

PlotSixPanelsRainbow[data_List, outFile_String] :=
  Module[{mList, colors, refStyles, panelCurve, rawG, rawE, rawF,
          normG, normE, normF, grid, panel, meta, title, colorLegend},
    mList = data[[All, "m"]];
    colors = RainbowColors[mList];
    refStyles = {
      Directive[GrayLevel[0.45], Dashed, AbsoluteThickness[1.0]],
      Directive[GrayLevel[0.45], Dotted, AbsoluteThickness[1.0]]
    };
    panelCurve[key_String, yTex_String, titleTex_String, powers_List:{1, 2}] :=
      Module[{curves, refs},
        curves = (#[key] & /@ data);
        refs = ReferencePowerCurvesLocal[Select[curves, Length[#] > 0 &], powers];
        ListLinePlot[
          Join[curves, refs],
          PlotStyle -> Join[(Directive[#, AbsoluteThickness[1.15]] & /@ colors),
            refStyles[[;; Length[refs]]]],
          PlotLegends -> None,
          Frame -> True,
          FrameLabel -> {Tex["t", 1.05], Tex[yTex, 0.85]},
          PlotRange -> All,
          ScalingFunctions -> {"Log", "Log"},
          ImageSize -> 430,
          PlotLabel -> Tex[titleTex, 0.95],
          BaseStyle -> {FontFamily -> "Times", 11}
        ]
      ];
    rawG = panelCurve["GQFI_mm", "Q^{G}_{mm}(t)", "\\text{Global QFI}", {1, 2}];
    rawE = panelCurve["EQFI_mm", "Q^{E}_{mm}(t)", "\\text{Environment QFI}", {1, 2}];
    rawF = panelCurve["EFI_mm", "F^{\\rm hom}_{mm}(t)", "\\text{environment FI}", {1, 2}];
    normG = panelCurve["GQFI_mm_per_exposure", "\\frac{Q^{G}_{mm}(t)}{\\int_0^t N(s)\\,ds}", "\\text{Global QFI per exposure}", {0, 1}];
    normE = panelCurve["EQFI_mm_per_exposure", "\\frac{Q^{E}_{mm}(t)}{\\int_0^t N(s)\\,ds}", "\\text{Environment QFI per exposure}", {0, 1}];
    normF = panelCurve["EFI_mm_per_exposure", "\\frac{F^{\\rm hom}_{mm}(t)}{\\int_0^t N(s)\\,ds}", "\\text{environment FI per exposure}", {0, 1}];
    meta = First[data];
    title = Style[
      Row[{"OBC SSH, ",
        Tex["N=" <> ToString[meta["N"]] <> ",\\; \\gamma=" <>
          ToString[NumberForm[meta["Gamma"], {4, 3}]] <> ",\\; g=" <>
          ToString[meta["g"]] <> ",\\; t_{\\max}=" <>
          ToString[NumberForm[meta["TMax"], {6, 0}]], 1.0],
        "   ", meta["StrategyLabel"], "   appended tail to t=6000"}],
      13
    ];
    colorLegend = BarLegend[{"Rainbow", {Min[mList], Max[mList]}},
      LegendLabel -> Tex["m", 1.0], LabelStyle -> Directive[11]];
    grid = Grid[{{rawG, rawE, rawF}, {normG, normE, normF}}, Spacings -> {0.35, 0.55}];
    panel = Legended[Column[{title, grid}, Spacings -> 0.45], Placed[colorLegend, Right]];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]

ExtendMassScanTo6000[] :=
  Module[{inputFile, oldData, outRoot, outDir, tMax, tailTimes, data,
          summaryRows, appendNStep = 240, tailStride = 2},
    inputFile = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "m_scan_gqfi_eqfi_efi_panels", "20260617_104748_efi_dense_early",
      "m_scan_gqfi_eqfi_efi_data_efi_dense_early.wl"}];
    oldData = Get[inputFile];
    tMax = 6000.;
    tailTimes = TimeGrid[tMax, appendNStep];
    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "m_scan_gqfi_eqfi_efi_panels"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}] <>
        "_t6000_appended"}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];
    Print["Input data: ", inputFile];
    Print["Output directory: ", outDir];
    Print["Full recompute grid points: ", Length[tailTimes], ", tMax=", tMax,
      ", appended tail stride=", tailStride];
    data = Table[
      Module[{rec = oldData[[i]], nCell, t1, t2, gam, r0, strategy,
              fullGlobal, fullEnvironment, fullDetected, fullExposure,
              mergedGlobal, mergedEnvironment, mergedDetected, mergedExposure,
              gmm, emm, fmm},
        nCell = rec["N"]; t1 = rec["Theta1"]; t2 = rec["Theta2"];
        gam = rec["Gamma"]; r0 = rec["R0"];
        strategy = <|"Name" -> rec["Strategy"], "Label" -> rec["StrategyLabel"],
          "Drive" -> "BothEdges", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>;
        Print["\n--- appending to t=6000, m = ", rec["m"], " (",
          i, "/", Length[oldData], ") ---"];
        fullGlobal = ComputeGlobalQFIMCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, appendNStep, strategy];
        fullEnvironment = ComputeEnvironmentQFICurveStrategyLocal[
          nCell, t1, t2, gam, r0, tMax, appendNStep, strategy, rec["DeltaTheta"]];
        fullDetected = ComputeDetectedFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, appendNStep, strategy, rec["DeltaTheta"]];
        fullExposure = PhotonExposureCurveStrategyTimes[
          nCell, t1, t2, gam, r0, tailTimes, strategy];
        mergedGlobal = AppendCumulativeCurve[rec["GlobalCurve"], fullGlobal, 3000., tailStride];
        mergedEnvironment = AppendCumulativeCurve[rec["EnvironmentCurve"], fullEnvironment, 3000., tailStride];
        mergedDetected = AppendCumulativeCurve[rec["DetectedCurve"], fullDetected, 3000., tailStride];
        mergedExposure = AppendCumulativeCurve[rec["ExposureCurve_EFI_Dense"], fullExposure, 3000., tailStride];
        gmm = PositiveDirectionCurve[DirectionMMCurveLocal[mergedGlobal]];
        emm = PositiveDirectionCurve[DirectionMMCurveLocal[mergedEnvironment]];
        fmm = PositiveDirectionCurve[DirectionMMCurveLocal[mergedDetected]];
        Join[rec, <|
          "TMax" -> tMax,
          "GlobalCurve" -> mergedGlobal,
          "EnvironmentCurve" -> mergedEnvironment,
          "DetectedCurve" -> mergedDetected,
          "ExposureCurve" -> mergedExposure,
          "ExposureCurve_EFI_Dense" -> mergedExposure,
          "GQFI_mm" -> gmm,
          "EQFI_mm" -> emm,
          "EFI_mm" -> fmm,
          "GQFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[gmm, mergedExposure],
          "EQFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[emm, mergedExposure],
          "EFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[fmm, mergedExposure],
          "AppendTailTimes" -> tailTimes,
          "AppendNote" -> "0<=t<=3000 copied from previous data; t>3000 added as old(3000)+recomputed increment; every other tail point kept"
        |>]
      ],
      {i, Length[oldData]}
    ];

    summaryRows = Table[
      With[{rec = data[[i]], expT = Last[data[[i]]["ExposureCurve_EFI_Dense"]][[2]]},
        {rec["m"], rec["Theta1"], rec["Theta2"], rec["Gamma"], rec["NcohSS"],
         expT, Last[rec["GQFI_mm"]][[2]], Last[rec["EQFI_mm"]][[2]], Last[rec["EFI_mm"]][[2]],
         If[expT > 0, Last[rec["GQFI_mm"]][[2]]/expT, Indeterminate],
         If[expT > 0, Last[rec["EQFI_mm"]][[2]]/expT, Indeterminate],
         If[expT > 0, Last[rec["EFI_mm"]][[2]]/expT, Indeterminate]}
      ],
      {i, Length[data]}
    ];

    Put[data, FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_data_t6000_appended.wl"}]];
    Export[FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_summary_t6000_appended.csv"}],
      Prepend[summaryRows, {"m", "theta1", "theta2", "gamma", "NcohSS",
        "ExposureT", "GQFI_T", "EQFI_T", "EFI_T", "GQFI_per_exposure_T",
        "EQFI_per_exposure_T", "EFI_per_exposure_T"}]];
    Put[<|"InputFile" -> inputFile, "OutputDirectory" -> outDir,
      "TailTimeGrid" -> tailTimes, "Note" -> "0-3000 copied; 3000-6000 appended."|>,
      FileNameJoin[{outDir, "run_summary_t6000_appended.wl"}]];
    PlotSixPanelsRainbow[data,
      FileNameJoin[{outDir, "OBC_N64_gamma002_t6000_m_scan_GQFI_EQFI_EFI_6panels_appended.png"}]];
    Print["Finished. Output directory: ", outDir];
    outDir
  ]

If[!ValueQ[$ExtendMassScanTo6000NoAutoRun] || !TrueQ[$ExtendMassScanTo6000NoAutoRun],
  ExtendMassScanTo6000[]
]
