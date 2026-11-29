(* ::Package:: *)

(* Recompute only the environmental homodyne FI column of the
   N=64, gamma=0.02, tMax=3000 mass scan with a denser early-time grid.

   The Global QFI and Environment QFI entries are copied from the strict
   finite-time data file.  The detected/environment FI is recomputed with
   the same finite-difference homodyne-drift formula as
   ComputeDetectedFICurveStrategy, but on a nonuniform time grid.
*)

$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];
Needs["MaTeX`"];
SetOptions[MaTeX,
  "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}
];

ClearAll[
  Tex, DenseEarlyTimeGrid, ComputeDetectedFICurveStrategyTimes,
  PhotonExposureCurveStrategyTimes, DirectionMMCurveLocal,
  NormalizeCurveByExposureLocal, LogSpacedGridLocal,
  ReferencePowerCurvesLocal, RainbowColors, PlotSixPanelsRainbow,
  RefineEFIOnlyMassScan
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

DenseEarlyTimeGrid[tMax_?NumericQ] :=
  DeleteDuplicates @ N @ Join[
    Subdivide[0., 1., 20],
    Subdivide[1., 10., 45],
    Subdivide[10., 100., 90],
    Subdivide[100., 300., 80],
    Subdivide[300., tMax, 90]
  ]

ComputeDetectedFICurveStrategyTimes[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, timesIn_List,
    strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, times, rvec, baseRates, readoutMatrix,
          pathFor, driftFor, h1p, h1m, h2p, h2m, dh1, dh2,
          acc11 = 0., acc12 = 0., acc22 = 0., dt},

    sigmat = MakeSigma[m];
    times = Sort @ DeleteDuplicates @ N[timesIn];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    baseRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    readoutMatrix = MakeReadoutMatrix[nCell, t1, t2, baseRates, strategy];

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      Table[ComputePhi[xmat, sigmat, rvec, tt], {tt, times}]
    ];

    driftFor[ta_, tb_] :=
      HomodyneDriftPathWithReadout[pathFor[ta, tb], readoutMatrix];

    h1p = driftFor[t1 + delta, t2];
    h1m = driftFor[t1 - delta, t2];
    h2p = driftFor[t1, t2 + delta];
    h2m = driftFor[t1, t2 - delta];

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
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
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
          PlotStyle -> Join[
            (Directive[#, AbsoluteThickness[1.15]] & /@ colors),
            refStyles[[;; Length[refs]]]
          ],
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
    normG = panelCurve[
      "GQFI_mm_per_exposure",
      "\\frac{Q^{G}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Global QFI per exposure}",
      {0, 1}
    ];
    normE = panelCurve[
      "EQFI_mm_per_exposure",
      "\\frac{Q^{E}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Environment QFI per exposure}",
      {0, 1}
    ];
    normF = panelCurve[
      "EFI_mm_per_exposure",
      "\\frac{F^{\\rm hom}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{environment FI per exposure}",
      {0, 1}
    ];

    meta = First[data];
    title = Style[
      Row[{
        "OBC SSH, ",
        Tex["N=" <> ToString[meta["N"]] <> ",\\; \\gamma=" <>
          ToString[NumberForm[meta["Gamma"], {4, 3}]] <> ",\\; g=" <>
          ToString[meta["g"]] <> ",\\; t_{\\max}=" <>
          ToString[NumberForm[meta["TMax"], {6, 0}]], 1.0],
        "   ",
        meta["StrategyLabel"],
        "   EFI dense early-time grid"
      }],
      13
    ];
    colorLegend = BarLegend[
      {"Rainbow", {Min[mList], Max[mList]}},
      LegendLabel -> Tex["m", 1.0],
      LabelStyle -> Directive[11]
    ];
    grid = Grid[
      {{rawG, rawE, rawF}, {normG, normE, normF}},
      Spacings -> {0.35, 0.55}
    ];
    panel = Legended[
      Column[{title, grid}, Spacings -> 0.45],
      Placed[colorLegend, Right]
    ];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]

RefineEFIOnlyMassScan[] :=
  Module[{inputFile, oldData, tMax, timesDense, outRoot, outDir, data, summaryRows},
    inputFile = "D:/BaiduSyncdisk/m_scan_gqfi_eqfi_efi_data_t3000_tmp.wl";
    If[!FileExistsQ[inputFile],
      inputFile = FileNameJoin[{scriptDir, "topological_strategy_outputs",
        "m_scan_gqfi_eqfi_efi_panels", "20260617_094122",
        "m_scan_gqfi_eqfi_efi_data.wl"}]
    ];
    oldData = Get[inputFile];
    tMax = First[oldData]["TMax"];
    timesDense = DenseEarlyTimeGrid[tMax];
    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs",
      "m_scan_gqfi_eqfi_efi_panels"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}] <>
        "_efi_dense_early"}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Input data: ", inputFile];
    Print["Output directory: ", outDir];
    Print["Dense EFI time points: ", Length[timesDense],
      ", min positive dt=", Min[Differences[timesDense]],
      ", tMax=", tMax];

    data = Table[
      Module[{rec = oldData[[i]], nCell, t1, t2, gam, r0, strategy,
              detected, fmm, exposureDense},
        nCell = rec["N"];
        t1 = rec["Theta1"];
        t2 = rec["Theta2"];
        gam = rec["Gamma"];
        r0 = rec["R0"];
        strategy = <|
          "Name" -> rec["Strategy"],
          "Label" -> rec["StrategyLabel"],
          "Drive" -> "BothEdges",
          "Loss" -> "Uniform",
          "Readout" -> "EdgeProfile"
        |>;
        Print["\n--- recomputing EFI, m = ", rec["m"], " (",
          i, "/", Length[oldData], ") ---"];
        detected = ComputeDetectedFICurveStrategyTimes[
          nCell, t1, t2, gam, r0, timesDense, strategy, rec["DeltaTheta"]
        ];
        fmm = PositiveDirectionCurve[DirectionMMCurveLocal[detected]];
        exposureDense = PhotonExposureCurveStrategyTimes[
          nCell, t1, t2, gam, r0, timesDense, strategy
        ];
        Join[
          rec,
          <|
            "EFIGridNote" -> "dense early-time grid only; GQFI/EQFI copied from original data",
            "EFI_NSamp" -> Length[timesDense],
            "DetectedCurve" -> detected,
            "EFI_mm" -> fmm,
            "ExposureCurve_EFI_Dense" -> exposureDense,
            "EFI_mm_per_exposure" -> NormalizeCurveByExposureLocal[fmm, exposureDense]
          |>
        ]
      ],
      {i, Length[oldData]}
    ];

    summaryRows = Table[
      With[{rec = data[[i]], expT = Last[data[[i]]["ExposureCurve_EFI_Dense"]][[2]]},
        {
          rec["m"], rec["Theta1"], rec["Theta2"], rec["Gamma"], rec["NcohSS"],
          expT, Last[rec["GQFI_mm"]][[2]], Last[rec["EQFI_mm"]][[2]],
          Last[rec["EFI_mm"]][[2]],
          If[expT > 0, Last[rec["GQFI_mm"]][[2]]/expT, Indeterminate],
          If[expT > 0, Last[rec["EQFI_mm"]][[2]]/expT, Indeterminate],
          If[expT > 0, Last[rec["EFI_mm"]][[2]]/expT, Indeterminate]
        }
      ],
      {i, Length[data]}
    ];

    Put[data, FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_data_efi_dense_early.wl"}]];
    Export[
      FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_summary_efi_dense_early.csv"}],
      Prepend[summaryRows,
        {"m", "theta1", "theta2", "gamma", "NcohSS", "ExposureT_dense",
         "GQFI_T", "EQFI_T", "EFI_T", "GQFI_per_exposure_T",
         "EQFI_per_exposure_T", "EFI_per_exposure_T"}]
    ];
    Put[
      <|"InputFile" -> inputFile, "OutputDirectory" -> outDir,
        "DenseEFITimeGrid" -> timesDense,
        "Note" -> "Only DetectedCurve/EFI_mm/EFI_mm_per_exposure were recomputed."|>,
      FileNameJoin[{outDir, "run_summary_efi_dense_early.wl"}]
    ];

    PlotSixPanelsRainbow[
      data,
      FileNameJoin[{outDir,
        "OBC_N64_gamma002_t3000_m_scan_GQFI_EQFI_EFI_6panels_efi_dense_early.png"}]
    ];

    Print["Finished. Output directory: ", outDir];
    outDir
  ]

If[!ValueQ[$RefineEFIOnlyNoAutoRun] || !TrueQ[$RefineEFIOnlyNoAutoRun],
  RefineEFIOnlyMassScan[]
]
