(* ::Package:: *)

(* Plot GQFI, Environment QFI and environmental homodyne FI vs t
   while scanning the SSH mass m at fixed N and gamma.

   Output is a 2 x 3 panel figure:
     top row    : raw GQFI, EQFI, EFI vs t
     bottom row : photon-exposure-normalized GQFI, EQFI, EFI

   Important: the production run below uses the strict finite-time
   routines:
     ComputeGlobalQFIMCurveStrategy
     ComputeEnvironmentQFICurveStrategyLocal
     ComputeDetectedFICurveStrategy
   It does not use steady-state rate tails or rate * t approximations.

   Line styles:
     GQFI : thick solid
     EQFI : dashed
     EFI  : thin solid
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
  ComputeEnvironmentQFICurveStrategyLocal, DirectionMMCurve,
  SteadyStateGQFIMmCurveStrategy, EnvironmentQFIRateStrategyLocal,
  PhotonExposureCurveStrategy, NormalizeCurveByExposure,
  StyleTriplesByMass, MassColorLegend, InfoTypeLegend,
  ReferencePowerCurves,
  Tex, PlotMassScanTriplePanels, PlotMassScanSixPanels,
  RunMassScanGQFIEQFIEFI
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

ReferencePowerCurves[curves_List, powers_List:{1, 2}, n_Integer:240] :=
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
    tVals = LogSpacedGrid[tMin, tMax, n];
    Table[
      ({#, yRef (#/tRef)^p} & /@ tVals),
      {p, powers}
    ]
  ]

SteadyStateGQFIMmCurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association, tList_List] :=
  Module[{dim = 4 nCell, sig, rates, xmat, rvec, phiSS, km, pplus,
          u, vv, evals, evecs, vmat, coeffLeft, coeffRight,
          modeWeights, qVals},
    sig = MakeSigma[2 nCell];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    phiSS = ComputePhiSS[xmat, sig, rvec];
    km = MakeKm[nCell];
    pplus = (IdentityMatrix[dim] + I sig)/2;
    u = km . phiSS;
    vv = pplus . u;

    {evals, evecs} = Eigensystem[N[xmat + 0. I]];
    vmat = Transpose[evecs];
    coeffLeft = N[u . vmat];
    coeffRight = LinearSolve[vmat, N[vv]];
    modeWeights = coeffLeft coeffRight;

    qVals = Table[
      Module[{tt = N[t], q},
        q = 8 Re @ Total[
          modeWeights *
            ((Exp[evals tt] - 1 - evals tt)/(evals^2))
        ];
        {tt, If[NumericQ[q] && q > 0, q, Indeterminate]}
      ],
      {t, tList}
    ];
    Select[qVals, NumericQ[#[[2]]] && #[[2]] > 0 &]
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

EnvironmentQFIRateStrategyLocal[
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
    <|"J11" -> j11, "J12" -> j12, "J22" -> j22,
      "Jmm" -> (j11 + j22 - 2 j12)/4|>
  ]

DirectionMMCurve[curve_List] := TransformQFIMCurveGM[curve][[All, {1, 3}]]

PhotonExposureCurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association] :=
  Module[{m = 2 nCell, sigmat, times, dt, rvec, rates, xmat, phiPath,
          nPath, exposure = 0.},
    sigmat = MakeSigma[m];
    times = TimeGrid[tMax, nStep];
    dt = N[tMax/nStep];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    phiPath = ComputePhiPathWithR[xmat, sigmat, rvec, tMax, nStep];
    nPath = Re[(# . #)/2.] & /@ phiPath;
    Table[
      If[k > 1, exposure += dt (nPath[[k - 1]] + nPath[[k]])/2.];
      {times[[k]], exposure},
      {k, 1, Length[times]}
    ]
  ]

NormalizeCurveByExposure[curve_List, exposureCurve_List] :=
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

StyleTriplesByMass[colors_List] :=
  Flatten[
    Table[
      {
        Directive[colors[[i]], AbsoluteThickness[3.0]],
        Directive[colors[[i]], Dashed, AbsoluteThickness[2.4]],
        Directive[colors[[i]], AbsoluteThickness[1.25]]
      },
      {i, Length[colors]}
    ],
    1
  ]

MassColorLegend[mList_List] :=
  BarLegend[
    {"LakeColors", {Min[mList], Max[mList]}},
    LegendLabel -> MaTeX["m", Magnification -> 1.0],
    LabelStyle -> Directive[12]
  ]

InfoTypeLegend[] :=
  SwatchLegend[
    {
      Directive[GrayLevel[0.15], AbsoluteThickness[3.0]],
      Directive[GrayLevel[0.15], Dashed, AbsoluteThickness[2.4]],
      Directive[GrayLevel[0.15], AbsoluteThickness[1.25]]
    },
    {
      MaTeX["\\mathrm{Global\\ QFI}\\ Q^G_{mm}", Magnification -> 0.75],
      MaTeX["\\mathrm{Environment\\ QFI}\\ Q^E_{mm}", Magnification -> 0.75],
      MaTeX["\\mathrm{environment\\ FI}\\ F^{\\rm hom}_{mm}", Magnification -> 0.75]
    },
    LegendFunction -> "Frame",
    LegendLayout -> "Column",
    LegendMarkerSize -> {34, 12}
  ]

PlotMassScanTriplePanels[data_List, outFile_String] :=
  Module[{mList, colors, rawCurves, expCurves, rawStyles, expStyles,
          rawPlot, expPlot, panel, rawRefs, expRefs, refStyles, tRange,
          title, meta},
    mList = data[[All, "m"]];
    colors = ColorData["LakeColors"] /@ Rescale[mList, {Min[mList], Max[mList]}];

    rawCurves = Flatten[
      ({#["GQFI_mm"], #["EQFI_mm"], #["EFI_mm"]} & /@ data),
      1
    ];
    expCurves = Flatten[
      ({#["GQFI_mm_per_exposure"], #["EQFI_mm_per_exposure"],
          #["EFI_mm_per_exposure"]} & /@ data),
      1
    ];

    rawRefs = ReferenceSlopeCurves[Select[rawCurves, Length[#] > 0 &]];
    expRefs = ReferenceSlopeCurves[Select[expCurves, Length[#] > 0 &]];
    refStyles = {Directive[GrayLevel[0.45], Dashed, AbsoluteThickness[1.8]],
      Directive[GrayLevel[0.45], Dotted, AbsoluteThickness[1.8]]};

    rawPlot = ListLinePlot[
      Join[rawCurves, rawRefs],
      PlotStyle -> Join[StyleTriplesByMass[colors], refStyles[[;; Length[rawRefs]]]],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        MaTeX["t", Magnification -> 1.15],
        MaTeX["Q^G_{mm},\\; Q^E_{mm},\\; F^{\\rm hom}_{mm}", Magnification -> 1.0]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980,
      PlotLabel -> MaTeX[
        "\\mathrm{raw\\ information\\ vs\\ time}",
        Magnification -> 1.0
      ]
    ];

    expPlot = ListLinePlot[
      Join[expCurves, expRefs],
      PlotStyle -> Join[StyleTriplesByMass[colors], refStyles[[;; Length[expRefs]]]],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        MaTeX["t", Magnification -> 1.15],
        MaTeX[
          "\\left(Q^G_{mm},\\; Q^E_{mm},\\; F^{\\rm hom}_{mm}\\right)/\\int_0^t N(s)ds",
          Magnification -> 0.9
        ]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980,
      PlotLabel -> MaTeX[
        "\\mathrm{photon\\ exposure\\ normalized}",
        Magnification -> 1.0
      ]
    ];

    meta = First[data];
    title = Style[
      "OBC SSH, N=" <> ToString[meta["N"]] <> ", gamma=" <>
        ToString[NumberForm[meta["Gamma"], {4, 3}]] <>
        ", g=" <> ToString[meta["g"]] <>
        ", strategy: " <> meta["StrategyLabel"],
      15
    ];

    panel = Legended[
      Column[{title, rawPlot, expPlot}, Spacings -> 0.6],
      Placed[
        Column[{MassColorLegend[mList], Spacer[8], InfoTypeLegend[]}],
        Right
      ]
    ];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]

PlotMassScanSixPanels[data_List, outFile_String] :=
  Module[{mList, colors, refStyles, panelCurve, rawG, rawE, rawF,
          normG, normE, normF, grid, panel, meta, title, colorLegend},
    mList = data[[All, "m"]];
    colors = ColorData["LakeColors"] /@
      Rescale[mList, {Min[mList], Max[mList]}];
    refStyles = {
      Directive[GrayLevel[0.45], Dashed, AbsoluteThickness[1.4]],
      Directive[GrayLevel[0.45], Dotted, AbsoluteThickness[1.4]]
    };

    panelCurve[key_String, yTex_String, titleTex_String, powers_List:{1, 2}] :=
      Module[{curves, refs},
        curves = (#[key] & /@ data);
        refs = ReferencePowerCurves[Select[curves, Length[#] > 0 &], powers];
        ListLinePlot[
          Join[curves, refs],
          PlotStyle -> Join[
            (Directive[#, AbsoluteThickness[2.0]] & /@ colors),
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

    rawG = panelCurve[
      "GQFI_mm",
      "Q^{G}_{mm}(t)",
      "\\text{Global QFI}",
      {1, 2}
    ];
    rawE = panelCurve[
      "EQFI_mm",
      "Q^{E}_{mm}(t)",
      "\\text{Environment QFI}",
      {1, 2}
    ];
    rawF = panelCurve[
      "EFI_mm",
      "F^{\\rm hom}_{mm}(t)",
      "\\text{environment FI}",
      {1, 2}
    ];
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
        meta["StrategyLabel"]
      }],
      13
    ];
    colorLegend = BarLegend[
      {"LakeColors", {Min[mList], Max[mList]}},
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

RunMassScanGQFIEQFIEFI[] :=
  Module[{nCell = 64, g0 = 0.9, gam = 0.02, r0 = 0.5,
          tMax = 3000., nStep = 120, delta = 10^-3,
          mList, strategy, outRoot, outDir, data, summaryRows},

    mList = Chop[
      Join[
        Range[-0.50, -0.25, 0.05],
        Range[-0.225, 0.225, 0.025],
        Range[0.25, 0.50, 0.05]
      ] // N,
      10^-12
    ] // DeleteDuplicates // Sort;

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
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["Settings: OBC, N=", nCell, ", gamma=", gam, ", g=", g0,
      ", r0=", r0, ", tMax=", tMax, ", nStep=", nStep];
    Print["m values: ", mList];

    data = Table[
      Module[{t1 = g0 + mv/2., t2 = g0 - mv/2., global, environment,
              detected, exposure, gmm, emm, fmm, ncoh, rates, sigmat,
              xmat, rvec},
        Print["\n--- m = ", mv, " ---"];
        global = ComputeGlobalQFIMCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strategy
        ];
        environment = ComputeEnvironmentQFICurveStrategyLocal[
          nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta
        ];
        detected = ComputeDetectedFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta
        ];
        exposure = PhotonExposureCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strategy
        ];
        gmm = PositiveDirectionCurve[DirectionMMCurve[global]];
        emm = PositiveDirectionCurve[DirectionMMCurve[environment]];
        fmm = PositiveDirectionCurve[DirectionMMCurve[detected]];

        rates = LossRateProfile[nCell, gam, Join[strategy,
          <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
        sigmat = MakeSigma[2 nCell];
        xmat = MakeXWithLossRates[nCell, t1, t2, rates];
        rvec = MakeDriveRByProfile[
          DriveXProfile[nCell, t1, t2, r0, strategy]
        ];
        ncoh = PhotonNumberFromRVec[xmat, sigmat, rvec];

        <|
          "N" -> nCell,
          "Gamma" -> gam,
          "g" -> g0,
          "m" -> mv,
          "Theta1" -> t1,
          "Theta2" -> t2,
          "R0" -> r0,
          "TMax" -> tMax,
          "NStep" -> nStep,
          "DeltaTheta" -> delta,
          "Strategy" -> StrategyTag[strategy],
          "StrategyLabel" -> StrategyLabel[strategy],
          "NcohSS" -> ncoh,
          "ExposureCurve" -> exposure,
          "GlobalCurve" -> global,
          "EnvironmentCurve" -> environment,
          "DetectedCurve" -> detected,
          "GQFI_mm" -> gmm,
          "EQFI_mm" -> emm,
          "EFI_mm" -> fmm,
          "GQFI_mm_per_exposure" -> NormalizeCurveByExposure[gmm, exposure],
          "EQFI_mm_per_exposure" -> NormalizeCurveByExposure[emm, exposure],
          "EFI_mm_per_exposure" -> NormalizeCurveByExposure[fmm, exposure]
        |>
      ],
      {mv, mList}
    ];

    summaryRows = Table[
      With[{entry = rec, lastG = Last[rec["GQFI_mm"]][[2]],
            lastE = Last[rec["EQFI_mm"]][[2]],
            lastF = Last[rec["EFI_mm"]][[2]],
            expT = Last[rec["ExposureCurve"]][[2]]},
        {
          rec["m"], rec["Theta1"], rec["Theta2"], rec["Gamma"], rec["NcohSS"],
          expT, lastG, lastE, lastF,
          If[expT > 0, lastG/expT, Indeterminate],
          If[expT > 0, lastE/expT, Indeterminate],
          If[expT > 0, lastF/expT, Indeterminate]
        }
      ],
      {rec, data}
    ];

    Put[data, FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_data.wl"}]];
    Export[
      FileNameJoin[{outDir, "m_scan_gqfi_eqfi_efi_summary.csv"}],
      Prepend[summaryRows,
        {"m", "theta1", "theta2", "gamma", "NcohSS", "ExposureT",
         "GQFI_T", "EQFI_T", "EFI_T", "GQFI_per_exposure_T",
         "EQFI_per_exposure_T", "EFI_per_exposure_T"}]
    ];
    Put[
      <|"N" -> nCell, "Gamma" -> gam, "g0" -> g0, "R0" -> r0,
        "TMax" -> tMax, "NStep" -> nStep, "DeltaTheta" -> delta,
        "mList" -> mList, "Strategy" -> strategy, "OutputDirectory" -> outDir|>,
      FileNameJoin[{outDir, "run_summary.wl"}]
    ];

    PlotMassScanSixPanels[
      data,
      FileNameJoin[{outDir, "OBC_N64_gamma002_t3000_m_scan_GQFI_EQFI_EFI_6panels.png"}]
    ];

    Print["Finished. Output directory: ", outDir];
    outDir
  ]

RunMassScanGQFIEQFIEFI[]
