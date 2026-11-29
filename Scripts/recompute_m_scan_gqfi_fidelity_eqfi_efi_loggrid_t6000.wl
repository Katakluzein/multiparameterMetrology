(* ::Package:: *)

(* Full recomputation on a nonuniform time grid:
   t = 0 plus a logarithmically spaced grid from 0.1 to tMax.
   All curves are recomputed from scratch on the same time list:
   Global QFI, Environment QFI, detected homodyne FI, and exposure.
*)

$TopologicalStrategyNoAutoRun = True;

scriptDir = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";
SetDirectory[scriptDir];
Get[FileNameJoin[{scriptDir, "compare_topological_drive_measurement_strategies.wl"}]];
Needs["MaTeX`"];
SetOptions[MaTeX, "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}];

ClearAll[
  Tex, FullMassScanMList, AdaptiveTimeGridLocal, StepPropagatorsLocal,
  ComputePhiPathByTimesLocal, ComputeEnvironmentQFICurveStrategyTimesLocal,
  ComputeDetectedFICurveStrategyTimesLocal, PhotonExposureCurveStrategyTimesLocal,
  GlobalFidelityEtaPathTimesLocal, GlobalFidelityMMCurveTimesLocal,
  DirectionMMCurveLocal,
  NormalizeCurveByExposureLocal, PositiveCurves, LogTicksLocal,
  LogSpacedGridLocal, ReferencePowerCurvesLocal, DataYRangeLocal,
  RainbowColors, PlotSixPanelsAdaptiveMassScan, RunAdaptiveMassScanT6000
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

FullMassScanMList[] := N @ DeleteDuplicates @ Sort @ Join[
  Range[-0.30, -0.22, 0.04],
  Range[-0.20, -0.08, 0.02],
  Range[-0.075, 0.075, 0.005],
  Range[0.08, 0.20, 0.02],
  Range[0.22, 0.30, 0.04]
]

AdaptiveTimeGridLocal[tMax_?NumericQ, nPositive_Integer:480] :=
  DeleteDuplicates @ N @ Join[
    {0.},
    Exp[Subdivide[Log[0.1], Log[tMax], nPositive - 1]]
  ]

StepPropagatorsLocal[xmat_, times_List] :=
  (MatrixExp[xmat #] & /@ Differences[times])

ComputePhiPathByTimesLocal[xmat_, sigmat_, rvec_, times_List] :=
  Module[{phiSS, stepMats, deltaVec, phiPath, nt},
    nt = Length[times];
    phiSS = ComputePhiSS[xmat, sigmat, rvec];
    stepMats = StepPropagatorsLocal[xmat, times];
    phiPath = ConstantArray[ConstantArray[0., Length[rvec]], nt];
    phiPath[[1]] = ConstantArray[0., Length[rvec]];
    deltaVec = phiSS;
    Do[
      deltaVec = stepMats[[k - 1]] . deltaVec;
      phiPath[[k]] = phiSS - deltaVec,
      {k, 2, nt}
    ];
    phiPath
  ]

ComputeEnvironmentQFICurveStrategyTimesLocal[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, times_List, strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, rvec, rates0, mrDiag,
          pathFor, phi1p, phi1m, phi2p, phi2m, dphi1, dphi2,
          acc11 = 0., acc12 = 0., acc22 = 0., dt},
    sigmat = MakeSigma[m];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    rates0 = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    mrDiag = Join[rates0, rates0]/2.;

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiPathByTimesLocal[xmat, sigmat, rvec, times]
    ];

    phi1p = pathFor[t1 + delta, t2];
    phi1m = pathFor[t1 - delta, t2];
    phi2p = pathFor[t1, t2 + delta];
    phi2m = pathFor[t1, t2 - delta];
    dphi1 = (phi1p - phi1m)/(2 delta);
    dphi2 = (phi2p - phi2m)/(2 delta);

    Table[
      If[k > 1,
        dt = times[[k]] - times[[k - 1]];
        acc11 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi1[[k]])];
        acc12 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi2[[k]])];
        acc22 += 4 dt Re[dphi2[[k]] . (mrDiag * dphi2[[k]])];
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, Length[times]}
    ]
  ]

ComputeDetectedFICurveStrategyTimesLocal[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, times_List, strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, rvec, baseRates, readoutMatrix,
          pathFor, driftFor, h1p, h1m, h2p, h2m, dh1, dh2,
          acc11 = 0., acc12 = 0., acc22 = 0., dt},
    sigmat = MakeSigma[m];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    baseRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    readoutMatrix = MakeReadoutMatrix[nCell, t1, t2, baseRates, strategy];

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiPathByTimesLocal[xmat, sigmat, rvec, times]
    ];

    driftFor[ta_, tb_] := HomodyneDriftPathWithReadout[pathFor[ta, tb], readoutMatrix];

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

PhotonExposureCurveStrategyTimesLocal[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, times_List, strategy_Association] :=
  Module[{m = 2 nCell, sigmat, rvec, rates, xmat, phiPath,
          nPath, exposure = 0., dt},
    sigmat = MakeSigma[m];
    rvec = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    phiPath = ComputePhiPathByTimesLocal[xmat, sigmat, rvec, times];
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

GlobalFidelityEtaPathTimesLocal[
    nCell_Integer,
    t1L_?NumericQ, t2L_?NumericQ,
    t1R_?NumericQ, t2R_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    times_List, strategy_Association,
    maxRKStep_:0.5,
    fixedDriveR_:Automatic] :=
  Module[{mSite = 2 nCell, dim, sig, rates, hL, hR,
          hbar, dH, rL, rR, rbar, dr, mr, xmat, ymat,
          deriv, rk4Step, state, path, dt, nSub, h, k, sub},
    dim = 2 mSite;
    sig = MakeSigma[mSite];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> (t1L + t1R)/2., "T2ForLoss" -> (t2L + t2R)/2.|>]];
    hL = MakeH[nCell, t1L, t2L];
    hR = MakeH[nCell, t1R, t2R];
    hbar = (hL + hR)/2.;
    dH = hL - hR;
    If[ListQ[fixedDriveR],
      rL = N[fixedDriveR]; rR = N[fixedDriveR];,
      rL = MakeDriveRByProfile[DriveXProfile[nCell, t1L, t2L, r0, strategy]];
      rR = MakeDriveRByProfile[DriveXProfile[nCell, t1R, t2R, r0, strategy]];
    ];
    rbar = (rL + rR)/2.;
    dr = rL - rR;
    mr = DiagonalMatrix[Join[rates, rates]/2.];
    xmat = sig . hbar - mr;
    ymat = -sig . mr . sig;

    deriv[m_, v_, eta_] := Module[{dm, dv, deta},
      dm = xmat . m + sig . rbar - I v . (dH . m + dr);
      dv = xmat . v + v . Transpose[xmat] + ymat -
        I v . dH . v + (I/4.) Transpose[sig] . dH . sig;
      deta = I (dr . m + 0.5 m . (dH . m) + 0.5 Tr[dH . v]);
      {dm, dv, deta}
    ];

    rk4Step[{m_, v_, eta_}, hh_] := Module[{k1, k2, k3, k4},
      k1 = deriv[m, v, eta];
      k2 = deriv[m + (hh/2.) k1[[1]], v + (hh/2.) k1[[2]], eta + (hh/2.) k1[[3]]];
      k3 = deriv[m + (hh/2.) k2[[1]], v + (hh/2.) k2[[2]], eta + (hh/2.) k2[[3]]];
      k4 = deriv[m + hh k3[[1]], v + hh k3[[2]], eta + hh k3[[3]]];
      {
        m + (hh/6.) (k1[[1]] + 2 k2[[1]] + 2 k3[[1]] + k4[[1]]),
        v + (hh/6.) (k1[[2]] + 2 k2[[2]] + 2 k3[[2]] + k4[[2]]),
        eta + (hh/6.) (k1[[3]] + 2 k2[[3]] + 2 k3[[3]] + k4[[3]])
      }
    ];

    state = {
      ConstantArray[0. + 0. I, dim],
      0.5 IdentityMatrix[dim] + 0. I,
      0. + 0. I
    };
    path = ConstantArray[0., {Length[times], 2}];
    path[[1]] = {times[[1]], 0.};
    Do[
      dt = times[[k + 1]] - times[[k]];
      nSub = Max[1, Ceiling[dt/maxRKStep]];
      h = N[dt/nSub];
      Do[state = rk4Step[state, h], {sub, 1, nSub}];
      path[[k + 1]] = {times[[k + 1]], Re[state[[3]]]},
      {k, 1, Length[times] - 1}
    ];
    path
  ]

GlobalFidelityMMCurveTimesLocal[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, times_List, strategy_Association,
    delta_:10^-3, maxRKStep_:0.5] :=
  Module[{fixedDriveR, etaPlusMinus, etaMinusPlus, qmm},
    fixedDriveR = MakeDriveRByProfile[DriveXProfile[nCell, t1, t2, r0, strategy]];
    etaPlusMinus = GlobalFidelityEtaPathTimesLocal[
      nCell,
      t1 + delta/4., t2 - delta/4.,
      t1 - delta/4., t2 + delta/4.,
      gam, r0, times, strategy, maxRKStep, fixedDriveR
    ];
    etaMinusPlus = GlobalFidelityEtaPathTimesLocal[
      nCell,
      t1 - delta/4., t2 + delta/4.,
      t1 + delta/4., t2 - delta/4.,
      gam, r0, times, strategy, maxRKStep, fixedDriveR
    ];
    qmm = 4. (etaPlusMinus[[All, 2]] + etaMinusPlus[[All, 2]])/delta^2;
    Transpose[{times, qmm}]
  ]

DirectionMMCurveLocal[curve_List] :=
  Which[
    Length[curve] > 0 && Length[curve[[1]]] >= 4,
      TransformQFIMCurveGM[curve][[All, {1, 3}]],
    Length[curve] > 0 && Length[curve[[1]]] == 2,
      curve,
    True,
      {}
  ]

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
    curves_List, powers_List:{1, 2}, xRange_List:{0.1, 6000.},
    n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    {tMin, tMax} = xRange;
    ref = First[nonempty];
    idx = First @ Ordering[Abs[ref[[All, 1]] - Sqrt[tMin tMax]], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = LogSpacedGridLocal[tMin, tMax, n];
    Table[({#, yRef (#/tRef)^p} & /@ tVals), {p, powers}]
  ]

DataYRangeLocal[curves_List, xRange_List:{0.1, 6000.}, pad_:0.055] :=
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

PlotSixPanelsAdaptiveMassScan[data_List, outFile_String] :=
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
    xRange = {0.1, meta["TMax"]};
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
        "   ", meta["StrategyLabel"], "   adaptive log grid from t=0.1"}],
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

RunAdaptiveMassScanT6000[] :=
  Module[{nCell, g0, gam, r0, tMax, nPositive, delta, times, mList, strategy,
          outRoot, outDir, data = {}, checkpointFile, computeOne,
          summaryRows, finalDataFile, finalPlotFile, summaryFile},

    If[TrueQ[ValueQ[$AdaptiveMassScanSmokeTest] && $AdaptiveMassScanSmokeTest],
      nCell = 4; g0 = 0.9; gam = 0.02; r0 = 0.2; tMax = 20.; nPositive = 32;
      delta = 10^-3; mList = {-0.1, 0.1};,
      nCell = If[ValueQ[$AdaptiveMassScanNCell], $AdaptiveMassScanNCell, 64];
      g0 = If[ValueQ[$AdaptiveMassScanG], $AdaptiveMassScanG, 0.9];
      gam = If[ValueQ[$AdaptiveMassScanGamma], $AdaptiveMassScanGamma, 0.02];
      r0 = If[ValueQ[$AdaptiveMassScanR0], $AdaptiveMassScanR0, 0.5];
      tMax = If[ValueQ[$AdaptiveMassScanTMax], $AdaptiveMassScanTMax, 6000.];
      nPositive = If[ValueQ[$AdaptiveMassScanNPositiveTimes], $AdaptiveMassScanNPositiveTimes, 150];
      delta = If[ValueQ[$AdaptiveMassScanDelta], $AdaptiveMassScanDelta, 10^-3];
      mList = If[ValueQ[$AdaptiveMassScanMList], N @ $AdaptiveMassScanMList,
        FullMassScanMList[]];
    ];

    times = AdaptiveTimeGridLocal[tMax, nPositive];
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
      "_fidelity_loggrid_t" <> ToString[Round[tMax]]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];
    checkpointFile = FileNameJoin[{outDir, "checkpoint_records.wl"}];

    Print["Output directory: ", outDir];
    Print["Adaptive fidelity recompute: N=", nCell, ", gamma=", gam, ", g=", g0,
      ", tMax=", tMax, ", positive time points=", nPositive,
      ", total points=", Length[times], ", number of m points=", Length[mList]];
    Print["First positive times: ", Take[times, UpTo[10]]];
    Print["Strategy: ", StrategyLabel[strategy]];

    computeOne[mVal_, idx_] := Module[
      {t1, t2, global, environment, detected, exposure, gmm, emm, fmm,
       rates, xmat, sigmat, rvec, ncohSS, rec},
      t1 = g0 + mVal/2.;
      t2 = g0 - mVal/2.;
      Print["\n--- adaptive fidelity recompute m=", NumberForm[mVal, {5, 3}],
        " (", idx, "/", Length[mList], "), theta1=", t1,
        ", theta2=", t2, " ---"];

      global = GlobalFidelityMMCurveTimesLocal[
        nCell, t1, t2, gam, r0, times, strategy, delta,
        If[ValueQ[$AdaptiveMassScanFidelityMaxRKStep], $AdaptiveMassScanFidelityMaxRKStep, 0.5]
      ];
      environment = ComputeEnvironmentQFICurveStrategyTimesLocal[
        nCell, t1, t2, gam, r0, times, strategy, delta
      ];
      detected = ComputeDetectedFICurveStrategyTimesLocal[
        nCell, t1, t2, gam, r0, times, strategy, delta
      ];
      exposure = PhotonExposureCurveStrategyTimesLocal[
        nCell, t1, t2, gam, r0, times, strategy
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
        "NPositiveTimes" -> nPositive,
        "Times" -> times,
        "DeltaTheta" -> delta,
        "GlobalQFIMethod" -> "FidelityFiniteDifference",
        "FidelityMaxRKStep" ->
          If[ValueQ[$AdaptiveMassScanFidelityMaxRKStep], $AdaptiveMassScanFidelityMaxRKStep, 0.5],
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
        "NoSpliceNote" -> "All curves in this record were recomputed on one adaptive logarithmic time grid.",
        "MethodNote" -> "Global QFI is computed by fidelity finite difference with a fixed nominal drive/readout configuration."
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
      "m_scan_gqfi_eqfi_efi_data_fidelity_loggrid.wl"}];
    summaryFile = FileNameJoin[{outDir,
      "m_scan_gqfi_eqfi_efi_summary_fidelity_loggrid.csv"}];
    finalPlotFile = FileNameJoin[{outDir,
      "OBC_N64_gamma002_t6000_m_scan_GQFI_EQFI_EFI_6panels_fidelity_loggrid.png"}];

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
      "NPositiveTimes" -> nPositive,
      "Times" -> times,
      "MList" -> mList,
      "Strategy" -> strategy,
      "Note" -> "Full recomputation on adaptive logarithmic time grid starting at t=0.1; Global QFI by fidelity finite difference."
    |>, FileNameJoin[{outDir, "run_summary_fidelity_loggrid.wl"}]];

    PlotSixPanelsAdaptiveMassScan[data, finalPlotFile];
    Print["Finished. Output directory: ", outDir];
    outDir
  ]

If[!ValueQ[$AdaptiveMassScanNoAutoRun] || !TrueQ[$AdaptiveMassScanNoAutoRun],
  RunAdaptiveMassScanT6000[]
]




