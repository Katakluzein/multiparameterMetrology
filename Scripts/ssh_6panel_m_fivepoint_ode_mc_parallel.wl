(* ::Package:: *)

(* ============================================================
   ssh_6panel_m_fivepoint_ode_mc_fixed.wl

   6-panel m-scan for OBC SSH continuous measurement.

   Top row:
      GQFI_mm(t), EQFI_mm(t), Monte-Carlo FI_mm(t)
   Bottom row:
      the same quantities divided by photon exposure.

   Main choices requested:
      - parameter m = theta1 - theta2, fixed g = (theta1+theta2)/2
      - five-point midpoint finite difference in m
      - N = 42, g = 0.9, gamma = 0.1, r0 = 0.5, tMax = 3000
      - edge-profile two-edge coherent drive
      - uniform gamma loss and readout on every lattice mode
      - first moments are propagated by numerical ODE, not MatrixExp
      - FI is estimated by Monte-Carlo trajectory + replay likelihood
      - independent m points are computed in parallel when UseParallelM -> True
   ============================================================ *)

With[{noAutoRunBeforeClear = If[ValueQ[$SixPanelNoAutoRun], $SixPanelNoAutoRun, False]},
  ClearAll["Global`*"];
  $SixPanelNoAutoRun = noAutoRunBeforeClear;
];

Quiet @ Check[
  Needs["MaTeX`"];
  SetOptions[MaTeX, "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}],
  Null
];

(* ---------------- configuration ---------------- *)

$RunConfig = <|
  "NCell" -> 42,
  "g" -> 0.9,
  "Gamma" -> 0.1,
  "R0" -> 0.5,
  "TMax" -> 3000.,
  "TMinPositive" -> 0.1,
  "NPositiveTimes" -> 150,
  "DeltaM" -> 10^-3,          (* h_m = DeltaM/2 below *)
  "NTrajectory" -> 128,
  "MCMaxStep" -> 0.5,
  "ODEMaxStep" -> 0.5,
  "ReadoutMode" -> "AllQuadratures",  (* "AllQuadratures" or "XHomodyne" *)
  "HomodynePhase" -> 0.,
  "Seed" -> 20260602,
  "UseParallelM" -> True,          (* parallelize independent m points *)
  "ParallelKernels" -> Automatic,  (* Automatic uses Mathematica's default subkernels; or set an integer *)
  "ParallelMethod" -> "CoarsestGrained",
  "OutputRoot" -> FileNameJoin[{Directory[], "ssh_6panel_m_fivepoint_ode_mc_outputs"}]
|>;

(* For quick testing before the full run, uncomment:
$RunConfig = Join[$RunConfig, <|
  "NCell" -> 6, "TMax" -> 30., "NPositiveTimes" -> 30,
  "NTrajectory" -> 8, "MCMaxStep" -> 0.5, "ODEMaxStep" -> 0.5
|>];
*)

(* ---------------- scan lists and grids ---------------- *)

ClearAll[FullMassScanMList, AdaptiveTimeGrid, RefinedTimeGridWithOutputPositions];

FullMassScanMList[] := N @ DeleteDuplicates @ Sort @ Join[
  Range[-0.30, -0.22, 0.04],
  Range[-0.20, -0.08, 0.02],
  Range[-0.075, 0.075, 0.005],
  Range[0.08, 0.20, 0.02],
  Range[0.22, 0.30, 0.04]
];

AdaptiveTimeGrid[tMax_?NumericQ, nPositive_Integer, tMin_:0.1] :=
  DeleteDuplicates @ N @ Join[
    {0.},
    Exp[Subdivide[Log[tMin], Log[tMax], nPositive - 1]]
  ];

RefinedTimeGridWithOutputPositions[outTimes_List, maxStep_?NumericQ] :=
  Module[{ref = {First[outTimes]}, outPos = {1}, t0, t1, dt, nSub, newPts},
    Do[
      t0 = outTimes[[k - 1]];
      t1 = outTimes[[k]];
      dt = t1 - t0;
      nSub = Max[1, Ceiling[dt/maxStep]];
      newPts = N[t0 + (dt/nSub) Range[nSub]];
      ref = Join[ref, newPts];
      AppendTo[outPos, Length[ref]],
      {k, 2, Length[outTimes]}
    ];
    <|"Times" -> ref, "OutputPositions" -> outPos|>
  ];

(* ---------------- SSH matrices ---------------- *)

ClearAll[MakeSigma, MakeHxOBC, MakeHSSH, MakeXUniformLoss];

MakeSigma[mModes_Integer] := ArrayFlatten[{
  {SparseArray[{}, {mModes, mModes}], IdentityMatrix[mModes, SparseArray]},
  {-IdentityMatrix[mModes, SparseArray], SparseArray[{}, {mModes, mModes}]}
}];

MakeHxOBC[nCell_Integer, theta1_?NumericQ, theta2_?NumericQ] :=
  Module[{mModes = 2 nCell, rules = {}, j},
    Do[
      AppendTo[rules, {2 j - 1, 2 j} -> theta1];
      AppendTo[rules, {2 j, 2 j - 1} -> theta1],
      {j, 1, nCell}
    ];
    Do[
      AppendTo[rules, {2 j, 2 j + 1} -> theta2];
      AppendTo[rules, {2 j + 1, 2 j} -> theta2],
      {j, 1, nCell - 1}
    ];
    SparseArray[rules, {mModes, mModes}]
  ];

MakeHSSH[nCell_Integer, theta1_?NumericQ, theta2_?NumericQ] :=
  Module[{hx = MakeHxOBC[nCell, theta1, theta2], z},
    z = SparseArray[{}, Dimensions[hx]];
    ArrayFlatten[{{hx, z}, {z, hx}}]
  ];

MakeXUniformLoss[nCell_Integer, theta1_?NumericQ, theta2_?NumericQ, gamma_?NumericQ] :=
  Module[{mModes = 2 nCell, dim, sig, h},
    dim = 4 nCell;
    sig = MakeSigma[mModes];
    h = MakeHSSH[nCell, theta1, theta2];
    N[sig . h - (gamma/2.) IdentityMatrix[dim, SparseArray]]
  ];

(* ---------------- edge-profile drive ---------------- *)

ClearAll[SafeNormalize, EdgeProfileModeVector, EdgeProfileDriveR];

SafeNormalize[v_List] := Module[{nn = Norm[N[v]]}, If[nn == 0 || !NumericQ[nn], N[v], N[v/nn]]];

EdgeProfileModeVector[nCell_Integer, theta1_?NumericQ, theta2_?NumericQ] :=
  Module[{mModes = 2 nCell, rho, left, right, j},
    rho = If[Abs[theta2] < 10^-12, 0., -theta1/theta2];
    left = ConstantArray[0., mModes];
    right = ConstantArray[0., mModes];
    Do[left[[2 j - 1]] = rho^(j - 1), {j, 1, nCell}];
    Do[right[[2 j]] = rho^(nCell - j), {j, 1, nCell}];
    SafeNormalize[SafeNormalize[left] + SafeNormalize[right]]
  ];

EdgeProfileDriveR[nCell_Integer, theta1_?NumericQ, theta2_?NumericQ, r0_?NumericQ] :=
  Module[{mModes = 2 nCell, xProfile},
    xProfile = EdgeProfileModeVector[nCell, theta1, theta2];
    Join[r0 xProfile, ConstantArray[0., mModes]]
  ];

(* ---------------- ODE propagation of first moments ---------------- *)

ClearAll[ThetaFromMG, PhiSolutionODE, PhiPathFromSolution, BuildPhiSolutionsForM];

ThetaFromMG[m_?NumericQ, g_?NumericQ] := {g + m/2., g - m/2.};

Options[PhiSolutionODE] = {
  "MaxStepSize" -> 0.5,
  "AccuracyGoal" -> 8,
  "PrecisionGoal" -> 8,
  "WorkingPrecision" -> MachinePrecision
};

PhiSolutionODE[
    nCell_Integer, theta1_?NumericQ, theta2_?NumericQ, gamma_?NumericQ,
    rVec_List, tMax_?NumericQ, phi0_:Automatic, OptionsPattern[]] :=
  Module[{dim = 4 nCell, mModes = 2 nCell, sig, xmat, bvec, vars, tt, init, eqs, ics},
    sig = MakeSigma[mModes];
    xmat = N @ Normal @ MakeXUniformLoss[nCell, theta1, theta2, gamma];
    bvec = N[sig . rVec];
    init = If[phi0 === Automatic, ConstantArray[0., dim], N[phi0]];

    (* IMPORTANT: use dim scalar functions y[1][t],...,y[dim][t].
       Do not use a single vector-valued y[t]; with SparseArray/Dot this can be
       interpreted by NDSolve as a scalar unknown and creates a wrong residual dimension. *)
    vars = Array[Unique["y"] &, dim];
    eqs = Thread[D[Through[vars[tt]], tt] == xmat . Through[vars[tt]] + bvec];
    ics = Thread[Through[vars[0]] == init];

    NDSolveValue[
      Join[eqs, ics],
      vars,
      {tt, 0, tMax},
      MaxStepSize -> OptionValue["MaxStepSize"],
      AccuracyGoal -> OptionValue["AccuracyGoal"],
      PrecisionGoal -> OptionValue["PrecisionGoal"],
      WorkingPrecision -> OptionValue["WorkingPrecision"]
    ]
  ];

ClearAll[EvalPhiSolution];
EvalPhiSolution[sol_List, t_?NumericQ] := N[Through[sol[t]]];
EvalPhiSolution[sol_, t_?NumericQ] := N[sol[t]];

PhiPathFromSolution[sol_, times_List] := EvalPhiSolution[sol, #] & /@ times;

BuildPhiSolutionsForM[mVal_?NumericQ, cfg_Association] :=
  Module[{nCell, g0, gamma, r0, tMax, hM, thetaNom, rNom,
          qList = {-2, -1, 0, 1, 2}, solAssoc, thetaQ},
    nCell = cfg["NCell"]; g0 = cfg["g"]; gamma = cfg["Gamma"];
    r0 = cfg["R0"]; tMax = cfg["TMax"];
    hM = cfg["DeltaM"]/2.;
    thetaNom = ThetaFromMG[mVal, g0];
    rNom = EdgeProfileDriveR[nCell, thetaNom[[1]], thetaNom[[2]], r0];
    solAssoc = Association @ Table[
      thetaQ = ThetaFromMG[mVal + q hM, g0];
      q -> PhiSolutionODE[
        nCell, thetaQ[[1]], thetaQ[[2]], gamma,
        rNom, tMax,
        Automatic,
        "MaxStepSize" -> cfg["ODEMaxStep"]
      ],
      {q, qList}
    ];
    <|"Solutions" -> solAssoc, "NominalDriveR" -> rNom|>
  ];

(* ---------------- deterministic GQFI/EQFI/exposure ---------------- *)

ClearAll[FivePointUPath, TrapIntegralCurve, DeterministicQFICurvesForM];

FivePointUPath[pathAssoc_Association, hM_?NumericQ] :=
  (-pathAssoc[2] + 8 pathAssoc[1] - 8 pathAssoc[-1] + pathAssoc[-2])/(12. hM);

TrapIntegralCurve[times_List, values_List, prefactor_:1.] :=
  Module[{acc = 0., out, dt},
    out = ConstantArray[0., Length[times]];
    Do[
      dt = times[[k]] - times[[k - 1]];
      acc += prefactor (values[[k - 1]] + values[[k]]) dt/2.;
      out[[k]] = acc,
      {k, 2, Length[times]}
    ];
    out
  ];

DeterministicQFICurvesForM[mVal_?NumericQ, cfg_Association, times_List, solPack_Association] :=
  Module[{hM = cfg["DeltaM"]/2., gamma = cfg["Gamma"], pathAssoc,
          uPath, wPath, eqfiVals, gqfiVals, phiNom, nCoh, exposureVals},
    pathAssoc = AssociationMap[PhiPathFromSolution[solPack["Solutions"][#], times] &, {-2, -1, 0, 1, 2}];
    uPath = FivePointUPath[pathAssoc, hM];
    wPath = Total[#^2] & /@ uPath;
    eqfiVals = TrapIntegralCurve[times, wPath, 2. gamma];
    gqfiVals = 2. wPath + eqfiVals;
    phiNom = pathAssoc[0];
    nCoh = 0.5 (Total[#^2] & /@ phiNom);
    exposureVals = TrapIntegralCurve[times, nCoh, 1.];
    <|
      "PhiPathNominal" -> phiNom,
      "UPathM" -> uPath,
      "WPath" -> wPath,
      "NcohPath" -> nCoh,
      "GQFI_mm" -> Transpose[{times, gqfiVals}],
      "EQFI_mm" -> Transpose[{times, eqfiVals}],
      "SystemQFI_mm" -> Transpose[{times, 2. wPath}],
      "ExposureCurve" -> Transpose[{times, exposureVals}]
    |>
  ];

(* ---------------- Monte Carlo replay FI ---------------- *)

ClearAll[ReadoutDriftFromPhi, MonteCarloReplayFICurveForM];

ReadoutDriftFromPhi[phi_List, cfg_Association] :=
  Module[{nCell = cfg["NCell"], gamma = cfg["Gamma"], mode = cfg["ReadoutMode"],
          phase = cfg["HomodynePhase"], mModes, x, p},
    mModes = 2 nCell;
    Switch[mode,
      "AllQuadratures",
        Sqrt[2. gamma] phi,
      "XHomodyne",
        x = Take[phi, mModes];
        p = Take[phi, -mModes];
        Sqrt[2. gamma] (Cos[phase] x + Sin[phase] p),
      _,
        Print["Unknown ReadoutMode = ", mode, "; using AllQuadratures."];
        Sqrt[2. gamma] phi
    ]
  ];

MonteCarloReplayFICurveForM[
    mVal_?NumericQ, cfg_Association, outTimes_List, solPack_Association, seed_Integer] :=
  Module[{hM = cfg["DeltaM"]/2., nTraj = cfg["NTrajectory"], gridInfo,
          refTimes, outPos, posToOut, segTimes, midTimes, dtList,
          qList = {-2, -1, 0, 1, 2}, driftAssoc, readDim,
          sumScores, sumScores2, scores, cum, dy, noise, inc, lq,
          j, r, rightPos, outIndex, fiVals},

    gridInfo = RefinedTimeGridWithOutputPositions[outTimes, cfg["MCMaxStep"]];
    refTimes = gridInfo["Times"];
    outPos = gridInfo["OutputPositions"];
    posToOut = AssociationThread[outPos -> Range[Length[outPos]]];
    dtList = Differences[refTimes];
    midTimes = (Most[refTimes] + Rest[refTimes])/2.;

    driftAssoc = Association @ Table[
      q -> (ReadoutDriftFromPhi[EvalPhiSolution[solPack["Solutions"][q], #], cfg] & /@ midTimes),
      {q, qList}
    ];
    readDim = Length[driftAssoc[0][[1]]];

    sumScores = ConstantArray[0., Length[outTimes]];
    sumScores2 = ConstantArray[0., Length[outTimes]];

    SeedRandom[seed];
    Do[
      scores = ConstantArray[0., Length[outTimes]];
      cum = 0.;
      Do[
        noise = RandomVariate[NormalDistribution[0, 1], readDim];
        dy = driftAssoc[0][[j]] dtList[[j]] + Sqrt[dtList[[j]]] noise;
        lq = Association @ Table[
          q -> (driftAssoc[q][[j]] . dy - 0.5 (driftAssoc[q][[j]] . driftAssoc[q][[j]]) dtList[[j]]),
          {q, {-2, -1, 1, 2}}
        ];
        inc = (-lq[2] + 8 lq[1] - 8 lq[-1] + lq[-2])/(12. hM);
        cum += inc;
        rightPos = j + 1;
        If[KeyExistsQ[posToOut, rightPos],
          outIndex = posToOut[rightPos];
          scores[[outIndex]] = cum;
        ],
        {j, 1, Length[dtList]}
      ];
      sumScores += scores;
      sumScores2 += scores^2,
      {r, 1, nTraj}
    ];

    fiVals = sumScores2/nTraj - (sumScores/nTraj)^2;
    <|
      "FI_mm" -> Transpose[{outTimes, fiVals}],
      "MeanScore" -> Transpose[{outTimes, sumScores/nTraj}],
      "NRefinedTimes" -> Length[refTimes],
      "ReadoutDimension" -> readDim
    |>
  ];

(* ---------------- post-processing and plotting ---------------- *)

ClearAll[NormalizeCurveByExposure, PositiveCurve, SafeNumberString, RainbowColors,
  ReferencePowerCurves, DataYRange, TexLabel, PlotSixPanels, ReplotSixPanelDirectory,
  SummaryRow];

NormalizeCurveByExposure[curve_List, exposureCurve_List] :=
  Module[{expInterp, clean},
    clean = Select[exposureCurve, #[[1]] >= 0 && #[[2]] > 0 &];
    If[Length[clean] < 2, Return[{}]];
    expInterp = Interpolation[clean];
    Select[
      ({#[[1]], #[[2]]/expInterp[#[[1]]]} & /@ Select[curve,
        #[[2]] > 0 && #[[1]] >= clean[[1, 1]] && #[[1]] <= clean[[-1, 1]] && expInterp[#[[1]]] > 0 &]),
      #[[1]] > 0 && #[[2]] > 0 &
    ]
  ];

PositiveCurve[curve_List] := Select[curve, Length[#] >= 2 && #[[1]] > 0 && #[[2]] > 0 &];

SafeNumberString[x_] := StringReplace[ToString[x, InputForm],
  {" " -> "", "." -> "p", "-" -> "m", "," -> "_", "{" -> "", "}" -> ""}];

RainbowColors[mList_List] := ColorData["Rainbow"] /@ Rescale[mList, {Min[mList], Max[mList]}];

TexLabel[tex_String, mag_:1.] := If[
  Names["MaTeX`MaTeX"] =!= {},
  Quiet @ Check[MaTeX[tex, Magnification -> mag], Style[tex, 12]],
  Style[tex, 12]
];

ReferencePowerCurves[curves_List, powers_List, xRange_List] :=
  Module[{nonempty, ref, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 3 &];
    If[Length[nonempty] == 0, Return[{}]];
    ref = First[nonempty];
    idx = First @ Ordering[Abs[Log[ref[[All, 1]]] - Mean[Log[xRange]]], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = Exp[Subdivide[Log[xRange[[1]]], Log[xRange[[2]]], 200]];
    Table[({#, yRef (#/tRef)^p} & /@ tVals), {p, powers}]
  ];

DataYRange[curves_List, xRange_List] :=
  Module[{pts, ys, logMin, logMax, span},
    pts = Select[Flatten[curves, 1], Length[#] >= 2 && xRange[[1]] <= #[[1]] <= xRange[[2]] && #[[2]] > 0 &];
    If[Length[pts] == 0, Return[All]];
    ys = pts[[All, 2]];
    logMin = Log10[Min[ys]];
    logMax = Log10[Max[ys]];
    span = Max[logMax - logMin, 0.2];
    {10^(logMin - 0.06 span), 10^(logMax + 0.06 span)}
  ];

PlotSixPanels[data_List, cfg_Association, outFile_String] :=
  Module[{mList, colors, xRange, panel, makePanel, rawG, rawE, rawF, normG, normE, normF,
          legend, title, grid},
    mList = data[[All, "m"]];
    colors = RainbowColors[mList];
    xRange = {Lookup[cfg, "PlotTMin", 1.], cfg["TMax"]};

    makePanel[key_, yLabel_, pTitle_, powers_] := Module[{curves, cleanCurves, refs},
      curves = data[[All, key]];
      cleanCurves = PositiveCurve /@ curves;
      refs = ReferencePowerCurves[cleanCurves, powers, xRange];
      ListLogLogPlot[
        Join[cleanCurves, refs],
        PlotStyle -> Join[
          (Directive[#, AbsoluteThickness[1.15]] & /@ colors),
          Table[Directive[GrayLevel[0.45 + 0.1 i], AbsoluteThickness[0.9]], {i, 0, Length[refs] - 1}]
        ],
        Frame -> True,
        Axes -> False,
        FrameLabel -> {TexLabel["t", 1.15], TexLabel[yLabel, 1.0]},
        PlotLabel -> TexLabel[pTitle, 1.0],
        PlotRange -> {xRange, DataYRange[cleanCurves, xRange]},
        ImageSize -> 420,
        BaseStyle -> {FontFamily -> "Times", 11}
      ]
    ];

    rawG = makePanel["GQFI_mm", "Q^G_{mm}(t)", "\\mathrm{Global\\ QFI}", {1, 2, 3, 4}];
    rawE = makePanel["EQFI_mm", "Q^E_{mm}(t)", "\\mathrm{Environment\\ QFI}", {1, 2, 3, 4}];
    rawF = makePanel["FI_mm", "F^{\\rm hom}_{mm}(t)", "\\mathrm{Monte\\!\\mbox{-}\\!Carlo\\ FI}", {1, 2, 3, 4}];
    normG = makePanel["GQFI_mm_per_exposure", "Q^G_{mm}(t)/\\mathcal N_{\\rm exp}(t)", "\\mathrm{Global\\ QFI\\ per\\ exposure}", {0, 1, 3, 4}];
    normE = makePanel["EQFI_mm_per_exposure", "Q^E_{mm}(t)/\\mathcal N_{\\rm exp}(t)", "\\mathrm{Environment\\ QFI\\ per\\ exposure}", {0, 1, 3, 4}];
    normF = makePanel["FI_mm_per_exposure", "F^{\\rm hom}_{mm}(t)/\\mathcal N_{\\rm exp}(t)", "\\mathrm{MC\\ FI\\ per\\ exposure}", {0, 1, 3, 4}];

    legend = BarLegend[{"Rainbow", {Min[mList], Max[mList]}}, LegendLabel -> TexLabel["m", 1.0]];
    title = TexLabel[
      "\\mathrm{OBC\\ SSH},\\; N=" <> ToString[cfg["NCell"]] <>
      ",\\; \\gamma=" <> ToString[NumberForm[cfg["Gamma"], {4, 3}]] <>
      ",\\; g=" <> ToString[NumberForm[cfg["g"], {4, 2}]] <>
      ",\\; r_0=" <> ToString[NumberForm[cfg["R0"], {4, 2}]] <>
      ",\\; t_{\\max}=" <> ToString[Round[cfg["TMax"]]],
      1.0
    ];
    grid = Grid[{{rawG, rawE, rawF}, {normG, normE, normF}}, Spacings -> {0.35, 0.55}];
    Export[outFile, Legended[Column[{title, grid}], Placed[legend, Right]], ImageResolution -> 170]
  ];

ReplotSixPanelDirectory[outDir_String, plotTMin_:1.] :=
  Module[{cfgFile, dataFile, cfg, data, plotFile},
    cfgFile = FileNameJoin[{outDir, "run_config.wl"}];
    dataFile = FileNameJoin[{outDir, "six_panel_m_scan_data.wl"}];
    If[!FileExistsQ[cfgFile], Print["Missing run_config.wl in ", outDir]; Return[$Failed]];
    If[!FileExistsQ[dataFile], Print["Missing six_panel_m_scan_data.wl in ", outDir]; Return[$Failed]];
    cfg = Get[cfgFile];
    data = Get[dataFile];
    cfg = Join[cfg, <|"PlotTMin" -> N[plotTMin]|>];
    plotFile = FileNameJoin[{outDir, "OBC_N" <> ToString[cfg["NCell"]] <>
      "_gamma" <> SafeNumberString[cfg["Gamma"]] <>
      "_t" <> ToString[Round[cfg["TMax"]]] <>
      "_GQFI_EQFI_FI_6panels_fivepoint_ode_mc_from_t" <> SafeNumberString[plotTMin] <>
      "_MaTeX_solidrefs.png"}];
    PlotSixPanels[data, cfg, plotFile];
    Print["Replotted: ", plotFile];
    plotFile
  ];

SummaryRow[rec_Association] := Module[{expT},
  expT = Last[rec["ExposureCurve"]][[2]];
  {rec["m"], rec["Theta1"], rec["Theta2"], rec["Gamma"], expT,
   Last[rec["GQFI_mm"]][[2]], Last[rec["EQFI_mm"]][[2]], Last[rec["FI_mm"]][[2]],
   If[expT > 0, Last[rec["GQFI_mm"]][[2]]/expT, Indeterminate],
   If[expT > 0, Last[rec["EQFI_mm"]][[2]]/expT, Indeterminate],
   If[expT > 0, Last[rec["FI_mm"]][[2]]/expT, Indeterminate]}
];


(* ---------------- parallel helper ---------------- *)

ClearAll[PrepareParallelKernels];

PrepareParallelKernels[cfg_Association] :=
  Module[{usePar = TrueQ[Lookup[cfg, "UseParallelM", False]], nK, existing},
    If[!usePar, Return[Null]];
    nK = Lookup[cfg, "ParallelKernels", Automatic];
    existing = Length[Kernels[]];
    If[existing == 0,
      If[nK === Automatic, LaunchKernels[], LaunchKernels[nK]]
    ];
    Print["Parallel m-scan enabled. Active subkernels: ", Length[Kernels[]]];
    (* Distribute all current Global definitions to subkernels.
       This is required because ComputeOneM calls user-defined functions on the subkernels. *)
    DistributeDefinitions["Global`"];
    Null
  ];

(* ---------------- main runner ---------------- *)

ClearAll[ComputeOneM, RunSixPanelFivePointODEMC];

ComputeOneM[mVal_?NumericQ, idx_Integer, cfg_Association, times_List, outDir_String] :=
  Module[{nCell = cfg["NCell"], g0 = cfg["g"], gamma = cfg["Gamma"], hM = cfg["DeltaM"]/2.,
          theta, recFile, solPack, det, mc, rec, checkDiff},
    theta = ThetaFromMG[mVal, g0];
    recFile = FileNameJoin[{outDir, "m_" <> SafeNumberString[NumberForm[mVal, {6, 4}]] <> "_record.wl"}];
    If[FileExistsQ[recFile],
      Print["[Skip] m=", NumberForm[mVal, {6, 4}], " already computed."];
      Return[Get[recFile]]
    ];

    Print["\n[Compute] m=", NumberForm[mVal, {6, 4}], "  theta1=", theta[[1]], "  theta2=", theta[[2]],
      "  (", idx, ")"];

    solPack = BuildPhiSolutionsForM[mVal, cfg];
    det = DeterministicQFICurvesForM[mVal, cfg, times, solPack];
    mc = MonteCarloReplayFICurveForM[mVal, cfg, times, solPack, cfg["Seed"] + idx];

    checkDiff = Max[Abs[(det["GQFI_mm"][[All, 2]] - det["EQFI_mm"][[All, 2]]) - det["SystemQFI_mm"][[All, 2]]]];

    rec = <|
      "m" -> mVal,
      "Theta1" -> theta[[1]],
      "Theta2" -> theta[[2]],
      "N" -> nCell,
      "g" -> g0,
      "Gamma" -> gamma,
      "R0" -> cfg["R0"],
      "TMax" -> cfg["TMax"],
      "DeltaM" -> cfg["DeltaM"],
      "FivePointStepH" -> hM,
      "NTrajectory" -> cfg["NTrajectory"],
      "MCMaxStep" -> cfg["MCMaxStep"],
      "ODEMaxStep" -> cfg["ODEMaxStep"],
      "ReadoutMode" -> cfg["ReadoutMode"],
      "Times" -> times,
      "GQFI_mm" -> det["GQFI_mm"],
      "EQFI_mm" -> det["EQFI_mm"],
      "SystemQFI_mm" -> det["SystemQFI_mm"],
      "FI_mm" -> mc["FI_mm"],
      "MeanScore" -> mc["MeanScore"],
      "ExposureCurve" -> det["ExposureCurve"],
      "GQFI_mm_per_exposure" -> NormalizeCurveByExposure[det["GQFI_mm"], det["ExposureCurve"]],
      "EQFI_mm_per_exposure" -> NormalizeCurveByExposure[det["EQFI_mm"], det["ExposureCurve"]],
      "FI_mm_per_exposure" -> NormalizeCurveByExposure[mc["FI_mm"], det["ExposureCurve"]],
      "ReadoutDimension" -> mc["ReadoutDimension"],
      "NRefinedTimes" -> mc["NRefinedTimes"],
      "Check_GMinusE_Equals_System_MaxAbs" -> checkDiff,
      "MethodNote" -> "GQFI/EQFI use five-point m derivative of first moments from ODE solutions; FI uses Monte-Carlo replay likelihood with the same five-point stencil."
    |>;

    Put[rec, recFile];
    rec
  ];

RunSixPanelFivePointODEMC[cfg0_:Automatic] :=
  Module[{cfg = If[cfg0 === Automatic, $RunConfig, cfg0], times, mList, outRoot, outDir,
          data, finalDataFile, summaryFile, plotFile, summaryRows},
    times = AdaptiveTimeGrid[cfg["TMax"], cfg["NPositiveTimes"], cfg["TMinPositive"]];
    mList = If[KeyExistsQ[cfg, "MList"], N[cfg["MList"]], FullMassScanMList[]];

    outRoot = cfg["OutputRoot"];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}] <>
      "_N" <> ToString[cfg["NCell"]] <>
      "_g" <> SafeNumberString[cfg["g"]] <>
      "_gamma" <> SafeNumberString[cfg["Gamma"]] <>
      "_t" <> ToString[Round[cfg["TMax"]]] <>
      "_fivepoint_ode_mc"}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["N=", cfg["NCell"], ", g=", cfg["g"], ", gamma=", cfg["Gamma"],
      ", r0=", cfg["R0"], ", tMax=", cfg["TMax"], ", DeltaM=", cfg["DeltaM"],
      ", h=", cfg["DeltaM"]/2., ", nTraj=", cfg["NTrajectory"]];
    Print["Number of m points: ", Length[mList], "; number of output times: ", Length[times]];

    Put[cfg, FileNameJoin[{outDir, "run_config.wl"}]];
    Put[times, FileNameJoin[{outDir, "times.wl"}]];
    Put[mList, FileNameJoin[{outDir, "m_list.wl"}]];

    PrepareParallelKernels[cfg];

    data = If[TrueQ[Lookup[cfg, "UseParallelM", False]],
      ParallelTable[
        ComputeOneM[mList[[i]], i, cfg, times, outDir],
        {i, Length[mList]},
        Method -> Lookup[cfg, "ParallelMethod", "CoarsestGrained"]
      ],
      Table[ComputeOneM[mList[[i]], i, cfg, times, outDir], {i, Length[mList]}]
    ];

    finalDataFile = FileNameJoin[{outDir, "six_panel_m_scan_data.wl"}];
    summaryFile = FileNameJoin[{outDir, "six_panel_m_scan_summary.csv"}];
    plotFile = FileNameJoin[{outDir, "OBC_N" <> ToString[cfg["NCell"]] <>
      "_gamma" <> SafeNumberString[cfg["Gamma"]] <>
      "_t" <> ToString[Round[cfg["TMax"]]] <>
      "_GQFI_EQFI_FI_6panels_fivepoint_ode_mc.png"}];

    Put[data, finalDataFile];
    summaryRows = SummaryRow /@ data;
    Export[summaryFile, Prepend[summaryRows,
      {"m", "theta1", "theta2", "gamma", "ExposureT", "GQFI_T", "EQFI_T", "FI_T",
       "GQFI_per_exposure_T", "EQFI_per_exposure_T", "FI_per_exposure_T"}]];
    PlotSixPanels[data, cfg, plotFile];

    Put[<|
      "OutputDirectory" -> outDir,
      "DataFile" -> finalDataFile,
      "SummaryFile" -> summaryFile,
      "PlotFile" -> plotFile,
      "Config" -> cfg,
      "MList" -> mList,
      "Times" -> times
    |>, FileNameJoin[{outDir, "run_summary.wl"}]];

    Print["Finished. Output directory: ", outDir];
    outDir
  ];

If[!ValueQ[$SixPanelNoAutoRun] || !TrueQ[$SixPanelNoAutoRun],
  RunSixPanelFivePointODEMC[]
];




