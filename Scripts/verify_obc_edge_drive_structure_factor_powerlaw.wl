$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  LocalBondMatrix, LocalMassMatrices, StrategyColor, SafeNumberString,
  ComputeSteadyCmmMatrix, BulkAbsCurve, EdgeAbsCurve,
  FitPowerAndExponential, PlotProfileCurves, PlotCorrelationMatrix,
  RunOBCStructureFactorPowerLawCheck
];

SafeNumberString[x_?NumericQ] := StringReplace[
  StringTrim @ ToString[
    NumberForm[N[x], {8, 4}, NumberPadding -> {"", "0"}],
    OutputForm
  ],
  {" " -> "", "." -> "p", "-" -> "m"}
]

LocalBondMatrix[nCell_Integer, u_Integer, v_Integer, coeff_:1.] :=
  Module[{m = 2 nCell, dim = 4 nCell},
    SparseArray[
      {
        {u, v} -> coeff,
        {v, u} -> coeff,
        {m + u, m + v} -> coeff,
        {m + v, m + u} -> coeff
      },
      {dim, dim}
    ]
  ]

LocalMassMatrices[nCell_Integer] :=
  Table[
    LocalBondMatrix[nCell, 2 j - 1, 2 j, 1/2] +
      If[j < nCell,
        LocalBondMatrix[nCell, 2 j, 2 j + 1, -1/2],
        SparseArray[{}, {4 nCell, 4 nCell}]
      ],
    {j, 1, nCell}
  ]

StrategyColor[i_Integer, n_Integer] :=
  ColorData["LakeColors"][If[n == 1, 0.5, (i - 1)/(n - 1)]]

ComputeSteadyCmmMatrix[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association] :=
  Module[{m = 2 nCell, sig, rates, xmat, rvec, phiSS, pplus,
      xinv, hList, uList, puList, qList, cMat, jKernelMat,
      nCoh, rate},

    sig = MakeSigma[m];
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];

    phiSS = ComputePhiSS[xmat, sig, rvec];
    nCoh = Re[phiSS . phiSS]/2;
    pplus = (IdentityMatrix[4 nCell] + I sig)/2;
    xinv = Inverse[xmat + 0. I];
    hList = LocalMassMatrices[nCell];

    (* Main coherent-displacement part of Eq. (6.7):
       C_ij = Re[phi_ss^T H_{m,i} P_+ H_{m,j} phi_ss].
       For passive SSH with vacuum covariance the trace term vanishes
       in the no-drive check; the drive-dependent spatial structure is
       therefore carried by this first term. *)
    uList = N[(# . phiSS) & /@ hList];
    puList = N[(pplus . #) & /@ uList];
    cMat = Table[
      Re[uList[[i]] . puList[[j]]],
      {i, 1, nCell}, {j, 1, nCell}
    ];

    rate = ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strategy];

    (* Time-integrated structure-factor kernel entering Global QFI:
       Sum_ij K_ij^(J) = J_mm, with
       K_ij^(J) = -4 Re[u_i^T X^-1 P_+ u_j + u_j^T X^-1 P_+ u_i].
       This is the real-space object that can become long-ranged even
       when the equal-time coherent-state C_ij is strictly short-ranged. *)
    qList = N[(xinv . #) & /@ puList];
    jKernelMat = Table[
      -4 Re[uList[[i]] . qList[[j]] + uList[[j]] . qList[[i]]],
      {i, 1, nCell}, {j, 1, nCell}
    ];

    <|
      "CMatrix" -> cMat,
      "JKernelMatrix" -> jKernelMat,
      "PhiSS" -> phiSS,
      "Ncoh" -> nCoh,
      "GlobalRate" -> rate,
      "MaxAbsC" -> Max[Abs[cMat]],
      "SumC" -> Total[Flatten[cMat]],
      "MaxAbsJKernel" -> Max[Abs[jKernelMat]],
      "SumJKernel" -> Total[Flatten[jKernelMat]],
      "JKernelRelativeError" ->
        If[Abs[rate["Jmm"]] > 0,
          Abs[Total[Flatten[jKernelMat]] - rate["Jmm"]]/Abs[rate["Jmm"]],
          Indeterminate
        ]
    |>
  ]

BulkAbsCurve[cMat_, marginFraction_:0.25] :=
  Module[{n = Length[cMat], iMin, iMax, rMax, pairs, vals},
    iMin = Max[1, Ceiling[marginFraction n]];
    iMax = Min[n, Floor[(1 - marginFraction) n]];
    rMax = Max[1, iMax - iMin];
    Table[
      pairs = Select[Range[iMin, iMax - r], iMin <= # && # + r <= iMax &];
      vals = Abs[cMat[[#, # + r]]] & /@ pairs;
      If[Length[vals] > 0, {r, Mean[vals]}, Nothing],
      {r, 1, rMax}
    ]
  ]

EdgeAbsCurve[cMat_, side_:"Left"] :=
  Module[{n = Length[cMat], anchor},
    anchor = If[side === "Right", n, 1];
    If[side === "Right",
      Table[{r, Abs[cMat[[anchor, anchor - r]]]}, {r, 1, n - 1}],
      Table[{r, Abs[cMat[[anchor, anchor + r]]]}, {r, 1, n - 1}]
    ]
  ]

FitPowerAndExponential[curve_List, fitRange_:Automatic] :=
  Module[{clean, rMin, rMax, vals, maxVal, fitData, xsPower, ys, xsExp,
      lmPower, lmExp, predPower, predExp, r2Power, r2Exp,
      slopePower, slopeExp, exponent, xi, best},

    clean = Select[curve, NumericQ[#[[1]]] && NumericQ[#[[2]]] &&
        #[[1]] > 0 && #[[2]] > 0 &];
    If[Length[clean] < 5, Return[<|"PowerR2" -> Indeterminate,
      "ExpR2" -> Indeterminate, "Best" -> "insufficient"|>]];

    {rMin, rMax} = If[fitRange === Automatic,
      {Max[2, clean[[1, 1]]], clean[[-1, 1]]},
      fitRange
    ];
    vals = Select[clean, rMin <= #[[1]] <= rMax &];
    If[Length[vals] < 5, Return[<|"PowerR2" -> Indeterminate,
      "ExpR2" -> Indeterminate, "Best" -> "insufficient"|>]];

    maxVal = Max[vals[[All, 2]]];
    fitData = Select[vals, #[[2]] > maxVal 10^-10 &];
    If[Length[fitData] < 5, Return[<|"PowerR2" -> Indeterminate,
      "ExpR2" -> Indeterminate, "Best" -> "too_small"|>]];

    xsPower = Log[fitData[[All, 1]]];
    xsExp = fitData[[All, 1]];
    ys = Log[fitData[[All, 2]]];

    lmPower = LinearModelFit[Transpose[{xsPower, ys}], x, x];
    lmExp = LinearModelFit[Transpose[{xsExp, ys}], x, x];
    predPower = lmPower /@ xsPower;
    predExp = lmExp /@ xsExp;

    r2Power = 1 - Total[(ys - predPower)^2]/Total[(ys - Mean[ys])^2];
    r2Exp = 1 - Total[(ys - predExp)^2]/Total[(ys - Mean[ys])^2];
    slopePower = lmPower["BestFitParameters"][[2]];
    slopeExp = lmExp["BestFitParameters"][[2]];
    exponent = -slopePower;
    xi = If[slopeExp < 0, -1/slopeExp, Indeterminate];
    best = If[NumericQ[r2Power] && NumericQ[r2Exp],
      If[r2Power > r2Exp, "power", "exponential"],
      "undetermined"
    ];

    <|
      "FitRMin" -> rMin,
      "FitRMax" -> rMax,
      "PointCount" -> Length[fitData],
      "PowerExponent" -> exponent,
      "PowerR2" -> r2Power,
      "ExpXi" -> xi,
      "ExpR2" -> r2Exp,
      "Best" -> best
    |>
  ]

PlotProfileCurves[records_List, profileKey_String, title_String,
    outPath_String, yLabel_String:"|C_mm(i,i+r)|"] :=
  Module[{curves, labels, colors, plt},
    curves = Lookup[records, profileKey];
    labels = Lookup[records, "Label"];
    colors = StrategyColor[#, Length[records]] & /@ Range[Length[records]];
    plt = ListLogLogPlot[
      curves,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      Frame -> True,
      FrameLabel -> {"distance r", yLabel},
      PlotLabel -> title,
      PlotRange -> All,
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

PlotCorrelationMatrix[record_Association, matrixKey_String, titlePrefix_String,
    outPath_String] :=
  Module[{c = record[matrixKey], floor, plt},
    floor = Max[Abs[c]] 10^-12;
    plt = MatrixPlot[
      Log10[Abs[c] + floor],
      PlotLegends -> Automatic,
      Frame -> True,
      FrameLabel -> {"j", "i"},
      PlotLabel -> titlePrefix <> ": " <> record["Label"] <> ", m=" <>
        ToString[NumberForm[record["m"], {5, 3}]],
      ImageSize -> 700
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

RunOBCStructureFactorPowerLawCheck[] := Module[
  {nCell = 96, g0 = 0.9, gamma = 0.02, r0 = 0.5,
   mList, strategies, outRoot, outDir, allRecords, fitRows, recordsByM},

  mList = {-0.12, -0.04, -0.02};
  strategies = {
    <|"Name" -> "uniform", "Label" -> "uniform drive",
      "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "All"|>,
    <|"Name" -> "alternating", "Label" -> "bulk alternating drive",
      "Drive" -> "Alternating", "Loss" -> "Uniform", "Readout" -> "All"|>,
    <|"Name" -> "boundary", "Label" -> "boundary-site drive",
      "Drive" -> "BothBoundarySites", "Loss" -> "Uniform", "Readout" -> "Edges"|>,
    <|"Name" -> "edge_profile", "Label" -> "edge-profile drive",
      "Drive" -> "BothEdges", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>
  };

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "obc_structure_factor_powerlaw_check"}];
  CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["OBC equal-time C_mm^st(i,j) check: N=", nCell,
    ", g=", g0, ", gamma=", gamma, ", r0=", r0];

  allRecords = Flatten[
    Table[
      Module[{m0 = mv, t1, t2, result, bulkCurve, edgeCurve,
          bulkJCurve, edgeJCurve, bulkFit, edgeFit, bulkJFit,
          edgeJFit, rec},
        t1 = g0 + m0/2;
        t2 = g0 - m0/2;
        Print["\n--- m = ", m0, ", strategy = ", strat["Label"], " ---"];
        result = ComputeSteadyCmmMatrix[nCell, t1, t2, gamma, r0, strat];
        bulkCurve = BulkAbsCurve[result["CMatrix"], 0.25];
        edgeCurve = EdgeAbsCurve[result["CMatrix"], "Left"];
        bulkJCurve = BulkAbsCurve[result["JKernelMatrix"], 0.25];
        edgeJCurve = EdgeAbsCurve[result["JKernelMatrix"], "Left"];
        bulkFit = FitPowerAndExponential[
          bulkCurve, {3, Max[6, Floor[nCell/4]]}
        ];
        edgeFit = FitPowerAndExponential[
          edgeCurve, {3, Max[8, Floor[nCell/2]]}
        ];
        bulkJFit = FitPowerAndExponential[
          bulkJCurve, {3, Max[6, Floor[nCell/4]]}
        ];
        edgeJFit = FitPowerAndExponential[
          edgeJCurve, {3, Max[8, Floor[nCell/2]]}
        ];
        rec = Join[
          <|
            "m" -> m0,
            "g" -> g0,
            "Theta1" -> t1,
            "Theta2" -> t2,
            "Gamma" -> gamma,
            "N" -> nCell,
            "Strategy" -> strat["Name"],
            "Label" -> strat["Label"],
            "BulkCurve" -> bulkCurve,
            "EdgeCurve" -> edgeCurve,
            "BulkJCurve" -> bulkJCurve,
            "EdgeJCurve" -> edgeJCurve,
            "BulkFit" -> bulkFit,
            "EdgeFit" -> edgeFit,
            "BulkJFit" -> bulkJFit,
            "EdgeJFit" -> edgeJFit
          |>,
          result
        ];
        PlotCorrelationMatrix[
          rec, "CMatrix", "equal-time C_mm",
          FileNameJoin[{outDir, strat["Name"] <> "_m" <>
            SafeNumberString[m0] <> "_Cmm_matrix_logabs.png"}]
        ];
        PlotCorrelationMatrix[
          rec, "JKernelMatrix", "QFI kernel K_mm",
          FileNameJoin[{outDir, strat["Name"] <> "_m" <>
            SafeNumberString[m0] <> "_Jkernel_matrix_logabs.png"}]
        ];
        rec
      ],
      {mv, mList}, {strat, strategies}
    ],
    1
  ];

  recordsByM = GatherBy[allRecords, #["m"] &];
  Do[
    Module[{mv = group[[1, "m"]], tag},
      tag = "m" <> SafeNumberString[mv];
      PlotProfileCurves[
        group, "BulkCurve",
        "Bulk-averaged |C_mm(i,i+r)|, m=" <>
          ToString[NumberForm[mv, {5, 3}]],
        FileNameJoin[{outDir, tag <> "_bulk_abs_Cmm_vs_r.png"}],
        "|C_mm(i,i+r)|"
      ];
      PlotProfileCurves[
        group, "EdgeCurve",
        "Left-edge |C_mm(1,1+r)|, m=" <>
          ToString[NumberForm[mv, {5, 3}]],
        FileNameJoin[{outDir, tag <> "_edge_abs_Cmm_vs_r.png"}],
        "|C_mm(1,1+r)|"
      ];
      PlotProfileCurves[
        group, "BulkJCurve",
        "Bulk-averaged |K_mm^(J)(i,i+r)|, m=" <>
          ToString[NumberForm[mv, {5, 3}]],
        FileNameJoin[{outDir, tag <> "_bulk_abs_Jkernel_vs_r.png"}],
        "|K_mm^(J)(i,i+r)|"
      ];
      PlotProfileCurves[
        group, "EdgeJCurve",
        "Left-edge |K_mm^(J)(1,1+r)|, m=" <>
          ToString[NumberForm[mv, {5, 3}]],
        FileNameJoin[{outDir, tag <> "_edge_abs_Jkernel_vs_r.png"}],
        "|K_mm^(J)(1,1+r)|"
      ];
    ],
    {group, recordsByM}
  ];

  fitRows = Flatten[
    Table[
      {
        rec["m"], rec["Strategy"], rec["Label"], "equalTimeC", "bulk",
        rec["BulkFit"]["FitRMin"], rec["BulkFit"]["FitRMax"],
        rec["BulkFit"]["PointCount"], rec["BulkFit"]["PowerExponent"],
        rec["BulkFit"]["PowerR2"], rec["BulkFit"]["ExpXi"],
        rec["BulkFit"]["ExpR2"], rec["BulkFit"]["Best"],
        rec["Ncoh"], rec["GlobalRate"]["Jmm"], rec["GlobalRate"]["JmmPerPhoton"],
        rec["MaxAbsC"], rec["SumC"], rec["MaxAbsJKernel"],
        rec["SumJKernel"], rec["JKernelRelativeError"]
      },
      {rec, allRecords}
    ],
    0
  ];
  fitRows = Join[
    fitRows,
    Flatten[
      Table[
        {
          rec["m"], rec["Strategy"], rec["Label"], "equalTimeC", "edge",
          rec["EdgeFit"]["FitRMin"], rec["EdgeFit"]["FitRMax"],
          rec["EdgeFit"]["PointCount"], rec["EdgeFit"]["PowerExponent"],
          rec["EdgeFit"]["PowerR2"], rec["EdgeFit"]["ExpXi"],
          rec["EdgeFit"]["ExpR2"], rec["EdgeFit"]["Best"],
          rec["Ncoh"], rec["GlobalRate"]["Jmm"],
          rec["GlobalRate"]["JmmPerPhoton"], rec["MaxAbsC"], rec["SumC"],
          rec["MaxAbsJKernel"], rec["SumJKernel"],
          rec["JKernelRelativeError"]
        },
        {rec, allRecords}
      ],
      0
    ]
  ];
  fitRows = Join[
    fitRows,
    Flatten[
      Table[
        {
          rec["m"], rec["Strategy"], rec["Label"], "QFIKernel", "bulk",
          rec["BulkJFit"]["FitRMin"], rec["BulkJFit"]["FitRMax"],
          rec["BulkJFit"]["PointCount"], rec["BulkJFit"]["PowerExponent"],
          rec["BulkJFit"]["PowerR2"], rec["BulkJFit"]["ExpXi"],
          rec["BulkJFit"]["ExpR2"], rec["BulkJFit"]["Best"],
          rec["Ncoh"], rec["GlobalRate"]["Jmm"],
          rec["GlobalRate"]["JmmPerPhoton"], rec["MaxAbsC"], rec["SumC"],
          rec["MaxAbsJKernel"], rec["SumJKernel"],
          rec["JKernelRelativeError"]
        },
        {rec, allRecords}
      ],
      0
    ],
    Flatten[
      Table[
        {
          rec["m"], rec["Strategy"], rec["Label"], "QFIKernel", "edge",
          rec["EdgeJFit"]["FitRMin"], rec["EdgeJFit"]["FitRMax"],
          rec["EdgeJFit"]["PointCount"], rec["EdgeJFit"]["PowerExponent"],
          rec["EdgeJFit"]["PowerR2"], rec["EdgeJFit"]["ExpXi"],
          rec["EdgeJFit"]["ExpR2"], rec["EdgeJFit"]["Best"],
          rec["Ncoh"], rec["GlobalRate"]["Jmm"],
          rec["GlobalRate"]["JmmPerPhoton"], rec["MaxAbsC"], rec["SumC"],
          rec["MaxAbsJKernel"], rec["SumJKernel"],
          rec["JKernelRelativeError"]
        },
        {rec, allRecords}
      ],
      0
    ]
  ];

  Export[
    FileNameJoin[{outDir, "powerlaw_fit_summary.csv"}],
    Prepend[
      fitRows,
      {"m", "Strategy", "Label", "Object", "Profile", "FitRMin", "FitRMax",
       "PointCount", "PowerExponent", "PowerR2", "ExpXi", "ExpR2",
       "BestFit", "Ncoh", "Jmm", "JmmPerPhoton", "MaxAbsC", "SumC",
       "MaxAbsJKernel", "SumJKernel", "JKernelRelativeError"}
    ],
    "CSV"
  ];

  Put[
    <|
      "N" -> nCell,
      "g" -> g0,
      "Gamma" -> gamma,
      "R0" -> r0,
      "BoundaryCondition" -> "OBC",
      "mList" -> mList,
      "Strategies" -> strategies,
      "Records" -> allRecords,
      "OutputDirectory" -> outDir,
      "Note" -> "Equal-time steady local mass-bond correlations C_mm and the time-integrated QFI kernel K_mm^(J); compare power-law and exponential fits of bulk and edge profiles. Sum_ij K_mm^(J)(i,j) should reproduce J_mm."
    |>,
    FileNameJoin[{outDir, "obc_structure_factor_powerlaw_data.wl"}]
  ];

  Print["Finished OBC structure-factor power-law check: ", outDir];
  outDir
]

RunOBCStructureFactorPowerLawCheck[];
