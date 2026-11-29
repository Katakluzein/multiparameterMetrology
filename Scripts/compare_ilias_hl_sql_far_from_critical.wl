$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  SafeNumberString, ColorSeries, SteadyStateQmmCurveStrategy,
  LocalLogSlopeCurve, SmoothLogSlopeCurve, ReferenceSlopeCurvesFrom,
  NormalizeBySQLRate, CrossoverTime, MakeHLToSQLPlots,
  RunIliasHLToSQLFarFromCriticalCheck
];

SafeNumberString[x_?NumericQ] := StringReplace[
  StringTrim @ ToString[
    NumberForm[N[x], {8, 4}, NumberPadding -> {"", "0"}],
    OutputForm
  ],
  {" " -> "", "." -> "p", "-" -> "m"}
]

ColorSeries[n_Integer] := ColorData["LakeColors"] /@
  If[n == 1, {0.5}, Subdivide[0.05, 0.95, n - 1]]

SteadyStateQmmCurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association, tList_List] :=
  Module[{dim = 4 nCell, sig, rates, xmat, rvec, phiSS, km, pplus,
      u, v, rate, evals, evecs, vmat, coeffLeft, coeffRight,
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
    v = pplus . u;
    rate = ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strategy];

    {evals, evecs} = Eigensystem[N[xmat + 0. I]];
    vmat = Transpose[evecs];
    coeffLeft = N[u . vmat];
    coeffRight = LinearSolve[vmat, N[v]];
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

    <|
      "Curve" -> Select[qVals, NumericQ[#[[2]]] && #[[2]] > 0 &],
      "Rate" -> rate,
      "PhiSS" -> phiSS
    |>
  ]

LocalLogSlopeCurve[curve_List] :=
  Module[{clean},
    clean = Select[curve, #[[1]] > 0 && #[[2]] > 0 &];
    Table[
      {
        clean[[i, 1]],
        (Log[clean[[i + 1, 2]]] - Log[clean[[i - 1, 2]]])/
          (Log[clean[[i + 1, 1]]] - Log[clean[[i - 1, 1]]])
      },
      {i, 2, Length[clean] - 1}
    ]
  ]

SmoothLogSlopeCurve[curve_List, halfWindow_Integer:5] :=
  Module[{clean, n},
    clean = Select[curve, #[[1]] > 0 && #[[2]] > 0 &];
    n = Length[clean];
    Table[
      Module[{lo, hi, data, lm, slope},
        lo = Max[1, i - halfWindow];
        hi = Min[n, i + halfWindow];
        data = ({Log[#[[1]]], Log[#[[2]]]} & /@ clean[[lo ;; hi]]);
        If[Length[data] < 3,
          Nothing,
          lm = LinearModelFit[data, x, x];
          slope = lm["BestFitParameters"][[2]];
          {clean[[i, 1]], slope}
        ]
      ],
      {i, 1, n}
    ]
  ]

ReferenceSlopeCurvesFrom[curves_List, tRef_:1., n_Integer:240] :=
  Module[{all, tMin, tMax, ref, idx, tref, yref, tVals},
    all = Select[curves, Length[#] > 0 &];
    If[Length[all] == 0, Return[{}]];
    tMin = Min[Flatten[all[[All, All, 1]]]];
    tMax = Max[Flatten[all[[All, All, 1]]]];
    ref = First[all];
    idx = First @ Ordering[Abs[ref[[All, 1]] - tRef], 1];
    {tref, yref} = ref[[idx]];
    tVals = LogSpacedGrid[tMin, tMax, n];
    {
      ({#, (yref/tref) #} & /@ tVals),
      ({#, (yref/tref^2) #^2} & /@ tVals)
    }
  ]

NormalizeBySQLRate[curve_List, rate_?NumericQ] :=
  Select[({#[[1]], #[[2]]/(rate #[[1]])} & /@ curve),
    NumericQ[#[[2]]] && #[[2]] > 0 &]

CrossoverTime[slope_List, threshold_:1.5] :=
  Module[{hits},
    hits = Select[slope, #[[2]] < threshold &];
    If[Length[hits] > 0, hits[[1, 1]], Missing["NotReached"]]
  ]

MakeHLToSQLPlots[records_List, outDir_String, strategyName_String] :=
  Module[{labels, colors, curves, slopes, smoothSlopes, normalized, refs,
      refStyles, qPlot, slopePlot, smoothSlopePlot, normPlot, base},

    labels = records[[All, "Label"]];
    curves = records[[All, "Curve"]];
    slopes = records[[All, "SlopeCurve"]];
    smoothSlopes = records[[All, "SmoothSlopeCurve"]];
    normalized = records[[All, "QOverJtCurve"]];
    colors = ColorSeries[Length[records]];
    refs = ReferenceSlopeCurvesFrom[curves, 1.];
    refStyles = {Directive[GrayLevel[0.35], Dashed, Thick],
      Directive[GrayLevel[0.35], Dotted, Thick]};
    base = FileNameJoin[{outDir, strategyName}];

    qPlot = ListLogLogPlot[
      Join[curves, refs],
      Joined -> True,
      PlotStyle -> Join[(Directive[#, Thick] & /@ colors),
        refStyles[[;; Length[refs]]]],
      PlotLegends -> Placed[
        Join[labels, {"SQL ref: t", "HL ref: t^2"}[[;; Length[refs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "steady-state Global QFI Q_mm(t)"},
      PlotRange -> All,
      ImageSize -> 980,
      PlotLabel -> strategyName <> ": near and far from critical"
    ];
    Export[base <> "_steady_Qmm_vs_t.png", qPlot, ImageResolution -> 170];

    slopePlot = ListLinePlot[
      slopes,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      ScalingFunctions -> {"Log", None},
      GridLines -> {None, {1, 2}},
      Frame -> True,
      FrameLabel -> {"t", "local log-log slope d log Q_mm / d log t"},
      PlotRange -> {0, 2.4},
      ImageSize -> 980,
      PlotLabel -> strategyName <> ": HL-like slope 2 crosses to SQL slope 1"
    ];
    Export[base <> "_local_slope.png", slopePlot, ImageResolution -> 170];

    smoothSlopePlot = ListLinePlot[
      smoothSlopes,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      ScalingFunctions -> {"Log", None},
      GridLines -> {None, {1, 2}},
      Frame -> True,
      FrameLabel -> {"t", "smoothed local slope d log Q_mm / d log t"},
      PlotRange -> {0, 2.2},
      ImageSize -> 980,
      PlotLabel -> strategyName <> ": smoothed HL-to-SQL crossover"
    ];
    Export[base <> "_smooth_local_slope.png", smoothSlopePlot,
      ImageResolution -> 170];

    normPlot = ListLogLogPlot[
      normalized,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[labels, Right],
      GridLines -> {None, {1}},
      Frame -> True,
      FrameLabel -> {"t", "Q_mm(t)/(J_mm t)"},
      PlotRange -> All,
      ImageSize -> 980,
      PlotLabel -> strategyName <> ": approach to SQL asymptote"
    ];
    Export[base <> "_Q_over_Jt.png", normPlot, ImageResolution -> 170];

    <|
      "QPlot" -> qPlot,
      "SlopePlot" -> slopePlot,
      "SmoothSlopePlot" -> smoothSlopePlot,
      "NormalizedPlot" -> normPlot
    |>
  ]

RunIliasHLToSQLFarFromCriticalCheck[] := Module[
  {nCell = 48, g0 = 0.9, gam = 0.02, r0 = 0.5,
   tMin = 0.02, tMax = 10.^5, nTime = 180,
   mList, strategies, outRoot, outDir, tList, allRecords, summaryRows,
   plots},

  mList = {-0.02, -0.12, -0.50, 0.50};
  strategies = {
    <|"Name" -> "boundary", "Label" -> "boundary-site drive",
      "Drive" -> "BothBoundarySites", "Loss" -> "Uniform",
      "Readout" -> "Edges"|>,
    <|"Name" -> "uniform", "Label" -> "uniform drive",
      "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "All"|>
  };
  tList = LogSpacedGrid[tMin, tMax, nTime];

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "ilias_hl_sql_far_from_critical"}];
  If[!DirectoryQ[outRoot],
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True]
  ];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["OBC steady-state QFI check: N=", nCell, ", g=", g0,
    ", gamma=", gam, ", r0=", r0];

  allRecords = Flatten[
    Table[
      Module[{m0 = mv, t1, t2, raw, curve, slope, smoothSlope, rate, label},
        t1 = g0 + m0/2;
        t2 = g0 - m0/2;
        Print["\n--- strategy=", strat["Name"], ", m=", m0,
          " (theta1=", t1, ", theta2=", t2, ") ---"];
        raw = SteadyStateQmmCurveStrategy[
          nCell, t1, t2, gam, r0, strat, tList
        ];
        curve = raw["Curve"];
        slope = LocalLogSlopeCurve[curve];
        smoothSlope = SmoothLogSlopeCurve[curve, 5];
        rate = raw["Rate"];
        label = "m=" <> ToString[NumberForm[m0, {4, 2}]] <>
          If[Abs[m0] <= 0.05, " near", " far"];
        <|
          "Strategy" -> strat["Name"],
          "StrategyLabel" -> strat["Label"],
          "m" -> m0,
          "Theta1" -> t1,
          "Theta2" -> t2,
          "Label" -> label,
          "Curve" -> curve,
          "SlopeCurve" -> slope,
          "SmoothSlopeCurve" -> smoothSlope,
          "Rate" -> rate,
          "QOverJtCurve" -> NormalizeBySQLRate[curve, rate["Jmm"]],
          "CrossoverT15" -> CrossoverTime[slope, 1.5],
          "SmoothCrossoverT15" -> CrossoverTime[smoothSlope, 1.5],
          "Jmm" -> rate["Jmm"],
          "Ncoh" -> rate["Ncoh"],
          "JmmPerPhoton" -> rate["JmmPerPhoton"]
        |>
      ],
      {strat, strategies}, {mv, mList}
    ],
    1
  ];

  plots = Table[
    MakeHLToSQLPlots[
      Select[allRecords, #["Strategy"] == strat["Name"] &],
      outDir,
      strat["Name"]
    ],
    {strat, strategies}
  ];

  summaryRows = Table[
    {
      rec["Strategy"], rec["m"], rec["Theta1"], rec["Theta2"],
      rec["Jmm"], rec["Ncoh"], rec["JmmPerPhoton"],
      rec["CrossoverT15"], rec["SmoothCrossoverT15"]
    },
    {rec, allRecords}
  ];
  Export[
    FileNameJoin[{outDir, "hl_sql_far_from_critical_summary.csv"}],
    Prepend[
      summaryRows,
      {"Strategy", "m", "theta1", "theta2", "Jmm", "Ncoh",
       "JmmPerPhoton", "t_slope_below_1p5",
       "t_smoothed_slope_below_1p5"}
    ],
    "CSV"
  ];

  Put[
    <|
      "N" -> nCell,
      "g" -> g0,
      "Gamma" -> gam,
      "R0" -> r0,
      "BoundaryCondition" -> "OBC",
      "TMin" -> tMin,
      "TMax" -> tMax,
      "MList" -> mList,
      "Strategies" -> strategies,
      "Records" -> allRecords,
      "OutputDirectory" -> outDir,
      "Note" -> "Steady-state finite-time Global QFI from Q(t)=8 Re[u^T X^-2(exp(Xt)-I-Xt)P_+u]. Shows generic HL-like to SQL-like crossover away from and near the SSH critical point."
    |>,
    FileNameJoin[{outDir, "hl_sql_far_from_critical_data.wl"}]
  ];

  Print["Finished HL-to-SQL far-from-critical check: ", outDir];
  outDir
]

RunIliasHLToSQLFarFromCriticalCheck[];
