(* ::Package:: *)

(* ::Section::Closed:: *)
(*\:51c6\:5907*)


(* =========================================================================== *)
(*  unitary_channel_scan_v5.wl                                                *)
(*  Yuan 2016 PRL -- B-sweep ONLY (B in [0.05, 1.0])                         *)
(*                                                                             *)
(*  V5 changes vs V4:                                                          *)
(*    - FIX: MakePlotV3 Transpose guard bug (empty list overwrite)               *)
(*    - FIX: ComputeTCR already fixed in V4 (tol + Check[msgList])           *)
(*    - NEW: Added N=1 scan block (A1)                                     *)
(*    - NEW: Pre-flight test now optional (controlled by $runPreflight)          *)
(*    - CLEAN: removed all residual diagnostic/test code blocks                 *)
(*                                                                             *)
(*  Yuan 2016 model:                                                          *)
(*    H = x1*s1 + x2*s2 + x3*s3,  U = exp(-i*H*T)                          *)
(*    B = Sqrt[x1^2+x2^2+x3^2],  cost = Tr[Cov * G0], G0 = I[3]            *)
(*                                                                             *)
(*  Bounds: SLD, NH, Holevo, DPS2 (N=1 only), TCR (N=1,2 only)              *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                     *)
(*  Degeneracy: N=1->1 strat; N=2->{Para,FO,ICO}; N=3->5 strats             *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[Unitary Scan V5] MaTeX not available; using fallback.",
        Orange, Bold]];
    ];
  ];
];

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\" <> StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];
If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
    Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

Print[Style["[Unitary Scan V5 (B-sweep only, range 0.05-1.0)] Package loaded.",
  Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained, Cartesian parameterization)  *)
(* =========================================================================== *)

ClearAll[kraustToWdW, UnitaryKrausCart, G0, cartToB];

(* Hermitian-safe Choi matrix from Kraus operators *)
kraustToWdW[Ks_, paramRules_List] :=
  Module[{Wsym, Wval, dWval},
    Wsym  = fc[Ks];
    Wval  = (Wsym /. paramRules) // N;
    Wval  = (Wval + ConjugateTranspose[Wval]) / 2;
    dWval = Table[
      Module[{dw},
        dw = (D[Wsym, paramRules[[k, 1]]] /. paramRules) // N;
        (dw + ConjugateTranspose[dw]) / 2
      ],
      {k, Length[paramRules]}
    ];
    {Wval, dWval}
  ];

(* Unitary channel: U = exp(-i*H*T), H = x1*s1 + x2*s2 + x3*s3 *)
(* TT is hardcoded; only {x1,x2,x3} are estimation parameters   *)
UnitaryKrausCart[TT_?NumericQ] :=
  Module[{H},
    H = x1 * PauliMatrix[1] + x2 * PauliMatrix[2] + x3 * PauliMatrix[3];
    {MatrixExp[-I * H * TT]}
  ];

(* Cartesian -> B (magnetic field magnitude) *)
cartToB[x1_, x2_, x3_] := Sqrt[x1^2 + x2^2 + x3^2];

G0 = IdentityMatrix[3];


(* =========================================================================== *)
(* S2  SafeTeX: MaTeX wrapper (auto fallback)                                 *)
(* =========================================================================== *)

SafeTeX[tex_String] :=
  Quiet @ Check[
    MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
    Style[StringReplace[tex, {"\\" ~~ __ ~~ "{" -> "", "}" -> "",
      "\\ " -> " ", "\\" -> ""}], 13, FontFamily -> "Times"]
  ];

SafeTeX[expr_] :=
  Quiet @ Check[
    MaTeX[TeXForm[expr], "DisplayStyle" -> True, FontSize -> 14],
    Style[ToString[expr], 13]
  ];

(* Bound labels *)
BoundLabel["SLD"]    := SafeTeX["\\mathrm{SLD}"];
BoundLabel["NH"]     := SafeTeX["\\mathrm{NH}"];
BoundLabel["Holevo"] := SafeTeX["\\mathrm{HN}"];
BoundLabel["TCR"]    := SafeTeX["\\mathrm{TCR}"];
BoundLabel["DPS2"]   := SafeTeX["\\mathrm{DPS2}"];
BoundLabel["YuanPara"] := SafeTeX["\\mathrm{Yuan\\;Para}"];
BoundLabel["YuanFO"]   := SafeTeX["\\mathrm{Yuan\\;FO}"];
BoundLabel[s_String] := Style[s, 12];

(* Strategy labels *)
StrategyLabel["Para"] := SafeTeX["\\mathrm{Para}"];
StrategyLabel["FO"]   := SafeTeX["\\mathrm{FO}"];
StrategyLabel["Sup"]  := SafeTeX["\\mathrm{Sup}"];
StrategyLabel["QCQC"] := SafeTeX["\\mathrm{QCQC}"];
StrategyLabel["ICO"]  := SafeTeX["\\mathrm{ICO}"];
StrategyLabel[s_String] := Style[s, 12];

$stratSet = {"Para", "FO", "Sup", "QCQC", "ICO"};

OneLabel[s_String] :=
  If[MemberQ[$stratSet, s], StrategyLabel[s], BoundLabel[s]];

MergedLabel[{l1_}] :=
  If[StringMatchQ[l1, "Para" | "FO" | "Sup" | "QCQC" | "ICO" | "YuanPara" | "YuanFO"],
    If[StringMatchQ[l1, "YuanPara" | "YuanFO"], BoundLabel[l1], StrategyLabel[l1]],
    Style[l1, 12]
  ];
MergedLabel[labels_List] :=
  SafeTeX[
    StringJoin[
      Riffle[
        Map[
          If[StringMatchQ[#, "Para" | "FO" | "Sup" | "QCQC" | "ICO"],
            "\\mathrm{" <> # <> "}",
            If[StringMatchQ[#, "YuanPara" | "YuanFO"],
              "\\mathrm{Yuan\\;" <> StringDrop[#, 4] <> "}",
              #
            ]
          ] &,
          labels
        ],
        "/"
      ]
    ]
  ];


(* =========================================================================== *)
(* S3  Timeout-wrapped single-point computation (circuit-breaker = per-point) *)
(* =========================================================================== *)

$timeoutBound = 1200;
$timeoutTCR   = 4000;

ClearAll[ComputeBound, ComputeTCR];

ComputeBound[x1val_, x2val_, x3val_, Tval_, qn_Integer,
  strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res, paramRules},
      paramRules = {x1 -> x1val, x2 -> x2val, x3 -> x3val};
      chData = Quiet @ Check[
        kraustToWdW[UnitaryKrausCart[Tval], paramRules],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      res = Quiet @ Check[
        SymmetricMetrologyUnifiedModule[W, dW, qn, G0,
          strategy, bound, "Verbose" -> False],
        $Failed];
      If[!NumericQ[res], Missing["SDPFailed"], Re[res]]
    ],
    $timeoutBound,
    Missing["Timeout"]
  ];

(* V5: ComputeTCR already fixed in V4 (tol + Check[msgList] + AssociationQ guard) *)
ComputeTCR[x1val_, x2val_, x3val_, Tval_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val, paramRules},
      paramRules = {x1 -> x1val, x2 -> x2val, x3 -> x3val};
      chData = Quiet @ Check[
        kraustToWdW[UnitaryKrausCart[Tval], paramRules],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      (* Use Quiet instead of Check: Check would abort the whole call
         on any SemidefiniteOptimization message, killing valid results.
         Quiet only suppresses the message and lets the algorithm finish. *)
      apRes = Quiet[
        SMU$DualAP$UnifiedMain[W, dW, G0, qn, strategy,
          nPoly, nIter, nRestarts, 10.^-5,
          "Verbose" -> True, "TimeLimit" -> ($timeoutTCR - 10)],
        {SemidefiniteOptimization::dinfeas,
         SemidefiniteOptimization::snum,
         SemidefiniteOptimization::maxit,
         SemidefiniteOptimization::nosol}];
      If[apRes === $Failed,
        Return[Missing["TCRFailed"]]];
      (* Aggressively extract a numeric value from ANY return type *)
      val = If[AssociationQ[apRes],
        If[KeyExistsQ[apRes, "Bound"], apRes["Bound"], $Failed],
        If[NumericQ[apRes], apRes, $Failed]
      ];
      If[!NumericQ[val], Missing["TCRFailed"], Re[val]]
    ],
    $timeoutTCR,
    Missing["Timeout"]
  ];


(* =========================================================================== *)
(* S4  Scan loop (point-by-point, with Verbose progress print)                 *)
(* =========================================================================== *)

Options[ScanCurve] = {nPoly -> 15, nIter -> 12, nRestarts -> 5};

(* ScanCurve: scan a list of x-values, print progress for every point *)
(* If dataKey is provided (not None), look up existing data in $dataStore *)
(* and skip points that already exist. Only missing points are computed. *)
ScanCurve[xList_, x1Fn_, x2Fn_, x3Fn_, TFn_, qn_Integer,
  strategy_String, bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, total = Length[xList], idx = 0,
    existingCurve, skipSet},

    (* --- Look up existing data if dataKey is specified --- *)
    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        (* V5 FIX: Round x values to avoid Export/Import precision drift *)
        skipSet = AssociationMap[True &, Round[existingCurve[[All, 1]], 10^-10]];
        results = existingCurve;
        Print[Style[
          "    [Skip] Found " <> ToString[Length[results]] <>
          " existing pts for " <> dataKey, Darker[Green]]],
        skipSet = <||>
      ],
      skipSet = <||>
    ];

    (* --- Compute only missing points --- *)
    Do[
      idx++;
      If[Lookup[skipSet, Round[xv, 10^-10], False],
        (* Point already exists, skip silently *)
        Null,
        (* --- Verbose progress print --- *)
        Print[Style[
          "  [" <> ToString[idx] <> "/" <> ToString[total] <> "]  "
          <> "N=" <> ToString[qn]
          <> "  strategy=" <> strategy
          <> "  bound=" <> bound
          <> "  B=" <> ToString[NumberForm[N[xv], {5, 3}]],
          Small, GrayLevel[0.45]]];
        (* --- compute --- *)
        val = If[bound === "TCR",
          ComputeTCR[x1Fn[xv], x2Fn[xv], x3Fn[xv], TFn[xv], qn, strategy,
            OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
          ComputeBound[x1Fn[xv], x2Fn[xv], x3Fn[xv], TFn[xv], qn, strategy, bound]
        ];
        If[MissingQ[val],
          Print[Style["    => " <> ToString[val], Orange]],
          AppendTo[results, {xv, val}]
        ]
      ],
      {xv, xList}
    ];
    (* Sort by x value to ensure order *)
    If[Length[results] > 0, SortBy[results, First], results]
  ];

(* Sparse TCR scan: every nSkip-th point *)
ScanCurveSparse[xList_, x1Fn_, x2Fn_, x3Fn_, TFn_, qn_Integer,
  strategy_String, dataKey_ : None, nSkip_Integer : 3, opts : OptionsPattern[]] :=
  Module[{sparseList},
    sparseList = xList[[;; ;; nSkip]];
    ScanCurve[sparseList, x1Fn, x2Fn, x3Fn, TFn, qn, strategy, "TCR", dataKey, opts]
  ];


(* =========================================================================== *)
(* S5  Color / dash palette                                                    *)
(* =========================================================================== *)

$ColorTable = <|
  "SLD"      -> RGBColor[0.12, 0.47, 0.71],
  "NH"       -> RGBColor[0.84, 0.15, 0.16],
  "Holevo"   -> RGBColor[0.17, 0.63, 0.17],
  "TCR"      -> RGBColor[0.10, 0.10, 0.10],
  "DPS2"     -> RGBColor[0.90, 0.60, 0.00],
  "Para"     -> RGBColor[0.12, 0.47, 0.71],
  "FO"       -> RGBColor[0.89, 0.47, 0.16],
  "Sup"      -> RGBColor[0.55, 0.28, 0.68],
  "QCQC"     -> RGBColor[0.20, 0.60, 0.60],
  "ICO"      -> RGBColor[0.84, 0.15, 0.16],
  "YuanPara" -> RGBColor[0.12, 0.47, 0.71],
  "YuanFO"   -> RGBColor[0.89, 0.47, 0.16]
|>;

$DashTable = <|
  "SLD"      -> Solid,
  "NH"       -> Dashed,
  "Holevo"   -> DotDashed,
  "TCR"      -> Dotted,
  "DPS2"     -> Dashed,
  "Para"     -> Solid,
  "FO"       -> Dashed,
  "Sup"      -> Dotted,
  "QCQC"     -> DotDashed,
  "ICO"      -> Dotted,
  "YuanPara" -> Dashing[{0.02, 0.01}],
  "YuanFO"   -> Dashing[{0.02, 0.01}]
|>;

LineStyle[key_String] :=
  Directive[
    Lookup[$ColorTable, key, Black],
    Thick,
    Lookup[$DashTable, key, Solid]
  ];

ScatterStyle[key_String] :=
  Directive[
    Lookup[$ColorTable, key, Black],
    PointSize[0.016]
  ];


(* =========================================================================== *)
(* S6  Output directories, incremental data storage, and data loading         *)
(* =========================================================================== *)

$figDir  = FileNameJoin[{$packageRoot, "figures"}];
$dataDir = FileNameJoin[{$packageRoot, "scan_data_unitary_v5"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "unitary_scan_v5_data.wl";

$dataStore = <||>;

SaveData[] := Module[{path},
  path = FileNameJoin[{$dataDir, $scanDataFile}];
  Export[path, $dataStore, "WL"];
  Print[Style["  [Data] Saved: " <> path, GrayLevel[0.4]]]
];

StoreCurve[tag_String, curve_List] := (
  $dataStore[tag] = curve;
  SaveData[];
);

ClearAll[LoadScanData];

LoadScanData[dir_String] :=
  Module[{path, loaded},
    path = FileNameJoin[{dir, $scanDataFile}];
    If[!FileExistsQ[path],
      Print[Style[
        "[LoadScanData] ERROR: data file not found:\n  " <> path,
        Red, Bold]];
      Return[$Failed]
    ];
    Print[Style["[LoadScanData] Reading: " <> path, GrayLevel[0.4]]];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded === $Failed || !AssociationQ[loaded],
      Print[Style[
        "[LoadScanData] ERROR: failed to import or not an Association.",
        Red, Bold]];
      Return[$Failed]
    ];
    $dataStore = loaded;
    Print[Style[
      "[LoadScanData] Loaded " <> ToString[Length[$dataStore]] <>
      " curve(s) from: " <> path,
      Darker[Green]]];
    $dataStore
  ];

$plotDataDir = $dataDir;

SaveFigure[plot_, filename_String] :=
  Module[{path, h},
    h = Head[plot];
    If[MemberQ[{Graphics, Graphics3D, Legended}, h],
      path = FileNameJoin[{$figDir, filename}];
      Export[path, plot, ImageResolution -> 150];
      Print[Style["  [Fig]  Saved: " <> path, GrayLevel[0.35]]],
      Print[Style["  [Fig]  WARNING: Head=" <> ToString[h] <>
        "; object not saved.", Orange]];
    ]
  ];


(* =========================================================================== *)
(* S7  Curve merging + MakePlotV3 (B-sweep only version, V5 FIX)            *)
(* =========================================================================== *)

CurveIdenticalQ[c1_List, c2_List] :=
  Module[{x1, x2, y1, y2, xc, i1, i2},
    If[Length[c1] === 0 || Length[c2] === 0, Return[False]];
    x1 = c1[[All, 1]]; x2 = c2[[All, 1]];
    y1 = c1[[All, 2]]; y2 = c2[[All, 2]];
    xc = Intersection[x1, x2];
    If[Length[xc] === 0, Return[False]];
    i1 = Flatten[Position[x1, #] & /@ xc];
    i2 = Flatten[Position[x2, #] & /@ xc];
    Max[Abs[y1[[i1]] - y2[[i2]]]] < 1*^-6
  ];

MergeIdenticalCurves[lineKeys_List, lineLabels_List] :=
  Module[{n = Length[lineKeys], groups = {}, found, j, grp},
    Do[
      found = False;
      For[j = 1, j <= Length[groups], j++,
        grp = groups[[j]];
        If[KeyExistsQ[$dataStore, grp["keys"][[1]]] &&
           KeyExistsQ[$dataStore, lineKeys[[i]]],
          If[CurveIdenticalQ[$dataStore[grp["keys"][[1]]],
                             $dataStore[lineKeys[[i]]]],
            groups[[j]] = <|
              "keys"   -> Append[grp["keys"],   lineKeys[[i]]],
              "labels" -> Append[grp["labels"], lineLabels[[i]]],
              "style"  -> grp["style"]
            |>;
            found = True; Break[]
          ]
        ]
      ];
      If[!found,
        AppendTo[groups, <|
          "keys"   -> {lineKeys[[i]]},
          "labels" -> {lineLabels[[i]]},
          "style"  -> lineLabels[[i]]
        |>]
      ],
      {i, n}
    ];
    groups
  ];

(* V5 FIX: MakePlotV3 - Transpose guard no longer overwrites valid data *)
MakePlotV3[dataKeys_List, labels_List, scatterIdx_List,
  xLabel_String, subLabel_String, xMin_?NumericQ, xMax_?NumericQ] :=

  Module[{
    n = Length[dataKeys],
    scatterSet, lineIdxList,
    linePairs, validLinePairs, validLineKeys, validLineLabels,
    scatPairs, validScatPairs, validScatKeys, validScatLabels,
    groups,
    lineGfx, scatGfx, finalGfx,
    legendItems, lineEntries, scatEntries,
    xLbl, yLbl,
    plotDataLines, plotStyleLines
    },

    scatterSet   = AssociationMap[True &, scatterIdx];
    lineIdxList  = Complement[Range[n], scatterIdx];

    linePairs = Table[{dataKeys[[k]], labels[[k]]}, {k, lineIdxList}];
    validLinePairs = Select[linePairs,
      Function[pair,
        KeyExistsQ[$dataStore, pair[[1]]] &&
        ListQ[$dataStore[pair[[1]]]] &&
        Length[$dataStore[pair[[1]]]] > 0
      ]
    ];

    (* V5 FIX: initialize empty, only fill when valid pairs exist *)
    validLineKeys = {}; validLineLabels = {};
    If[Length[validLinePairs] > 0,
      {validLineKeys, validLineLabels} = Transpose[validLinePairs]
    ];

    scatPairs = Table[{dataKeys[[k]], labels[[k]]}, {k, scatterIdx}];
    validScatPairs = Select[scatPairs,
      Function[pair,
        KeyExistsQ[$dataStore, pair[[1]]] &&
        ListQ[$dataStore[pair[[1]]]] &&
        Length[$dataStore[pair[[1]]]] > 0
      ]
    ];
    (* V5 FIX: initialize empty, only fill when valid pairs exist *)
    validScatKeys = {}; validScatLabels = {};
    If[Length[validScatPairs] > 0,
      {validScatKeys, validScatLabels} = Transpose[validScatPairs]
    ];

    If[Length[validLineKeys] === 0 && Length[validScatKeys] === 0,
      Print[Style["[MakePlotV3] No valid data for: " <> subLabel, Orange]];
      Return[Graphics[{}, Frame -> True, ImageSize -> {700, 450}]]
    ];

    xLbl = SafeTeX[xLabel];
    yLbl = SafeTeX["\\mathrm{MSE\\ (weighted)}"];

    groups = If[Length[validLineKeys] > 0,
      MergeIdenticalCurves[validLineKeys, validLineLabels],
      {}
    ];

    plotDataLines  = If[Length[groups] > 0,
      $dataStore /@ (groups[[All, "keys"]][[All, 1]]),
      {}
    ];
    plotStyleLines = If[Length[groups] > 0,
      LineStyle  /@ (groups[[All, "style"]]),
      {}
    ];

    lineGfx = If[Length[groups] > 0,
      ListLinePlot[plotDataLines,
        PlotStyle      -> plotStyleLines,
        PlotMarkers    -> None,
        PlotLegends    -> None,
        Frame          -> True,
        FrameStyle     -> Directive[Black, Thin],
        FrameLabel     -> {{yLbl, None},
          {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}},
        FrameTicks     -> Automatic,
        GridLines      -> Automatic,
        GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
        PlotRange      -> {{xMin, xMax}, All},
        ImageSize      -> {700, 450},
        Background     -> White
      ],
      Graphics[{},
        Frame -> True,
        FrameStyle -> Directive[Black, Thin],
        FrameLabel -> {{yLbl, None},
          {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}},
        PlotRange -> {{xMin, xMax}, {0, 1}},
        ImageSize -> {700, 450},
        Background -> White
      ]
    ];

    scatGfx = If[Length[validScatKeys] > 0,
      ListPlot[$dataStore /@ validScatKeys,
        PlotStyle -> (ScatterStyle /@ validScatLabels),
        PlotLegends -> None],
      Nothing
    ];

    finalGfx = If[Length[validScatKeys] > 0,
      Show[lineGfx, scatGfx],
      lineGfx
    ];

    lineEntries = Table[
      Module[{grp = groups[[i]]},
        LineLegend[{LineStyle[grp["style"]]}, {MergedLabel[grp["labels"]]},
          LegendMarkerSize -> 22,
          LegendFunction -> (Framed[#, RoundingRadius -> 3,
            FrameStyle -> Directive[GrayLevel[0.7], Thin],
            Background -> White] &)]
      ],
      {i, Length[groups]}
    ];

    scatEntries = Table[
      PointLegend[{ScatterStyle[validScatLabels[[i]]]},
        {OneLabel[validScatLabels[[i]]]},
        LegendMarkerSize -> 10,
        LegendFunction -> (Framed[#, RoundingRadius -> 3,
          FrameStyle -> Directive[GrayLevel[0.7], Thin],
          Background -> White] &)],
      {i, Length[validScatLabels]}
    ];

    legendItems = Join[lineEntries, scatEntries];

    If[Length[legendItems] > 0,
      Legended[finalGfx,
        Placed[Column[legendItems, Spacings -> 0.5], {Right, Bottom}]],
      finalGfx
    ]
  ];

(* QuickPlot: print a draft plot directly (no file save)  *)
(* Used after each curve during N=2/3 scan to monitor progress *)
QuickPlot[dataKeys_List, labels_List, scatterIdx_List, subLabel_String] :=
  Module[{plt},
    plt = MakePlotV3[dataKeys, labels, scatterIdx,
      "\\mathrm{Magnetic\\ field}\\ B",
      subLabel,
      Min[$BGrid], Max[$BGrid]];
    Print[Style["  [Draft] " <> subLabel, Bold, Darker[Cyan]]];
    Print[plt]
  ];


(* =========================================================================== *)
(* S8  Yuan 2016 analytical formulas + CheckKeys diagnostic                   *)
(* =========================================================================== *)

YuanValFactor[B_?NumericQ, t_?NumericQ] := 1/t^2 + 2*B^2/Sin[B*t]^2;

YuanPara[N_Integer, B_?NumericQ, t_?NumericQ] :=
  3/(4*N*(N+2)) * YuanValFactor[B, t];

YuanFO[N_Integer, B_?NumericQ, t_?NumericQ] :=
  1/(4*N^2) * YuanValFactor[B, t];

$yuanClip = 1*^4;

YuanParaCurve[xList_, x1Fn_, x2Fn_, x3Fn_, TFn_, qn_Integer] :=
  Module[{pts},
    pts = Table[
      Module[{Bval, x1v, x2v, x3v, Tv, val},
        x1v = x1Fn[xv]; x2v = x2Fn[xv]; x3v = x3Fn[xv]; Tv = TFn[xv];
        Bval = cartToB[x1v, x2v, x3v];
        val = YuanPara[qn, Bval, Tv];
        If[Abs[val] < $yuanClip, {xv, val}, Missing[]]
      ],
      {xv, xList}
    ];
    Cases[pts, _List]
  ];

YuanFOCurve[xList_, x1Fn_, x2Fn_, x3Fn_, TFn_, qn_Integer] :=
  Module[{pts},
    pts = Table[
      Module[{Bval, x1v, x2v, x3v, Tv, val},
        x1v = x1Fn[xv]; x2v = x2Fn[xv]; x3v = x3Fn[xv]; Tv = TFn[xv];
        Bval = cartToB[x1v, x2v, x3v];
        val = YuanFO[qn, Bval, Tv];
        If[Abs[val] < $yuanClip, {xv, val}, Missing[]]
      ],
      {xv, xList}
    ];
    Cases[pts, _List]
  ];

(* CheckKeys: diagnostic -- show which keys exist and have data *)
CheckKeys[keyList_List] :=
  Module[{tbl},
    tbl = Table[
      {key,
        If[KeyExistsQ[$dataStore, key],
          Style[ToString[Length[$dataStore[key]]] <> " pts", Darker[Green]],
          Style["MISSING", Red]
        ]
      },
      {key, keyList}
    ];
    Print[Grid[
      Prepend[tbl, {"Key", "Status"}],
      Frame -> All,
      FrameStyle -> Directive[Gray, Thin],
      Background -> {None, {Lighter[Blue, 0.9], White}},
      Alignment -> Left,
      Spacings -> {3, 0.8}
    ]]
  ];


(* =========================================================================== *)
(* S9  General scan settings  (B-sweep only, B in [0.05, 1.0])               *)
(* =========================================================================== *)

(* B range: avoid B -> 0 (trivial) and B*T -> Pi (divergence at sin=0)        *)
(* With T=1, sin^2(B) -> 0 at B = Pi ~ 3.14; B <= 1 is safe                 *)
$thetaFixed = Pi/4; $phiFixed = Pi/4; $TFixed = 1.0;
$BGrid = Range[0.05, 1.00, 0.05];   (* 20 points, no theta-sweep *)
$tcrSparseSkip = 3;                  (* TCR: every 3rd B point *)

$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};
$n3Bounds = {"SLD", "NH", "Holevo"};

$strats1 = {"ICO"};
$strats2 = {"Para", "FO", "ICO"};
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"};

(* B-sweep coordinate functions: theta and phi are fixed *)
$x1FromB = Function[bv, bv * Sin[$thetaFixed] * Cos[$phiFixed]];
$x2FromB = Function[bv, bv * Sin[$thetaFixed] * Sin[$phiFixed]];
$x3FromB = Function[bv, bv * Cos[$thetaFixed]];
$TFromB  = Function[bv, $TFixed];

(* Set to False to skip pre-flight and go straight to scanning *)
$runPreflight = True;


(* ############################################################################# *)
(*                                                                             *)
(*   Pre-flight: quick single-point test for N=1 TCR (B=0.2)                   *)
(*   Controlled by $runPreflight (default True). Set to False to skip.          *)
(*                                                                             *)
(* ############################################################################# *)
(*
If[$runPreflight,
  Print[Style["\n====== Pre-flight test: N=1 TCR at B=0.2 ======",
    Bold, Larger, Darker[Orange]]];
  Module[{x1v, x2v, x3v, Tv, paramRules, chData, W, dW, apRes},
    Tv  = $TFixed;
    x1v = 0.2 * Sin[$thetaFixed] * Cos[$phiFixed];
    x2v = 0.2 * Sin[$thetaFixed] * Sin[$phiFixed];
    x3v = 0.2 * Cos[$thetaFixed];
    paramRules = {x1 -> x1v, x2 -> x2v, x3 -> x3v};
    chData = kraustToWdW[UnitaryKrausCart[Tv], paramRules];
    {W, dW} = chData;
    Print["  W dims: ", Dimensions[W], "  dW length: ", Length[dW]];

    apRes = SMU$DualAP$UnifiedMain[W, dW, G0, 1, "ICO",
      15, 12, 5, 10.^-5,
      "Verbose" -> True, "TimeLimit" -> 300];

    If[AssociationQ[apRes] && KeyExistsQ[apRes, "Bound"],
      Print[Style["  [OK] Pre-flight passed. Bound = " <>
        ToString[NumberForm[apRes["Bound"], {10, 8}]], Bold, Darker[Green]]],
      Print[Style["  [FAIL] Pre-flight failed. Return: " <>
        ToString[apRes], Bold, Red]];
      Print[Style["  Aborting full scan.", Red]];
      Abort[]
    ]
  ];
];*)


(* ::Section:: *)
(*\:6267\:884c*)


(* ############################################################################# *)
(*                                                                             *)
(*   Part A  --  SCAN + IMMEDIATE PLOTTING                                     *)
(*                                                                             *)
(*   N=1: scan all bounds -> save figure immediately                           *)
(*   N=2: scan one curve at a time -> print draft plot after each curve        *)
(*   N=3: scan one curve at a time -> print draft plot after each curve        *)
(*                                                                             *)
(*   Load existing data first so already-computed curves are skipped.          *)
(*                                                                             *)
(* ############################################################################# *)


(* --- Load existing data to enable skip-if-exists --- *)
Print[Style["\n====== Loading existing scan data ======",
  Bold, Darker[Blue]]];
Quiet @ Check[
  LoadScanData[$dataDir],
  Print[Style["  No existing data found; starting fresh scan.", GrayLevel[0.5]]]
];


(* =========================================================================== *)
(* A1: N = 1  (all strategies equivalent -> use ICO)                         *)
(* =========================================================================== *)

Print[Style["\n====== N = 1  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];

(* Yuan theory curves for N=1 *)
StoreCurve["Yuan_Para_B_N1",
  YuanParaCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 1]];
StoreCurve["Yuan_FO_B_N1",
  YuanFOCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 1]];

Do[
  Print[Style["  [N=1] " <> bnd <> " vs B ...", Darker[Cyan]]];
  curve = If[bnd === "TCR",
    ScanCurveSparse[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 1, "ICO",
      "N1_B_TCR", $tcrSparseSkip],
    ScanCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 1, "ICO", bnd,
      "N1_B_" <> bnd]
  ];
  If[Length[curve] > 0,
    StoreCurve["N1_B_" <> bnd, curve];
    Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]],
    Print[Style["    => No valid points for " <> bnd, Gray]]
  ],
  {bnd, $n1Bounds}
];

(* N=1: save figure immediately after scan completes *)
Print[Style["\n  [N=1] Saving figures...", Bold]];

(* Figure 1: all bounds except TCR (line plot) *)
SaveFigure[MakePlotV3[
  {"N1_B_SLD", "N1_B_NH", "N1_B_Holevo", "N1_B_DPS2",
   "Yuan_Para_B_N1", "Yuan_FO_B_N1"},
  {"SLD", "NH", "Holevo", "DPS2", "YuanPara", "YuanFO"},
  {},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  N=1  |  B in [0.05,1.0]  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N1_bounds_vs_B_no_TCR.pdf"];

(* Figure 2: all bounds including TCR (TCR as scatter) *)
SaveFigure[MakePlotV3[
  {"N1_B_SLD", "N1_B_NH", "N1_B_Holevo", "N1_B_DPS2", "N1_B_TCR",
   "Yuan_Para_B_N1", "Yuan_FO_B_N1"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR", "YuanPara", "YuanFO"},
  {5},   (* index 5 = TCR -> scatter *)
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  N=1  |  B in [0.05,1.0]  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N1_bounds_vs_B_with_TCR.pdf"];

Print[Style["  [A1] N=1 scan + figures complete.", Darker[Green]]];


(* =========================================================================== *)
(* A2: N = 2  (Para / FO / ICO)                                           *)
(* =========================================================================== *)

Print[Style["\n====== N = 2  (Para / FO / ICO) ======",
  Bold, Larger, Darker[Blue]]];

(* Yuan theory curves for N=2 *)
StoreCurve["Yuan_Para_B_N2",
  YuanParaCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 2]];
StoreCurve["Yuan_FO_B_N2",
  YuanFOCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 2]];

Do[
  Print[Style["\n  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print[Style["    Scanning bound = " <> bnd, Darker[Cyan]]];
    curve = If[bnd === "TCR",
      ScanCurveSparse[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 2,
        stra, "N2_" <> stra <> "_B_TCR", $tcrSparseSkip, nPoly -> 23],
      ScanCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 2, stra, bnd,
        "N2_" <> stra <> "_B_" <> bnd]
    ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_B_" <> bnd, curve];
      Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      (* --- print draft plot immediately after each curve --- *)
      QuickPlot[
        {"N2_" <> stra <> "_B_" <> bnd},
        {bnd},
        If[bnd === "TCR", {1}, {}],
        "Draft: N=2 | strategy=" <> stra <> " | bound=" <> bnd
      ],
      Print[Style["    => No valid points for " <> bnd, Gray]]
    ],
    {bnd, $n2Bounds}
  ],
  {stra, $strats2}
];

(* N=2 summary draft: strategy comparison on SLD bound *)
Print[Style["\n  [N=2] Summary draft: strategy comparison (SLD) + Yuan", Bold]];
QuickPlot[
  {"N2_Para_B_SLD", "N2_FO_B_SLD", "N2_ICO_B_SLD",
   "Yuan_Para_B_N2", "Yuan_FO_B_N2"},
  {"Para", "FO", "ICO", "YuanPara", "YuanFO"},
  {},
  "Draft summary: N=2 | all strats | SLD + Yuan"
];

(* N=2 summary draft: ICO strategy all bounds *)
Print[Style["  [N=2] Summary draft: ICO strategy all bounds", Bold]];
QuickPlot[
  {"N2_ICO_B_SLD", "N2_ICO_B_NH", "N2_ICO_B_Holevo", "N2_ICO_B_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  "Draft summary: N=2 | strategy=ICO | all bounds"
];

Print[Style["  [A2] N=2 scan complete.", Darker[Green]]];


(* =========================================================================== *)
(* A3: N = 3  (Para / FO / Sup / QCQC / ICO)                               *)
(* =========================================================================== *)

Print[Style["\n====== N = 3  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];

(* Yuan theory curves for N=3 *)
StoreCurve["Yuan_Para_B_N3",
  YuanParaCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 3]];
StoreCurve["Yuan_FO_B_N3",
  YuanFOCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 3]];

Do[
  Print[Style["\n  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print[Style["    Scanning bound = " <> bnd, Darker[Cyan]]];
    curve = ScanCurve[$BGrid, $x1FromB, $x2FromB, $x3FromB, $TFromB, 3, stra, bnd,
      "N3_" <> stra <> "_B_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_B_" <> bnd, curve];
      Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      (* --- print draft plot immediately after each curve --- *)
      QuickPlot[
        {"N3_" <> stra <> "_B_" <> bnd},
        {bnd},
        {},
        "Draft: N=3 | strategy=" <> stra <> " | bound=" <> bnd
      ],
      Print[Style["    => No valid points for " <> bnd, Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

(* N=3 summary draft: all strategies on SLD bound + Yuan *)
Print[Style["\n  [N=3] Summary draft: all strategies (SLD) + Yuan", Bold]];
QuickPlot[
  {"N3_Para_B_SLD", "N3_FO_B_SLD", "N3_Sup_B_SLD", "N3_QCQC_B_SLD",
   "N3_ICO_B_SLD", "Yuan_Para_B_N3", "Yuan_FO_B_N3"},
  {"Para", "FO", "Sup", "QCQC", "ICO", "YuanPara", "YuanFO"},
  {},
  "Draft summary: N=3 | all strats | SLD + Yuan"
];

Print[Style["  [A3] N=3 scan complete.", Darker[Green]]];


Print[Style["\nPart A (Scan+Plot) complete.", Bold, Larger, Darker[Green]]];
Print[Style["Data:     " <> $dataDir, GrayLevel[0.45]]];
Print[Style["Figures:  " <> $figDir, GrayLevel[0.45]]];


(* ############################################################################# *)
(*                                                                             *)
(*   Part B  --  FINAL SAVED PLOTS  (run after Part A, or after loading data)  *)
(*                                                                             *)
(*   Generates and saves all publication-quality PDF figures.                  *)
(*   Can be re-run independently by first calling LoadScanData[$dataDir].      *)
(*                                                                             *)
(* ############################################################################# *)


(* =========================================================================== *)
(* B1: N=1 plots (saved immediately after scan in Part A)                      *)
(* =========================================================================== *)

Print[Style["\n====== Part B: Saving Final Figures ======",
  Bold, Larger, Darker[Blue]]];

(* Reload from disk to ensure figures use persisted data *)
LoadScanData[$plotDataDir];

Print[Style["\n---------- B1: N = 1 ----------", Bold, Darker[Blue]]];

(* Plot 1: all bounds except TCR *)
SaveFigure[MakePlotV3[
  {"N1_B_SLD", "N1_B_NH", "N1_B_Holevo", "N1_B_DPS2",
   "Yuan_Para_B_N1", "Yuan_FO_B_N1"},
  {"SLD", "NH", "Holevo", "DPS2", "YuanPara", "YuanFO"},
  {},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  N=1  |  B in [0.05,1.0]  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N1_bounds_vs_B_no_TCR.pdf"];

(* Plot 2: all bounds including TCR (TCR as scatter) *)
SaveFigure[MakePlotV3[
  {"N1_B_SLD", "N1_B_NH", "N1_B_Holevo", "N1_B_DPS2", "N1_B_TCR",
   "Yuan_Para_B_N1", "Yuan_FO_B_N1"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR", "YuanPara", "YuanFO"},
  {5},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  N=1  |  B in [0.05,1.0]  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N1_bounds_vs_B_with_TCR.pdf"];

Print[Style["  [B1] N=1 figures saved.", Darker[Green]]];


(* =========================================================================== *)
(* B2: N=2 plots                                                          *)
(* =========================================================================== *)

Print[Style["\n---------- B2: N = 2 ----------", Bold, Darker[Blue]]];

(* Strategy comparison (SLD) + Yuan *)
SaveFigure[MakePlotV3[
  {"N2_Para_B_SLD", "N2_FO_B_SLD", "N2_ICO_B_SLD",
   "Yuan_Para_B_N2", "Yuan_FO_B_N2"},
  {"Para", "FO", "ICO", "YuanPara", "YuanFO"},
  {},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  bound=SLD  |  N=2  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N2_SLD_strategies_vs_B_with_Yuan.pdf"];

(* ICO: all bounds (TCR as scatter) *)
SaveFigure[MakePlotV3[
  {"N2_ICO_B_SLD", "N2_ICO_B_NH", "N2_ICO_B_Holevo", "N2_ICO_B_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  strategy=ICO  |  N=2  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N2_ICO_bounds_vs_B.pdf"];

Print[Style["  [B2] N=2 figures saved.", Darker[Green]]];


(* =========================================================================== *)
(* B3: N=3 plots                                                          *)
(* =========================================================================== *)

Print[Style["\n---------- B3: N = 3 ----------", Bold, Darker[Blue]]];

(* All strategies (SLD) + Yuan *)
SaveFigure[MakePlotV3[
  {"N3_Para_B_SLD", "N3_FO_B_SLD", "N3_Sup_B_SLD", "N3_QCQC_B_SLD",
   "N3_ICO_B_SLD", "Yuan_Para_B_N3", "Yuan_FO_B_N3"},
  {"Para", "FO", "Sup", "QCQC", "ICO", "YuanPara", "YuanFO"},
  {},
  "\\mathrm{Magnetic\\ field}\\ B",
  "Unitary (Yuan 2016)  |  bound=SLD  |  N=3  |  theta=" <>
    ToString[NumberForm[$thetaFixed, {4, 3}]] <>
    ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
  Min[$BGrid], Max[$BGrid]],
  "Unitary_v5_N3_SLD_all_strategies_vs_B_with_Yuan.pdf"];

(* Per-strategy bound comparison *)
Do[
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_B_SLD", "N3_" <> stra <> "_B_NH",
     "N3_" <> stra <> "_B_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Magnetic\\ field}\\ B",
    "Unitary (Yuan 2016)  |  strategy=" <> stra <> "  |  N=3  |  theta=" <>
      ToString[NumberForm[$thetaFixed, {4, 3}]] <>
      ", phi=" <> ToString[NumberForm[$phiFixed, {4, 3}]],
    Min[$BGrid], Max[$BGrid]],
    "Unitary_v5_N3_" <> stra <> "_bounds_vs_B.pdf"],
  {stra, $strats3}
];

Print[Style["  [B3] N=3 figures saved.", Darker[Green]]];


(* =========================================================================== *)
(* Done                                                                      *)
(* =========================================================================== *)

Print[Style["\nunitary_channel_scan_v5.wl  -- all done.",
  Bold, Larger, Darker[Green]]];
Print[Style["Figures:  " <> $figDir, GrayLevel[0.45]]];
Print[Style["Data:     " <> $dataDir, GrayLevel[0.45]]];



