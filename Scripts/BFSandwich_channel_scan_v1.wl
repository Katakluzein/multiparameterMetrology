(* ::Package:: *)

(* =========================================================================== *)
(*  BFSandwich_channel_scan_v1.wl                                             *)
(*  Bit-Flip Sandwich channel -- p-sweep AND theta-sweep                       *)
(*                                                                             *)
(*  Channel: bit-flip noise -> Z-rotation -> bit-flip noise                   *)
(*    B0 = Sqrt[1-pp] * I,  B1 = Sqrt[pp] * sigma_x                        *)
(*    U  = exp(-i*theta/2 * sigma_z)                                        *)
(*    K00 = B0 . U . B0,  K01 = B0 . U . B1                               *)
(*    K10 = B1 . U . B0,  K11 = B1 . U . B1                               *)
(*                                                                             *)
(*  Parameters: pp (bit-flip rate, p in [0,1]), theta (Z-rotation angle)      *)
(*  G0 = IdentityMatrix[2]  (2 estimation parameters)                        *)
(*                                                                             *)
(*  Bounds: SLD, NH, Holevo, DPS2, TCR                                       *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                     *)
(*  Degeneracy: N=1->1 strat; N=2->{Para,FO,ICO}; N=3->5 strats            *)
(*  DPS2: N=1 only; TCR: N=1,N=2 only                                       *)
(*                                                                             *)
(*  Structure: S0-S9 (definitions) + Part A (scan) + Part B (patch)         *)
(*             + Part C (plotting)                                             *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[BFSandwich Scan V1] MaTeX not available; using fallback.",
        Orange, Bold]];
    ]
  ];
];

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\" <> StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];
If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
    Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

Print[Style["[BFSandwich Scan V1] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained)                              *)
(* =========================================================================== *)

ClearAll[kraustToWdW, BFKrausSymbolic, G0];

(* Hermitian-safe Choi matrix from Kraus operators *)
(* V1 FIX: force Hermitianize both W and dW to avoid floating-point drift *)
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

(* Bit-Flip Sandwich channel Kraus operators *)
(* Parameters: pp = bit-flip rate p, tt = rotation angle theta *)
BFKrausSymbolic := Module[{B0, B1, U, K00, K01, K10, K11},
  B0 = Sqrt[1 - pp] * IdentityMatrix[2];
  B1 = Sqrt[pp] * PauliMatrix[1];
  U  = MatrixExp[-I * tt / 2 * PauliMatrix[3]];
  K00 = B0 . U . B0;
  K01 = B0 . U . B1;
  K10 = B1 . U . B0;
  K11 = B1 . U . B1;
  {K00, K01, K10, K11}
];

G0 = IdentityMatrix[2];


(* =========================================================================== *)
(* S2  SafeTeX: MaTeX wrapper (auto fallback)                                  *)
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


(* =========================================================================== *)
(* S3  Timeout-wrapped single-point computation (circuit-breaker = per-point)  *)
(* =========================================================================== *)

$timeoutBound = 1200;
$timeoutTCR   = 4000;

ClearAll[ComputeBound, ComputeTCR];

(* --- SDP bounds (single point) --- *)
ComputeBound[pVal_, tVal_, qn_Integer, strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res},
      chData = Quiet @ Check[
        kraustToWdW[BFKrausSymbolic, {pp -> pVal, tt -> tVal}],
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

(* --- TCR bound (single point) --- *)
(* V1 FIX: pass tol = 10.^-5 explicitly; use Quiet[msgList] instead of Quiet@Check; *)
(* add AssociationQ guard before accessing "Bound" key *)
ComputeTCR[pVal_, tVal_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val},
      chData = Quiet @ Check[
        kraustToWdW[BFKrausSymbolic, {pp -> pVal, tt -> tVal}],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      (* Use Quiet instead of Check: Check would abort the whole call
         on any SemidefiniteOptimization message, killing valid results.
         Quiet only suppresses the message and lets the algorithm finish. *)
      apRes = Quiet[
        SMU$DualAP$UnifiedMain[W, dW, G0, qn, strategy,
          nPoly, nIter, nRestarts, 10.^-5,
          "Verbose" -> False, "TimeLimit" -> ($timeoutTCR - 10)],
        {SemidefiniteOptimization::dinfeas,
         SemidefiniteOptimization::snum,
         SemidefiniteOptimization::maxit,
         SemidefiniteOptimization::nosol}];
      If[apRes === $Failed, Return[Missing["TCRFailed"]]];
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
(* S4  Scan loop (point-by-point, each point independently timed)               *)
(* =========================================================================== *)

Options[ScanCurve] = {nPoly -> 15, nIter -> 12, nRestarts -> 5};

(* pFn[xv] -> bit-flip rate p;  tFn[xv] -> rotation angle theta *)
(* If dataKey is provided (not None), look up existing data in $dataStore *)
(* and skip points that already exist. Only missing points are computed. *)
ScanCurve[xList_, pFn_, tFn_, qn_Integer, strategy_String,
  bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, total = Length[xList], idx = 0,
    existingCurve, skipSet},

    (* --- Look up existing data if dataKey is specified --- *)
    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        (* Round x values to avoid Export/Import precision drift *)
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
        val = If[bound === "TCR",
          ComputeTCR[pFn[xv], tFn[xv], qn, strategy,
            OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
          ComputeBound[pFn[xv], tFn[xv], qn, strategy, bound]
        ];
        If[MissingQ[val],
          Print[Style["    => " <> ToString[val], Orange]],
          AppendTo[results, {xv, val}];
          If[bound === "TCR" && dataKey =!= None,
            StoreCurve[dataKey, SortBy[results, First]]
          ]
        ]
      ],
      {xv, xList}
    ];
    (* Sort by x value to ensure order *)
    If[Length[results] > 0, SortBy[results, First], results]
  ];

(* TCR sparse scan (take every nSkip-th point) *)
ScanCurveSparse[xList_, pFn_, tFn_, qn_Integer, strategy_String,
  dataKey_ : None, nSkip_Integer : 3, opts : OptionsPattern[]] :=
  Module[{sparseList},
    sparseList = xList[[;; ;; nSkip]];
    ScanCurve[sparseList, pFn, tFn, qn, strategy, "TCR", dataKey, opts]
  ];


(* =========================================================================== *)
(* S5  Color / dash palette                                                    *)
(* =========================================================================== *)

$ColorTable = <|
  "SLD"   -> RGBColor[0.12, 0.47, 0.71],
  "NH"    -> RGBColor[0.84, 0.15, 0.16],
  "Holevo"-> RGBColor[0.17, 0.63, 0.17],
  "TCR"   -> RGBColor[0.10, 0.10, 0.10],
  "DPS2"  -> RGBColor[0.90, 0.60, 0.00],
  "Para"  -> RGBColor[0.12, 0.47, 0.71],
  "FO"    -> RGBColor[0.89, 0.47, 0.16],
  "Sup"   -> RGBColor[0.55, 0.28, 0.68],
  "QCQC"  -> RGBColor[0.20, 0.60, 0.60],
  "ICO"   -> RGBColor[0.84, 0.15, 0.16]
|>;

$DashTable = <|
  "SLD"   -> Solid,
  "NH"    -> Dashed,
  "Holevo"-> DotDashed,
  "TCR"   -> Dotted,
  "DPS2"  -> Dashed,
  "Para"  -> Solid,
  "FO"    -> Dashed,
  "Sup"   -> Dotted,
  "QCQC"  -> DotDashed,
  "ICO"   -> Dotted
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
(* S6  Label helpers                                                           *)
(* =========================================================================== *)

BoundLabel["SLD"]    := SafeTeX["\\mathrm{SLD}"];
BoundLabel["NH"]     := SafeTeX["\\mathrm{NH}"];
BoundLabel["Holevo"] := SafeTeX["\\mathrm{HN}"];
BoundLabel["TCR"]    := SafeTeX["\\mathrm{TCR}"];
BoundLabel["DPS2"]   := SafeTeX["\\mathrm{DPS2}"];
BoundLabel[s_String] := Style[s, 12];

StrategyLabel["Para"] := SafeTeX["\\mathrm{Para}"];
StrategyLabel["FO"]   := SafeTeX["\\mathrm{FO}"];
StrategyLabel["Sup"]  := SafeTeX["\\mathrm{Sup}"];
StrategyLabel["QCQC"] := SafeTeX["\\mathrm{QCQC}"];
StrategyLabel["ICO"]  := SafeTeX["\\mathrm{ICO}"];
StrategyLabel[s_String] := Style[s, 12];

$stratSet = {"Para", "FO", "Sup", "QCQC", "ICO"};

(* Produce a display expression for one legend entry *)
OneLabel[s_String] :=
  If[MemberQ[$stratSet, s], StrategyLabel[s], BoundLabel[s]];

(* Merged label for a group of identical curves *)
MergedLabel[{l1_}] := OneLabel[l1];
MergedLabel[labels_List] :=
  SafeTeX[StringJoin[Riffle[
    Map[If[MemberQ[$stratSet, #],
      "\\mathrm{" <> # <> "}", "\\mathrm{" <> # <> "}"] &,
      labels],
    "/"]]];


(* =========================================================================== *)
(* S7  Output directories, incremental data storage, and data loading          *)
(* =========================================================================== *)

$figDir  = FileNameJoin[{$packageRoot, "figures"}];
$dataDir = FileNameJoin[{$packageRoot, "scan_data_bfsandwich_v1"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "BFSandwich_scan_v1_data.wl";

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
        "; object not saved.", Orange]]
    ]
  ];


(* =========================================================================== *)
(* S8  Curve merging + MakePlotV3 + CheckKeys                                  *)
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
    (* V1 FIX: only Transpose when non-empty; no else-branch overwrite *)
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

    plotDataLines  = $dataStore /@ (groups[[All, "keys"]][[All, 1]]);
    plotStyleLines = LineStyle  /@ (groups[[All, "style"]]);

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
        Placed[Column[legendItems, Spacings -> 0.5],
          {Right, Bottom}]],
      finalGfx
    ]
  ];

(* Diagnostic: report which keys are present / absent *)
(* V1 FIX: upgraded to Grid table format (shows point counts) *)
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
(* S9  General scan settings                                                    *)
(* =========================================================================== *)

$pFixed = 0.3;      (* Fixed bit-flip rate for theta-sweep *)
$thetaFixed = 1.0;  (* Fixed rotation angle for p-sweep *)

$pGrid     = Range[0.05, 0.6, 0.02];  (* p sweep grid *)
$thetaGrid = Range[0.1, 3.0, 0.1];   (* theta sweep grid *)

$tcrSparseSkip = 3;

(* Bounds per N *)
$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};
$n2BoundsNoTCR = DeleteCases[$n2Bounds, "TCR"];
$n3Bounds = {"SLD", "NH", "Holevo"};

(* Strategies per N (with degeneracy applied) *)
$strats1 = {"ICO"};
$strats2 = {"Para", "FO", "Sup", "QCQC", "ICO"};
$strats2TCR = {"QCQC"};
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"};

(* p-sweep: theta fixed *)
$pFromP       = Function[pv, pv];
$thetaFromP   = Function[pv, $thetaFixed];

(* theta-sweep: p fixed *)
$pFromTheta    = Function[tv, $pFixed];
$thetaFromTheta = Function[tv, tv];


(* ############################################################################# *)
(*                                                                             *)
(*   Part A  --  SCAN SECTION (can run independently after S0-S9)              *)
(*                                                                             *)
(*   Evaluating Sections S0-S9 + Part A performs the full parameter scan      *)
(*   and saves results incrementally to disk via StoreCurve[].                *)
(*                                                                             *)
(* ############################################################################# *)


(* --- Load existing data to enable skip-if-exists --- *)
Print[Style["\n====== Loading existing scan data ======",
  Bold, Darker[Blue]]];
Quiet @ Check[
  LoadScanData[$dataDir],
  Print[Style["  No existing data found; starting fresh scan.", GrayLevel[0.5]]]
];


(* ----- A1: N=1 (all strategies equivalent -> use ICO) ----- *)

Print[Style["\n====== N = 1  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];

(* N=1 p-sweep *)
Print["[N=1] Bounds vs p (theta = ", $thetaFixed, ") ..."];
Do[
  Print[Style["  [N=1] " <> bnd <> " vs p ...", Darker[Cyan]]];
  curve = If[bnd === "TCR",
    ScanCurveSparse[$pGrid, $pFromP, $thetaFromP, 1, "ICO",
      "N1_p_TCR", $tcrSparseSkip],
    ScanCurve[$pGrid, $pFromP, $thetaFromP, 1, "ICO", bnd, "N1_p_" <> bnd]
  ];
  If[Length[curve] > 0,
    StoreCurve["N1_p_" <> bnd, curve],
    Print[Style["      (no valid for " <> bnd <> ")", Gray]]
  ],
  {bnd, $n1Bounds}
];

(* N=1 theta-sweep *)
Print["[N=1] Bounds vs theta (p = ", $pFixed, ") ..."];
Do[
  Print[Style["  [N=1] " <> bnd <> " vs theta ...", Darker[Cyan]]];
  curve = If[bnd === "TCR",
    ScanCurveSparse[$thetaGrid, $pFromTheta, $thetaFromTheta, 1,
      "ICO", "N1_theta_TCR", $tcrSparseSkip],
    ScanCurve[$thetaGrid, $pFromTheta, $thetaFromTheta, 1, "ICO", bnd,
      "N1_theta_" <> bnd]
  ];
  If[Length[curve] > 0,
    StoreCurve["N1_theta_" <> bnd, curve],
    Print[Style["      (no valid for " <> bnd <> ")", Gray]]
  ],
  {bnd, $n1Bounds}
];

Print[Style["  [N=1] Scan complete.", Darker[Green]]];


(* ----- A2: N=2 (all five strategies; TCR only for QCQC) ----- *)

Print[Style["\n====== N = 2  (Para / FO / Sup / QCQC / ICO; TCR only QCQC) ======",
  Bold, Larger, Darker[Blue]]];

(* N=2 p-sweep *)
Print["[N=2] Scanning vs p (theta = ", $thetaFixed, ") ..."];
Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = If[bnd === "TCR",
      ScanCurveSparse[$pGrid, $pFromP, $thetaFromP, 2, stra,
        "N2_" <> stra <> "_p_TCR", $tcrSparseSkip],
      ScanCurve[$pGrid, $pFromP, $thetaFromP, 2, stra, bnd,
        "N2_" <> stra <> "_p_" <> bnd]
    ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_p_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, If[MemberQ[$strats2TCR, stra], $n2Bounds, $n2BoundsNoTCR]}
  ],
  {stra, $strats2}
];

(* N=2 theta-sweep *)
Print["[N=2] Scanning vs theta (p = ", $pFixed, ") ..."];
Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = If[bnd === "TCR",
      ScanCurveSparse[$thetaGrid, $pFromTheta, $thetaFromTheta, 2,
        stra, "N2_" <> stra <> "_theta_TCR", $tcrSparseSkip],
      ScanCurve[$thetaGrid, $pFromTheta, $thetaFromTheta, 2, stra, bnd,
        "N2_" <> stra <> "_theta_" <> bnd]
    ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_theta_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, If[MemberQ[$strats2TCR, stra], $n2Bounds, $n2BoundsNoTCR]}
  ],
  {stra, $strats2}
];

Print[Style["  [N=2] Scan complete.", Darker[Green]]];


(* ----- A3: N=3 (Para / FO / Sup / QCQC / ICO) ----- *)

Print[Style["\n====== N = 3  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];

(* N=3 p-sweep *)
Print["[N=3] Scanning vs p (theta = ", $thetaFixed, ") ..."];
Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$pGrid, $pFromP, $thetaFromP, 3, stra, bnd,
      "N3_" <> stra <> "_p_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_p_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

(* N=3 theta-sweep *)
Print["[N=3] Scanning vs theta (p = ", $pFixed, ") ..."];
Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$thetaGrid, $pFromTheta, $thetaFromTheta, 3, stra, bnd,
      "N3_" <> stra <> "_theta_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_theta_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

Print[Style["  [N=3] Scan complete.", Darker[Green]]];

Print[Style["\nPart A (Scan Section) complete.", Bold, Larger, Darker[Green]]];
Print[Style["Data directory: " <> $dataDir, GrayLevel[0.45]]];


(* ############################################################################# *)
(*                                                                             *)
(*   Part B  --  PATCH MISSING POINTS (can run independently after S0-S9)      *)
(*                                                                             *)
(*   Loads existing scan data, identifies missing TCR sparse points,           *)
(*   computes them, and merges into the stored data.                           *)
(*                                                                             *)
(* ############################################################################# *)

Print[Style["\n====== Part B: Patch Missing Points ======",
  Bold, Larger, Darker[Blue]]];

LoadScanData[$dataDir];

(* Define patch targets: {key, strategy, xList, pFn, tFn, qn} *)
$patchTargets = Join[
  (* N=1 TCR patches *)
  Table[
    {"N1_" <> sweep <> "_TCR", "ICO",
      If[sweep === "p", $pGrid, $thetaGrid],
      If[sweep === "p", $pFromP, $pFromTheta],
      If[sweep === "p", $thetaFromP, $thetaFromTheta],
      1},
    {sweep, {"p", "theta"}}
  ],
  (* N=2 TCR patches *)
  Flatten[Table[
    Table[
      {"N2_" <> stra <> "_" <> sweep <> "_TCR", stra,
        If[sweep === "p", $pGrid, $thetaGrid],
        If[sweep === "p", $pFromP, $pFromTheta],
        If[sweep === "p", $thetaFromP, $thetaFromTheta],
        2},
      {stra, $strats2TCR}
    ],
    {sweep, {"p", "theta"}}
  ], 1]
];

patchCount = 0;
Do[
  Module[{tag, stra, xList, pFn, tFn, qn,
      sparseXVals, existingXVals, missingXVals, newPts, merged},
    {tag, stra, xList, pFn, tFn, qn} = tgt;
    (* Generate the sparse grid of x-values *)
    sparseXVals = xList[[;; ;; $tcrSparseSkip]];
    (* Find which x-values are already present in existing data *)
    existingXVals = If[KeyExistsQ[$dataStore, tag],
      $dataStore[tag][[All, 1]],
      {}
    ];
    missingXVals = Select[sparseXVals,
      !MemberQ[Round[existingXVals, 10^-10], Round[#, 10^-10]] &];
    If[Length[missingXVals] > 0,
      Print[Style["  [Patch] " <> tag <> ": " <>
        ToString[Length[missingXVals]] <> " missing points", Darker[Cyan]]];
      newPts = ScanCurve[missingXVals, pFn, tFn, qn, stra, "TCR"];
      If[Length[newPts] > 0,
        merged = Join[$dataStore[tag], newPts];
        merged = DeleteDuplicatesBy[merged, First];
        merged = SortBy[merged, First];
        StoreCurve[tag, merged];
        patchCount += Length[newPts];
        Print[Style["      Added " <> ToString[Length[newPts]] <> " points.", Darker[Green]]],
        Print[Style["      No new valid points computed.", Gray]]
      ]
    ]
  ],
  {tgt, $patchTargets}
];

If[patchCount === 0,
  Print[Style["  [Patch] No missing points found. All TCR data is complete.",
    Darker[Green]]],
  Print[Style["  [Patch] Total " <> ToString[patchCount] <> " points added.",
    Darker[Green]]]
];

Print[Style["\nPart B (Patch Section) complete.", Bold, Larger, Darker[Green]]];


(* ############################################################################# *)
(*                                                                             *)
(*   Part C  --  PLOTTING SECTION (can run independently after S0-S9)          *)
(*                                                                             *)
(*   Loads scan data from $plotDataDir and generates all figures.              *)
(*   Override $plotDataDir before evaluating to use a different dataset.        *)
(*                                                                             *)
(* ############################################################################# *)

Print[Style["\n====== Part C: Plotting Section ======",
  Bold, Larger, Darker[Blue]]];

(* Load data from disk *)
LoadScanData[$plotDataDir];


(* ----- C1: N=1 plots ----- *)

(* N=1 p-sweep: all bounds (no Yuan theory for BFSandwich) *)
SaveFigure[MakePlotV3[
  {"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2"},
  {"SLD", "NH", "Holevo", "DPS2"},
  {},
  "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
  "BFSandwich  |  N=1  |  " <> ToString[StringTemplate["theta=`1`"][$thetaFixed]],
  Min[$pGrid], Max[$pGrid]],
  "BFSandwich_v1_N1_bounds_vs_p.pdf"];

(* N=1 p-sweep: with TCR scatter *)
SaveFigure[MakePlotV3[
  {"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2", "N1_p_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},
  "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
  "BFSandwich  |  N=1  |  " <> ToString[StringTemplate["theta=`1`"][$thetaFixed]],
  Min[$pGrid], Max[$pGrid]],
  "BFSandwich_v1_N1_bounds_vs_p_with_TCR.pdf"];

(* N=1 theta-sweep: all bounds *)
SaveFigure[MakePlotV3[
  {"N1_theta_SLD", "N1_theta_NH", "N1_theta_Holevo", "N1_theta_DPS2"},
  {"SLD", "NH", "Holevo", "DPS2"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "BFSandwich  |  N=1  |  " <> ToString[StringTemplate["p=`1`"][$pFixed]],
  Min[$thetaGrid], Max[$thetaGrid]],
  "BFSandwich_v1_N1_bounds_vs_theta.pdf"];

(* N=1 theta-sweep: with TCR scatter *)
SaveFigure[MakePlotV3[
  {"N1_theta_SLD", "N1_theta_NH", "N1_theta_Holevo", "N1_theta_DPS2",
   "N1_theta_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "BFSandwich  |  N=1  |  " <> ToString[StringTemplate["p=`1`"][$pFixed]],
  Min[$thetaGrid], Max[$thetaGrid]],
  "BFSandwich_v1_N1_bounds_vs_theta_with_TCR.pdf"];

Print[Style["  [C1] N=1 plots done.", Darker[Green]]];


(* ----- C2: N=2 plots ----- *)

(* N=2 p-sweep: strategy comparison (SLD bound) *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_SLD", "N2_FO_p_SLD", "N2_ICO_p_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
  "BFSandwich  |  bound=SLD  |  N=2  |  " <>
    ToString[StringTemplate["theta=`1`"][$thetaFixed]],
  Min[$pGrid], Max[$pGrid]],
  "BFSandwich_v1_N2_SLD_strategies_vs_p.pdf"];

(* N=2 p-sweep: QCQC bounds (including TCR scatter) *)
SaveFigure[MakePlotV3[
  {"N2_QCQC_p_SLD", "N2_QCQC_p_NH", "N2_QCQC_p_Holevo", "N2_QCQC_p_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
  "BFSandwich  |  strategy=QCQC  |  N=2  |  " <>
    ToString[StringTemplate["theta=`1`"][$thetaFixed]],
  Min[$pGrid], Max[$pGrid]],
  "BFSandwich_v1_N2_QCQC_bounds_vs_p.pdf"];

(* N=2 theta-sweep: strategy comparison (SLD bound) *)
SaveFigure[MakePlotV3[
  {"N2_Para_theta_SLD", "N2_FO_theta_SLD", "N2_ICO_theta_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "BFSandwich  |  bound=SLD  |  N=2  |  " <>
    ToString[StringTemplate["p=`1`"][$pFixed]],
  Min[$thetaGrid], Max[$thetaGrid]],
  "BFSandwich_v1_N2_SLD_strategies_vs_theta.pdf"];

(* N=2 theta-sweep: QCQC bounds (including TCR scatter) *)
SaveFigure[MakePlotV3[
  {"N2_QCQC_theta_SLD", "N2_QCQC_theta_NH", "N2_QCQC_theta_Holevo",
   "N2_QCQC_theta_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "BFSandwich  |  strategy=QCQC  |  N=2  |  " <>
    ToString[StringTemplate["p=`1`"][$pFixed]],
  Min[$thetaGrid], Max[$thetaGrid]],
  "BFSandwich_v1_N2_QCQC_bounds_vs_theta.pdf"];

Print[Style["  [C2] N=2 plots done.", Darker[Green]]];


(* ----- C3: N=3 plots ----- *)

(* N=3 p-sweep: all strategies (SLD) *)
SaveFigure[MakePlotV3[
  {"N3_Para_p_SLD", "N3_FO_p_SLD", "N3_Sup_p_SLD", "N3_QCQC_p_SLD",
   "N3_ICO_p_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
  "BFSandwich  |  bound=SLD  |  N=3  |  " <>
    ToString[StringTemplate["theta=`1`"][$thetaFixed]],
  Min[$pGrid], Max[$pGrid]],
  "BFSandwich_v1_N3_SLD_all_strategies_vs_p.pdf"];

(* N=3 p-sweep: per-strategy bounds *)
Do[
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_p_SLD", "N3_" <> stra <> "_p_NH",
     "N3_" <> stra <> "_p_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Bit\\text{-}flip\\ rate}\\ p",
    "BFSandwich  |  strategy=" <> stra <> "  |  N=3  |  " <>
      ToString[StringTemplate["theta=`1`"][$thetaFixed]],
    Min[$pGrid], Max[$pGrid]],
    "BFSandwich_v1_N3_" <> stra <> "_bounds_vs_p.pdf"],
  {stra, $strats3}
];

(* N=3 theta-sweep: all strategies (SLD) *)
SaveFigure[MakePlotV3[
  {"N3_Para_theta_SLD", "N3_FO_theta_SLD", "N3_Sup_theta_SLD",
   "N3_QCQC_theta_SLD", "N3_ICO_theta_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "BFSandwich  |  bound=SLD  |  N=3  |  " <>
    ToString[StringTemplate["p=`1`"][$pFixed]],
  Min[$thetaGrid], Max[$thetaGrid]],
  "BFSandwich_v1_N3_SLD_all_strategies_vs_theta.pdf"];

(* N=3 theta-sweep: per-strategy bounds *)
Do[
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_theta_SLD", "N3_" <> stra <> "_theta_NH",
     "N3_" <> stra <> "_theta_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Rotation\\ angle}\\ \\theta",
    "BFSandwich  |  strategy=" <> stra <> "  |  N=3  |  " <>
      ToString[StringTemplate["p=`1`"][$pFixed]],
    Min[$thetaGrid], Max[$thetaGrid]],
    "BFSandwich_v1_N3_" <> stra <> "_bounds_vs_theta.pdf"],
  {stra, $strats3}
];

Print[Style["  [C3] N=3 plots done.", Darker[Green]]];


(*(* ----- C4: Sanity-check table ----- *)

Print[Style["\n========== Sanity-check (p=0.3, theta=1.0) ==========",
  Bold, Darker[Blue]]];

Module[{pTest = 0.3, tTest = 1.0,
    Wchk, dWchk, strats, bnds, tbl},
  {Wchk, dWchk} = kraustToWdW[BFKrausSymbolic, {pp -> pTest, tt -> tTest}];
  Do[
    Print[Style["\n  N = " <> ToString[qn], Bold]];
    strats = If[qn === 1, {"ICO"},
      If[qn === 2, {"Para", "FO", "ICO"},
        {"Para", "FO", "Sup", "QCQC", "ICO"}]];
    bnds = {"SLD", "NH", "Holevo"};
    tbl = Table[
      Module[{r = Quiet @ Check[
          SymmetricMetrologyUnifiedModule[Wchk, dWchk, qn, G0, stra, bnd,
            "Verbose" -> False], "Fail"]},
        If[NumericQ[r], NumberForm[Re[r], {8, 5}], Style["--", Red]]
      ],
      {stra, strats}, {bnd, bnds}
    ];
    Print[Grid[
      Prepend[MapThread[Prepend[Style[#2, Bold], #1] &, {tbl, strats}],
        Prepend[bnds, "Strategy \\ Bound"] /. s_String :>
          Style[s, Bold, Background -> Lighter[Blue, 0.85]]],
      Frame -> All, FrameStyle -> Directive[Gray, Thin],
      Background -> {None, {Lighter[Blue, 0.9], {White, Lighter[Gray, 0.93]}}},
      Alignment -> Center, Spacings -> {2, 1.2}
    ]],
    {qn, {1, 2, 3}}
  ]
];*)


(* ----- Done ----- *)

Print[Style["\nBFSandwich_channel_scan_v1.wl  -- all done.", Bold, Larger, Darker[Green]]];
Print[Style["Figures:  " <> $figDir, GrayLevel[0.45]]];
Print[Style["Data:     " <> $dataDir, GrayLevel[0.45]]];

