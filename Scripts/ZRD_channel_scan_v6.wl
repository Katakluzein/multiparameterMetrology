(* ::Package:: *)

(* ::Section:: *)
(*\:51c6\:5907*)


(* =========================================================================== *)
(*  ZRD_channel_scan_v6.wl                                                    *)
(*  Z-Rotation + Depolarizing channel multi-N parameter scan (p-sweep only)    *)
(*                                                                             *)
(*  V6 changes vs V5:                                                          *)
(*    1. FIX: ComputeTCR now passes tol = 10.^-5 explicitly (was missing,      *)
(*       causing "Verbose"->False to match tol_ parameter)                     *)
(*    2. FIX: ComputeTCR uses Check[..., msgList] instead of Quiet@Check     *)
(*       (avoids capturing benign MOSEK warnings as failures)                   *)
(*    3. FIX: ComputeTCR adds AssociationQ guard before accessing "Bound" key  *)
(*    4. FIX: MakePlotV3 Transpose guard was overwriting valid data with      *)
(*       empty lists (If[>0, Transpose, {}] -> Transpose always discarded)     *)
(*    5. FIX: kraustToWdW now Hermitianizes both W and dW columns              *)
(*                                                                             *)
(*  Channel: Z-rotation then depolarizing. Curves are FLAT vs theta.           *)
(*  Only sweep p (depolarizing rate).                                          *)
(*                                                                             *)
(*  Bounds: SLD, NH, Holevo, DPS2, TCR                                        *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                      *)
(*                                                                             *)
(*  Degeneracy rules:                                                          *)
(*    N=1: 5 strategies equivalent -> use ICO only                            *)
(*    N=2: Sup/QCQC/ICO equivalent -> keep ICO; Para and FO distinct -> 3     *)
(*    N=3: 5 strategies all distinct                                           *)
(*    DPS2 computed for N=1 only (computationally expensive)                   *)
(*    TCR computed for N=1 and N=2; not for N=3                               *)
(*                                                                             *)
(*  Usage (full run):  << "path/to/ZRD_channel_scan_v6.wl"                   *)
(*  Usage (plot only): Set $plotDataDir, then evaluate the Plotting section.  *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[ZRD Scan V6] MaTeX not available; using fallback labels.",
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

Print[Style["[ZRD Scan V6] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained)                              *)
(* =========================================================================== *)

ClearAll[kraustToWdW, ZRDKrausSymbolic, G0];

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

(* Z-rotation + depolarizing channel Kraus operators *)
(* Parameters: tt = rotation angle Theta (rad), pp = depolarizing rate p in [0,1] *)
ZRDKrausSymbolic := {
  Sqrt[1 - 3*pp/4] * {{Exp[-I*tt/2], 0          }, {0,           Exp[I*tt/2]}},
  Sqrt[pp/4]       * {{0,            Exp[I*tt/2] }, {Exp[-I*tt/2], 0         }},
  Sqrt[pp/4]       * {{0,          -I*Exp[I*tt/2]}, {I*Exp[-I*tt/2], 0       }},
  Sqrt[pp/4]       * {{Exp[-I*tt/2], 0           }, {0,          -Exp[I*tt/2]}}
};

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

$timeoutBound = 1200;   (* per-point SLD/NH/Holevo/DPS2 timeout (seconds) *)
$timeoutTCR   = 4000;   (* per-point TCR timeout (seconds) *)

ClearAll[ComputeBound, ComputeTCR];

(* --- SDP bounds (single point, TimeConstrained wraps entire function body) --- *)
ComputeBound[tVal_, pVal_, qn_Integer, strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res},
      chData = Quiet @ Check[
        kraustToWdW[ZRDKrausSymbolic, {tt -> tVal, pp -> pVal}],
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

(* --- TCR bound (single point, TimeConstrained wraps entire function body) --- *)
(* V6 FIX: pass tol = 10.^-5 explicitly; use Check[msgList] not Quiet@Check; *)
(* add AssociationQ guard before accessing "Bound" key *)
ComputeTCR[tVal_, pVal_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val},
      chData = Quiet @ Check[
        kraustToWdW[ZRDKrausSymbolic, {tt -> tVal, pp -> pVal}],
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
(* S4  Scan loop (point-by-point, each point independently timed)             *)
(* =========================================================================== *)

Options[ScanCurve] = {nPoly -> 15, nIter -> 12, nRestarts -> 5};

(* tFn[xv] -> theta (fixed during p-sweep);  pFn[xv] -> depolarizing rate p *)
(* If dataKey is provided (not None), look up existing data in $dataStore *)
(* and skip points that already exist. Only missing points are computed. *)
ScanCurve[xList_, tFn_, pFn_, qn_Integer, strategy_String,
  bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, total = Length[xList], idx = 0,
    existingCurve, skipSet},

    (* --- Look up existing data if dataKey is specified --- *)
    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        (* V6 FIX: Round x values to avoid Export/Import precision drift *)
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
        Print[Style[
          "  [" <> ToString[idx] <> "/" <> ToString[total] <> "]  "
          <> "N=" <> ToString[qn]
          <> "  strategy=" <> strategy
          <> "  bound=" <> bound
          <> "  p=" <> ToString[NumberForm[N[xv], {5, 3}]],
          Small, GrayLevel[0.45]]];
        val = If[bound === "TCR",
          ComputeTCR[tFn[xv], pFn[xv], qn, strategy,
            OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
          ComputeBound[tFn[xv], pFn[xv], qn, strategy, bound]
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
ScanCurveSparse[xList_, tFn_, pFn_, qn_Integer, strategy_String,
  dataKey_ : None, nSkip_Integer : 3, opts : OptionsPattern[]] :=
  Module[{sparseList},
    sparseList = xList[[;; ;; nSkip]];
    ScanCurve[sparseList, tFn, pFn, qn, strategy, "TCR", dataKey, opts]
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

OneLabel[s_String] :=
  If[MemberQ[$stratSet, s], StrategyLabel[s], BoundLabel[s]];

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
$dataDir = FileNameJoin[{$packageRoot, "scan_data_zrd_v4"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "ZRD_scan_v4_data.wl";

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
        "[LoadScanData] ERROR: failed to import or result is not an Association.",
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
(* S8  Curve merging (empty-list guard included)                               *)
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


(* =========================================================================== *)
(* S9  MakePlotV3  (reads from $dataStore)                                    *)
(* =========================================================================== *)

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

    linePairs = Table[
      {dataKeys[[k]], labels[[k]]},
      {k, lineIdxList}
    ];
    validLinePairs = Select[linePairs,
      Function[pair,
        KeyExistsQ[$dataStore, pair[[1]]] &&
        ListQ[$dataStore[pair[[1]]]] &&
        Length[$dataStore[pair[[1]]]] > 0
      ]
    ];

    (* V6 FIX: only Transpose when non-empty; no else-branch overwrite *)
    validLineKeys = {}; validLineLabels = {};
    If[Length[validLinePairs] > 0,
      {validLineKeys, validLineLabels} = Transpose[validLinePairs]
    ];

    scatPairs = Table[
      {dataKeys[[k]], labels[[k]]},
      {k, scatterIdx}
    ];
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
        FrameLabel     -> {
          {yLbl, None},
          {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}
        },
        FrameTicks     -> Automatic,
        GridLines      -> Automatic,
        GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
        PlotRange      -> {{xMin, xMax}, All},
        ImageSize      -> {700, 450},
        Background     -> White
      ],
      Graphics[{},
        Frame          -> True,
        FrameStyle     -> Directive[Black, Thin],
        FrameLabel     -> {
          {yLbl, None},
          {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}
        },
        PlotRange      -> {{xMin, xMax}, {0, 1}},
        ImageSize      -> {700, 450},
        Background     -> White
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


(* =========================================================================== *)
(* S9b QuickPlot: draft plot printed immediately after each curve              *)
(* =========================================================================== *)

QuickPlot[dataKeys_List, labels_List, scatterIdx_List, subLabel_String] :=
  Module[{plt},
    plt = MakePlotV3[dataKeys, labels, scatterIdx,
      "\\mathrm{Depolarizing\\ rate}\\ p",
      subLabel,
      Min[$pGrid], Max[$pGrid]];
    Print[Style["  [Draft] " <> subLabel, Bold, Darker[Cyan]]];
    Print[plt]
  ];


(* =========================================================================== *)
(* S9c PrintCurveDict: print curve data in key -> {{x,y}...} format           *)
(* =========================================================================== *)

PrintCurveDict[tag_String] :=
  Module[{curve},
    If[!KeyExistsQ[$dataStore, tag],
      Print[Style["  [Dict] " <> tag <> " => MISSING", Orange]],
      curve = $dataStore[tag];
      If[!ListQ[curve] || Length[curve] === 0,
        Print[Style["  [Dict] " <> tag <> " => {} (empty)", Orange]],
        Print[Style["  [Dict] " <> tag <> " => " <>
          ToString[Length[curve]] <> " pts", GrayLevel[0.5]]];
        Print[tag <> " -> ", Map[
          Function[pt,
            "{" <> ToString[NumberForm[pt[[1]], {5, 3}]] <> ", " <>
            ToString[NumberForm[pt[[2]], {8, 6}]] <> "}"],
          curve]]
      ]
    ]
  ];


(* =========================================================================== *)
(* S10 Diagnostic: report which keys are present / absent in $dataStore       *)
(* =========================================================================== *)

CheckKeys[keyList_List] :=
  Module[{present, absent},
    present = Select[keyList, KeyExistsQ[$dataStore, #] &];
    absent  = Complement[keyList, present];
    If[Length[absent] > 0,
      Print[Style["  [WARN] Missing keys: " <> ToString[absent], Orange]],
      Print[Style["  [OK]  All keys present: " <> ToString[present],
        Darker[Green]]]
    ]
  ];


(* =========================================================================== *)
(* S11 General settings (p-sweep only, NO theta sweep)                        *)
(* =========================================================================== *)

$tFixed = 0.5;    (* Fixed rotation angle Theta = 0.5 rad *)
$pFixed = 0.3;    (* Default fixed depolarizing rate p = 0.3 *)

(* p grid: depolarizing rate, cap at 0.6 per user request *)
$pGrid = Range[0.05, 0.6, 0.02];

(* Parameter wrapper functions for p-sweep (Theta fixed) *)
$tFromP = Function[pv, $tFixed];   (* Theta = fixed *)
$pFromP = Function[pv, pv];        (* p = current scan variable *)

$tcrSparseSkip = 3;

(* Bounds per N *)
$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};  (* N=1: all 5 bounds *)
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};           (* N=2: no DPS2 *)
$n2BoundsNoTCR = DeleteCases[$n2Bounds, "TCR"];
$n3Bounds = {"SLD", "NH", "Holevo"};                   (* N=3: no TCR, no DPS2 *)

(* Strategies per N (with degeneracy applied) *)
$strats1 = {"ICO"};                           (* N=1: 5 strategies equivalent *)
$strats2 = {"Para", "FO", "Sup", "QCQC", "ICO"}; (* N=2: compute all non-TCR strategies explicitly *)
$strats2TCR = {"QCQC"};                       (* N=2: TCR is computed only for QCQC *)
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"}; (* N=3: 5 strategies all distinct *)


(* ::Section:: *)
(*\:8ba1\:7b97*)


(* ############################################################################# *)
(*                                                                              *)
(*   Scan section (p-sweep ONLY, no theta sweep)                               *)
(*   Each computed curve is immediately written to $dataDir/$scanDataFile.      *)
(*   Existing data is loaded first; already-computed curves are skipped.        *)
(*   After each curve: print data dict + draft plot.                           *)
(*                                                                              *)
(* ############################################################################# *)


(* --- Load existing data to enable skip-if-exists --- *)
Print[Style["\n====== Loading existing scan data ======",
  Bold, Darker[Blue]]];
Quiet @ Check[
  LoadScanData[$dataDir],
  Print[Style["  No existing data found; starting fresh scan.", GrayLevel[0.5]]]
];


(* ************************************************************************** *)
(* S12  N = 1  (all strategies equivalent -> use ICO; include DPS2 and TCR)  *)
(* ************************************************************************** *)

Print[Style["\n====== N = 1  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];

(* --- N=1, sweep p only --- *)
Print["[N=1] Bounds vs p (Theta = ", $tFixed, ") ..."];
Do[
  Print[Style["  [N=1] " <> bnd <> " vs p ...", Darker[Cyan]]];
  curve =
    If[bnd === "TCR",
      ScanCurveSparse[$pGrid, $tFromP, $pFromP, 1, "ICO",
        "N1_p_TCR", $tcrSparseSkip],
      ScanCurve[$pGrid, $tFromP, $pFromP, 1, "ICO", bnd, "N1_p_" <> bnd]
    ];
  If[Length[curve] > 0,
    StoreCurve["N1_p_" <> bnd, curve];
    Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
    PrintCurveDict["N1_p_" <> bnd];
    QuickPlot[
      {"N1_p_" <> bnd},
      {bnd},
      If[bnd === "TCR", {1}, {}],
      "N=1 | ICO | " <> bnd
    ],
    Print[Style["    => No valid points for " <> bnd, Gray]]
  ],
  {bnd, $n1Bounds}
];

Print[Style["  [N=1] Scan done.", Darker[Green]]];


(* ************************************************************************** *)
(* S13  N = 2  (all five strategies; TCR only for QCQC; no DPS2)             *)
(* ************************************************************************** *)

Print[Style["\n====== N = 2  (Para / FO / Sup / QCQC / ICO; TCR only QCQC) ======",
  Bold, Larger, Darker[Blue]]];

(* --- N=2, sweep p only --- *)
Print["[N=2] Scanning bounds vs p (Theta = ", $tFixed, ") ..."];
Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve =
      If[bnd === "TCR",
        ScanCurveSparse[$pGrid, $tFromP, $pFromP, 2, stra,
          "N2_" <> stra <> "_p_TCR", $tcrSparseSkip],
        ScanCurve[$pGrid, $tFromP, $pFromP, 2, stra, bnd,
          "N2_" <> stra <> "_p_" <> bnd]
      ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_p_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N2_" <> stra <> "_p_" <> bnd];
      QuickPlot[
        {"N2_" <> stra <> "_p_" <> bnd},
        {bnd},
        If[bnd === "TCR", {1}, {}],
        "N=2 | " <> stra <> " | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, If[MemberQ[$strats2TCR, stra], $n2Bounds, $n2BoundsNoTCR]}
  ],
  {stra, $strats2}
];

Print[Style["  [N=2] Scan done.", Darker[Green]]];


(* ************************************************************************** *)
(* S14  N = 3  (Para / FO / Sup / QCQC / ICO; 5 strategies all distinct)    *)
(*         No TCR; no DPS2                                                   *)
(* ************************************************************************** *)

Print[Style["\n====== N = 3  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];

(* --- N=3, sweep p only --- *)
Print["[N=3] Scanning bounds vs p (Theta = ", $tFixed, ") ..."];
Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$pGrid, $tFromP, $pFromP, 3, stra, bnd,
      "N3_" <> stra <> "_p_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_p_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N3_" <> stra <> "_p_" <> bnd];
      QuickPlot[
        {"N3_" <> stra <> "_p_" <> bnd},
        {bnd},
        {},
        "N=3 | " <> stra <> " | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

Print[Style["  [N=3] Scan done.", Darker[Green]]];


(* ::Section:: *)
(*\:753b\:56fe*)


(* ############################################################################# *)
(*                                                                              *)
(*   Plotting section                                                           *)
(*   Data is loaded from $plotDataDir (default = $dataDir) at the start        *)
(*   of this section via LoadScanData[].                                       *)
(*                                                                              *)
(* ############################################################################# *)

Print[Style["\n========== Loading data for plotting ==========",
  Bold, Darker[Blue]]];
Print[Style["  Source directory: " <> $plotDataDir, GrayLevel[0.4]]];

If[LoadScanData[$plotDataDir] === $Failed,
  Print[Style[
    "  [Plotting] ERROR: Could not load data from " <> $plotDataDir <>
    "\n  Plotting section aborted.  Check $plotDataDir and re-evaluate.",
    Red, Bold]];
  Abort[]
];

Print[Style["  Data loaded successfully. Generating figures ...", Darker[Green]]];


(* ************************************************************************** *)
(* S15  Plotting: N = 1                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 1 ----------", Bold, Darker[Blue]]];

Print["[N=1] Generating plot vs p ..."];
CheckKeys[{"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2", "N1_p_TCR"}];
SaveFigure[MakePlotV3[
  {"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2", "N1_p_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},   (* index 5 = TCR -> scatter *)
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  N=1  |  Theta=" <> ToString[$tFixed] <>    "  |  all strategies equivalent",
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N1_bounds_vs_p.pdf"];
Print[Style["  [N=1] Plot vs p done.", Darker[Green]]];


(* ************************************************************************** *)
(* S16  Plotting: N = 2                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 2 ----------", Bold, Darker[Blue]]];

Print["[N=2] Generating plots vs p ..."];
CheckKeys[{"N2_Para_p_SLD", "N2_FO_p_SLD", "N2_ICO_p_SLD",
           "N2_Para_p_Holevo", "N2_FO_p_Holevo", "N2_ICO_p_Holevo",
           "N2_QCQC_p_SLD", "N2_QCQC_p_NH", "N2_QCQC_p_Holevo",
           "N2_QCQC_p_TCR"}];

(* Plot A: N=2, three strategies under SLD vs p *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_SLD", "N2_FO_p_SLD", "N2_ICO_p_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=SLD  |  N=2  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N2_SLD_strategies_vs_p.pdf"];

(* Plot B: N=2, three strategies under Holevo vs p *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_Holevo", "N2_FO_p_Holevo", "N2_ICO_p_Holevo"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=Holevo  |  N=2  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N2_Holevo_strategies_vs_p.pdf"];

(* Plot C: N=2, QCQC strategy, all bounds vs p (with TCR) *)
SaveFigure[MakePlotV3[
  {"N2_QCQC_p_SLD", "N2_QCQC_p_NH", "N2_QCQC_p_Holevo", "N2_QCQC_p_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},   (* index 4 = TCR -> scatter *)
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  strategy=QCQC  |  N=2  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N2_QCQC_bounds_vs_p.pdf"];

(* Group 1: Fixed strategy -- compare SLD / NH / Holevo *)
$n2StratSubtitle = <|
  "Para" -> "Para",
  "FO"   -> "FO",
  "Sup"  -> "Sup",
  "QCQC" -> "QCQC",
  "ICO"  -> "ICO"
|>;

Do[
  SaveFigure[MakePlotV3[
    {"N2_" <> stra <> "_p_SLD",
     "N2_" <> stra <> "_p_NH",
     "N2_" <> stra <> "_p_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Depolarizing\\ rate}\\ p",
    "ZRD  |  strategy=" <> $n2StratSubtitle[stra] <> "  |  N=2  |  Theta=" <> ToString[$tFixed],
    Min[$pGrid], Max[$pGrid]
  ], "ZRD_v6_N2_" <> stra <> "_bounds_vs_p.pdf"],
  {stra, $strats2}
];

(* Group 2: Fixed bound -- compare Para / FO / ICO strategies *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_Para_p_" <> bnd,
     "N2_FO_p_"   <> bnd,
     "N2_ICO_p_"  <> bnd},
    {"Para", "FO", "ICO"},
    {},
    "\\mathrm{Depolarizing\\ rate}\\ p",
    "ZRD  |  bound=" <> bnd <> "  |  N=2  |  Theta=" <> ToString[$tFixed],
    Min[$pGrid], Max[$pGrid]
  ], "ZRD_v6_N2_" <> bnd <> "_strategies_vs_p.pdf"],
  {bnd, {"SLD", "NH", "Holevo"}}
];

(* QCQC TCR scatter only *)
SaveFigure[MakePlotV3[
  {"N2_QCQC_p_TCR"},
  {"QCQC"},
  {1},   (* QCQC TCR -> scatter only *)
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=TCR  |  N=2  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N2_QCQC_TCR_vs_p.pdf"];

Print[Style["  [N=2] All plots done.", Darker[Green]]];


(* ************************************************************************** *)
(* S17  Plotting: N = 3                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 3 ----------", Bold, Darker[Blue]]];

Print["[N=3] Generating plots vs p ..."];
CheckKeys[{
  "N3_Para_p_SLD", "N3_FO_p_SLD", "N3_Sup_p_SLD", "N3_QCQC_p_SLD", "N3_ICO_p_SLD",
  "N3_Para_p_NH",   "N3_FO_p_NH",  "N3_Sup_p_NH",  "N3_QCQC_p_NH",  "N3_ICO_p_NH",
  "N3_Para_p_Holevo", "N3_FO_p_Holevo", "N3_Sup_p_Holevo",
  "N3_QCQC_p_Holevo", "N3_ICO_p_Holevo"
}];

(* Plot A: N=3, all 5 strategies under SLD vs p *)
SaveFigure[MakePlotV3[
  {"N3_Para_p_SLD", "N3_FO_p_SLD", "N3_Sup_p_SLD",
   "N3_QCQC_p_SLD", "N3_ICO_p_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=SLD  |  N=3  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N3_SLD_all_strategies_vs_p.pdf"];

(* Plot B: N=3, all 5 strategies under Holevo vs p *)
SaveFigure[MakePlotV3[
  {"N3_Para_p_Holevo", "N3_FO_p_Holevo", "N3_Sup_p_Holevo",
   "N3_QCQC_p_Holevo", "N3_ICO_p_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=Holevo  |  N=3  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N3_Holevo_all_strategies_vs_p.pdf"];

(* Plot C: N=3, each strategy, SLD / NH / Holevo comparison vs p *)
Do[
  CheckKeys[{"N3_" <> stra <> "_p_SLD",
             "N3_" <> stra <> "_p_NH",
             "N3_" <> stra <> "_p_Holevo"}];
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_p_SLD",
     "N3_" <> stra <> "_p_NH",
     "N3_" <> stra <> "_p_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Depolarizing\\ rate}\\ p",
    "ZRD  |  strategy=" <> stra <> "  |  N=3  |  Theta=" <> ToString[$tFixed],
    Min[$pGrid], Max[$pGrid]
  ], "ZRD_v6_N3_" <> stra <> "_bounds_vs_p.pdf"],
  {stra, $strats3}
];

(* Plot D: N=3, all 5 strategies under NH vs p *)
CheckKeys[{"N3_Para_p_NH", "N3_FO_p_NH", "N3_Sup_p_NH", "N3_QCQC_p_NH", "N3_ICO_p_NH"}];
SaveFigure[MakePlotV3[
  {"N3_Para_p_NH", "N3_FO_p_NH", "N3_Sup_p_NH",
   "N3_QCQC_p_NH", "N3_ICO_p_NH"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Depolarizing\\ rate}\\ p",
  "ZRD  |  bound=NH  |  N=3  |  Theta=" <> ToString[$tFixed],
  Min[$pGrid], Max[$pGrid]
], "ZRD_v6_N3_NH_all_strategies_vs_p.pdf"];

(* Group: Fixed bound -- compare all 5 strategies *)
Do[
  CheckKeys[{"N3_Para_p_" <> bnd,
             "N3_FO_p_"   <> bnd,
             "N3_Sup_p_"  <> bnd,
             "N3_QCQC_p_" <> bnd,
             "N3_ICO_p_"  <> bnd}];
  SaveFigure[MakePlotV3[
    {"N3_Para_p_" <> bnd,
     "N3_FO_p_"   <> bnd,
     "N3_Sup_p_"  <> bnd,
     "N3_QCQC_p_" <> bnd,
     "N3_ICO_p_"  <> bnd},
    {"Para", "FO", "Sup", "QCQC", "ICO"},
    {},
    "\\mathrm{Depolarizing\\ rate}\\ p",
    "ZRD  |  bound=" <> bnd <> "  |  N=3  |  Theta=" <> ToString[$tFixed],
    Min[$pGrid], Max[$pGrid]
  ], "ZRD_v6_N3_" <> bnd <> "_all_strategies_vs_p.pdf"],
  {bnd, {"SLD", "NH", "Holevo"}}
];

Print[Style["  [N=3] All plots done.", Darker[Green]]];




