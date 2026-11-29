(* ::Package:: *)

(* ::Section::Closed:: *)
(*\:51c6\:5907*)


(* =========================================================================== *)
(*  AsymLeak_channel_scan_v1.wl                                                *)
(*  Asymmetric Leakage channel multi-N parameter scan (gam-sweep only)         *)
(*                                                                             *)
(*  Channel: AsymLeak(gam, del, phi) - 3-parameter asymmetric leakage        *)
(*  Only sweep gam (leakage rate). del and phi held fixed.                    *)
(*                                                                             *)
(*  Bounds: SLD, NH, Holevo, DPS2, TCR                                       *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                     *)
(*                                                                             *)
(*  Degeneracy rules:                                                          *)
(*    N=1: 5 strategies equivalent -> use ICO only                            *)
(*    N=2: Sup/QCQC/ICO equivalent -> keep ICO; Para and FO distinct -> 3     *)
(*    N=3: 5 strategies all distinct                                           *)
(*    DPS2 computed for N=1 only (computationally expensive)                   *)
(*    TCR computed for N=1 and N=2; not for N=3                               *)
(*                                                                             *)
(*  Usage (full run):  << "path/to/AsymLeak_channel_scan_v1.wl"              *)
(*  Usage (plot only): Set $plotDataDir, then evaluate the Plotting section.  *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[AsymLeak Scan V1] MaTeX not available; using fallback labels.",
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

Print[Style["[AsymLeak Scan V1] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained)                              *)
(* =========================================================================== *)

ClearAll[kraustToWdW, AsymLeakKrausSymbolic, G0];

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

(* Asymmetric Leakage channel Kraus operators *)
(* Parameters: gam = leakage rate, del = second leakage rate, phi = phase *)
AsymLeakKrausSymbolic := Module[{Uphi3U, K03U, K13U, K23U},
  Uphi3U = {{Exp[-I phi/2], 0}, {0, Exp[I phi/2]}};
  K03U = {{Sqrt[1 - del], 0}, {0, Sqrt[1 - gam]}} . Uphi3U;
  K13U = {{0, Sqrt[gam]}, {0, 0}} . Uphi3U;
  K23U = {{Sqrt[del], 0}, {0, 0}} . Uphi3U;
  {K03U, K13U, K23U}
];

(* G0 = IdentityMatrix[3] because tParams = 3 *)
G0 = IdentityMatrix[3];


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
ComputeBound[gamVal_, delVal_, phiVal_, qn_Integer, strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res},
      chData = Quiet @ Check[
        kraustToWdW[AsymLeakKrausSymbolic, {gam -> gamVal, del -> delVal, phi -> phiVal}],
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
ComputeTCR[gamVal_, delVal_, phiVal_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val},
      chData = Quiet @ Check[
        kraustToWdW[AsymLeakKrausSymbolic, {gam -> gamVal, del -> delVal, phi -> phiVal}],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      apRes = Quiet[
        SMU$DualAP$UnifiedMain[W, dW, G0, qn, strategy,
          nPoly, nIter, nRestarts, 10.^-5,
          "Verbose" -> False, "TimeLimit" -> ($timeoutTCR - 10)],
        {SemidefiniteOptimization::dinfeas,
         SemidefiniteOptimization::snum,
         SemidefiniteOptimization::maxit,
         SemidefiniteOptimization::nosol}];
      If[apRes === $Failed, Return[Missing["TCRFailed"]]];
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

ScanCurve[xList_, delFixed_, phiFixed_, qn_Integer, strategy_String,
  bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, total = Length[xList], idx = 0,
    existingCurve, skipSet},

    (* --- Look up existing data if dataKey is specified --- *)
    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        (* V1 FIX: Round x values to avoid Export/Import precision drift *)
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
        Null,
        Print[Style[
          "  [" <> ToString[idx] <> "/" <> ToString[total] <> "]  "
          <> "N=" <> ToString[qn]
          <> "  strategy=" <> strategy
          <> "  bound=" <> bound
          <> "  gam=" <> ToString[NumberForm[N[xv], {5, 3}]],
          Small, GrayLevel[0.45]]];
        val = If[bound === "TCR",
          ComputeTCR[xv, delFixed, phiFixed, qn, strategy,
            OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
          ComputeBound[xv, delFixed, phiFixed, qn, strategy, bound]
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

(* TCR sparse scan (take every nSkip-th point) *)
ScanCurveSparse[xList_, delFixed_, phiFixed_, qn_Integer, strategy_String,
  dataKey_ : None, nSkip_Integer : 3, opts : OptionsPattern[]] :=
  Module[{sparseList},
    sparseList = xList[[;; ;; nSkip]];
    ScanCurve[sparseList, delFixed, phiFixed, qn, strategy, "TCR", dataKey, opts]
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
$dataDir = FileNameJoin[{$packageRoot, "scan_data_asymleak_v1"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "AsymLeak_scan_v1_data.wl";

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

    (* Only Transpose when non-empty; no else-branch overwrite *)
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
      "\\gamma",   (* scan parameter label *)
      subLabel,
      Min[$gamGrid], Max[$gamGrid]];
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
(* S11 General settings (gam-sweep only)                                       *)
(* =========================================================================== *)

$delFixed = 0.15;   (* Fixed delta = 0.15 *)
$phiFixed = 0.70;   (* Fixed phi = 0.70 *)

(* gam grid: leakage rate, from 0.1 to 0.8 *)
$gamGrid = Range[0.1, 0.8, 0.02];

$tcrSparseSkip = 3;

(* Bounds per N *)
$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};  (* N=1: all 5 bounds *)
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};           (* N=2: no DPS2 *)
$n3Bounds = {"SLD", "NH", "Holevo"};                   (* N=3: no TCR, no DPS2 *)

(* Strategies per N (with degeneracy applied) *)
$strats1 = {"ICO"};                           (* N=1: 5 strategies equivalent *)
$strats2 = {"Para", "FO", "ICO"};             (* N=2: Sup/QCQC/ICO equivalent -> keep ICO *)
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"}; (* N=3: 5 strategies all distinct *)


(* ::Section:: *)
(*\:8ba1\:7b97*)


(* ############################################################################# *)
(*                                                                              *)
(*   Scan section (gam-sweep ONLY)                                              *)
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

Print["[N=1] Bounds vs gam (del = ", $delFixed, ", phi = ", $phiFixed, ") ..."];
Do[
  Print[Style["  [N=1] " <> bnd <> " vs gam ...", Darker[Cyan]]];
  curve =
    If[bnd === "TCR",
      ScanCurveSparse[$gamGrid, $delFixed, $phiFixed, 1, "ICO",
        "N1_gam_TCR", $tcrSparseSkip],
      ScanCurve[$gamGrid, $delFixed, $phiFixed, 1, "ICO", bnd, "N1_gam_" <> bnd]
    ];
  If[Length[curve] > 0,
    StoreCurve["N1_gam_" <> bnd, curve];
    Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
    PrintCurveDict["N1_gam_" <> bnd];
    QuickPlot[
      {"N1_gam_" <> bnd},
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
(* S13  N = 2  (Para / FO / ICO;  Sup~QCQC~ICO -> keep ICO only)            *)
(*         TCR computed; no DPS2                                              *)
(* ************************************************************************** *)

Print[Style["\n====== N = 2  (Para / FO / ICO) ======",
  Bold, Larger, Darker[Blue]]];

Print["[N=2] Scanning bounds vs gam (del = ", $delFixed, ", phi = ", $phiFixed, ") ..."];
Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve =
      If[bnd === "TCR",
        ScanCurveSparse[$gamGrid, $delFixed, $phiFixed, 2, stra,
          "N2_" <> stra <> "_gam_TCR", $tcrSparseSkip],
        ScanCurve[$gamGrid, $delFixed, $phiFixed, 2, stra, bnd,
          "N2_" <> stra <> "_gam_" <> bnd]
      ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_gam_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N2_" <> stra <> "_gam_" <> bnd];
      QuickPlot[
        {"N2_" <> stra <> "_gam_" <> bnd},
        {bnd},
        If[bnd === "TCR", {1}, {}],
        "N=2 | " <> stra <> " | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, $n2Bounds}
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

Print["[N=3] Scanning bounds vs gam (del = ", $delFixed, ", phi = ", $phiFixed, ") ..."];
Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$gamGrid, $delFixed, $phiFixed, 3, stra, bnd,
      "N3_" <> stra <> "_gam_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_gam_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N3_" <> stra <> "_gam_" <> bnd];
      QuickPlot[
        {"N3_" <> stra <> "_gam_" <> bnd},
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

Print["[N=1] Generating plot vs gam ..."];
CheckKeys[{"N1_gam_SLD", "N1_gam_NH", "N1_gam_Holevo", "N1_gam_DPS2", "N1_gam_TCR"}];
SaveFigure[MakePlotV3[
  {"N1_gam_SLD", "N1_gam_NH", "N1_gam_Holevo", "N1_gam_DPS2", "N1_gam_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},   (* index 5 = TCR -> scatter *)
  "\\gamma",
  "AsymLeak  |  N=1  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed] <> "  |  all strategies equivalent",
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N1_bounds_vs_gam.pdf"];
Print[Style["  [N=1] Plot vs gam done.", Darker[Green]]];


(* ************************************************************************** *)
(* S16  Plotting: N = 2                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 2 ----------", Bold, Darker[Blue]]];

Print["[N=2] Generating plots vs gam ..."];
CheckKeys[{"N2_Para_gam_SLD", "N2_FO_gam_SLD", "N2_ICO_gam_SLD",
           "N2_Para_gam_Holevo", "N2_FO_gam_Holevo", "N2_ICO_gam_Holevo",
           "N2_ICO_gam_NH", "N2_ICO_gam_TCR"}];

(* Plot A: N=2, three strategies under SLD vs gam *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_SLD", "N2_FO_gam_SLD", "N2_ICO_gam_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\gamma",
  "AsymLeak  |  bound=SLD  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N2_SLD_strategies_vs_gam.pdf"];

(* Plot B: N=2, three strategies under Holevo vs gam *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_Holevo", "N2_FO_gam_Holevo", "N2_ICO_gam_Holevo"},
  {"Para", "FO", "ICO"},
  {},
  "\\gamma",
  "AsymLeak  |  bound=Holevo  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N2_Holevo_strategies_vs_gam.pdf"];

(* Plot C: N=2, ICO strategy, all bounds vs gam (with TCR) *)
SaveFigure[MakePlotV3[
  {"N2_ICO_gam_SLD", "N2_ICO_gam_NH", "N2_ICO_gam_Holevo", "N2_ICO_gam_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},   (* index 4 = TCR -> scatter *)
  "\\gamma",
  "AsymLeak  |  strategy=ICO  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N2_ICO_bounds_vs_gam.pdf"];

(* Group 1: Fixed strategy -- compare SLD / NH / Holevo / TCR *)
$n2StratSubtitle = <|
  "Para" -> "Para",
  "FO"   -> "FO",
  "ICO"  -> "ICO (= Sup = QCQC)"
|>;

Do[
  SaveFigure[MakePlotV3[
    {"N2_" <> stra <> "_gam_SLD",
     "N2_" <> stra <> "_gam_NH",
     "N2_" <> stra <> "_gam_Holevo",
     "N2_" <> stra <> "_gam_TCR"},
    {"SLD", "NH", "Holevo", "TCR"},
    {4},   (* index 4 = TCR -> scatter *)
    "\\gamma",
    "AsymLeak  |  strategy=" <> $n2StratSubtitle[stra] <> "  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
    Min[$gamGrid], Max[$gamGrid]
  ], "AsymLeak_v1_N2_" <> stra <> "_bounds_vs_gam.pdf"],
  {stra, {"Para", "FO", "ICO"}}
];

(* Group 2: Fixed bound -- compare Para / FO / ICO strategies *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_Para_gam_" <> bnd,
     "N2_FO_gam_"   <> bnd,
     "N2_ICO_gam_"  <> bnd},
    {"Para", "FO", "ICO"},
    {},
    "\\gamma",
    "AsymLeak  |  bound=" <> bnd <> "  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
    Min[$gamGrid], Max[$gamGrid]
  ], "AsymLeak_v1_N2_" <> bnd <> "_strategies_vs_gam.pdf"],
  {bnd, {"SLD", "NH", "Holevo"}}
];

(* TCR scatter for all three strategies *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_TCR", "N2_FO_gam_TCR", "N2_ICO_gam_TCR"},
  {"Para", "FO", "ICO"},
  {1, 2, 3},   (* all scatter *)
  "\\gamma",
  "AsymLeak  |  bound=TCR  |  N=2  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N2_TCR_strategies_vs_gam.pdf"];

Print[Style["  [N=2] All plots done.", Darker[Green]]];


(* ************************************************************************** *)
(* S17  Plotting: N = 3                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 3 ----------", Bold, Darker[Blue]]];

Print["[N=3] Generating plots vs gam ..."];
CheckKeys[{
  "N3_Para_gam_SLD", "N3_FO_gam_SLD", "N3_Sup_gam_SLD", "N3_QCQC_gam_SLD", "N3_ICO_gam_SLD",
  "N3_Para_gam_Holevo", "N3_FO_gam_Holevo", "N3_Sup_gam_Holevo",
  "N3_QCQC_gam_Holevo", "N3_ICO_gam_Holevo"
}];

(* Plot A: N=3, all 5 strategies under SLD vs gam *)
SaveFigure[MakePlotV3[
  {"N3_Para_gam_SLD", "N3_FO_gam_SLD", "N3_Sup_gam_SLD",
   "N3_QCQC_gam_SLD", "N3_ICO_gam_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\gamma",
  "AsymLeak  |  bound=SLD  |  N=3  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N3_SLD_all_strategies_vs_gam.pdf"];

(* Plot B: N=3, all 5 strategies under Holevo vs gam *)
SaveFigure[MakePlotV3[
  {"N3_Para_gam_Holevo", "N3_FO_gam_Holevo", "N3_Sup_gam_Holevo",
   "N3_QCQC_gam_Holevo", "N3_ICO_gam_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\gamma",
  "AsymLeak  |  bound=Holevo  |  N=3  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
  Min[$gamGrid], Max[$gamGrid]
], "AsymLeak_v1_N3_Holevo_all_strategies_vs_gam.pdf"];

(* Plot C: N=3, each strategy, SLD / NH / Holevo comparison vs gam *)
Do[
  CheckKeys[{"N3_" <> stra <> "_gam_SLD",
             "N3_" <> stra <> "_gam_NH",
             "N3_" <> stra <> "_gam_Holevo"}];
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_gam_SLD",
     "N3_" <> stra <> "_gam_NH",
     "N3_" <> stra <> "_gam_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\gamma",
    "AsymLeak  |  strategy=" <> stra <> "  |  N=3  |  \\delta=" <> ToString[$delFixed] <> "  \\phi=" <> ToString[$phiFixed],
    Min[$gamGrid], Max[$gamGrid]
  ], "AsymLeak_v1_N3_" <> stra <> "_bounds_vs_gam.pdf"],
  {stra, $strats3}
];

Print[Style["  [N=3] All plots done.", Darker[Green]]];


(* ************************************************************************** *)
(* S18  Sanity-check table                                                    *)
(* ************************************************************************** *)

Print[Style["\n========== Sanity-check (gam=0.3, del=0.15, phi=0.7) ==========",
  Bold, Darker[Blue]]];

Do[
  Print[Style["\n--- N = " <> ToString[qn] <> " ---", Bold]];
  {Wchk, dWchk} = kraustToWdW[AsymLeakKrausSymbolic, {gam -> 0.3, del -> 0.15, phi -> 0.7}];
  strats = If[qn === 1, {"ICO"},
            If[qn === 2, {"Para", "FO", "ICO"},
                          {"Para", "FO", "Sup", "QCQC", "ICO"}]];
  bnds   = {"SLD", "NH", "Holevo"};
  tbl = Table[
    Module[{res = Quiet @ Check[
        SymmetricMetrologyUnifiedModule[Wchk, dWchk, qn, G0,
          stra, bnd, "Verbose" -> False],
        "Fail"]},
      If[NumericQ[res], NumberForm[Re[res], {8, 6}], Style["--", Red]]
    ],
    {stra, strats}, {bnd, bnds}
  ];
  Print[Grid[
    Prepend[
      MapThread[Prepend[Style[#2, Bold], #1] &, {tbl, strats}],
      Prepend[bnds, "Strategy \\ Bound"] /. s_String :>
        Style[s, Bold, Background -> Lighter[Blue, 0.85]]
    ],
    Frame      -> All,
    FrameStyle -> Directive[Gray, Thin],
    Background -> {None, {Lighter[Blue, 0.9], {White, Lighter[Gray, 0.93]}}},
    Alignment  -> Center,
    Spacings   -> {2, 1.2}
  ]],
  {qn, {1, 2, 3}}
];

Print[Style["\nAsymLeak_channel_scan_v1.wl  -- all done.",
  Bold, Larger, Darker[Green]]];
Print[Style["Figures:  " <> $figDir, GrayLevel[0.45]]];
Print[Style["Data:     " <> $plotDataDir, GrayLevel[0.45]]];
