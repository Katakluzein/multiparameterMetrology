(* ::Package:: *)

(* ::Section:: *)
(*\:51c6\:5907*)


(* =========================================================================== *)
(*  XRReset_channel_scan_v1.wl                                                 *)
(*  X-Rotation + Probabilistic Reset channel, multi-N parameter scan           *)
(*  Sweep: p-sweep  (theta fixed)  AND  theta-sweep  (p fixed)                *)
(*                                                                             *)
(*  Channel definition:                                                        *)
(*    E(rho) = p * U_theta rho U_theta^dag + (1-p) * |0><0|                  *)
(*                                                                             *)
(*  where U_theta = Exp[-i theta sigma_x / 2]                                 *)
(*       = {{Cos[theta/2], -I Sin[theta/2]}, {-I Sin[theta/2], Cos[theta/2]}} *)
(*                                                                             *)
(*  Kraus operators:                                                           *)
(*    K0 = Sqrt[1-p] * {{Cos[t/2], -I Sin[t/2]}, {0, 0}}                    *)
(*    K1 = Sqrt[1-p] * {{-I Sin[t/2], Cos[t/2]}, {0, 0}}                    *)
(*    K2 = Sqrt[p]   * {{Cos[t/2], -I Sin[t/2]}, {-I Sin[t/2], Cos[t/2]}}  *)
(*                                                                             *)
(*  Parameters to estimate: pp (reset probability 1-p) and tt (rotation       *)
(*  angle theta). Both parameters appear non-trivially; curves are NOT flat    *)
(*  vs either parameter.                                                        *)
(*                                                                             *)
(*  Bounds:    SLD, NH, Holevo, DPS2, TCR                                     *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                      *)
(*                                                                             *)
(*  Degeneracy rules (inherited from channel symmetry analysis):              *)
(*    N=1: 5 strategies equivalent -> use ICO only                            *)
(*    N=2: Sup/QCQC/ICO equivalent -> keep ICO; Para and FO distinct -> 3    *)
(*    N=3: 5 strategies all distinct                                           *)
(*    DPS2 computed for N=1 only (computationally expensive)                  *)
(*    TCR computed for N=1 and N=2; not for N=3                              *)
(*                                                                             *)
(*  Sweep modes:                                                               *)
(*    (A) p-sweep  : vary pp in $pGrid,  theta = $tFixed                     *)
(*    (B) theta-sweep : vary tt in $tGrid, p = $pFixed                       *)
(*                                                                             *)
(*  Usage (full run):  << "path/to/XRReset_channel_scan_v1.wl"              *)
(*  Usage (plot only): Set $plotDataDir, then evaluate the Plotting section. *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                         *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[XRReset Scan V1] MaTeX not available; using fallback labels.",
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

Print[Style["[XRReset Scan V1] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained)                             *)
(* =========================================================================== *)

ClearAll[kraustToWdW, XRResetKrausSymbolic, G0];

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

(* X-rotation + probabilistic reset channel Kraus operators              *)
(* Parameters:                                                            *)
(*   tt = rotation angle theta (rad)                                      *)
(*   pp = "keep" probability p  in [0,1]                                  *)
(*        (so reset probability = 1-pp)                                   *)
(*                                                                        *)
(* Channel: E(rho) = pp * U_tt rho U_tt^dag + (1-pp) * |0><0|           *)
(*                                                                        *)
(* Kraus verification:                                                    *)
(*   K0^dag K0 + K1^dag K1 = (1-pp) U_tt^dag (|0><0|+|1><1|) U_tt      *)
(*                         = (1-pp) I                                     *)
(*   K2^dag K2 = pp I                                                     *)
(*   Sum = I  [CPTP confirmed]                                            *)
(*                                                                        *)
(* Channel action:                                                         *)
(*   K0 rho K0^dag + K1 rho K1^dag                                       *)
(*     = (1-pp)|0><0| tr(U_tt rho U_tt^dag) = (1-pp)|0><0|              *)
(*   K2 rho K2^dag = pp U_tt rho U_tt^dag                                *)

XRResetKrausSymbolic := {
  Sqrt[1 - pp] * {{Cos[tt/2], -I*Sin[tt/2]}, {0,            0          }},
  Sqrt[1 - pp] * {{-I*Sin[tt/2], Cos[tt/2]}, {0,            0          }},
  Sqrt[pp]     * {{Cos[tt/2], -I*Sin[tt/2]}, {-I*Sin[tt/2], Cos[tt/2] }}
};

(* Weight matrix: identity (symmetric estimation of both parameters) *)
G0 = IdentityMatrix[2];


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


(* =========================================================================== *)
(* S3  Timeout-wrapped single-point computation (circuit-breaker = per-point) *)
(* =========================================================================== *)

$timeoutBound = 1200;   (* per-point SLD/NH/Holevo/DPS2 timeout (seconds) *)
$timeoutTCR   = 4000;   (* per-point TCR timeout (seconds) *)

ClearAll[ComputeBound, ComputeTCR];

(* --- SDP bounds (single point) --- *)
(* tVal = theta,  pVal = keep-probability p *)
ComputeBound[tVal_, pVal_, qn_Integer, strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res},
      chData = Quiet @ Check[
        kraustToWdW[XRResetKrausSymbolic, {tt -> tVal, pp -> pVal}],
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
ComputeTCR[tVal_, pVal_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val},
      chData = Quiet @ Check[
        kraustToWdW[XRResetKrausSymbolic, {tt -> tVal, pp -> pVal}],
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
(* S4  Scan loop (point-by-point, each point independently timed)            *)
(* =========================================================================== *)

Options[ScanCurve] = {nPoly -> 15, nIter -> 12, nRestarts -> 5};

(* xList  = list of scan-variable values (either p or theta)             *)
(* tFn[xv] -> theta at this point;  pFn[xv] -> keep-probability p       *)
(* dataKey: if provided, existing computed points are loaded and skipped  *)
ScanCurve[xList_, tFn_, pFn_, qn_Integer, strategy_String,
  bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, total = Length[xList], idx = 0,
    existingCurve, skipSet},

    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        skipSet = AssociationMap[True &, Round[existingCurve[[All, 1]], 10^-10]];
        results = existingCurve;
        Print[Style[
          "    [Skip] Found " <> ToString[Length[results]] <>
          " existing pts for " <> dataKey, Darker[Green]]],
        skipSet = <||>
      ],
      skipSet = <||>
    ];

    Do[
      idx++;
      If[Lookup[skipSet, Round[xv, 10^-10], False],
        Null,
        Print[Style[
          "  [" <> ToString[idx] <> "/" <> ToString[total] <> "]  "
          <> "N=" <> ToString[qn]
          <> "  strategy=" <> strategy
          <> "  bound=" <> bound
          <> "  x=" <> ToString[NumberForm[N[xv], {5, 3}]],
          Small, GrayLevel[0.45]]];
        val = If[bound === "TCR",
          ComputeTCR[tFn[xv], pFn[xv], qn, strategy,
            OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
          ComputeBound[tFn[xv], pFn[xv], qn, strategy, bound]
        ];
        If[MissingQ[val],
          Print[Style["    => " <> ToString[val], Orange]],
          AppendTo[results, {xv, val}]
        ]
      ],
      {xv, xList}
    ];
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
(* S5  Color / dash palette                                                   *)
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
(* S6  Label helpers                                                          *)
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
(* S7  Output directories, incremental data storage, and data loading         *)
(* =========================================================================== *)

$figDir  = FileNameJoin[{$packageRoot, "figures"}];
$dataDir = FileNameJoin[{$packageRoot, "scan_data_xrreset_v1"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "XRReset_scan_v1_data.wl";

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
(* S8  Curve merging (empty-list guard included)                              *)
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
(* S9  MakePlotV3  (reads from $dataStore)                                   *)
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
(* S9b QuickPlot: draft plot printed immediately after each curve             *)
(* =========================================================================== *)

QuickPlotP[dataKeys_List, labels_List, scatterIdx_List, subLabel_String] :=
  Module[{plt},
    plt = MakePlotV3[dataKeys, labels, scatterIdx,
      "\\mathrm{Keep\\ probability}\\ p",
      subLabel,
      Min[$pGrid], Max[$pGrid]];
    Print[Style["  [Draft-p] " <> subLabel, Bold, Darker[Cyan]]];
    Print[plt]
  ];

QuickPlotT[dataKeys_List, labels_List, scatterIdx_List, subLabel_String] :=
  Module[{plt},
    plt = MakePlotV3[dataKeys, labels, scatterIdx,
      "\\mathrm{Rotation\\ angle}\\ \\theta\\ (\\mathrm{rad})",
      subLabel,
      Min[$tGrid], Max[$tGrid]];
    Print[Style["  [Draft-theta] " <> subLabel, Bold, Darker[Cyan]]];
    Print[plt]
  ];


(* =========================================================================== *)
(* S9c PrintCurveDict: print curve data in key -> {{x,y}...} format          *)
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
(* S10 Diagnostic: report which keys are present / absent in $dataStore      *)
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
(* S11 General settings: grids and parameter wrappers for both sweep modes   *)
(* =========================================================================== *)

(* Fixed values for each single-parameter sweep *)
$tFixed = Pi/4;   (* Fixed rotation angle theta = pi/4 rad during p-sweep  *)
$pFixed = 0.2;    (* Fixed keep-probability p = 0.2 during theta-sweep      *)

(* p grid: keep-probability, [0,1] but avoid degenerate endpoints *)
$pGrid = Range[0.35, 0.95, 0.05];

(* theta grid: rotation angle in [0, pi] (avoid 0 and pi for numerics) *)
$tGrid = N @ Range[0.1, Pi - 0.1, 0.1];

$tcrSparseSkip = 3;

(* Bounds per N *)
$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};  (* N=1: all 5 bounds *)
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};           (* N=2: no DPS2 *)
$n3Bounds = {"SLD", "NH", "Holevo"};                   (* N=3: no TCR, no DPS2 *)

(* Strategies per N (with degeneracy applied) *)
$strats1 = {"ICO"};                                (* N=1: 5 strategies equivalent *)
$strats2 = {"Para", "FO", "ICO"};                 (* N=2: Sup/QCQC/ICO -> keep ICO *)
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"}; (* N=3: 5 strategies all distinct *)

(* --- Sweep A: p-sweep (theta fixed at $tFixed) --- *)
$tFromP = Function[pv, $tFixed];   (* theta = fixed during p-sweep *)
$pFromP = Function[pv, pv];        (* p = current scan variable *)

(* --- Sweep B: theta-sweep (p fixed at $pFixed) --- *)
$tFromT = Function[tv, tv];        (* theta = current scan variable *)
$pFromT = Function[tv, $pFixed];   (* p = fixed during theta-sweep *)


(* ::Section:: *)
(*\:8ba1\:7b97*)


(* ############################################################################# *)
(*                                                                               *)
(*   Scan section                                                                *)
(*   Sweep A: p-sweep  (theta = $tFixed)                                       *)
(*   Sweep B: theta-sweep (p = $pFixed)                                         *)
(*   Each curve is immediately written to disk on completion.                    *)
(*   Existing points are loaded first and skipped if already computed.           *)
(*   After each curve: print data dict + draft plot.                            *)
(*                                                                               *)
(* ############################################################################# *)


(* --- Load existing data to enable skip-if-exists --- *)
Print[Style["\n====== Loading existing scan data ======",
  Bold, Darker[Blue]]];
Quiet @ Check[
  LoadScanData[$dataDir],
  Print[Style["  No existing data found; starting fresh scan.", GrayLevel[0.5]]]
];


(* ************************************************************************** *)
(* S12  N = 1  [Sweep A: p-sweep,  theta = $tFixed]                         *)
(*             [Sweep B: theta-sweep, p = $pFixed]                           *)
(* ************************************************************************** *)

Print[Style["\n====== N = 1  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];


(* ---- N=1, Sweep A: p-sweep ---- *)
Print[Style["\n-- N=1, Sweep A: bounds vs p  (theta=" <>
  ToString[N[$tFixed, 4]] <> " rad) --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=1,p] " <> bnd <> " vs p ...", Darker[Cyan]]];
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
    QuickPlotP[
      {"N1_p_" <> bnd},
      {bnd},
      If[bnd === "TCR", {1}, {}],
      "N=1 | ICO | p-sweep | " <> bnd
    ],
    Print[Style["    => No valid points for " <> bnd, Gray]]
  ],
  {bnd, $n1Bounds}
];

(* ---- N=1, Sweep B: theta-sweep ---- *)
Print[Style["\n-- N=1, Sweep B: bounds vs theta  (p=" <>
  ToString[$pFixed] <> ") --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=1,t] " <> bnd <> " vs theta ...", Darker[Cyan]]];
  curve =
    If[bnd === "TCR",
      ScanCurveSparse[$tGrid, $tFromT, $pFromT, 1, "ICO",
        "N1_t_TCR", $tcrSparseSkip],
      ScanCurve[$tGrid, $tFromT, $pFromT, 1, "ICO", bnd, "N1_t_" <> bnd]
    ];
  If[Length[curve] > 0,
    StoreCurve["N1_t_" <> bnd, curve];
    Print[Style["    => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
    PrintCurveDict["N1_t_" <> bnd];
    QuickPlotT[
      {"N1_t_" <> bnd},
      {bnd},
      If[bnd === "TCR", {1}, {}],
      "N=1 | ICO | theta-sweep | " <> bnd
    ],
    Print[Style["    => No valid points for " <> bnd, Gray]]
  ],
  {bnd, $n1Bounds}
];

Print[Style["  [N=1] Scan done.", Darker[Green]]];


(* ************************************************************************** *)
(* S13  N = 2  [Sweep A: p-sweep,  theta = $tFixed]                         *)
(*             [Sweep B: theta-sweep, p = $pFixed]                           *)
(*         TCR computed; no DPS2                                             *)
(* ************************************************************************** *)

Print[Style["\n====== N = 2  (Para / FO / ICO) ======",
  Bold, Larger, Darker[Blue]]];


(* ---- N=2, Sweep A: p-sweep ---- *)
Print[Style["\n-- N=2, Sweep A: bounds vs p  (theta=" <>
  ToString[N[$tFixed, 4]] <> " rad) --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=2,p] Strategy = " <> stra, Bold, Darker[Cyan]]];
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
      QuickPlotP[
        {"N2_" <> stra <> "_p_" <> bnd},
        {bnd},
        If[bnd === "TCR", {1}, {}],
        "N=2 | " <> stra <> " | p-sweep | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, $n2Bounds}
  ],
  {stra, $strats2}
];

(* ---- N=2, Sweep B: theta-sweep ---- *)
Print[Style["\n-- N=2, Sweep B: bounds vs theta  (p=" <>
  ToString[$pFixed] <> ") --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=2,t] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve =
      If[bnd === "TCR",
        ScanCurveSparse[$tGrid, $tFromT, $pFromT, 2, stra,
          "N2_" <> stra <> "_t_TCR", $tcrSparseSkip],
        ScanCurve[$tGrid, $tFromT, $pFromT, 2, stra, bnd,
          "N2_" <> stra <> "_t_" <> bnd]
      ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_t_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N2_" <> stra <> "_t_" <> bnd];
      QuickPlotT[
        {"N2_" <> stra <> "_t_" <> bnd},
        {bnd},
        If[bnd === "TCR", {1}, {}],
        "N=2 | " <> stra <> " | theta-sweep | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, $n2Bounds}
  ],
  {stra, $strats2}
];

Print[Style["  [N=2] Scan done.", Darker[Green]]];


(* ************************************************************************** *)
(* S14  N = 3  [Sweep A: p-sweep,  theta = $tFixed]                         *)
(*             [Sweep B: theta-sweep, p = $pFixed]                           *)
(*         No TCR; no DPS2                                                   *)
(* ************************************************************************** *)

Print[Style["\n====== N = 3  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];


(* ---- N=3, Sweep A: p-sweep ---- *)
Print[Style["\n-- N=3, Sweep A: bounds vs p  (theta=" <>
  ToString[N[$tFixed, 4]] <> " rad) --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=3,p] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$pGrid, $tFromP, $pFromP, 3, stra, bnd,
      "N3_" <> stra <> "_p_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_p_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N3_" <> stra <> "_p_" <> bnd];
      QuickPlotP[
        {"N3_" <> stra <> "_p_" <> bnd},
        {bnd},
        {},
        "N=3 | " <> stra <> " | p-sweep | " <> bnd
      ],
      Print[Style["      (no valid points, skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

(* ---- N=3, Sweep B: theta-sweep ---- *)
Print[Style["\n-- N=3, Sweep B: bounds vs theta  (p=" <>
  ToString[$pFixed] <> ") --", Bold, Darker[Blue]]];
Do[
  Print[Style["  [N=3,t] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$tGrid, $tFromT, $pFromT, 3, stra, bnd,
      "N3_" <> stra <> "_t_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_t_" <> bnd, curve];
      Print[Style["      => " <> ToString[Length[curve]] <> " pts stored.", Darker[Green]]];
      PrintCurveDict["N3_" <> stra <> "_t_" <> bnd];
      QuickPlotT[
        {"N3_" <> stra <> "_t_" <> bnd},
        {bnd},
        {},
        "N=3 | " <> stra <> " | theta-sweep | " <> bnd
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
(*                                                                               *)
(*   Plotting section                                                            *)
(*   Data is loaded from $plotDataDir at the start of this section.             *)
(*   Two families of figures:                                                    *)
(*     (A) Sweep A figures: x-axis = p  (theta fixed)                          *)
(*     (B) Sweep B figures: x-axis = theta  (p fixed)                          *)
(*                                                                               *)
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


(* ========================================================================= *)
(* Helper: two x-label strings                                               *)
(* ========================================================================= *)

$xLabelP = "\\mathrm{Keep\\ probability}\\ p";
$xLabelT = "\\mathrm{Rotation\\ angle}\\ \\theta\\ (\\mathrm{rad})";


(* ************************************************************************** *)
(* S15  Plotting: N = 1                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 1 ----------", Bold, Darker[Blue]]];


(* -- N=1, Sweep A: bounds vs p -- *)
Print["[N=1] Sweep A: Generating plot vs p ..."];
CheckKeys[{"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2", "N1_p_TCR"}];
SaveFigure[MakePlotV3[
  {"N1_p_SLD", "N1_p_NH", "N1_p_Holevo", "N1_p_DPS2", "N1_p_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},   (* index 5 = TCR -> scatter *)
  $xLabelP,
  "XRReset  |  N=1  |  theta=" <> ToString[N[$tFixed, 4]] <> "  |  all strategies equivalent",
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N1_bounds_vs_p.pdf"];

(* -- N=1, Sweep B: bounds vs theta -- *)
Print["[N=1] Sweep B: Generating plot vs theta ..."];
CheckKeys[{"N1_t_SLD", "N1_t_NH", "N1_t_Holevo", "N1_t_DPS2", "N1_t_TCR"}];
SaveFigure[MakePlotV3[
  {"N1_t_SLD", "N1_t_NH", "N1_t_Holevo", "N1_t_DPS2", "N1_t_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},
  $xLabelT,
  "XRReset  |  N=1  |  p=" <> ToString[$pFixed] <> "  |  all strategies equivalent",
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N1_bounds_vs_theta.pdf"];

Print[Style["  [N=1] Plots done.", Darker[Green]]];


(* ************************************************************************** *)
(* S16  Plotting: N = 2                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 2 ----------", Bold, Darker[Blue]]];


(* -- N=2, Sweep A: p-sweep plots -- *)
Print["[N=2] Sweep A: Generating plots vs p ..."];
CheckKeys[{"N2_Para_p_SLD", "N2_FO_p_SLD",   "N2_ICO_p_SLD",
           "N2_Para_p_Holevo", "N2_FO_p_Holevo", "N2_ICO_p_Holevo",
           "N2_ICO_p_NH", "N2_ICO_p_TCR"}];

(* Plot A1: N=2 Sweep A, three strategies under SLD vs p *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_SLD", "N2_FO_p_SLD", "N2_ICO_p_SLD"},
  {"Para", "FO", "ICO"},
  {},
  $xLabelP,
  "XRReset  |  bound=SLD  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N2_SLD_strategies_vs_p.pdf"];

(* Plot A2: N=2 Sweep A, three strategies under Holevo vs p *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_Holevo", "N2_FO_p_Holevo", "N2_ICO_p_Holevo"},
  {"Para", "FO", "ICO"},
  {},
  $xLabelP,
  "XRReset  |  bound=Holevo  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N2_Holevo_strategies_vs_p.pdf"];

(* Plot A3: N=2 Sweep A, ICO strategy, all bounds vs p (with TCR) *)
SaveFigure[MakePlotV3[
  {"N2_ICO_p_SLD", "N2_ICO_p_NH", "N2_ICO_p_Holevo", "N2_ICO_p_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  $xLabelP,
  "XRReset  |  strategy=ICO  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N2_ICO_bounds_vs_p.pdf"];

$n2StratSubtitle = <|
  "Para" -> "Para",
  "FO"   -> "FO",
  "ICO"  -> "ICO (= Sup = QCQC)"
|>;

(* Group A4: fixed strategy, compare bounds (including TCR) vs p *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_" <> stra <> "_p_SLD",
     "N2_" <> stra <> "_p_NH",
     "N2_" <> stra <> "_p_Holevo",
     "N2_" <> stra <> "_p_TCR"},
    {"SLD", "NH", "Holevo", "TCR"},
    {4},
    $xLabelP,
    "XRReset  |  strategy=" <> $n2StratSubtitle[stra] <> "  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
    Min[$pGrid], Max[$pGrid]
  ], "XRReset_v1_N2_" <> stra <> "_bounds_vs_p.pdf"],
  {stra, {"Para", "FO", "ICO"}}
];

(* Group A5: fixed bound, compare strategies vs p *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_Para_p_" <> bnd,
     "N2_FO_p_"   <> bnd,
     "N2_ICO_p_"  <> bnd},
    {"Para", "FO", "ICO"},
    {},
    $xLabelP,
    "XRReset  |  bound=" <> bnd <> "  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
    Min[$pGrid], Max[$pGrid]
  ], "XRReset_v1_N2_" <> bnd <> "_strategies_vs_p.pdf"],
  {bnd, {"SLD", "NH", "Holevo"}}
];

(* TCR scatter, all strategies vs p *)
SaveFigure[MakePlotV3[
  {"N2_Para_p_TCR", "N2_FO_p_TCR", "N2_ICO_p_TCR"},
  {"Para", "FO", "ICO"},
  {1, 2, 3},
  $xLabelP,
  "XRReset  |  bound=TCR  |  N=2  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N2_TCR_strategies_vs_p.pdf"];


(* -- N=2, Sweep B: theta-sweep plots -- *)
Print["[N=2] Sweep B: Generating plots vs theta ..."];
CheckKeys[{"N2_Para_t_SLD", "N2_FO_t_SLD",   "N2_ICO_t_SLD",
           "N2_Para_t_Holevo", "N2_FO_t_Holevo", "N2_ICO_t_Holevo",
           "N2_ICO_t_NH", "N2_ICO_t_TCR"}];

(* Plot B1: N=2 Sweep B, three strategies under SLD vs theta *)
SaveFigure[MakePlotV3[
  {"N2_Para_t_SLD", "N2_FO_t_SLD", "N2_ICO_t_SLD"},
  {"Para", "FO", "ICO"},
  {},
  $xLabelT,
  "XRReset  |  bound=SLD  |  N=2  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N2_SLD_strategies_vs_theta.pdf"];

(* Plot B2: N=2 Sweep B, three strategies under Holevo vs theta *)
SaveFigure[MakePlotV3[
  {"N2_Para_t_Holevo", "N2_FO_t_Holevo", "N2_ICO_t_Holevo"},
  {"Para", "FO", "ICO"},
  {},
  $xLabelT,
  "XRReset  |  bound=Holevo  |  N=2  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N2_Holevo_strategies_vs_theta.pdf"];

(* Plot B3: N=2 Sweep B, ICO strategy, all bounds vs theta *)
SaveFigure[MakePlotV3[
  {"N2_ICO_t_SLD", "N2_ICO_t_NH", "N2_ICO_t_Holevo", "N2_ICO_t_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  $xLabelT,
  "XRReset  |  strategy=ICO  |  N=2  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N2_ICO_bounds_vs_theta.pdf"];

(* Group B4: fixed strategy, compare bounds vs theta *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_" <> stra <> "_t_SLD",
     "N2_" <> stra <> "_t_NH",
     "N2_" <> stra <> "_t_Holevo",
     "N2_" <> stra <> "_t_TCR"},
    {"SLD", "NH", "Holevo", "TCR"},
    {4},
    $xLabelT,
    "XRReset  |  strategy=" <> $n2StratSubtitle[stra] <> "  |  N=2  |  p=" <> ToString[$pFixed],
    Min[$tGrid], Max[$tGrid]
  ], "XRReset_v1_N2_" <> stra <> "_bounds_vs_theta.pdf"],
  {stra, {"Para", "FO", "ICO"}}
];

(* Group B5: fixed bound, compare strategies vs theta *)
Do[
  SaveFigure[MakePlotV3[
    {"N2_Para_t_" <> bnd,
     "N2_FO_t_"   <> bnd,
     "N2_ICO_t_"  <> bnd},
    {"Para", "FO", "ICO"},
    {},
    $xLabelT,
    "XRReset  |  bound=" <> bnd <> "  |  N=2  |  p=" <> ToString[$pFixed],
    Min[$tGrid], Max[$tGrid]
  ], "XRReset_v1_N2_" <> bnd <> "_strategies_vs_theta.pdf"],
  {bnd, {"SLD", "NH", "Holevo"}}
];

(* TCR scatter, all strategies vs theta *)
SaveFigure[MakePlotV3[
  {"N2_Para_t_TCR", "N2_FO_t_TCR", "N2_ICO_t_TCR"},
  {"Para", "FO", "ICO"},
  {1, 2, 3},
  $xLabelT,
  "XRReset  |  bound=TCR  |  N=2  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N2_TCR_strategies_vs_theta.pdf"];

Print[Style["  [N=2] All plots done.", Darker[Green]]];


(* ************************************************************************** *)
(* S17  Plotting: N = 3                                                       *)
(* ************************************************************************** *)

Print[Style["\n---------- Plotting: N = 3 ----------", Bold, Darker[Blue]]];


(* -- N=3, Sweep A: p-sweep plots -- *)
Print["[N=3] Sweep A: Generating plots vs p ..."];
CheckKeys[{
  "N3_Para_p_SLD", "N3_FO_p_SLD", "N3_Sup_p_SLD", "N3_QCQC_p_SLD", "N3_ICO_p_SLD",
  "N3_Para_p_Holevo", "N3_FO_p_Holevo", "N3_Sup_p_Holevo",
  "N3_QCQC_p_Holevo", "N3_ICO_p_Holevo"
}];

(* Plot A: N=3, Sweep A, all 5 strategies under SLD vs p *)
SaveFigure[MakePlotV3[
  {"N3_Para_p_SLD", "N3_FO_p_SLD", "N3_Sup_p_SLD",
   "N3_QCQC_p_SLD", "N3_ICO_p_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  $xLabelP,
  "XRReset  |  bound=SLD  |  N=3  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N3_SLD_all_strategies_vs_p.pdf"];

(* Plot B: N=3, Sweep A, all 5 strategies under Holevo vs p *)
SaveFigure[MakePlotV3[
  {"N3_Para_p_Holevo", "N3_FO_p_Holevo", "N3_Sup_p_Holevo",
   "N3_QCQC_p_Holevo", "N3_ICO_p_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  $xLabelP,
  "XRReset  |  bound=Holevo  |  N=3  |  theta=" <> ToString[N[$tFixed, 4]],
  Min[$pGrid], Max[$pGrid]
], "XRReset_v1_N3_Holevo_all_strategies_vs_p.pdf"];

(* N=3, Sweep A: fixed strategy, compare SLD / NH / Holevo vs p *)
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
    $xLabelP,
    "XRReset  |  strategy=" <> stra <> "  |  N=3  |  theta=" <> ToString[N[$tFixed, 4]],
    Min[$pGrid], Max[$pGrid]
  ], "XRReset_v1_N3_" <> stra <> "_bounds_vs_p.pdf"],
  {stra, $strats3}
];


(* -- N=3, Sweep B: theta-sweep plots -- *)
Print["[N=3] Sweep B: Generating plots vs theta ..."];
CheckKeys[{
  "N3_Para_t_SLD", "N3_FO_t_SLD", "N3_Sup_t_SLD", "N3_QCQC_t_SLD", "N3_ICO_t_SLD",
  "N3_Para_t_Holevo", "N3_FO_t_Holevo", "N3_Sup_t_Holevo",
  "N3_QCQC_t_Holevo", "N3_ICO_t_Holevo"
}];

(* Plot A: N=3, Sweep B, all 5 strategies under SLD vs theta *)
SaveFigure[MakePlotV3[
  {"N3_Para_t_SLD", "N3_FO_t_SLD", "N3_Sup_t_SLD",
   "N3_QCQC_t_SLD", "N3_ICO_t_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  $xLabelT,
  "XRReset  |  bound=SLD  |  N=3  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N3_SLD_all_strategies_vs_theta.pdf"];

(* Plot B: N=3, Sweep B, all 5 strategies under Holevo vs theta *)
SaveFigure[MakePlotV3[
  {"N3_Para_t_Holevo", "N3_FO_t_Holevo", "N3_Sup_t_Holevo",
   "N3_QCQC_t_Holevo", "N3_ICO_t_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  $xLabelT,
  "XRReset  |  bound=Holevo  |  N=3  |  p=" <> ToString[$pFixed],
  Min[$tGrid], Max[$tGrid]
], "XRReset_v1_N3_Holevo_all_strategies_vs_theta.pdf"];

(* N=3, Sweep B: fixed strategy, compare SLD / NH / Holevo vs theta *)
Do[
  CheckKeys[{"N3_" <> stra <> "_t_SLD",
             "N3_" <> stra <> "_t_NH",
             "N3_" <> stra <> "_t_Holevo"}];
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_t_SLD",
     "N3_" <> stra <> "_t_NH",
     "N3_" <> stra <> "_t_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    $xLabelT,
    "XRReset  |  strategy=" <> stra <> "  |  N=3  |  p=" <> ToString[$pFixed],
    Min[$tGrid], Max[$tGrid]
  ], "XRReset_v1_N3_" <> stra <> "_bounds_vs_theta.pdf"],
  {stra, $strats3}
];

Print[Style["  [N=3] All plots done.", Darker[Green]]];
