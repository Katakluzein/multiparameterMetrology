(* ::Package:: *)

(* =========================================================================== *)
(*  rotated_amplitude_damping_scan_v1.wl                                        *)
(*  Rotated Amplitude Damping channel multi-N parameter scan                    *)
(*  V1.1: added Verbose scan output, th-sweep, N=2 nPoly=23, gam from 0.3     *)
(*                                                                             *)
(*  Channel: V = rotation by (th, ph); then amplitude damping with rate gam  *)
(*  Kraus operators:                                                           *)
(*    K0 = V . {{Sqrt[1-gam],0},{0,1}} . V^\[Dagger]                                *)
(*    K1 = V . {{0,Sqrt[gam]},{0,0}} . V^\[Dagger]                                    *)
(*  3 parameters: gam, th, ph  -> G0 = I[3]                                 *)
(*                                                                             *)
(*  Sweep modes:                                                               *)
(*    gam-sweep: scan gam in [0.3, 0.95], fix th=0.8, ph=1.2                 *)
(*    th-sweep:  scan th  in [0.05, 3.05], fix gam=0.5, ph=1.2              *)
(*                                                                             *)
(*  Bounds: SLD, NH, Holevo, DPS2, TCR                                       *)
(*  Strategies: Para, FO, Sup, QCQC, ICO                                     *)
(*  Degeneracy rules:                                                          *)
(*    N=1: 5 strategies equivalent -> use ICO only                            *)
(*    N=2: Sup/QCQC/ICO equivalent -> keep ICO; Para and FO distinct -> 3     *)
(*    N=3: 5 strategies all distinct                                           *)
(*    DPS2 computed for N=1 only (computationally expensive)                   *)
(*    TCR computed for N=1 and N=2; not for N=3                               *)
(*                                                                             *)
(*  TCR is computed via dual method (SMU$DualAP$UnifiedMain),                  *)
(*  NOT via primal (FindBestTCRBUnified).                                      *)
(*                                                                             *)
(*  Usage:  << "path/to/rotated_amplitude_damping_scan_v1.wl"                *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load MaTeX and multiparameterMetrology package                          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[RAD Scan V1] MaTeX not available; using fallback.",
        Orange, Bold]];
    ];
  ];
];

$packageRoot = "C:\\Users\\wei wenjie\\Documents\\BaiduSyncdisk\\mathematica\\\:53f0\:5f0f\:ff1a\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";
If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
    Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

Print[Style["[RAD Scan V1] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel utility functions (self-contained)                                *)
(* =========================================================================== *)

ClearAll[kraustToWdW, RADKrausSymbolic, G0];

(* Symbolic Kraus operators for Rotated Amplitude Damping channel *)
(* Parameters: gam, th, ph (treated as symbols, substituted at runtime) *)
RADKrausSymbolic := {
  Module[{V},
    V = {{Cos[th/2], -Exp[-I ph] Sin[th/2]}, {Exp[I ph] Sin[th/2], Cos[th/2]}};
    V . {{Sqrt[1 - gam], 0}, {0, 1}} . ConjugateTranspose[V]
  ],
  Module[{V},
    V = {{Cos[th/2], -Exp[-I ph] Sin[th/2]}, {Exp[I ph] Sin[th/2], Cos[th/2]}};
    V . {{0, Sqrt[gam]}, {0, 0}} . ConjugateTranspose[V]
  ]
};

(* Convert symbolic Kraus operators to W and dW *)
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

(* G0 = I[3] for this 3-parameter channel *)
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

(* Bound labels *)
BoundLabel["SLD"]    := SafeTeX["\\mathrm{SLD}"];
BoundLabel["NH"]     := SafeTeX["\\mathrm{NH}"];
BoundLabel["Holevo"] := SafeTeX["\\mathrm{HN}"];
BoundLabel["TCR"]    := SafeTeX["\\mathrm{TCR}"];
BoundLabel["DPS2"]   := SafeTeX["\\mathrm{DPS2}"];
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

MergedLabel[{l1_}] := OneLabel[l1];
MergedLabel[labels_List] :=
  SafeTeX[StringJoin[Riffle[
    Map[If[MemberQ[$stratSet, #], "\\mathrm{" <> # <> "}",
      "\\mathrm{" <> # <> "}"] &,
      labels],
    "/"]]];


(* =========================================================================== *)
(* S3  Timeout-wrapped single-point computation (circuit-breaker = per-point)  *)
(* =========================================================================== *)

$timeoutBound = 1200;   (* per-point SLD/NH/Holevo/DPS2 timeout (seconds) *)
$timeoutTCR   = 4000;   (* per-point TCR timeout (seconds) *)

ClearAll[ComputeBound, ComputeTCR];

(* SDP bounds (single point, TimeConstrained wraps entire function body) *)
ComputeBound[gamVal_, thVal_, phVal_, qn_Integer,
  strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res, paramRules},
      paramRules = {gam -> gamVal, th -> thVal, ph -> phVal};
      chData = Quiet @ Check[
        kraustToWdW[RADKrausSymbolic, paramRules],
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

(* TCR bound via DUAL method (NOT primal) *)
(* Uses SMU$DualAP$UnifiedMain from multiparameterMetrology package *)
ComputeTCR[gamVal_, thVal_, phVal_, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=
  TimeConstrained[
    Module[{chData, W, dW, apRes, val, paramRules},
      paramRules = {gam -> gamVal, th -> thVal, ph -> phVal};
      chData = Quiet @ Check[
        kraustToWdW[RADKrausSymbolic, paramRules],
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

(* xList = parameter values; gFn[xv]->gam; tFn[xv]->th; pFn[xv]->ph *)
(* If dataKey is provided (not None), look up existing data in $dataStore *)
(* and skip points that already exist. Only missing points are computed. *)
ScanCurve[xList_, gFn_, tFn_, pFn_, qn_Integer,
  strategy_String, bound_String, dataKey_ : None, opts : OptionsPattern[]] :=
  Module[{results = {}, val, totalPts = Length[xList],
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

    Do[
      Module[{idx = i},
        If[Lookup[skipSet, Round[i, 10^-10], False],
          (* Point already exists, skip silently *)
          Null,
          val = If[bound === "TCR",
            ComputeTCR[gFn[idx], tFn[idx], pFn[idx], qn, strategy,
              OptionValue[nPoly], OptionValue[nIter], OptionValue[nRestarts]],
            ComputeBound[gFn[idx], tFn[idx], pFn[idx], qn, strategy, bound]
          ];
          If[MissingQ[val],
            Print["      [" <> ToString[i] <> "/" <> ToString[totalPts] <>
              "]  N=" <> ToString[qn] <> "  " <> strategy <> "  " <> bound <>
              "  gam=" <> ToString[gFn[idx]] <> "  th=" <> ToString[tFn[idx]] <>
              "  ph=" <> ToString[pFn[idx]] <> "  -> MISSING"],
            AppendTo[results, {i, val}];
            Print["      [" <> ToString[i] <> "/" <> ToString[totalPts] <>
              "]  N=" <> ToString[qn] <> "  " <> strategy <> "  " <> bound <>
              "  gam=" <> ToString[gFn[idx]] <> "  th=" <> ToString[tFn[idx]] <>
              "  ph=" <> ToString[pFn[idx]] <> "  -> " <> ToString[NumberForm[val, {8, 6}]]]
          ]
        ]
      ],
      {i, xList}
    ];
    (* Sort by x value to ensure order *)
    If[Length[results] > 0, SortBy[results, First], results]
  ];

(* TCR sparse scan (take every nSkip-th point) *)
ScanCurveSparse[xList_, gFn_, tFn_, pFn_, qn_Integer,
  strategy_String, dataKey_ : None, nSkip_Integer : 3, opts : OptionsPattern[]] :=
  Module[{sparseList},
    sparseList = xList[[;; ;; nSkip]];
    ScanCurve[sparseList, gFn, tFn, pFn, qn, strategy, "TCR", dataKey, opts]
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
(* S6  Output directories, incremental data storage, and data loading          *)
(* =========================================================================== *)

$figDir  = FileNameJoin[{$packageRoot, "figures"}];
$dataDir = FileNameJoin[{$packageRoot, "scan_data_rad_v2"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "rad_scan_v2_data.wl";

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
(* S7  Curve merging                                                          *)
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
(* S8  MakePlotV3                                                           *)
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

    linePairs = Table[{dataKeys[[k]], labels[[k]]}, {k, lineIdxList}];
    validLinePairs = Select[linePairs,
      Function[pair,
        KeyExistsQ[$dataStore, pair[[1]]] &&
        ListQ[$dataStore[pair[[1]]]] &&
        Length[$dataStore[pair[[1]]]] > 0
      ]
    ];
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
        Placed[Column[legendItems, Spacings -> 0.5], {Right, Bottom}]],
      finalGfx
    ]
  ];


(* =========================================================================== *)
(* S9  Diagnostic: report which keys are present / absent in $dataStore       *)
(* =========================================================================== *)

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
(* S10 General settings                                                        *)
(* =========================================================================== *)

$thFixed = 0.8;   (* Fixed rotation angle theta = 0.8 rad (from your example) *)
$phFixed = 1.2;   (* Fixed rotation phase phi = 1.2 rad (from your example) *)

(* ----- gam-sweep settings ----- *)
(* gam grid: decay rate, start from 0.3 to reduce variance *)
$gamGrid = Range[0.3, 0.65, 0.02];

(* Parameter wrapper functions for gam-sweep (th and ph fixed) *)
$gFromGam = Function[gv, gv];                      (* gam = current scan variable *)
$tFromGam = Function[gv, $thFixed];                (* th = fixed *)
$pFromGam = Function[gv, $phFixed];                (* ph = fixed *)

(* ----- th-sweep settings ----- *)
(* th grid: rotation angle, fix gam=0.5, ph=1.2 *)
$gamFixedTh = 0.5;
$thGrid = Range[0.05, 0.1, 0.1];

(* Parameter wrapper functions for th-sweep (gam and ph fixed) *)
$gFromTh = Function[tv, $gamFixedTh];              (* gam = fixed *)
$tFromTh = Function[tv, tv];                        (* th = current scan variable *)
$pFromTh = Function[tv, $phFixed];                 (* ph = fixed *)

$tcrSparseSkip = 3;

(* Bounds per N (same degeneracy rules as unitary/ZRD) *)
$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};
$n3Bounds = {"SLD", "NH", "Holevo"};

(* Strategies per N (with degeneracy applied) *)
$strats1 = {"ICO"};
$strats2 = {"Para", "FO", "ICO"};
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"};


(* ############################################################################# *)
(*                                                                             *)
(*   Part A  --  SCAN SECTION (can run independently after S0-S10)               *)
(*                                                                             *)
(*   Evaluating Sections S0-S10 + Part A performs the full parameter scan       *)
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


(* =========================================================================== *)
(* A1: N=1 (all strategies equivalent -> use ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 1  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];

(* N=1 gam-sweep *)
Print["[N=1] Bounds vs gam (th = ", $thFixed, ", ph = ", $phFixed, ") ..."];
Do[
  Print[Style["  [N=1] " <> bnd <> " vs gam ...", Darker[Cyan]]];
  curve = If[bnd === "TCR",
    ScanCurveSparse[$gamGrid, $gFromGam, $tFromGam, $pFromGam, 1, "ICO",
      "N1_gam_TCR", $tcrSparseSkip],
    ScanCurve[$gamGrid, $gFromGam, $tFromGam, $pFromGam, 1, "ICO", bnd,
      "N1_gam_" <> bnd]
  ];
  If[Length[curve] > 0,
    StoreCurve["N1_gam_" <> bnd, curve],
    Print[Style["      (no valid points for " <> bnd <> ", skipped)", Gray]]
  ],
  {bnd, $n1Bounds}
];

Print[Style["  [N=1] Scan complete.", Darker[Green]]];


(* =========================================================================== *)
(* A2: N=2 (Para / FO / ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 2  (Para / FO / ICO) ======",
  Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = If[bnd === "TCR",
      ScanCurveSparse[$gamGrid, $gFromGam, $tFromGam, $pFromGam, 2, stra,
        "N2_" <> stra <> "_gam_TCR", $tcrSparseSkip, nPoly -> 23],
      ScanCurve[$gamGrid, $gFromGam, $tFromGam, $pFromGam, 2, stra, bnd,
        "N2_" <> stra <> "_gam_" <> bnd]
    ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_gam_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n2Bounds}
  ],
  {stra, $strats2}
];

Print[Style["  [N=2] Scan complete.", Darker[Green]]];


(* =========================================================================== *)
(* A3: N=3 (Para / FO / Sup / QCQC / ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 3  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$gamGrid, $gFromGam, $tFromGam, $pFromGam, 3, stra, bnd,
      "N3_" <> stra <> "_gam_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_gam_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

Print[Style["  [N=3] Scan complete.", Darker[Green]]];

Print[Style["\n  --- gam-sweep complete. Starting th-sweep (gam=" <>
  ToString[$gamFixedTh] <> ") ---", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* A4: N=1 th-sweep (all strategies equivalent -> use ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 1  th-sweep  (all strategies equivalent) ======",
  Bold, Larger, Darker[Blue]]];

Print["[N=1 th-sweep] Bounds vs th (gam = ", $gamFixedTh, ", ph = ", $phFixed, ") ..."];
Do[
  Print[Style["  [N=1 th-sweep] " <> bnd <> " vs th ...", Darker[Cyan]]];
  curve = If[bnd === "TCR",
    ScanCurveSparse[$thGrid, $gFromTh, $tFromTh, $pFromTh, 1, "ICO",
      "N1_th_TCR", $tcrSparseSkip],
    ScanCurve[$thGrid, $gFromTh, $tFromTh, $pFromTh, 1, "ICO", bnd,
      "N1_th_" <> bnd]
  ];
  If[Length[curve] > 0,
    StoreCurve["N1_th_" <> bnd, curve],
    Print[Style["      (no valid points for " <> bnd <> ", skipped)", Gray]]
  ],
  {bnd, $n1Bounds}
];

Print[Style["  [N=1 th-sweep] Scan complete.", Darker[Green]]];


(* =========================================================================== *)
(* A5: N=2 th-sweep (Para / FO / ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 2  th-sweep  (Para / FO / ICO) ======",
  Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=2 th-sweep] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = If[bnd === "TCR",
      ScanCurveSparse[$thGrid, $gFromTh, $tFromTh, $pFromTh, 2, stra,
        "N2_" <> stra <> "_th_TCR", $tcrSparseSkip, nPoly -> 23],
      ScanCurve[$thGrid, $gFromTh, $tFromTh, $pFromTh, 2, stra, bnd,
        "N2_" <> stra <> "_th_" <> bnd]
    ];
    If[Length[curve] > 0,
      StoreCurve["N2_" <> stra <> "_th_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n2Bounds}
  ],
  {stra, $strats2}
];

Print[Style["  [N=2 th-sweep] Scan complete.", Darker[Green]]];


(* =========================================================================== *)
(* A6: N=3 th-sweep (Para / FO / Sup / QCQC / ICO) *)
(* =========================================================================== *)

Print[Style["\n====== N = 3  th-sweep  (Para / FO / Sup / QCQC / ICO) ======",
  Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=3 th-sweep] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Do[
    Print["    bound = ", bnd];
    curve = ScanCurve[$thGrid, $gFromTh, $tFromTh, $pFromTh, 3, stra, bnd,
      "N3_" <> stra <> "_th_" <> bnd];
    If[Length[curve] > 0,
      StoreCurve["N3_" <> stra <> "_th_" <> bnd, curve],
      Print[Style["      (skipped)", Gray]]
    ],
    {bnd, $n3Bounds}
  ],
  {stra, $strats3}
];

Print[Style["  [N=3 th-sweep] Scan complete.", Darker[Green]]];

Print[Style["\nPart A (Scan Section) complete.", Bold, Larger, Darker[Green]]];
Print[Style["Data directory: " <> $dataDir, GrayLevel[0.45]]];


(* ############################################################################# *)
(*                                                                             *)
(*   Part B  --  PATCH MISSING POINTS (can run independently after S0-S10)      *)
(*                                                                             *)
(*   Loads existing scan data, identifies missing TCR sparse points,           *)
(*   computes them, and merges into the stored data.                           *)
(*                                                                             *)
(* ############################################################################# *)

Print[Style["\n====== Part B: Patch Missing Points ======",
  Bold, Larger, Darker[Blue]]];

LoadScanData[$dataDir];

(* Define patch targets: {key, strategy, xList, gFn, tFn, pFn, qn, opts} *)
(* opts is an empty list or {nPoly -> 23} for N=2 TCR *)
$patchTargets = Join[
  (* gam-sweep TCR patch *)
  Table[
    {"N1_gam_" <> bnd, "ICO", $gamGrid, $gFromGam, $tFromGam, $pFromGam, 1, {}},
    {bnd, {"TCR"}}
  ],
  Flatten[Table[
    Table[
      {"N2_" <> stra <> "_gam_TCR", stra,
        $gamGrid, $gFromGam, $tFromGam, $pFromGam, 2, {nPoly -> 23}},
      {stra, $strats2}
    ],
    1]
  ],
  (* th-sweep TCR patch *)
  Table[
    {"N1_th_" <> bnd, "ICO", $thGrid, $gFromTh, $tFromTh, $pFromTh, 1, {}},
    {bnd, {"TCR"}}
  ],
  Flatten[Table[
    Table[
      {"N2_" <> stra <> "_th_TCR", stra,
        $thGrid, $gFromTh, $tFromTh, $pFromTh, 2, {nPoly -> 23}},
      {stra, $strats2}
    ],
    1]
  ]
];

patchCount = 0;
Do[
  {tag, stra, xList, gFn, tFn, pFn, qn, opts} = tgt;
  sparseXVals = xList[[;; ;; $tcrSparseSkip]];
  existingXVals = If[KeyExistsQ[$dataStore, tag],
    $dataStore[tag][[All, 1]],
    {}
  ];
  missingXVals = Select[sparseXVals,
    !MemberQ[Round[existingXVals, 10^-10], Round[#, 10^-10]] &];
  If[Length[missingXVals] > 0,
    Print[Style["  [Patch] " <> tag <> ": " <>
      ToString[Length[missingXVals]] <> " missing points", Darker[Cyan]]];
    newPts = ScanCurve[missingXVals, gFn, tFn, pFn, qn, stra, "TCR",
      Sequence @@ opts];
    If[Length[newPts] > 0,
      merged = Join[$dataStore[tag], newPts];
      merged = DeleteDuplicatesBy[merged, First];
      merged = SortBy[merged, First];
      StoreCurve[tag, merged];
      patchCount += Length[newPts];
      Print[Style["      Added " <> ToString[Length[newPts]] <> " points.", Darker[Green]]],
      Print[Style["      No new valid points computed.", Gray]]
    ],
    (* else: nothing missing *)
    (* silent *)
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
(*   Part C  --  PLOTTING SECTION (can run independently after S0-S10)          *)
(*                                                                             *)
(*   Loads scan data from $plotDataDir and generates all figures.              *)
(*   Override $plotDataDir before evaluating to use a different dataset.        *)
(*                                                                             *)
(* ############################################################################# *)

Print[Style["\n====== Part C: Plotting Section ======",
  Bold, Larger, Darker[Blue]]];

(* Load data from disk *)
LoadScanData[$plotDataDir];


(* =========================================================================== *)
(* C1: N=1 plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 1 ----------", Bold, Darker[Blue]]];

Print["[N=1] Generating plot vs gam ..."];
CheckKeys[{"N1_gam_SLD", "N1_gam_NH", "N1_gam_Holevo", "N1_gam_DPS2", "N1_gam_TCR"}];

(* N=1 gam-sweep: all bounds + TCR scatter *)
SaveFigure[MakePlotV3[
  {"N1_gam_SLD", "N1_gam_NH", "N1_gam_Holevo", "N1_gam_DPS2", "N1_gam_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},   (* index 5 = TCR -> scatter *)
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  N=1  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed] <>
    "  |  all strategies equivalent",
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N1_bounds_vs_gam.pdf"];

Print[Style["  [C1] N=1 plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C2: N=2 plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 2 ----------", Bold, Darker[Blue]]];

Print["[N=2] Generating plots vs gam ..."];
CheckKeys[{"N2_Para_gam_SLD", "N2_FO_gam_SLD", "N2_ICO_gam_SLD",
           "N2_Para_gam_Holevo", "N2_FO_gam_Holevo", "N2_ICO_gam_Holevo",
           "N2_ICO_gam_NH", "N2_Para_gam_TCR", "N2_FO_gam_TCR", "N2_ICO_gam_TCR"}];

(* Plot A: N=2, three strategies under SLD vs gam *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_SLD", "N2_FO_gam_SLD", "N2_ICO_gam_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  bound=SLD  |  N=2  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N2_SLD_strategies_vs_gam.pdf"];

(* Plot B: N=2, three strategies under Holevo vs gam *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_Holevo", "N2_FO_gam_Holevo", "N2_ICO_gam_Holevo"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  bound=Holevo  |  N=2  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N2_Holevo_strategies_vs_gam.pdf"];

(* Plot C: N=2, ICO strategy, all bounds vs gam (with TCR) *)
SaveFigure[MakePlotV3[
  {"N2_ICO_gam_SLD", "N2_ICO_gam_NH", "N2_ICO_gam_Holevo", "N2_ICO_gam_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},   (* index 4 = TCR -> scatter *)
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  strategy=ICO  |  N=2  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N2_ICO_bounds_vs_gam.pdf"];

(* Plot D: N=2, TCR scatter for all three strategies *)
SaveFigure[MakePlotV3[
  {"N2_Para_gam_TCR", "N2_FO_gam_TCR", "N2_ICO_gam_TCR"},
  {"Para", "FO", "ICO"},
  {1, 2, 3},   (* all three indices -> scatter only *)
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  bound=TCR  |  N=2  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N2_TCR_strategies_vs_gam.pdf"];

Print[Style["  [C2] N=2 plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C3: N=3 plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 3 ----------", Bold, Darker[Blue]]];

Print["[N=3] Generating plots vs gam ..."];
CheckKeys[{"N3_Para_gam_SLD", "N3_FO_gam_SLD", "N3_Sup_gam_SLD",
           "N3_QCQC_gam_SLD", "N3_ICO_gam_SLD",
           "N3_Para_gam_Holevo", "N3_FO_gam_Holevo", "N3_Sup_gam_Holevo",
           "N3_QCQC_gam_Holevo", "N3_ICO_gam_Holevo"}];

(* Plot A: N=3, all 5 strategies under SLD vs gam *)
SaveFigure[MakePlotV3[
  {"N3_Para_gam_SLD", "N3_FO_gam_SLD", "N3_Sup_gam_SLD",
   "N3_QCQC_gam_SLD", "N3_ICO_gam_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  bound=SLD  |  N=3  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N3_SLD_all_strategies_vs_gam.pdf"];

(* Plot B: N=3, all 5 strategies under Holevo vs gam *)
SaveFigure[MakePlotV3[
  {"N3_Para_gam_Holevo", "N3_FO_gam_Holevo", "N3_Sup_gam_Holevo",
   "N3_QCQC_gam_Holevo", "N3_ICO_gam_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Decay\\ rate}\\ \\gamma",
  "RAD  |  bound=Holevo  |  N=3  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$gamGrid], Max[$gamGrid]
], "RAD_v2_N3_Holevo_all_strategies_vs_gam.pdf"];

(* Plot C: N=3, per-strategy bounds *)
Do[
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_gam_SLD", "N3_" <> stra <> "_gam_NH",
     "N3_" <> stra <> "_gam_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Decay\\ rate}\\ \\gamma",
    "RAD  |  strategy=" <> stra <> "  |  N=3  |  \\[Theta]=" <> ToString[$thFixed] <> "  \\[Phi]=" <> ToString[$phFixed],
    Min[$gamGrid], Max[$gamGrid]
  ], "RAD_v2_N3_" <> stra <> "_bounds_vs_gam.pdf"],
  {stra, $strats3}
];

Print[Style["  [C3] N=3 plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C3b: N=1 th-sweep plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 1  th-sweep ----------", Bold, Darker[Blue]]];

Print["[N=1 th-sweep] Generating plot vs th ..."];
CheckKeys[{"N1_th_SLD", "N1_th_NH", "N1_th_Holevo", "N1_th_DPS2", "N1_th_TCR"}];

SaveFigure[MakePlotV3[
  {"N1_th_SLD", "N1_th_NH", "N1_th_Holevo", "N1_th_DPS2", "N1_th_TCR"},
  {"SLD", "NH", "Holevo", "DPS2", "TCR"},
  {5},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  N=1  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed] <>
    "  |  all strategies equivalent",
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N1_bounds_vs_th.pdf"];

Print[Style["  [C3b] N=1 th-sweep plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C3c: N=2 th-sweep plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 2  th-sweep ----------", Bold, Darker[Blue]]];

Print["[N=2 th-sweep] Generating plots vs th ..."];
CheckKeys[{"N2_Para_th_SLD", "N2_FO_th_SLD", "N2_ICO_th_SLD",
           "N2_Para_th_Holevo", "N2_FO_th_Holevo", "N2_ICO_th_Holevo",
           "N2_ICO_th_NH", "N2_Para_th_TCR", "N2_FO_th_TCR", "N2_ICO_th_TCR"}];

SaveFigure[MakePlotV3[
  {"N2_Para_th_SLD", "N2_FO_th_SLD", "N2_ICO_th_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  bound=SLD  |  N=2  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N2_SLD_strategies_vs_th.pdf"];

SaveFigure[MakePlotV3[
  {"N2_ICO_th_SLD", "N2_ICO_th_NH", "N2_ICO_th_Holevo", "N2_ICO_th_TCR"},
  {"SLD", "NH", "Holevo", "TCR"},
  {4},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  strategy=ICO  |  N=2  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N2_ICO_bounds_vs_th.pdf"];

SaveFigure[MakePlotV3[
  {"N2_Para_th_TCR", "N2_FO_th_TCR", "N2_ICO_th_TCR"},
  {"Para", "FO", "ICO"},
  {1, 2, 3},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  bound=TCR  |  N=2  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N2_TCR_strategies_vs_th.pdf"];

Print[Style["  [C3c] N=2 th-sweep plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C3d: N=3 th-sweep plots *)
(* =========================================================================== *)

Print[Style["\n---------- Plotting: N = 3  th-sweep ----------", Bold, Darker[Blue]]];

Print["[N=3 th-sweep] Generating plots vs th ..."];
CheckKeys[{"N3_Para_th_SLD", "N3_FO_th_SLD", "N3_Sup_th_SLD",
           "N3_QCQC_th_SLD", "N3_ICO_th_SLD",
           "N3_Para_th_Holevo", "N3_FO_th_Holevo", "N3_Sup_th_Holevo",
           "N3_QCQC_th_Holevo", "N3_ICO_th_Holevo"}];

SaveFigure[MakePlotV3[
  {"N3_Para_th_SLD", "N3_FO_th_SLD", "N3_Sup_th_SLD",
   "N3_QCQC_th_SLD", "N3_ICO_th_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  bound=SLD  |  N=3  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N3_SLD_all_strategies_vs_th.pdf"];

SaveFigure[MakePlotV3[
  {"N3_Para_th_Holevo", "N3_FO_th_Holevo", "N3_Sup_th_Holevo",
   "N3_QCQC_th_Holevo", "N3_ICO_th_Holevo"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\mathrm{Rotation\\ angle}\\ \\theta",
  "RAD  |  bound=Holevo  |  N=3  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
  Min[$thGrid], Max[$thGrid]
], "RAD_v2_N3_Holevo_all_strategies_vs_th.pdf"];

Do[
  SaveFigure[MakePlotV3[
    {"N3_" <> stra <> "_th_SLD", "N3_" <> stra <> "_th_NH",
     "N3_" <> stra <> "_th_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    "\\mathrm{Rotation\\ angle}\\ \\theta",
    "RAD  |  strategy=" <> stra <> "  |  N=3  |  \\gamma=" <> ToString[$gamFixedTh] <> "  \\[Phi]=" <> ToString[$phFixed],
    Min[$thGrid], Max[$thGrid]
  ], "RAD_v2_N3_" <> stra <> "_bounds_vs_th.pdf"],
  {stra, $strats3}
];

Print[Style["  [C3d] N=3 th-sweep plots done.", Darker[Green]]];


(* =========================================================================== *)
(* C4: Sanity-check table *)
(* =========================================================================== *)

Print[Style["\n========== Sanity-check (gam=0.25, th=0.8, ph=1.2) ==========",
  Bold, Darker[Blue]]];

Module[{gamTest = 0.5, thTest = 0.8, phTest = 1.2,
    Wchk, dWchk, strats, bnds, tbl},
  {Wchk, dWchk} = kraustToWdW[RADKrausSymbolic,
    {gam -> gamTest, th -> thTest, ph -> phTest}];
  Do[
    Print[Style["\n  N = " <> ToString[qn], Bold]];
    strats = If[qn === 1, {"ICO"},
      If[qn === 2, {"Para", "FO", "ICO"},
        {"Para", "FO", "Sup", "QCQC", "ICO"}]];
    bnds = {"SLD", "NH", "Holevo"};
    tbl = Table[
      Module[{r = Quiet @ Check[
          SymmetricMetrologyUnifiedModule[Wchk, dWchk, qn, G0,
            stra, bnd, "Verbose" -> False], "Fail"]},
        If[NumericQ[r], NumberForm[Re[r], {8, 6}], Style["--", Red]]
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
];


(* =========================================================================== *)
(* Done                                                                       *)
(* =========================================================================== *)

Print[Style["\nrotated_amplitude_damping_scan_v1.wl  -- all done.",
  Bold, Larger, Darker[Green]]];
Print[Style["Figures:  " <> $figDir, GrayLevel[0.45]]];
Print[Style["Data:     " <> $dataDir, GrayLevel[0.45]]];



