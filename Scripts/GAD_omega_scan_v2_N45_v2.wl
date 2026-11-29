(* ::Package:: *)

(* =========================================================================== *)
(*  GAD_omega_scan_v2.wl                                                *)
(*  GAD + Z-rotation channel, scan gg (GAD rate), SLD + 1/SLD (QFI)    *)
(*                                                                             *)
(*  Channel: Uww (unitary) then GAD (channel)                            *)
(*  Fixed: ww (omega, estimation parameter, single param -> G0={{1}})   *)
(*  Fixed: tt (theta, mixing angle)                                       *)
(*  Scan:  gg (GAD rate) from 0.01 to 1                                 *)
(*  Compute: SLD bound; QFI = 1/SLD derived directly (no extra SDP)     *)
(*                                                                             *)
(*  Usage:  << "path/to/GAD_omega_scan_v2.wl"                             *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load packages                                                            *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[GAD Omega] MaTeX not available.", Orange, Bold]];
    ];
  ];
];

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot, Red, Bold]];
  Abort[]
];

Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

Print[Style["[GAD Omega Scan V2] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel: symbolic Kraus operators + kraustToWdW                       *)
(* =========================================================================== *)

ClearAll[kraustToWdWn, kraustToWdW2, G0];

(* kraustToWdWn: symbolic Kraus -> {W, dW}                             *)
(* ksls: expression that evaluates to Kraus list (may contain symbols)    *)
(* syms: list of symbols to differentiate w.r.t.                        *)
(* vals: numeric values to substitute for syms                          *)
kraustToWdWn[ksls_, syms_List, vals_List] :=
  Module[{subs, choi, W, dWList},
    subs = Thread[syms -> vals];
    choi = ks2choi[ksls] // simConj;
    W = N[(choi /. subs) // Normal];
    W = (W + ConjugateTranspose[W])/2;
    dWList = Table[
      Module[{dw = N[(D[choi, syms[[k]]] /. subs) // Normal]},
        (dw + ConjugateTranspose[dw])/2
      ],
      {k, Length[syms]}
    ];
    {W, dWList}
  ];

(* Single-parameter convenience wrapper *)
kraustToWdW2[ksls_, {p1_, v1_}] := kraustToWdWn[ksls, {p1}, {v1}];

G0 = {{1}};  (* Single parameter omega *)


(* =========================================================================== *)
(* S2  Labels and palette (SLD, QFI, strategies)                               *)
(* =========================================================================== *)

SafeTeX[tex_String] :=
  Quiet @ Check[
    MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
    Style[tex, 13, FontFamily -> "Times"]
  ];

BoundLabel["SLD"]    := SafeTeX["\\mathrm{SLD}"];
BoundLabel["QFI"]    := SafeTeX["\\mathrm{QFI = 1/SLD}"];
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


(* =========================================================================== *)
(* S3  Compute SLD bound (single point); QFI derived as 1/SLD                  *)
(* =========================================================================== *)

$timeoutBound = 1200;

(* --- GAD channel bound --- *)
(* NOTE: No Quiet@Check — let SDP solver messages propagate so the user
   can see exactly what happens.  Result validity is checked by type.  *)
ComputeBoundGAD[ggVal_, qn_Integer, strategy_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res, verboseFlag},
      verboseFlag = If[qn >= 4, True, False];
      chData = kraustToWdW2[
        With[{gg = ggVal, tt = $ttFixed},
          Module[{K0, K1, K2, K3, U},
            U   = MatrixExp[-I \[Omega] PauliMatrix[3]];
            K0  = Cos[tt] {{1, 0}, {0, Sqrt[1 - gg]}} . U;
            K1  = Cos[tt] {{0, Sqrt[gg]}, {0, 0}} . U;
            K2  = Sin[tt] {{Sqrt[1 - gg], 0}, {0, 1}} . U;
            K3  = Sin[tt] {{0, 0}, {Sqrt[gg], 0}} . U;
            {K0, K1, K2, K3}
          ]],
        {\[Omega], $wwFixed}];
      If[!MatchQ[chData, {_, _List}],
        Print[Style["    [GAD-Channel] Unexpected: " <> ToString[Head[chData]],
          Red, Bold]];
        Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      res = SymmetricMetrologyUnifiedModule[W, dW, qn, G0,
        strategy, "SLD", "Verbose" -> verboseFlag];
      If[MatchQ[res, _?NumericQ], Re[res],
        Print[Style["    [GAD-SDP] Non-numeric result: " <>
          ToString[res], Red, Bold]];
        Missing["SDPFailed"]
      ]
    ],
    $timeoutBound,
    Missing["Timeout"]
  ];

(* --- Bit-flip channel bound --- *)
(* K1 = Sqrt[pp] U,  K2 = Sqrt[1-pp] X.U,  U = exp(-i omega sigma_z / 2) *)
(* NOTE: No Quiet@Check — same rationale as ComputeBoundGAD.            *)
ComputeBoundBF[ppVal_, qn_Integer, strategy_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res, verboseFlag},
      verboseFlag = If[qn >= 4, True, False];
      chData = kraustToWdW2[
        With[{pp = ppVal},
            Module[{K1, K2, U},
              U  = MatrixExp[-I \[Omega] PauliMatrix[3]];
              K1 = Sqrt[pp] U;
              K2 = Sqrt[1 - pp] PauliMatrix[1] . U;
              {K1, K2}
            ]],
          {\[Omega], $wwFixed}];
      If[!MatchQ[chData, {_, _List}],
        Print[Style["    [BF-Channel] Unexpected: " <> ToString[Head[chData]],
          Red, Bold]];
        Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      res = SymmetricMetrologyUnifiedModule[W, dW, qn, G0,
        strategy, "SLD", "Verbose" -> verboseFlag];
      If[MatchQ[res, _?NumericQ], Re[res],
        Print[Style["    [BF-SDP] Non-numeric result: " <>
          ToString[res], Red, Bold]];
        Missing["SDPFailed"]
      ]
    ],
    $timeoutBound,
    Missing["Timeout"]
  ];

(* Default compute function (switch between GAD and BF) *)
$channelComputeFunc = ComputeBoundGAD;

(* QFI = 1/SLD: derive directly from an already-computed SLD curve.         *)
(* No extra SDP calls needed.                                                *)
DeriveQFICurve[sldCurve_List] :=
  Select[
    Map[
      Function[pt,
        If[pt[[2]] > 0, {pt[[1]], 1 / pt[[2]]}, Nothing]
      ],
      sldCurve
    ],
    ListQ
  ];


(* =========================================================================== *)
(* S4  Scan loop                                                                 *)
(* =========================================================================== *)

Options[ScanCurve] = {"AutoSave" -> False};

ScanCurve[xList_, qn_Integer, strategy_String,
  bound_String, dataKey_ : None, OptionsPattern[]] :=
  Module[{results = {}, val, totalPts = Length[xList],
    existingCurve, skipSet, idx = 0,
    autoSave = OptionValue["AutoSave"]},

    (* Load existing data if available *)
    If[dataKey =!= None && KeyExistsQ[$dataStore, dataKey],
      existingCurve = $dataStore[dataKey];
      If[ListQ[existingCurve] && Length[existingCurve] > 0,
        skipSet = AssociationMap[True &, Round[existingCurve[[All, 1]], 10^-10]];
        results = existingCurve;
        Print[Style["    [Skip] Found " <> ToString[Length[results]] <>
          " existing pts for " <> dataKey, Darker[Green]]]
        (* NOTE: do NOT reset skipSet here; keep it populated so existing
           points are correctly skipped in the loop below *)
      ],
      skipSet = <||>
    ];

    (* Compute missing points *)
    Do[
      idx++;
      Module[{ggVal = gg},
        If[Lookup[skipSet, Round[gg, 10^-10], False],
          Null,  (* Skip existing point *)
          Print[Style[
            "  [" <> ToString[idx] <> "/" <> ToString[totalPts] <> "]  "
            <> "N=" <> ToString[qn]
            <> "  strategy=" <> strategy
            <> "  bound=" <> bound
            <> "  gg=" <> ToString[NumberForm[ggVal, {5, 3}]],
            Small, GrayLevel[0.45]]];
          val = $channelComputeFunc[ggVal, qn, strategy];
          If[MissingQ[val],
            Print[Style["    => " <> ToString[val], Orange]],
            AppendTo[results, {ggVal, val}];
            (* AutoSave: immediately persist after each new point *)
            If[autoSave && dataKey =!= None,
              StoreCurve[dataKey, SortBy[results, First]];
              Print[Style["    [AutoSave] " <> dataKey <>
                " (" <> ToString[Length[results]] <> " pts)", GrayLevel[0.5]]]
            ]
          ]
        ]
      ],
      {gg, xList}
    ];

    If[Length[results] > 0, SortBy[results, First], results]
  ];


(* =========================================================================== *)
(* S5  Color / style palette                                                    *)
(* =========================================================================== *)

$ColorTable = <|
  "SLD"   -> RGBColor[0.12, 0.47, 0.71],
  "QFI"   -> RGBColor[0.17, 0.63, 0.17]
|>;

$DashTable = <|
  "SLD"   -> Solid,
  "QFI"   -> Dashed
|>;

$StratColor = <|
  "Para"  -> RGBColor[0.12, 0.47, 0.71],
  "FO"    -> RGBColor[0.89, 0.47, 0.16],
  "Sup"   -> RGBColor[0.55, 0.28, 0.68],
  "QCQC"  -> RGBColor[0.20, 0.60, 0.60],
  "ICO"   -> RGBColor[0.84, 0.15, 0.16]
|>;

$StratDash = <|
  "Para"  -> Solid,
  "FO"    -> Dashed,
  "Sup"   -> Dotted,
  "QCQC"  -> DotDashed,
  "ICO"   -> Dotted
|>;

LineStyle[key_String] :=
  Directive[
    Lookup[$ColorTable, key, Lookup[$StratColor, key, Black]],
    Thick,
    Lookup[$DashTable, key, Lookup[$StratDash, key, Solid]]
  ];

ScatterStyle[key_String] :=
  Directive[
    Lookup[$ColorTable, key, Lookup[$StratColor, key, Black]],
    PointSize[0.016]
  ];


(* =========================================================================== *)
(* S6  Data storage and loading                                                 *)
(* =========================================================================== *)

$figDir  = FileNameJoin[{$packageRoot, "figures"}];
$dataDir = FileNameJoin[{$packageRoot, "scan_data_gad_omega_v1"}];
If[!DirectoryQ[$figDir],  CreateDirectory[$figDir]];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

$scanDataFile = "gad_omega_scan_v1_data.wl";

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

LoadScanData[dir_String] :=
  Module[{path, loaded},
    path = FileNameJoin[{dir, $scanDataFile}];
    If[!FileExistsQ[path],
      Print[Style["[LoadScanData] ERROR: file not found:\n  " <> path, Red, Bold]];
      Return[$Failed]
    ];
    Print[Style["[LoadScanData] Reading: " <> path, GrayLevel[0.4]]];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded === $Failed || !AssociationQ[loaded],
      Print[Style["[LoadScanData] ERROR: import failed.", Red, Bold]];
      Return[$Failed]
    ];
    $dataStore = loaded;
    Print[Style["[LoadScanData] Loaded " <> ToString[Length[$dataStore]] <>
      " curve(s) from: " <> path, Darker[Green]]];
    $dataStore
  ];

SaveFigure[plot_, filename_String] :=
  Module[{path, h},
    h = Head[plot];
    If[MemberQ[{Graphics, Graphics3D, Legended}, h],
      path = FileNameJoin[{$figDir, filename}];
      Export[path, plot, ImageResolution -> 150];
      Print[Style["  [Fig] Saved: " <> path, GrayLevel[0.35]]],
      Print[Style["  [Fig] WARNING: Head=" <> ToString[h] <> "; not saved.", Orange]]
    ]
  ];


(* =========================================================================== *)
(* S7  MakePlotV3 (aligned with su2_ad_scan_v1.wl)                             *)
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

MergedLabel[{l1_}] := OneLabel[l1];
MergedLabel[labels_List] :=
  SafeTeX[StringJoin[Riffle[
    Map[If[MemberQ[$stratSet, #], "\\mathrm{" <> # <> "}",
      "\\mathrm{" <> # <> "}"] &,
      labels],
    "/"]]];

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
    yLbl = SafeTeX["\\mathrm{MSE\\ (bound)}"];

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
        PlotLegends -> Nothing],
      Nothing
    ];

    finalGfx = If[Length[validScatKeys] > 0,
      Show[lineGfx, scatGfx],
      lineGfx
    ];

    legendItems = Join[
      Table[
        Placed[
          LineLegend[{LineStyle[groups[[i, "style"]]]},
            {MergedLabel[groups[[i, "labels"]]]},
            LegendMarkerSize -> 22,
            LegendFunction -> (Framed[#, RoundingRadius -> 3,
              FrameStyle -> Directive[GrayLevel[0.7], Thin],
              Background -> White] &)],
          After
        ],
        {i, Length[groups]}
      ],
      Table[
        Placed[
          PointLegend[{ScatterStyle[validScatLabels[[i]]]},
            {OneLabel[validScatLabels[[i]]]},
            LegendMarkerSize -> 10,
            LegendFunction -> (Framed[#, RoundingRadius -> 3,
              FrameStyle -> Directive[GrayLevel[0.7], Thin],
              Background -> White] &)],
          After
        ],
        {i, Length[validScatLabels]}
      ]
    ];

    If[Length[legendItems] > 0,
      Legended[finalGfx,
        Placed[Column[legendItems[[All, 1]], Spacings -> 0.5],
          {Right, Bottom}]],
      finalGfx
    ]
  ];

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
(* S8  Scan settings                                                            *)
(* =========================================================================== *)

$wwFixed = 0.5;       (* omega: fixed estimation parameter (Z-rotation angle) *)
$ttFixed = Pi/4;      (* theta: fixed mixing angle *)

$ggGrid = Range[0.01, 1, 0.05];  (* Scan grid for gg (GAD rate) *)

$strats1 = {"ICO"};                      (* N=1: all equivalent *)
$strats2 = {"Para", "FO", "ICO"};       (* N=2 *)
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"};  (* N=3 *)
$strats4 = {"Para", "ICO"};                           (* N=4: Para + ICO only *)
$strats5 = {"Para", "ICO"};                           (* N=5: Para + ICO only *)

(* --- Bit-flip channel settings --- *)
$ppGrid = Range[0.01, 1, 0.05];  (* Scan grid for pp (bit-flip probability) *)
$bfDataDir = FileNameJoin[{$packageRoot, "scan_data_bitflip_v1"}];
If[!DirectoryQ[$bfDataDir], CreateDirectory[$bfDataDir]];
$bfScanDataFile = "bf_omega_scan_data.wl";


(* ############################################################################# *)
(*  Part A: SCAN (SLD only; QFI = 1/SLD derived immediately, no extra SDP)    *)
(* ############################################################################# *)

Print[Style["\n====== Part A: Scan Section ======", Bold, Darker[Blue]]];

LoadScanData[$dataDir];  (* Load existing data to enable skip *)

(* ----- A1: N=1 (all strategies equivalent) ----- *)

Print[Style["\n====== N = 1 (all equivalent) ======", Bold, Larger, Darker[Blue]]];

Module[{curve, qfiCurve},
  Print[Style["  [N=1] Computing SLD ...", Darker[Cyan]]];
  curve = ScanCurve[$ggGrid, 1, "ICO", "SLD", "N1_gg_SLD"];
  If[Length[curve] > 0,
    StoreCurve["N1_gg_SLD", curve];
    qfiCurve = DeriveQFICurve[curve];
    StoreCurve["N1_gg_QFI", qfiCurve];
    Print[Style["  [N=1] QFI derived from SLD (" <>
      ToString[Length[qfiCurve]] <> " pts).", Darker[Green]]],
    Print[Style["      (no valid points, skipped)", Gray]]
  ]
];

Print[Style["  [N=1] Done.", Darker[Green]]];


(* ----- A2: N=2 (Para, FO, ICO) ----- *)

Print[Style["\n====== N = 2 (Para/FO/ICO) ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "N2_" <> stra <> "_gg_SLD",
                            qfiKey = "N2_" <> stra <> "_gg_QFI"},
    curve = ScanCurve[$ggGrid, 2, stra, "SLD", sldKey];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats2}
];

Print[Style["  [N=2] Done.", Darker[Green]]];


(* ----- A3: N=3 (Para, FO, Sup, QCQC, ICO) ----- *)

Print[Style["\n====== N = 3 (all 5 strategies) ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "N3_" <> stra <> "_gg_SLD",
                            qfiKey = "N3_" <> stra <> "_gg_QFI"},
    curve = ScanCurve[$ggGrid, 3, stra, "SLD", sldKey];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats3}
];

Print[Style["  [N=3] Done.", Darker[Green]]];


(* ----- A4: N=4 (Para, ICO) — AutoSave: each point saved immediately ----- *)

Print[Style["\n====== N = 4 (Para/ICO) ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=4] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "N4_" <> stra <> "_gg_SLD",
                            qfiKey = "N4_" <> stra <> "_gg_QFI"},
    curve = ScanCurve[$ggGrid, 4, stra, "SLD", sldKey, "AutoSave" -> True];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats4}
];

Print[Style["  [N=4] Done.", Darker[Green]]];


(* ----- A5: N=5 (Para, ICO) — AutoSave: each point saved immediately ----- *)

Print[Style["\n====== N = 5 (Para/ICO) ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [N=5] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "N5_" <> stra <> "_gg_SLD",
                            qfiKey = "N5_" <> stra <> "_gg_QFI"},
    curve = ScanCurve[$ggGrid, 5, stra, "SLD", sldKey, "AutoSave" -> True];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats5}
];

Print[Style["  [N=5] Done.", Darker[Green]]];

Print[Style["\nPart A (GAD) complete.", Bold, Larger, Darker[Green]]];

(* ############################################################################# *)
(*  Part A2: BIT-FLIP SCAN (SLD only; QFI derived as 1/SLD)                    *)
(* ############################################################################# *)

Print[Style["\n====== Part A2: Bit-flip Scan Section ======", Bold, Darker[Blue]]];

(* Save GAD state, switch to BF *)
$gadDataDir = $dataDir;
$gadScanDataFile = $scanDataFile;
$dataDir        = $bfDataDir;
$scanDataFile   = $bfScanDataFile;
$channelComputeFunc = ComputeBoundBF;

LoadScanData[$dataDir];  (* Load existing BF data to enable skip *)


(* ----- AF1: BF N=1 ----- *)

Print[Style["\n====== BF N = 1 ======", Bold, Larger, Darker[Blue]]];

Module[{curve, qfiCurve},
  Print[Style["  [BF-N=1] Computing SLD ...", Darker[Cyan]]];
  curve = ScanCurve[$ppGrid, 1, "ICO", "SLD", "BF_N1_pp_SLD"];
  If[Length[curve] > 0,
    StoreCurve["BF_N1_pp_SLD", curve];
    qfiCurve = DeriveQFICurve[curve];
    StoreCurve["BF_N1_pp_QFI", qfiCurve];
    Print[Style["  [BF-N=1] QFI derived (" <>
      ToString[Length[qfiCurve]] <> " pts).", Darker[Green]]],
    Print[Style["      (no valid points, skipped)", Gray]]
  ]
];

Print[Style["  [BF-N=1] Done.", Darker[Green]]];


(* ----- AF2: BF N=2 ----- *)

Print[Style["\n====== BF N = 2 ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [BF-N=2] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "BF_N2_" <> stra <> "_pp_SLD",
                            qfiKey = "BF_N2_" <> stra <> "_pp_QFI"},
    curve = ScanCurve[$ppGrid, 2, stra, "SLD", sldKey];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats2}
];

Print[Style["  [BF-N=2] Done.", Darker[Green]]];


(* ----- AF3: BF N=3 ----- *)

Print[Style["\n====== BF N = 3 ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [BF-N=3] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "BF_N3_" <> stra <> "_pp_SLD",
                            qfiKey = "BF_N3_" <> stra <> "_pp_QFI"},
    curve = ScanCurve[$ppGrid, 3, stra, "SLD", sldKey];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats3}
];

Print[Style["  [BF-N=3] Done.", Darker[Green]]];


(* ----- AF4: BF N=4 — AutoSave: each point saved immediately ----- *)

Print[Style["\n====== BF N = 4 ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [BF-N=4] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "BF_N4_" <> stra <> "_pp_SLD",
                            qfiKey = "BF_N4_" <> stra <> "_pp_QFI"},
    curve = ScanCurve[$ppGrid, 4, stra, "SLD", sldKey, "AutoSave" -> True];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats4}
];

Print[Style["  [BF-N=4] Done.", Darker[Green]]];


(* ----- AF5: BF N=5 — AutoSave: each point saved immediately ----- *)

Print[Style["\n====== BF N = 5 ======", Bold, Larger, Darker[Blue]]];

Do[
  Print[Style["  [BF-N=5] Strategy = " <> stra, Bold, Darker[Cyan]]];
  Module[{curve, qfiCurve, sldKey = "BF_N5_" <> stra <> "_pp_SLD",
                            qfiKey = "BF_N5_" <> stra <> "_pp_QFI"},
    curve = ScanCurve[$ppGrid, 5, stra, "SLD", sldKey, "AutoSave" -> True];
    If[Length[curve] > 0,
      StoreCurve[sldKey, curve];
      qfiCurve = DeriveQFICurve[curve];
      StoreCurve[qfiKey, qfiCurve];
      Print[Style["    QFI derived (" <> ToString[Length[qfiCurve]] <> " pts).",
        Darker[Green]]],
      Print[Style["      (skipped)", Gray]]
    ]
  ],
  {stra, $strats5}
];

Print[Style["  [BF-N=5] Done.", Darker[Green]]];

Print[Style["\nPart A2 (Bit-flip) complete.", Bold, Larger, Darker[Green]]];

(* Restore GAD state *)
$dataDir          = $gadDataDir;
$scanDataFile     = $gadScanDataFile;
$channelComputeFunc = ComputeBoundGAD;



(* ############################################################################# *)
(*  Part B: PLOTTING                                                            *)
(* ############################################################################# *)

Print[Style["\n====== Part B: Plotting Section ======", Bold, Larger, Darker[Blue]]];

$plotDataDir = $dataDir;
LoadScanData[$plotDataDir];


(* ----- B1: N=1 (SLD + QFI) ----- *)

Print[Style["\n---------- B1: N=1 (SLD + QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N1_gg_SLD", "N1_gg_QFI"}];

SaveFigure[MakePlotV3[
  {"N1_gg_SLD", "N1_gg_QFI"},
  {"SLD", "QFI"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  N=1  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]] <>
    "  |  all strategies equivalent",
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N1_SLD_QFI_vs_gg.pdf"];

Print[Style["  [B1] Done.", Darker[Green]]];


(* ----- B2: N=2 (SLD for 3 strategies) ----- *)

Print[Style["\n---------- B2: N=2 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N2_Para_gg_SLD", "N2_FO_gg_SLD", "N2_ICO_gg_SLD"}];

SaveFigure[MakePlotV3[
  {"N2_Para_gg_SLD", "N2_FO_gg_SLD", "N2_ICO_gg_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=SLD  |  N=2  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N2_SLD_strategies_vs_gg.pdf"];

Print[Style["\n---------- B2: N=2 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N2_Para_gg_QFI", "N2_FO_gg_QFI", "N2_ICO_gg_QFI"}];

SaveFigure[MakePlotV3[
  {"N2_Para_gg_QFI", "N2_FO_gg_QFI", "N2_ICO_gg_QFI"},
  {"Para", "FO", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=QFI  |  N=2  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N2_QFI_strategies_vs_gg.pdf"];

Print[Style["  [B2] Done.", Darker[Green]]];


(* ----- B3: N=3 (SLD for 5 strategies) ----- *)

Print[Style["\n---------- B3: N=3 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N3_Para_gg_SLD", "N3_FO_gg_SLD", "N3_Sup_gg_SLD",
           "N3_QCQC_gg_SLD", "N3_ICO_gg_SLD"}];

SaveFigure[MakePlotV3[
  {"N3_Para_gg_SLD", "N3_FO_gg_SLD", "N3_Sup_gg_SLD",
   "N3_QCQC_gg_SLD", "N3_ICO_gg_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=SLD  |  N=3  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N3_SLD_all_strategies_vs_gg.pdf"];

Print[Style["\n---------- B3: N=3 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N3_Para_gg_QFI", "N3_FO_gg_QFI", "N3_Sup_gg_QFI",
           "N3_QCQC_gg_QFI", "N3_ICO_gg_QFI"}];

SaveFigure[MakePlotV3[
  {"N3_Para_gg_QFI", "N3_FO_gg_QFI", "N3_Sup_gg_QFI",
   "N3_QCQC_gg_QFI", "N3_ICO_gg_QFI"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=QFI  |  N=3  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N3_QFI_all_strategies_vs_gg.pdf"];

Print[Style["  [B3] Done.", Darker[Green]]];


(* ----- B4: N=4 (SLD for Para, ICO) ----- *)

Print[Style["\n---------- B4: N=4 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N4_Para_gg_SLD", "N4_ICO_gg_SLD"}];

SaveFigure[MakePlotV3[
  {"N4_Para_gg_SLD", "N4_ICO_gg_SLD"},
  {"Para", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=SLD  |  N=4  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N4_SLD_Para_ICO_vs_gg.pdf"];

Print[Style["\n---------- B4: N=4 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N4_Para_gg_QFI", "N4_ICO_gg_QFI"}];

SaveFigure[MakePlotV3[
  {"N4_Para_gg_QFI", "N4_ICO_gg_QFI"},
  {"Para", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=QFI  |  N=4  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N4_QFI_Para_ICO_vs_gg.pdf"];

Print[Style["  [B4] Done.", Darker[Green]]];


(* ----- B5: N=5 (SLD for Para, ICO) ----- *)

Print[Style["\n---------- B5: N=5 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N5_Para_gg_SLD", "N5_ICO_gg_SLD"}];

SaveFigure[MakePlotV3[
  {"N5_Para_gg_SLD", "N5_ICO_gg_SLD"},
  {"Para", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=SLD  |  N=5  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N5_SLD_Para_ICO_vs_gg.pdf"];

Print[Style["\n---------- B5: N=5 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"N5_Para_gg_QFI", "N5_ICO_gg_QFI"}];

SaveFigure[MakePlotV3[
  {"N5_Para_gg_QFI", "N5_ICO_gg_QFI"},
  {"Para", "ICO"},
  {},
  "\\gamma\\ (\\mathrm{GAD\\ rate})",
  "GAD+Rot  |  bound=QFI  |  N=5  |  omega=" <> ToString[$wwFixed] <>
    ", theta=" <> ToString[NumberForm[$ttFixed, {4, 3}]],
  Min[$ggGrid], Max[$ggGrid]
], "GAD_omega_v2_N5_QFI_Para_ICO_vs_gg.pdf"];

Print[Style["  [B5] Done.", Darker[Green]]];


(* ############################################################################# *)
(*  Part B2: BIT-FLIP PLOTTING                                                  *)
(* ############################################################################# *)

Print[Style["\n====== Part B2: Bit-flip Plotting Section ======", Bold, Larger, Darker[Blue]]];

(* Switch to BF data *)
$gadDataDirB    = $dataDir;
$gadScanFileB   = $scanDataFile;
$dataDir        = $bfDataDir;
$scanDataFile   = $bfScanDataFile;
LoadScanData[$dataDir];


(* ----- BF1: N=1 (SLD + QFI) ----- *)

Print[Style["\n---------- BF1: N=1 (SLD + QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N1_pp_SLD", "BF_N1_pp_QFI"}];

SaveFigure[MakePlotV3[
  {"BF_N1_pp_SLD", "BF_N1_pp_QFI"},
  {"SLD", "QFI"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  N=1  |  omega=" <> ToString[$wwFixed] <>
    "  |  all strategies equivalent",
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N1_SLD_QFI_vs_pp.pdf"];

Print[Style["  [BF1] Done.", Darker[Green]]];


(* ----- BF2: N=2 ----- *)

Print[Style["\n---------- BF2: N=2 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N2_Para_pp_SLD", "BF_N2_FO_pp_SLD", "BF_N2_ICO_pp_SLD"}];

SaveFigure[MakePlotV3[
  {"BF_N2_Para_pp_SLD", "BF_N2_FO_pp_SLD", "BF_N2_ICO_pp_SLD"},
  {"Para", "FO", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=SLD  |  N=2  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N2_SLD_strategies_vs_pp.pdf"];

Print[Style["\n---------- BF2: N=2 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N2_Para_pp_QFI", "BF_N2_FO_pp_QFI", "BF_N2_ICO_pp_QFI"}];

SaveFigure[MakePlotV3[
  {"BF_N2_Para_pp_QFI", "BF_N2_FO_pp_QFI", "BF_N2_ICO_pp_QFI"},
  {"Para", "FO", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=QFI  |  N=2  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N2_QFI_strategies_vs_pp.pdf"];

Print[Style["  [BF2] Done.", Darker[Green]]];


(* ----- BF3: N=3 ----- *)

Print[Style["\n---------- BF3: N=3 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N3_Para_pp_SLD", "BF_N3_FO_pp_SLD", "BF_N3_Sup_pp_SLD",
           "BF_N3_QCQC_pp_SLD", "BF_N3_ICO_pp_SLD"}];

SaveFigure[MakePlotV3[
  {"BF_N3_Para_pp_SLD", "BF_N3_FO_pp_SLD", "BF_N3_Sup_pp_SLD",
   "BF_N3_QCQC_pp_SLD", "BF_N3_ICO_pp_SLD"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=SLD  |  N=3  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N3_SLD_all_strategies_vs_pp.pdf"];

Print[Style["\n---------- BF3: N=3 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N3_Para_pp_QFI", "BF_N3_FO_pp_QFI", "BF_N3_Sup_pp_QFI",
           "BF_N3_QCQC_pp_QFI", "BF_N3_ICO_pp_QFI"}];

SaveFigure[MakePlotV3[
  {"BF_N3_Para_pp_QFI", "BF_N3_FO_pp_QFI", "BF_N3_Sup_pp_QFI",
   "BF_N3_QCQC_pp_QFI", "BF_N3_ICO_pp_QFI"},
  {"Para", "FO", "Sup", "QCQC", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=QFI  |  N=3  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N3_QFI_all_strategies_vs_pp.pdf"];

Print[Style["  [BF3] Done.", Darker[Green]]];


(* ----- BF4: N=4 ----- *)

Print[Style["\n---------- BF4: N=4 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N4_Para_pp_SLD", "BF_N4_ICO_pp_SLD"}];

SaveFigure[MakePlotV3[
  {"BF_N4_Para_pp_SLD", "BF_N4_ICO_pp_SLD"},
  {"Para", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=SLD  |  N=4  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N4_SLD_Para_ICO_vs_pp.pdf"];

Print[Style["\n---------- BF4: N=4 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N4_Para_pp_QFI", "BF_N4_ICO_pp_QFI"}];

SaveFigure[MakePlotV3[
  {"BF_N4_Para_pp_QFI", "BF_N4_ICO_pp_QFI"},
  {"Para", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=QFI  |  N=4  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N4_QFI_Para_ICO_vs_pp.pdf"];

Print[Style["  [BF4] Done.", Darker[Green]]];


(* ----- BF5: N=5 ----- *)

Print[Style["\n---------- BF5: N=5 (SLD) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N5_Para_pp_SLD", "BF_N5_ICO_pp_SLD"}];

SaveFigure[MakePlotV3[
  {"BF_N5_Para_pp_SLD", "BF_N5_ICO_pp_SLD"},
  {"Para", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=SLD  |  N=5  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N5_SLD_Para_ICO_vs_pp.pdf"];

Print[Style["\n---------- BF5: N=5 (QFI) ----------", Bold, Darker[Blue]]];

CheckKeys[{"BF_N5_Para_pp_QFI", "BF_N5_ICO_pp_QFI"}];

SaveFigure[MakePlotV3[
  {"BF_N5_Para_pp_QFI", "BF_N5_ICO_pp_QFI"},
  {"Para", "ICO"},
  {},
  "p\ (\mathrm{bit\text{-}flip\ prob})",
  "Bit-flip  |  bound=QFI  |  N=5  |  omega=" <> ToString[$wwFixed],
  Min[$ppGrid], Max[$ppGrid]
], "BF_omega_v2_N5_QFI_Para_ICO_vs_pp.pdf"];

Print[Style["  [BF5] Done.", Darker[Green]]];

Print[Style["\nPart B2 (Bit-flip) complete.", Bold, Larger, Darker[Green]]];

(* Restore GAD state for sanity-check *)
$dataDir      = $gadDataDirB;
$scanDataFile = $gadScanFileB;
LoadScanData[$dataDir];



(* ----- B6: Sanity-check table ----- *)

Print[Style["\n========== Sanity-check (gg=0.3) ==========", Bold, Darker[Blue]]];

Module[{ggTest = 0.3, Wchk, dWchk, tbl},
  {Wchk, dWchk} = kraustToWdW2[
    With[{gg = ggTest, tt = $ttFixed},
      Module[{K0, K1, K2, K3, U},
        U   = MatrixExp[-I \[Omega] PauliMatrix[3]];
        K0  = Cos[tt] {{1, 0}, {0, Sqrt[1 - gg]}} . U;
        K1  = Cos[tt] {{0, Sqrt[gg]}, {0, 0}} . U;
        K2  = Sin[tt] {{Sqrt[1 - gg], 0}, {0, 1}} . U;
        K3  = Sin[tt] {{0, 0}, {Sqrt[gg], 0}} . U;
        {K0, K1, K2, K3}
      ]],
    {\[Omega], $wwFixed}];

  (* N=1: ICO only; N=2: Para, FO, ICO; N=3: all 5 strategies *)
  tbl = Table[
    Module[{qnVal = qn, strats, r, verboseFlag},
      strats = If[qnVal == 1, {"ICO"},
      verboseFlag = If[qnVal >= 4, True, False];
        If[qnVal == 2, {"Para", "FO", "ICO"},
          If[qnVal <= 3, {"Para", "FO", "Sup", "QCQC", "ICO"},
            {"Para", "ICO"}]]];
      r = Quiet @ Check[
        SymmetricMetrologyUnifiedModule[Wchk, dWchk, qnVal, G0,
          #, "SLD", "Verbose" -> False],
        "Fail"] & /@ strats;
      If[NumericQ[#], NumberForm[Re[#], {8, 6}], Style["--", Red]] & /@ r
    ],
    {qn, {1, 2, 3, 4, 5}}
  ];

  (* Header: N\Strategy | ICO | Para | FO | Sup | QCQC | ICO (longest row = N=3) *)
  Print[Grid[
    Prepend[
      Join[
        {Prepend[tbl[[1]], "N=1"]},
        {Prepend[tbl[[2]], "N=2"]},
        {Prepend[tbl[[3]], "N=3"]},
        {Prepend[tbl[[4]], "N=4"]},
        {Prepend[tbl[[5]], "N=5"]}
      ],
      {Style["N \\ Strategy", Bold],"Para", "FO", "Sup", "QCQC", "ICO"}
    ],
    Frame -> All, FrameStyle -> Directive[Gray, Thin],
    Background -> {None, {Lighter[Blue, 0.9], {White, Lighter[Gray, 0.93]}}},
    Alignment -> Center, Spacings -> {2, 1.2}
  ]]
];


(* ----- Done ----- *)

Print[Style["\nGAD_omega_scan_v2_N45_v2.wl  --  ALL DONE.", Bold, Larger, Darker[Green]]];
Print[Style["Figures:    " <> $figDir, GrayLevel[0.45]]];
Print[Style["Data (GAD): " <> $gadDataDir, GrayLevel[0.45]]];
Print[Style["Data (BF):  " <> $bfDataDir, GrayLevel[0.45]]];

