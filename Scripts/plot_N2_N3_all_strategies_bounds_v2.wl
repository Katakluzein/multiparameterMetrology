(* ::Package:: *)

(* =========================================================================== *)
(*  plot_N2_N3_all_strategies_bounds_v2.wl                                 *)
(*  \:6bcf\:4e2a\:56fe\:5b8c\:5168\:72ec\:7acb\:4ee3\:7801\:ff0c\:65e0\:7edf\:4e00\:753b\:56fe\:51fd\:6570                                      *)
(*  \:626b\:63cf\:8303\:56f4\:660e\:786e\:6807\:6ce8\:5728\:6bcf\:4e2a\:56fe\:533a\:5757\:9876\:90e8\:ff0c\:65b9\:4fbf\:4fee\:6539                            *)
(*  \:91cd\:5408\:66f2\:7ebf\:81ea\:52a8\:5408\:5e76\:56fe\:4f8b                                                      *)
(*  \:7ebf\:7c97\:7ec6\:7528\:53d8\:91cf\:63a7\:5236\:ff0c\:4fee\:6539\:4e00\:5904\:5373\:53ef                                            *)
(*  \:6240\:6709\:9009\:9879\:660e\:786e\:5199\:51fa\:ff0c\:65b9\:4fbf\:540e\:7eed\:5ba2\:5236\:5316\:ff08\:653e\:5927/\:5b50\:56fe/inset\:ff09                     *)
(* =========================================================================== *)


(* =========================================================================== *)
(*  Section 0  Configuration                                                    *)
(* =========================================================================== *)

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

(* \:8f93\:51fa\:76ee\:5f55 *)
$figDir = FileNameJoin[{$packageRoot, "figures"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];


(* =========================================================================== *)
(*  Section 1  Helper Functions                                               *)
(* =========================================================================== *)

(* --- MaTeX \:652f\:6301 --- *)
$MaTeXLoaded = False;
Quiet @ Check[
  Needs["MaTeX`"];
  $MaTeXLoaded = True;,
  $MaTeXLoaded = False;
];

SafeTeX[tex_String] :=
  If[$MaTeXLoaded,
    Quiet @ Check[
      MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
      Style[tex, 13, FontFamily -> "Times"]
    ],
    Style[tex, 13, FontFamily -> "Times"]
  ];

(* --- \:52a0\:8f7d\:6570\:636e (\:652f\:6301 keyPrefix \:907f\:514d\:8de8\:4fe1\:9053 key \:51b2\:7a81) --- *)
$dataStore = <||>;

LoadChannelData[chName_String] :=
  Module[{info, path, loaded, prefix},
    info = $channels[chName];
    path = FileNameJoin[{$packageRoot, info["dataDir"], info["dataFile"]}];
    prefix = Lookup[info, "keyPrefix", None];
    Print[Style["[Load] " <> chName <> ": " <> path <> If[prefix =!= None, " (prefix: " <> prefix <> ")", ""], GrayLevel[0.45]]];
    If[!FileExistsQ[path],
      Print[Style["  [WARN] File not found: " <> path, Orange]];
      Return[]
    ];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded =!= $Failed && AssociationQ[loaded],
      Scan[
        ($dataStore[If[prefix =!= None, prefix <> #, #]] = loaded[#]) &,
        Keys[loaded]];
      Print[Style["  Loaded " <> ToString[Length[loaded]] <> " keys" <> If[prefix =!= None, " (with prefix " <> prefix <> ")", ""], Darker[Green]]],
      Print[Style["  [ERROR] Load failed: " <> path, Red]];
    ];
  ];

(* --- \:5224\:65ad\:4e24\:6761\:66f2\:7ebf\:662f\:5426\:6570\:503c\:91cd\:5408 --- *)
CurveIdenticalQ[c1_List, c2_List, tol_:1*^-6] :=
  Module[{p1, p2},
    If[!ListQ[c1] || !ListQ[c2], Return[False]];
    If[Length[c1] =!= Length[c2], Return[False]];
    p1 = Select[c1, ListQ[#] && Length[#] >= 2 &];
    p2 = Select[c2, ListQ[#] && Length[#] >= 2 &];
    If[Length[p1] =!= Length[p2], Return[False]];
    And @@ MapThread[
      Abs[#1[[1]] - #2[[1]]] < tol && Abs[#1[[2]] - #2[[2]]] < tol &,
      {p1, p2}]
  ];

(* --- \:5408\:5e76\:91cd\:5408\:66f2\:7ebf\:7684\:56fe\:4f8b --- *)
MergeIdenticalCurves[cls_List] :=
  Module[{groups = {}, merged = {}, i, j, found},
    (* cls = {{curve, label, style}, ...} *)
    For[i = 1, i <= Length[cls], i++,
      found = False;
      For[j = 1, j <= Length[groups], j++,
        If[CurveIdenticalQ[cls[[i, 1]], groups[[j, 1, 1]], 10^-6],
          AppendTo[groups[[j]], cls[[i]]];
          found = True;
          Break[]
        ]
      ];
      If[!found, AppendTo[groups, {cls[[i]]}]];
    ];
    (* build merged *)
    For[i = 1, i <= Length[groups], i++,
      If[Length[groups[[i]]] > 1,
(* \:5408\:5e76\:6807\:7b7e\:ff0c\:7528 "/" \:5206\:9694 *)
AppendTo[merged, {
  groups[[i, 1, 1]],
  Row[Riffle[Map[#[[2]] &, groups[[i]]], "/"],   (* \[LeftArrow] \:6539\:8fd9\:91cc *)
      BaseStyle -> {FontSize -> 11}],
  groups[[i, 1, 3]]}],
        (* \:5355\:6761\:66f2\:7ebf\:ff0c\:65e0\:9700\:5408\:5e76 *)
        AppendTo[merged, groups[[i, 1]]]
      ]
    ];
    merged
  ];


(* =========================================================================== *)
(*  Section 2  Channel Definitions (\:4ec5\:7528\:4e8e\:52a0\:8f7d\:6570\:636e)                          *)
(* =========================================================================== *)

$channels = <|
  "BFSandwich"  -> <| "dataDir"  -> "scan_data_bfsandwich_v1",
                       "dataFile" -> "BFSandwich_scan_v1_data.wl",
                       "keyPrefix" -> "BFS_" |>,
   "Z rotation AD"  -> <| "dataDir"  -> "scan_data_zrd_v4",
                       "dataFile" -> "ZRD_scan_v4_data.wl",
                       "keyPrefix" -> "ZRD_" |>,
  "AsymLeak"    -> <| "dataDir"  -> "scan_data_asymleak_v1",
                       "dataFile" -> "AsymLeak_scan_v1_data.wl" |>,
  "SU2AD"       -> <| "dataDir"  -> "scan_data_su2ad_v1",
                       "dataFile" -> "su2ad_scan_v1_data.wl" |>,
  "Unitary"     -> <| "dataDir"  -> "scan_data_unitary_v5",
                       "dataFile" -> "unitary_scan_v5_data.wl" |>,
  "PhaseCtrlAD" -> <| "dataDir"  -> "scan_data_phase_ctrl_ad_p1_v1",
                       "dataFile" -> "phase_ctrl_ad_p1_scan_v1_data.wl" |>
|>;


(* =========================================================================== *)
(*  Section 3  Load All Data                                                  *)
(* =========================================================================== *)

Print[Style["\n====== Loading All Data ======", Bold, Larger, Darker[Blue]]];

Scan[LoadChannelData, Keys[$channels]];

Print[Style["Done. Total keys in $dataStore: " <> ToString[Length[$dataStore]], Darker[Green]]];


(* =========================================================================== *)
(*  Section 4  N=2 Plots  (\:6bcf\:4e2a\:56fe\:5b8c\:5168\:72ec\:7acb\:4ee3\:7801)                              *)
(* =========================================================================== *)

Print[Style["\n====== N=2 Plots ======", Bold, Larger, Darker[Blue]]];


(* ------------------------------------------------------------------------- *)
(*  Plot 1  N=2  BFSandwich  p-sweep                                     *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: p in [0.05, 0.59]                                             *)
(*  \:4fee\:6539 xRange \:548c lineThickness \:5373\:53ef\:8c03\:6574                                   *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 1: N2 BFSandwich p-sweep", Bold, Darker[Cyan]]];

Module[{
    (* === \:7528\:6237\:4fee\:6539\:533a (\:4fee\:6539\:6b64\:5904\:5373\:53ef) ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,
    (* ================================================================ *)
    
    (* \:6570\:636e *)
    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    (* \:6837\:5f0f *)
    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    (* \:5408\:5e76\:56fe\:4f8b\:7528 *)
    allItems, merged,

    (* \:5206\:79bb\:7ebf\:56fe\:548c\:6563\:70b9 *)
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,

    linePlot, scatPlot, finalPlot, legend, fname
  },

  (* --- \:53d6\:6570\:636e --- *)
  paraSLD    = Lookup[$dataStore, "BFS_N2_Para_p_SLD",    {}];
  paraNH     = Lookup[$dataStore, "BFS_N2_Para_p_NH",     {}];
  paraHolevo = Lookup[$dataStore, "BFS_N2_Para_p_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "BFS_N2_Para_p_TCR",    {}];
  foSLD      = Lookup[$dataStore, "BFS_N2_FO_p_SLD",      {}];
  foNH       = Lookup[$dataStore, "BFS_N2_FO_p_NH",       {}];
  foHolevo   = Lookup[$dataStore, "BFS_N2_FO_p_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "BFS_N2_FO_p_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "BFS_N2_ICO_p_SLD",     {}];
  icoNH      = Lookup[$dataStore, "BFS_N2_ICO_p_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "BFS_N2_ICO_p_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "BFS_N2_ICO_p_TCR",     {}];

  (* --- \:5b9a\:4e49\:6837\:5f0f (\:540c\:7b56\:7565\:540c\:8272\:7cfb\:ff0c\:4e0d\:540c\:754c\:4e0d\:540c\:6df1\:6d45/\:7ebf\:578b) --- *)
  (*  Para: ColorData[97][1] = \:84dd\:8272\:7cfb *)
  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  (*  FO: ColorData[97][2] = \:6a59\:8272\:7cfb *)
  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  (*  ICO: ColorData[97][5] = \:7d2b\:8272\:7cfb *)
  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  (* --- \:6536\:96c6\:6240\:6709\:66f2\:7ebf\:7528\:4e8e\:5408\:5e76\:56fe\:4f8b --- *)
  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  (* --- \:5206\:79bb\:7ebf\:56fe\:548c\:6563\:70b9 --- *)
  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,    item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels,  item[[2]]],
        AppendTo[lineData,    item[[1]]];
        AppendTo[lineStyles,  item[[3]]];
        AppendTo[lineLabels,  item[[2]]]
      ]
    ], merged];

  (* --- \:753b\:7ebf\:56fe (\:6240\:6709\:9009\:9879\:660e\:786e\:5199\:51fa) --- *)
  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}
    ], Nothing];

  (* --- \:753b\:6563\:70b9 (\:6240\:6709\:9009\:9879\:660e\:786e\:5199\:51fa) --- *)
  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}
    ], Nothing];

  (* --- \:7ec4\:5408 (\:6240\:6709\:9009\:9879\:660e\:786e\:5199\:51fa) --- *)
  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}
  ];

  (* --- \:56fe\:4f8b (\:6240\:6709\:9009\:9879\:660e\:786e\:5199\:51fa) --- *)
  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{
            Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0, 0.5}, {1, 0.5}}]},
              ImageSize -> {40, 14}],
            lineLabels[[i]]},
            {i, Length[lineData]}],
          Table[{
            Graphics[{scatStyles[[j]], AbsolutePointSize[5],
              Point[{0.5, 0.5}]}, ImageSize -> {40, 14}],
            scatLabels[[j]]},
            {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  (* --- \:5bfc\:51fa --- *)
  fname = FileNameJoin[{$figDir, "N2_All_BFSandwich_p.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];

  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 2  N=2  BFSandwich  theta-sweep                                 *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: theta in [0.1, 3.0]                                           *)
(*  \:4fee\:6539 xRange \:548c lineThickness \:5373\:53ef\:8c03\:6574                                   *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 2: N2 BFSandwich theta-sweep", Bold, Darker[Cyan]]];

Module[{
    (* === \:7528\:6237\:4fee\:6539\:533a ============================== *)
    xRange        = {{0.1, 3.0}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,
    (* ========================================== *)
    
    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "BFS_N2_Para_theta_SLD",    {}];
  paraNH     = Lookup[$dataStore, "BFS_N2_Para_theta_NH",     {}];
  paraHolevo = Lookup[$dataStore, "BFS_N2_Para_theta_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "BFS_N2_Para_theta_TCR",    {}];
  foSLD      = Lookup[$dataStore, "BFS_N2_FO_theta_SLD",      {}];
  foNH       = Lookup[$dataStore, "BFS_N2_FO_theta_NH",       {}];
  foHolevo   = Lookup[$dataStore, "BFS_N2_FO_theta_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "BFS_N2_FO_theta_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "BFS_N2_ICO_theta_SLD",     {}];
  icoNH      = Lookup[$dataStore, "BFS_N2_ICO_theta_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "BFS_N2_ICO_theta_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "BFS_N2_ICO_theta_TCR",     {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,   item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels, item[[2]]],
        AppendTo[lineData,   item[[1]]];
        AppendTo[lineStyles, item[[3]]];
        AppendTo[lineLabels, item[[2]]]
      ]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\theta"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                     ImageSize->{40,14}], lineLabels[[i]]},
                {i, Length[lineData]}],
          Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5],
                     Point[{0.5,0.5}]}, ImageSize->{40,14}],
                scatLabels[[j]]},
                {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N2_All_BFSandwich_theta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 3  N=2  AsymLeak  gam-sweep                                     *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: gam in [0.1, 0.8]                                            *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 3: N2 AsymLeak gam-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.1, 0.8}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,

    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "N2_Para_gam_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N2_Para_gam_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N2_Para_gam_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "N2_Para_gam_TCR",    {}];
  foSLD      = Lookup[$dataStore, "N2_FO_gam_SLD",      {}];
  foNH       = Lookup[$dataStore, "N2_FO_gam_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N2_FO_gam_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "N2_FO_gam_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "N2_ICO_gam_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N2_ICO_gam_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N2_ICO_gam_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "N2_ICO_gam_TCR",     {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,   item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels, item[[2]]],
        AppendTo[lineData,   item[[1]]];
        AppendTo[lineStyles, item[[3]]];
        AppendTo[lineLabels, item[[2]]]
      ]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{AsymLeak},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                     ImageSize->{40,14}], lineLabels[[i]]},
                {i, Length[lineData]}],
          Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5],
                     Point[{0.5,0.5}]}, ImageSize->{40,14}],
                scatLabels[[j]]},
                {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N2_All_AsymLeak_gam.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 4  N=2  SU2AD  gamma-sweep                                         *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: gamma in [0.1, 0.6]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 4: N2 SU2AD gamma-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 0.6}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,

    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "N2_Para_gamma_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N2_Para_gamma_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N2_Para_gamma_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "N2_Para_gamma_TCR",    {}];
  foSLD      = Lookup[$dataStore, "N2_FO_gamma_SLD",      {}];
  foNH       = Lookup[$dataStore, "N2_FO_gamma_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N2_FO_gamma_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "N2_FO_gamma_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "N2_ICO_gamma_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N2_ICO_gamma_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N2_ICO_gamma_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "N2_ICO_gamma_TCR",     {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,   item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels, item[[2]]],
        AppendTo[lineData,   item[[1]]];
        AppendTo[lineStyles, item[[3]]];
        AppendTo[lineLabels, item[[2]]]
      ]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{SU2AD},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                     ImageSize->{40,14}], lineLabels[[i]]},
                {i, Length[lineData]}],
          Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5],
                     Point[{0.5,0.5}]}, ImageSize->{40,14}],
                scatLabels[[j]]},
                {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N2_All_SU2AD_gamma.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 5  N=2  Unitary  B-sweep                                         *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: B in [0.05, 1.0]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 5: N2 Unitary B-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 1.0}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,

    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "N2_Para_B_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N2_Para_B_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N2_Para_B_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "N2_Para_B_TCR",    {}];
  foSLD      = Lookup[$dataStore, "N2_FO_B_SLD",      {}];
  foNH       = Lookup[$dataStore, "N2_FO_B_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N2_FO_B_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "N2_FO_B_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "N2_ICO_B_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N2_ICO_B_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N2_ICO_B_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "N2_ICO_B_TCR",     {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,   item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels, item[[2]]],
        AppendTo[lineData,   item[[1]]];
        AppendTo[lineStyles, item[[3]]];
        AppendTo[lineLabels, item[[2]]]
      ]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["B"],
       Style[SafeTeX["\\mathrm{Unitary},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                     ImageSize->{40,14}], lineLabels[[i]]},
                {i, Length[lineData]}],
          Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5],
                     Point[{0.5,0.5}]}, ImageSize->{40,14}],
                scatLabels[[j]]},
                {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N2_All_Unitary_B.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 5.5  N=2  Z rotation AD  p-sweep                           *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO                                                    *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\:8303\:56f4: p in [0.05, 0.59]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 5.5: N=2 Z rotation AD p-sweep", Bold, Darker[Cyan]]];

Module[{
    (* === \:7528\:6237\:4fee\:6539\:533a ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.0030,
    scatterSize   = 0.015,
    (* ========================================== *)
    
    (* \:6570\:636e *)
    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,
    
    (* \:6837\:5f0f *)
    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,
    
    (* \:5408\:5e76\:66f2\:7ebf\:7528 *)
    allItems, merged,
    
    (* \:753b\:7ebf\:548c\:6563\:70b9 *)
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    
    linePlot, scatPlot, finalPlot, legend, fname
  },
  
  (* --- \:8bfb\:6570\:636e --- *)
  paraSLD    = Lookup[$dataStore, "ZRD_N2_Para_p_SLD",    {}];
  paraNH     = Lookup[$dataStore, "ZRD_N2_Para_p_NH",     {}];
  paraHolevo = Lookup[$dataStore, "ZRD_N2_Para_p_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "ZRD_N2_Para_p_TCR",    {}];
  foSLD      = Lookup[$dataStore, "ZRD_N2_FO_p_SLD",      {}];
  foNH       = Lookup[$dataStore, "ZRD_N2_FO_p_NH",       {}];
  foHolevo   = Lookup[$dataStore, "ZRD_N2_FO_p_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "ZRD_N2_FO_p_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "ZRD_N2_ICO_p_SLD",     {}];
  icoNH      = Lookup[$dataStore, "ZRD_N2_ICO_p_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "ZRD_N2_ICO_p_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "ZRD_N2_ICO_p_TCR",     {}];
  
  (* --- \:5b9a\:4e49\:6837\:5f0f (\:540c\:7b56\:7565\:540c\:8272\:7cfb\:ff0c\:4e0d\:540c\:754c\:4e0d\:540c\:7ebf\:578b/\:7c97\:7ec6) --- *)
  (*  Para: ColorData[97][1] = \:84dd\:8272\:7cfb *)
  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];
  
  (*  FO: ColorData[97][2] = \:6a59\:8272\:7cfb *)
  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];
  
  (*  ICO: ColorData[97][5] = \:7d2b\:8272\:7cfb *)
  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];
  
  (* --- \:5408\:5e76\:66f2\:7ebf\:7528\:5217\:8868 --- *)
  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];
  
  merged = MergeIdenticalCurves[allItems];
  
  (* --- \:5206\:79bb\:753b\:7ebf\:548c\:6563\:70b9 --- *)
  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,    item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels,  item[[2]]],
        AppendTo[lineData,    item[[1]]];
        AppendTo[lineStyles,  item[[3]]];
        AppendTo[lineLabels,  item[[2]]]
      ]
    ], merged];
  
  (* --- \:753b\:7ebf\:56fe --- *)
  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}
    ], Nothing];
  
  (* --- \:6563\:70b9\:56fe --- *)
  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle    -> scatStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}
    ], Nothing];
  
  (* --- \:7ec4\:5408 --- *)
  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p"],
       Style[SafeTeX["\\mathrm{Z\\ rotation\\ AD},\\ N=2"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}
  ];
  
  (* --- \:56fe\:4f8b --- *)

  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                     ImageSize->{40,14}], lineLabels[[i]]},
                {i, Length[lineData]}],
          Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5],
                     Point[{0.5,0.5}]}, ImageSize->{40,14}],
                scatLabels[[j]]},
                {j, Length[scatData]}]],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];
    
  finalPlot = Legended[finalPlot, legend];
  
  (* --- \:5bfc\:51fa --- *)
  fname = FileNameJoin[{$figDir, "N2_All_ZRD_p.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  
  finalPlot
];


Print[Style["\n====== N=2 Plots Done ======", Bold, Darker[Green]]];


(* =========================================================================== *)
(*  Section 5  N=3 Plots  (\:6bcf\:4e2a\:56fe\:5b8c\:5168\:72ec\:7acb\:4ee3\:7801)                              *)
(* =========================================================================== *)
(*  N=3 \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                    *)
(*  N=3 \:754c:   SLD, NH, Holevo   (\:65e0 TCR, \:65e0 DPS2)                        *)
(* =========================================================================== *)

Print[Style["\n====== N=3 Plots ======", Bold, Larger, Darker[Blue]]];


(* ------------------------------------------------------------------------- *)
(*  Plot 6  N=3  BFSandwich  p-sweep                                     *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                        *)
(*  \:754c:   SLD, NH, Holevo                                                 *)
(*  x\:8303\:56f4: p in [0.05, 0.59]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 6: N3 BFSandwich p-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.0030,

    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    linePlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "BFS_N3_Para_p_SLD",    {}];
  paraNH     = Lookup[$dataStore, "BFS_N3_Para_p_NH",     {}];
  paraHolevo = Lookup[$dataStore, "BFS_N3_Para_p_Holevo", {}];
  foSLD      = Lookup[$dataStore, "BFS_N3_FO_p_SLD",      {}];
  foNH       = Lookup[$dataStore, "BFS_N3_FO_p_NH",       {}];
  foHolevo   = Lookup[$dataStore, "BFS_N3_FO_p_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "BFS_N3_Sup_p_SLD",     {}];
  supNH      = Lookup[$dataStore, "BFS_N3_Sup_p_NH",      {}];
  supHolevo  = Lookup[$dataStore, "BFS_N3_Sup_p_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "BFS_N3_QCQC_p_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "BFS_N3_QCQC_p_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "BFS_N3_QCQC_p_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "BFS_N3_ICO_p_SLD",     {}];
  icoNH      = Lookup[$dataStore, "BFS_N3_ICO_p_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "BFS_N3_ICO_p_Holevo",  {}];

  (*  Para: ColorData[97][1] *)
  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  (*  FO: ColorData[97][2] *)
  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  (*  Sup: ColorData[97][3] *)
  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  (*  QCQC: ColorData[97][4] *)
  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  (*  ICO: ColorData[97][5] *)
  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],     supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],      supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],  supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],    qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],     qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"], qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\ N=3"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                   ImageSize->{40,14}], lineLabels[[i]]},
              {i, Length[lineData]}],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N3_All_BFSandwich_p.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 7  N=3  BFSandwich  theta-sweep                                 *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                        *)
(*  \:754c:   SLD, NH, Holevo                                                 *)
(*  x\:8303\:56f4: theta in [0.1, 3.0]                                           *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 7: N3 BFSandwich theta-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.1, 3.0}, Automatic},
    lineThickness = 0.0030,

    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    linePlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "BFS_N3_Para_theta_SLD",    {}];
  paraNH     = Lookup[$dataStore, "BFS_N3_Para_theta_NH",     {}];
  paraHolevo = Lookup[$dataStore, "BFS_N3_Para_theta_Holevo", {}];
  foSLD      = Lookup[$dataStore, "BFS_N3_FO_theta_SLD",      {}];
  foNH       = Lookup[$dataStore, "BFS_N3_FO_theta_NH",       {}];
  foHolevo   = Lookup[$dataStore, "BFS_N3_FO_theta_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "BFS_N3_Sup_theta_SLD",     {}];
  supNH      = Lookup[$dataStore, "BFS_N3_Sup_theta_NH",      {}];
  supHolevo  = Lookup[$dataStore, "BFS_N3_Sup_theta_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "BFS_N3_QCQC_theta_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "BFS_N3_QCQC_theta_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "BFS_N3_QCQC_theta_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "BFS_N3_ICO_theta_SLD",     {}];
  icoNH      = Lookup[$dataStore, "BFS_N3_ICO_theta_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "BFS_N3_ICO_theta_Holevo",  {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],     supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],      supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],  supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],    qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],     qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"], qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\theta"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\ N=3"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                   ImageSize->{40,14}], lineLabels[[i]]},
              {i, Length[lineData]}],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N3_All_BFSandwich_theta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(*(* ------------------------------------------------------------------------- *)
(*  Plot 8  N=3  AsymLeak  gam-sweep                                   *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                        *)
(*  \:754c:   SLD, NH, Holevo                                                 *)
(*  x\:8303\:56f4: gam in [0.1, 0.8]                                            *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 8: N3 AsymLeak gam-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.1, 0.8}, Automatic},
    lineThickness = 0.005,

    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    linePlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "N3_Para_gam_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N3_Para_gam_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N3_Para_gam_Holevo", {}];
  foSLD      = Lookup[$dataStore, "N3_FO_gam_SLD",      {}];
  foNH       = Lookup[$dataStore, "N3_FO_gam_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N3_FO_gam_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "N3_Sup_gam_SLD",     {}];
  supNH      = Lookup[$dataStore, "N3_Sup_gam_NH",      {}];
  supHolevo  = Lookup[$dataStore, "N3_Sup_gam_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "N3_QCQC_gam_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "N3_QCQC_gam_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "N3_QCQC_gam_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "N3_ICO_gam_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N3_ICO_gam_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N3_ICO_gam_Holevo",  {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],     supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],      supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],  supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],    qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],     qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"], qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{AsymLeak},\\ N=3"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                   ImageSize->{40,14}], lineLabels[[i]]},
              {i, Length[lineData]}],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N3_All_AsymLeak_gam.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];*)


(* ------------------------------------------------------------------------- *)
(*  Plot 9  N=3  SU2AD  gamma-sweep                                       *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                        *)
(*  \:754c:   SLD, NH, Holevo                                                 *)
(*  x\:8303\:56f4: gamma in [0.1, 0.6]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 9: N3 SU2AD gamma-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 0.6}, Automatic},
    lineThickness = 0.0030,

    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    linePlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "N3_Para_gamma_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N3_Para_gamma_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N3_Para_gamma_Holevo", {}];
  foSLD      = Lookup[$dataStore, "N3_FO_gamma_SLD",      {}];
  foNH       = Lookup[$dataStore, "N3_FO_gamma_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N3_FO_gamma_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "N3_Sup_gamma_SLD",     {}];
  supNH      = Lookup[$dataStore, "N3_Sup_gamma_NH",      {}];
  supHolevo  = Lookup[$dataStore, "N3_Sup_gamma_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "N3_QCQC_gamma_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "N3_QCQC_gamma_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "N3_QCQC_gamma_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "N3_ICO_gamma_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N3_ICO_gamma_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N3_ICO_gamma_Holevo",  {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],     supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],      supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],  supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],    qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],     qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"], qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{SU2AD},\\ N=3"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                   ImageSize->{40,14}], lineLabels[[i]]},
              {i, Length[lineData]}],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N3_All_SU2AD_gamma.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 9.5  N=3  Z rotation AD  p-sweep                             *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, Sup, QCQC, ICO                                        *)
(*  \:754c:   SLD, NH, Holevo   (\:65e0 TCR, \:65e0 DPS2)                        *)
(*  x\:8303\:56f4: p in [0.05, 0.59]                                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 9.5: N3 Z rotation AD p-sweep", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.0030,

    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    allItems, merged,
    lineData, lineStyles, lineLabels,
    linePlot, finalPlot, legend, fname
  },

  paraSLD    = Lookup[$dataStore, "ZRD_N3_Para_p_SLD",    {}];
  paraNH     = Lookup[$dataStore, "ZRD_N3_Para_p_NH",     {}];
  paraHolevo = Lookup[$dataStore, "ZRD_N3_Para_p_Holevo", {}];
  foSLD      = Lookup[$dataStore, "ZRD_N3_FO_p_SLD",      {}];
  foNH       = Lookup[$dataStore, "ZRD_N3_FO_p_NH",       {}];
  foHolevo   = Lookup[$dataStore, "ZRD_N3_FO_p_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "ZRD_N3_Sup_p_SLD",     {}];
  supNH      = Lookup[$dataStore, "ZRD_N3_Sup_p_NH",      {}];
  supHolevo  = Lookup[$dataStore, "ZRD_N3_Sup_p_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "ZRD_N3_QCQC_p_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "ZRD_N3_QCQC_p_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "ZRD_N3_QCQC_p_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "ZRD_N3_ICO_p_SLD",     {}];
  icoNH      = Lookup[$dataStore, "ZRD_N3_ICO_p_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "ZRD_N3_ICO_p_Holevo",  {}];

  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],     supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],      supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],  supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],    qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],     qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"], qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"], icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle    -> lineStyles,
      PlotRange   -> All,
      Frame       -> False,
      Axes        -> False,
      ImageSize   -> {700, 440}],
    Nothing];

  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p"],
       Style[SafeTeX["\\mathrm{Z\\ rotation\\ AD},\\ N=3"], 11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines   -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Placed[
    Framed[
      Grid[
        Table[{Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0,0.5},{1,0.5}}]},
                   ImageSize->{40,14}], lineLabels[[i]]},
              {i, Length[lineData]}],
        Spacings -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  fname = FileNameJoin[{$figDir, "N3_All_ZRD_p.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];
  finalPlot
];


Print[Style["\n====== N=3 Plots Done ======", Bold, Darker[Green]]];


(* =========================================================================== *)
(*  Section 6  PhaseCtrlAD Plots  (\:6bcf\:4e2a\:56fe\:5b8c\:5168\:72ec\:7acb\:4ee3\:7801)                        *)
(*  \:4fe1\:9053: Phase-Ctrl-AD(\[Omega], p1), q=0.25 \:56fa\:5b9a, \[Omega]=0.5 \:56fa\:5b9a                                     *)
(*  \:626b\:63cf\u53c2\:6570: p1 \in [0.05, 0.60], \:6b65\:957f 0.025                                  *)
(*  \:4f30\:8ba1\:53c2\:6570: \[Omega], p1 (\:5171 2 \:4e2a), G0 = I[2]                                      *)
(* =========================================================================== *)

Print[Style["\n====== PhaseCtrlAD Plots ======", Bold, Larger, Darker[Blue]]];


(* ------------------------------------------------------------------------- *)
(*  Plot 10  N=2  PhaseCtrlAD  p1-sweep                                      *)
(* ------------------------------------------------------------------------- *)
(*  \:7b56\:7565: Para, FO, ICO  (\:9000\:5316\u89c4\u5219: Sup/QCQC/ICO \u5408\u5e76\u4e3a ICO)                *)
(*  \:754c:   SLD, NH, Holevo, TCR                                            *)
(*  x\u8303\u56f4: p1 \in [0.05, 0.60]   (\u6765\u81ea $p1Grid = Range[0.05, 0.60, 0.025])     *)
(*  \u5b50\u6807\u9898: PhaseCtrlAD(\u03c9=0.5, q=0.25), N=2                                  *)
(*  \u4fee\u6539 xRange / lineThickness / scatterSize \u5373\u53ef\u8c03\u6574                          *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 10: N2 PhaseCtrlAD p1-sweep", Bold, Darker[Cyan]]];

Module[{
    (* === \u7528\u6237\u4fee\u6539\u533a (\u4fee\u6539\u6b64\u5904\u5373\u53ef) ============================== *)
    xRange        = {{0.05, 0.60}, Automatic},  (* p1 \u626b\u63cf\u8303\u56f4: [0.05, 0.60] *)
    lineThickness = 0.0030,
    scatterSize   = 0.015,
    (* ================================================================ *)

    (* \u6570\u636e *)
    paraSLD, paraNH, paraHolevo, paraTCR,
    foSLD, foNH, foHolevo, foTCR,
    icoSLD, icoNH, icoHolevo, icoTCR,

    (* \u6837\u5f0f *)
    paraSLDSt, paraNHSt, paraHolevoSt, paraTCRSt,
    foSLDSt, foNHSt, foHolevoSt, foTCRSt,
    icoSLDSt, icoNHSt, icoHolevoSt, icoTCRSt,

    (* \u5408\u5e76\u56fe\u4f8b\u7528 *)
    allItems, merged,

    (* \u5206\u79bb\u7ebf\u56fe\u548c\u6563\u70b9 *)
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,

    linePlot, scatPlot, finalPlot, legend, fname
  },

  (* --- \u53d6\u6570\u636e: key \u683c\u5f0f "N2_{Strategy}_p1_{Bound}" --- *)
  paraSLD    = Lookup[$dataStore, "N2_Para_p1_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N2_Para_p1_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N2_Para_p1_Holevo", {}];
  paraTCR    = Lookup[$dataStore, "N2_Para_p1_TCR",    {}];
  foSLD      = Lookup[$dataStore, "N2_FO_p1_SLD",      {}];
  foNH       = Lookup[$dataStore, "N2_FO_p1_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N2_FO_p1_Holevo",   {}];
  foTCR      = Lookup[$dataStore, "N2_FO_p1_TCR",      {}];
  icoSLD     = Lookup[$dataStore, "N2_ICO_p1_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N2_ICO_p1_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N2_ICO_p1_Holevo",  {}];
  icoTCR     = Lookup[$dataStore, "N2_ICO_p1_TCR",     {}];

  (* --- \u5b9a\u4e49\u6837\u5f0f (\u540c\u7b56\u7565\u540c\u8272\u7cfb\uff0c\u4e0d\u540c\u754c\u4e0d\u540c\u6df1\u6d45/\u7ebf\u578b) --- *)
  (*  Para: ColorData[97][1] = \u84dd\u8272\u7cfb *)
  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];
  paraTCRSt    = Directive[Lighter[ColorData[97][1], 0.3], PointSize[scatterSize]];

  (*  FO: ColorData[97][2] = \u6a59\u8272\u7cfb *)
  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];
  foTCRSt    = Directive[Lighter[ColorData[97][2], 0.3], PointSize[scatterSize]];

  (*  ICO: ColorData[97][5] = \u7d2b\u8272\u7cfb *)
  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];
  icoTCRSt    = Directive[Lighter[ColorData[97][5], 0.3], PointSize[scatterSize]];

  (* --- \u6536\u96c6\u6240\u6709\u66f2\u7ebf\u7528\u4e8e\u5408\u5e76\u56fe\u4f8b --- *)
  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],    paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],     paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"], paraHolevoSt},
    {paraTCR,    SafeTeX["\\mathrm{Para\\text{-}TCR}"],    paraTCRSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],      foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],       foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],   foHolevoSt},
    {foTCR,      SafeTeX["\\mathrm{FO\\text{-}TCR}"],      foTCRSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],     icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],      icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HN}"],  icoHolevoSt},
    {icoTCR,     SafeTeX["\\mathrm{ICO\\text{-}TCR}"],     icoTCRSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  (* --- \u5206\u79bb\u7ebf\u56fe\u548c\u6563\u70b9 --- *)
  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
  Scan[
    Function[item,
      If[MatchQ[item[[3]], _Directive] &&
         MemberQ[item[[3]], PointSize[_], Infinity],
        AppendTo[scatData,   item[[1]]];
        AppendTo[scatStyles, item[[3]]];
        AppendTo[scatLabels, item[[2]]],
        AppendTo[lineData,   item[[1]]];
        AppendTo[lineStyles, item[[3]]];
        AppendTo[lineLabels, item[[2]]]
      ]
    ], merged];

  (* --- \u753b\u7ebf\u56fe (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle  -> lineStyles,
      PlotRange  -> All,
      Frame      -> False,
      Axes       -> False,
      ImageSize  -> {700, 440}
    ], Nothing];

  (* --- \u753b\u6563\u70b9 (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  scatPlot = If[Length[scatData] > 0,
    ListPlot[scatData,
      PlotStyle  -> scatStyles,
      PlotRange  -> All,
      Frame      -> False,
      Axes       -> False,
      ImageSize  -> {700, 440}
    ], Nothing];

  (* --- \u7ec4\u5408 (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    If[Head[scatPlot] === Graphics, scatPlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p_1"],
       Style[SafeTeX["\\mathrm{PhaseCtrlAD}(\\omega{=}0.5,\\,q{=}0.25),\\ N{=}2"],
         11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines    -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  (* --- \u56fe\u4f8b (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  legend = Placed[
    Framed[
      Grid[
        Join[
          Table[{
            Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0, 0.5}, {1, 0.5}}]},
              ImageSize -> {40, 14}],
            lineLabels[[i]]},
            {i, Length[lineData]}],
          Table[{
            Graphics[{scatStyles[[j]], AbsolutePointSize[5],
              Point[{0.5, 0.5}]}, ImageSize -> {40, 14}],
            scatLabels[[j]]},
            {j, Length[scatData]}]],
        Spacings  -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  (* --- \u5bfc\u51fa --- *)
  fname = FileNameJoin[{$figDir, "N2_All_PhaseCtrlAD_p1.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];

  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 11  N=3  PhaseCtrlAD  p1-sweep                                      *)
(* ------------------------------------------------------------------------- *)
(*  \u7b56\u7565: Para, FO, Sup, QCQC, ICO  (\u5168\u90e8 5 \u79cd\u7b56\u7565)                          *)
(*  \u754c:   SLD, NH, Holevo  (N=3 \u4e0d\u8ba1\u7b97 TCR / DPS2)                    *)
(*  x\u8303\u56f4: p1 \in [0.05, 0.60]   (\u6765\u81ea $p1Grid = Range[0.05, 0.60, 0.025])     *)
(*  \u5b50\u6807\u9898: PhaseCtrlAD(\u03c9=0.5, q=0.25), N=3                                  *)
(*  \u4fee\u6539 xRange / lineThickness \u5373\u53ef\u8c03\u6574                                    *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 11: N3 PhaseCtrlAD p1-sweep", Bold, Darker[Cyan]]];

Module[{
    (* === \u7528\u6237\u4fee\u6539\u533a (\u4fee\u6539\u6b64\u5904\u5373\u53ef) ============================== *)
    xRange        = {{0.05, 0.60}, Automatic},  (* p1 \u626b\u63cf\u8303\u56f4: [0.05, 0.60] *)
    lineThickness = 0.0030,
    (* ================================================================ *)

    (* \u6570\u636e *)
    paraSLD, paraNH, paraHolevo,
    foSLD, foNH, foHolevo,
    supSLD, supNH, supHolevo,
    qcqcSLD, qcqcNH, qcqcHolevo,
    icoSLD, icoNH, icoHolevo,

    (* \u6837\u5f0f *)
    paraSLDSt, paraNHSt, paraHolevoSt,
    foSLDSt, foNHSt, foHolevoSt,
    supSLDSt, supNHSt, supHolevoSt,
    qcqcSLDSt, qcqcNHSt, qcqcHolevoSt,
    icoSLDSt, icoNHSt, icoHolevoSt,

    (* \u5408\u5e76\u56fe\u4f8b\u7528 *)
    allItems, merged,

    (* \u53ea\u6709\u7ebf\u56fe\uff0cN=3 \u65e0\u6563\u70b9 *)
    lineData, lineStyles, lineLabels,

    linePlot, finalPlot, legend, fname
  },

  (* --- \u53d6\u6570\u636e: key \u683c\u5f0f "N3_{Strategy}_p1_{Bound}" --- *)
  paraSLD    = Lookup[$dataStore, "N3_Para_p1_SLD",    {}];
  paraNH     = Lookup[$dataStore, "N3_Para_p1_NH",     {}];
  paraHolevo = Lookup[$dataStore, "N3_Para_p1_Holevo", {}];
  foSLD      = Lookup[$dataStore, "N3_FO_p1_SLD",      {}];
  foNH       = Lookup[$dataStore, "N3_FO_p1_NH",       {}];
  foHolevo   = Lookup[$dataStore, "N3_FO_p1_Holevo",   {}];
  supSLD     = Lookup[$dataStore, "N3_Sup_p1_SLD",     {}];
  supNH      = Lookup[$dataStore, "N3_Sup_p1_NH",      {}];
  supHolevo  = Lookup[$dataStore, "N3_Sup_p1_Holevo",  {}];
  qcqcSLD    = Lookup[$dataStore, "N3_QCQC_p1_SLD",    {}];
  qcqcNH     = Lookup[$dataStore, "N3_QCQC_p1_NH",     {}];
  qcqcHolevo = Lookup[$dataStore, "N3_QCQC_p1_Holevo", {}];
  icoSLD     = Lookup[$dataStore, "N3_ICO_p1_SLD",     {}];
  icoNH      = Lookup[$dataStore, "N3_ICO_p1_NH",      {}];
  icoHolevo  = Lookup[$dataStore, "N3_ICO_p1_Holevo",  {}];

  (* --- \u5b9a\u4e49\u6837\u5f0f --- *)
  (*  Para: ColorData[97][1] = \u84dd\u8272\u7cfb *)
  paraSLDSt    = Directive[ColorData[97][1], Thickness[lineThickness]];
  paraNHSt     = Directive[ColorData[97][1], Dashed, Thickness[lineThickness]];
  paraHolevoSt = Directive[Lighter[ColorData[97][1], 0.15], DotDashed, Thickness[lineThickness]];

  (*  FO: ColorData[97][2] = \u6a59\u8272\u7cfb *)
  foSLDSt    = Directive[ColorData[97][2], Thickness[lineThickness]];
  foNHSt     = Directive[ColorData[97][2], Dashed, Thickness[lineThickness]];
  foHolevoSt = Directive[Lighter[ColorData[97][2], 0.15], DotDashed, Thickness[lineThickness]];

  (*  Sup: ColorData[97][3] = \u7ef\:633f\u8272\u7cfb *)
  supSLDSt    = Directive[ColorData[97][3], Thickness[lineThickness]];
  supNHSt     = Directive[ColorData[97][3], Dashed, Thickness[lineThickness]];
  supHolevoSt = Directive[Lighter[ColorData[97][3], 0.15], DotDashed, Thickness[lineThickness]];

  (*  QCQC: ColorData[97][4] = \u7ea2\u8272\u7cfb *)
  qcqcSLDSt    = Directive[ColorData[97][4], Thickness[lineThickness]];
  qcqcNHSt     = Directive[ColorData[97][4], Dashed, Thickness[lineThickness]];
  qcqcHolevoSt = Directive[Lighter[ColorData[97][4], 0.15], DotDashed, Thickness[lineThickness]];

  (*  ICO: ColorData[97][5] = \u7d2b\u8272\u7cfb *)
  icoSLDSt    = Directive[ColorData[97][5], Thickness[lineThickness]];
  icoNHSt     = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  icoHolevoSt = Directive[Lighter[ColorData[97][5], 0.15], DotDashed, Thickness[lineThickness]];

  (* --- \u6536\u96c6\u6240\u6709\u66f2\u7ebf\u7528\u4e8e\u5408\u5e76\u56fe\u4f8b --- *)
  allItems = DeleteCases[{
    {paraSLD,    SafeTeX["\\mathrm{Para\\text{-}SLD}"],     paraSLDSt},
    {paraNH,     SafeTeX["\\mathrm{Para\\text{-}NH}"],      paraNHSt},
    {paraHolevo, SafeTeX["\\mathrm{Para\\text{-}HN}"],  paraHolevoSt},
    {foSLD,      SafeTeX["\\mathrm{FO\\text{-}SLD}"],       foSLDSt},
    {foNH,       SafeTeX["\\mathrm{FO\\text{-}NH}"],        foNHSt},
    {foHolevo,   SafeTeX["\\mathrm{FO\\text{-}HN}"],    foHolevoSt},
    {supSLD,     SafeTeX["\\mathrm{Sup\\text{-}SLD}"],      supSLDSt},
    {supNH,      SafeTeX["\\mathrm{Sup\\text{-}NH}"],       supNHSt},
    {supHolevo,  SafeTeX["\\mathrm{Sup\\text{-}HN}"],   supHolevoSt},
    {qcqcSLD,    SafeTeX["\\mathrm{QCQC\\text{-}SLD}"],     qcqcSLDSt},
    {qcqcNH,     SafeTeX["\\mathrm{QCQC\\text{-}NH}"],      qcqcNHSt},
    {qcqcHolevo, SafeTeX["\\mathrm{QCQC\\text{-}HN}"],  qcqcHolevoSt},
    {icoSLD,     SafeTeX["\\mathrm{ICO\\text{-}SLD}"],      icoSLDSt},
    {icoNH,      SafeTeX["\\mathrm{ICO\\text{-}NH}"],       icoNHSt},
    {icoHolevo,  SafeTeX["\\mathrm{ICO\\text{-}HB}"],   icoHolevoSt}
  }, {{}, _, _}];

  merged = MergeIdenticalCurves[allItems];

  (* --- \u5206\u79bb\u7ebf\u56fe (\u53ea\u6709\u7ebf\u56fe, N=3 \u65e0 TCR \u6563\u70b9) --- *)
  lineData = {}; lineStyles = {}; lineLabels = {};
  Scan[
    Function[item,
      AppendTo[lineData,   item[[1]]];
      AppendTo[lineStyles, item[[3]]];
      AppendTo[lineLabels, item[[2]]]
    ], merged];

  (* --- \u753b\u7ebf\u56fe (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle  -> lineStyles,
      PlotRange  -> All,
      Frame      -> False,
      Axes       -> False,
      ImageSize  -> {700, 440}
    ], Nothing];

  (* --- \u7ec4\u5408 (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  finalPlot = Show[
    If[Head[linePlot] === Graphics, linePlot, Nothing],
    Frame        -> True,
    FrameStyle   -> Directive[Black, Thickness[0.001]],
    FrameLabel   -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX["p_1"],
       Style[SafeTeX["\\mathrm{PhaseCtrlAD}(\\omega{=}0.5,\\,q{=}0.25),\\ N{=}3"],
         11, GrayLevel[0.4]]}},
    FrameTicks   -> {{Automatic, None}, {Automatic, None}},
    GridLines    -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange    -> xRange,
    ImageSize    -> {700, 440},
    Background   -> White,
    AspectRatio  -> Full,
    BaseStyle    -> {FontFamily -> "Times", FontSize -> 12}];

  (* --- \u56fe\u4f8b (\u6240\u6709\u9009\u9879\u660e\u786e\u5199\u51fa) --- *)
  legend = Placed[
    Framed[
      Grid[
        Table[{
          Graphics[{lineStyles[[i]], AbsoluteThickness[1.8], Line[{{0, 0.5}, {1, 0.5}}]},
            ImageSize -> {40, 14}],
          lineLabels[[i]]},
          {i, Length[lineData]}],
        Spacings  -> {0, 0.6},
        Alignment -> Left,
        BaseStyle -> {FontSize -> 11}],
      RoundingRadius -> 3,
      FrameStyle -> Directive[GrayLevel[0.7], Thickness[0.001]],
      Background -> White,
      FrameMargins -> 4],
    {After, Center}];

  finalPlot = Legended[finalPlot, legend];

  (* --- \u5bfc\u51fa --- *)
  fname = FileNameJoin[{$figDir, "N3_All_PhaseCtrlAD_p1.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  Saved: " <> fname, Darker[Green]]];

  finalPlot
];


Print[Style["\n====== PhaseCtrlAD Plots Done ======", Bold, Darker[Green]]];
Print[Style["\n====== All Done ======", Bold, Larger, Darker[Green]]];
Print[Style["Output directory: " <> $figDir, GrayLevel[0.45]]];


(* End of file *)
