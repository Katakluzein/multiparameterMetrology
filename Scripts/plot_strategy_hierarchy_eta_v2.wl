(* ::Package:: *)

(* =========================================================================== *)
(*  plot_strategy_hierarchy_eta_v2.wl                                          *)
(*  Strategy hierarchy eta plots.                                               *)
(*                                                                             *)
(*  Changes vs. v1:                                                            *)
(*    [BUG FIX] BuildEtaPlot: FrameLabel x/y axes were swapped; corrected.   *)
(*    [NEW]     BuildEtaCrossNPlot  -- single plot per channel combining       *)
(*              N=2 and N=3 eta curves (colour = etaIndex, lightness = N,      *)
(*              linestyle = bound), mirroring V5 BuildCrossNPlot style.        *)
(*    [NEW]     BuildEtaCrossNBarePlot -- legend-free / export-free variant    *)
(*              for embedding in the four-panel figure.                        *)
(*    [NEW]     BuildFourPanelEta -- 2x2 GraphicsGrid of the four primary     *)
(*              channels' Cross-N eta plots, shared legend on the right,       *)
(*              mirroring V5 BuildFourPanelCrossN style.                       *)
(*                                                                             *)
(*  Colour scheme (eta index r):                                               *)
(*    r=0  RGBColor[0.10, 0.30, 0.75]  blue    Para -> FO                    *)
(*    r=1  RGBColor[0.85, 0.35, 0.05]  orange  FO   -> Sup/ICO               *)
(*    r=2  RGBColor[0.10, 0.65, 0.25]  green   Sup  -> QCQC                  *)
(*    r=3  RGBColor[0.75, 0.10, 0.10]  red     QCQC -> ICO                   *)
(*  Lightness encodes N: N=2 lighter (0.35), N=3 full (0.0)                  *)
(*  Linestyle encodes bound:                                                   *)
(*    SLD    solid                                                              *)
(*    Holevo AbsoluteDashing[{6,3}]                                            *)
(*    NH     AbsoluteDashing[{1.5,2.5,6,2.5}]                                 *)
(*                                                                             *)
(*  Plots produced:                                                            *)
(*    Per channel (6 channels): N=2, N=3, Cross-N                             *)
(*    Four-panel: SU2AD | BFSandwich / ZRD | PhaseCtrlAD                     *)
(*                                                                             *)
(*  Usage: evaluate the entire file in a fresh Mathematica session.           *)
(*  Requires: data files on disk; MaTeX optional.                             *)
(* =========================================================================== *)


(* =========================================================================== *)
(*  Section 0  Configuration                                                   *)
(* =========================================================================== *)

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

$figDir = FileNameJoin[{$packageRoot, "figures"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];


(* =========================================================================== *)
(*  Section 1  Helper Functions                                                *)
(* =========================================================================== *)

(* --- MaTeX support --- *)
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

(* --- Data store --- *)
$dataStore = <||>;

LoadChannelData[chName_String] :=
  Module[{info, path, loaded, prefix},
    info   = $channels[chName];
    path   = FileNameJoin[{$packageRoot, info["dataDir"], info["dataFile"]}];
    prefix = Lookup[info, "keyPrefix", chName <> "_"];
    Print[Style["[Load] " <> chName <> ": " <> path, GrayLevel[0.45]]];
    If[!FileExistsQ[path],
      Print[Style["  [WARN] File not found: " <> path, Orange]];
      Return[]
    ];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded =!= $Failed && AssociationQ[loaded],
      Scan[($dataStore[prefix <> #] = loaded[#]) &, Keys[loaded]];
      Print[Style["  Loaded " <> ToString[Length[loaded]] <>
                  " keys (prefix: " <> prefix <> ")", Darker[Green]]],
      Print[Style["  [ERROR] Load failed: " <> path, Red]]
    ];
  ];

(* --- Eta curve: eta_r = (S_r - S_{r+1}) / S_r, point-by-point --- *)
EtaCurve[xKey_String, yKey_String] :=
  Module[{xD, yD, xVals, yVals, result},
    xD = Lookup[$dataStore, xKey, {}];
    yD = Lookup[$dataStore, yKey, {}];
    If[!ListQ[xD] || !ListQ[yD] || Length[xD] === 0 || Length[yD] === 0,
      Return[{}]
    ];
    xVals = Association[Rule @@@ xD];
    yVals = Association[Rule @@@ yD];
    result = {};
    Scan[
      Function[x,
        If[KeyExistsQ[yVals, x] && Abs[xVals[x]] > 10^-12,
          AppendTo[result, {x, (xVals[x] - yVals[x]) / xVals[x]}]
        ]
      ],
      Keys[xVals]
    ];
    SortBy[result, First]
  ];

(* --- Strategy hierarchies --- *)
$stratHierarchyN3 = {"Para", "FO", "Sup", "QCQC", "ICO"};
$stratHierarchyN2 = {"Para", "FO", "Sup", "QCQC", "ICO"};

EtaKey[n_Integer, r_Integer, sweep_String, bound_String] :=
  Module[{hierarchy, sR, sR1},
    hierarchy = If[n === 2, $stratHierarchyN2, $stratHierarchyN3];
    sR  = hierarchy[[r + 1]];
    sR1 = hierarchy[[r + 2]];
    {
      "N" <> ToString[n] <> "_" <> sR  <> "_" <> sweep <> "_" <> bound,
      "N" <> ToString[n] <> "_" <> sR1 <> "_" <> sweep <> "_" <> bound
    }
  ];

(* ComputeAllEtas returns Association of "eta{r}_{bound}" -> curve *)
ComputeAllEtas[chPrefix_String, n_Integer, sweep_String] :=
  Module[{hierarchy, maxR, result, r, bounds, b, keys, curve},
    hierarchy = If[n === 2, $stratHierarchyN2, $stratHierarchyN3];
    maxR   = Length[hierarchy] - 2;
    result = <||>;
    bounds = {"SLD", "Holevo", "NH"};
    For[r = 0, r <= maxR, r++,
      For[b = 1, b <= Length[bounds], b++,
        keys  = EtaKey[n, r, sweep, bounds[[b]]];
        keys  = {chPrefix <> keys[[1]], chPrefix <> keys[[2]]};
        curve = EtaCurve[keys[[1]], keys[[2]]];
        If[Length[curve] > 0,
          result["eta" <> ToString[r] <> "_" <> bounds[[b]]] = curve
        ];
      ];
    ];
    result
  ];
cld=ColorData[3,"ColorList"]
(* --- Shared colour/style constants --- *)
$etaColors = <|
  0 -> cld[[1]],  (* blue   -- Para -> FO   *)
  1 -> cld[[2]],  (* orange -- FO   -> Sup  *)
  2 -> cld[[6]],  (* green  -- Sup  -> QCQC *)
  3 -> cld[[8]]  (* red    -- QCQC -> ICO  *)
|>;
(*$etaColors = <|
  0 -> RGBColor[0.10, 0.30, 0.75],  (* blue   -- Para -> FO   *)
  1 -> RGBColor[0.85, 0.35, 0.05],  (* orange -- FO   -> Sup  *)
  2 -> RGBColor[0.10, 0.65, 0.25],  (* green  -- Sup  -> QCQC *)
  3 -> RGBColor[0.75, 0.10, 0.10]   (* red    -- QCQC -> ICO  *)
|>;*)

$nLighter = <|2 -> 0.35, 3 -> 0.0|>;  (* N=2 lighter, N=3 full *)

$boundDash = <|
  "SLD"    -> {},
  "Holevo" -> AbsoluteDashing[{6, 3}],
  "NH"     -> AbsoluteDashing[{1.5, 2.5, 6, 2.5}]
|>;

$boundLabelTex = <|
  "SLD"    -> "SLD",
  "Holevo" -> "Holevo",
  "NH"     -> "NH"
|>;


(* =========================================================================== *)
(*  Section 2  Channel Definitions                                             *)
(* =========================================================================== *)

$channels = <|
  "BFSandwich" -> <|
    "dataDir"        -> "scan_data_bfsandwich_v1",
    "dataFile"       -> "BFSandwich_scan_v1_data.wl",
    "keyPrefix"      -> "BFS_",
    "sweepParam"     -> "p",
    "sweepTexLabel"  -> "\\mathrm{p}",
    "channelTexLabel"-> "\\mathrm{BFSandwich}",
    "xRange"         -> {{0.05, 0.59}, {-0.01,0.14}}
  |>,
  "ZRD" -> <|
    "dataDir"        -> "scan_data_zrd_v4",
    "dataFile"       -> "ZRD_scan_v4_data.wl",
    "keyPrefix"      -> "ZRD_",
    "sweepParam"     -> "p",
    "sweepTexLabel"  -> "\\mathrm{p}",
    "channelTexLabel"-> "\\mathrm{ZRD}",
    "xRange"         -> {{0.05, 0.59}, Automatic}
  |>,
  "AsymLeak" -> <|
    "dataDir"        -> "scan_data_asymleak_v1",
    "dataFile"       -> "AsymLeak_scan_v1_data.wl",
    "keyPrefix"      -> "AsymLeak_",
    "sweepParam"     -> "gam",
    "sweepTexLabel"  -> "\\gamma",
    "channelTexLabel"-> "\\mathrm{AsymLeak}",
    "xRange"         -> {{0.10, 0.80}, Automatic}
  |>,
  "SU2AD" -> <|
    "dataDir"        -> "scan_data_su2ad_v1",
    "dataFile"       -> "su2ad_scan_v1_data.wl",
    "keyPrefix"      -> "SU2AD_",
    "sweepParam"     -> "ga",
    "sweepTexLabel"  -> "\\gamma",
    "channelTexLabel"-> "\\mathrm{SU2AD}",
    "xRange"         -> {{0, 0.60}, Automatic}
  |>,
  "Unitary" -> <|
    "dataDir"        -> "scan_data_unitary_v5",
    "dataFile"       -> "unitary_scan_v5_data.wl",
    "keyPrefix"      -> "Unitary_",
    "sweepParam"     -> "B",
    "sweepTexLabel"  -> "B",
    "channelTexLabel"-> "\\mathrm{Unitary}",
    "xRange"         -> {{0.05, 3.05}, Automatic}
  |>,
  "PhaseCtrlAD" -> <|
    "dataDir"        -> "scan_data_phase_ctrl_ad_p1_v1",
    "dataFile"       -> "phase_ctrl_ad_p1_scan_v1_data.wl",
    "keyPrefix"      -> "PhaseCtrlAD_",
    "sweepParam"     -> "p1",
    "sweepTexLabel"  -> "p_1",
    "channelTexLabel"-> "\\mathrm{PhaseCtrlAD}",
    "xRange"         -> {{0.05, 0.60}, Automatic}
  |>
|>;


(* =========================================================================== *)
(*  Section 3  Load All Data                                                   *)
(* =========================================================================== *)

Print[Style["\n====== Loading All Data ======", Bold, Larger, Darker[Blue]]];
Scan[LoadChannelData, Keys[$channels]];
Print[Style["Done. Total keys in $dataStore: " <> ToString[Length[$dataStore]], Darker[Green]]];


(* =========================================================================== *)
(*  Section 4  BuildEtaPlot                                                    *)
(*  Single-N individual eta plot.                                              *)
(*                                                                             *)
(*  BUG FIX vs. v1: FrameLabel had x/y axes swapped.                         *)
(*    LEFT  (y-axis) = \\eta                                                   *)
(*    BOTTOM (x-axis) = sweepTex                                               *)
(* =========================================================================== *)

BuildEtaPlot[chName_String, n_Integer, outFname_String] :=
  Module[{
      prefix   = $channels[chName]["keyPrefix"],
      sweep    = $channels[chName]["sweepParam"],
      sweepTex = $channels[chName]["sweepTexLabel"],
      chTex    = $channels[chName]["channelTexLabel"],
      xRange   = $channels[chName]["xRange"],
      maxR     = Length[If[n === 2, $stratHierarchyN2, $stratHierarchyN3]] - 2,
      lineThickness = 0.005,
      allEtas,
      lineData   = {},
      lineStyles = {},
      lineLabels = {},
      r, b, bounds, curve, col, dsh, style, label,
      finalPlot, legend, entries, nCols, nPad, fname
    },

    allEtas = ComputeAllEtas[prefix, n, sweep];
    If[Length[allEtas] === 0,
      Print[Style["  [SKIP] No eta data for " <> chName <> " N=" <> ToString[n], Orange]];
      Return[$Failed]
    ];

    bounds = {"SLD", "Holevo", "NH"};
    For[r = 0, r <= maxR, r++,
      For[b = 1, b <= Length[bounds], b++,
        curve = Lookup[allEtas, "eta" <> ToString[r] <> "_" <> bounds[[b]], {}];
        If[Length[curve] > 0,
          col   = Lighter[$etaColors[r], $nLighter[n]];
          dsh   = $boundDash[bounds[[b]]];
          style = Directive @@ DeleteCases[{col, dsh, Thickness[lineThickness]}, {}];
          label = SafeTeX[
            "\\eta_" <> ToString[r] <> "^{" <> $boundLabelTex[bounds[[b]]] <> "}"
          ];
          AppendTo[lineData,   curve];
          AppendTo[lineStyles, style];
          AppendTo[lineLabels, label];
        ];
      ];
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No valid curves for " <> chName <> " N=" <> ToString[n], Orange]];
      Return[$Failed]
    ];

    (* BUG FIX: LEFT = eta (y-axis), BOTTOM = sweepTex (x-axis) *)
    finalPlot = ListLinePlot[lineData,
      PlotStyle      -> lineStyles,
      Frame          -> True,
      FrameStyle     -> Directive[Black, Thickness[0.001]],
      FrameLabel     -> {
        {SafeTeX["\\eta"], None},
        {SafeTeX[sweepTex],
         Style[SafeTeX[chTex <> ",\\,N=" <> ToString[n]], 11, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      ImageSize      -> {700, 440},
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 12},
      InterpolationOrder->2
    ];

    (* 2-column legend *)
    nCols = 2;
    entries = Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}]},
        ImageSize -> {40, 14}],
      lineLabels[[i]]
    }, {i, Length[lineData]}];

    nPad = Mod[Length[entries], nCols];
    If[nPad =!= 0,
      Do[AppendTo[entries, {"", ""}], {nCols - nPad}]
    ];

    legend = Grid[
      Partition[Flatten[entries, 1], 2 * nCols],
      Spacings  -> {{0, 0.3, 1.2, 0.3, 0, 0.3}, 0.6},
      Alignment -> {Left, Center},
      BaseStyle -> {FontSize -> 11}
    ];

    finalPlot = Legended[finalPlot,
      Placed[Framed[legend,
        RoundingRadius -> 3,
        FrameStyle     -> Directive[GrayLevel[0.7], Thin],
        Background     -> White,
        FrameMargins   -> 4],
        {After, Center}]];

    fname = FileNameJoin[{$figDir, outFname}];
    Export[fname, finalPlot];
    Print[Style["  [Saved] " <> fname, Darker[Green]]];
    finalPlot
  ];


(* =========================================================================== *)
(*  Section 5  BuildEtaCrossNPlot                                              *)
(*  Combines N=2 and N=3 eta curves on a single plot per channel.             *)
(*                                                                             *)
(*  Encoding (mirrors V5 BuildCrossNPlot):                                    *)
(*    Colour hue  = eta index r  (same as BuildEtaPlot)                       *)
(*    Lightness   = N  (N=2 lighter, N=3 full)                                *)
(*    Linestyle   = bound  (SLD solid, Holevo dashed, NH dot-dashed)          *)
(*                                                                             *)
(*  Legend: 2-column layout (same as V5 cross-N plots).                       *)
(*  Missing data keys are silently skipped.                                    *)
(* =========================================================================== *)

BuildEtaCrossNPlot[chName_String, outFname_String] :=
  Module[{
      prefix   = $channels[chName]["keyPrefix"],
      sweep    = $channels[chName]["sweepParam"],
      sweepTex = $channels[chName]["sweepTexLabel"],
      chTex    = $channels[chName]["channelTexLabel"],
      xRange   = $channels[chName]["xRange"],
      lineThickness = 0.005,
      allEtas2, allEtas3,
      lineData   = {},
      lineStyles = {},
      lineLabels = {},
      nVals, nVal, maxR, allEtas,
      r, b, bounds, curveKey, curve, col, dsh, style, label, legendSuffix,
      finalPlot, legend, entries, nCols, nPad, fname
    },

    allEtas2 = ComputeAllEtas[prefix, 2, sweep];
    allEtas3 = ComputeAllEtas[prefix, 3, sweep];

    bounds = {"SLD", "Holevo", "NH"};

    (* Collect curves: N=2 first, then N=3, grouped by eta index r *)
    Do[
      {nVal, allEtas, maxR} = nSpec;
      For[r = 0, r <= maxR, r++,
        For[b = 1, b <= Length[bounds], b++,
          curveKey = "eta" <> ToString[r] <> "_" <> bounds[[b]];
          curve    = Lookup[allEtas, curveKey, {}];
          If[Length[curve] > 0,
            col   = Lighter[$etaColors[r], $nLighter[nVal]];
            dsh   = $boundDash[bounds[[b]]];
            style = Directive @@ DeleteCases[{col, dsh, Thickness[lineThickness]}, {}];
            legendSuffix = "N=" <> ToString[nVal] <> ",\\eta_" <> ToString[r] <>
                           "^{" <> $boundLabelTex[bounds[[b]]] <> "}";
            label = SafeTeX[legendSuffix];
            AppendTo[lineData,   curve];
            AppendTo[lineStyles, style];
            AppendTo[lineLabels, label];
          ];
        ];
      ],
      {nSpec, {{2, allEtas2, Length[$stratHierarchyN2] - 2},
                {3, allEtas3, Length[$stratHierarchyN3] - 2}}}
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No data for " <> chName <> " Cross-N", Orange]];
      Return[$Failed]
    ];

    finalPlot = ListLinePlot[lineData,
      PlotStyle      -> lineStyles,
      Frame          -> True,
      FrameStyle     -> Directive[Black, Thickness[0.001]],
      FrameLabel     -> {
        {SafeTeX["\\eta"], None},
        {SafeTeX[sweepTex],
         Style[SafeTeX[chTex], 11, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      ImageSize      -> {700, 440},
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 12},
      InterpolationOrder->2
    ];

    (* 2-column legend, matching V5 Cross-N style *)
    nCols = 2;
    entries = Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}]},
        ImageSize -> {40, 14}],
      lineLabels[[i]]
    }, {i, Length[lineData]}];

    nPad = Mod[Length[entries], nCols];
    If[nPad =!= 0,
      Do[AppendTo[entries, {"", ""}], {nCols - nPad}]
    ];

    legend = Grid[
      Partition[Flatten[entries, 1], 2 * nCols],
      Spacings  -> {{0, 0.3, 1.2, 0.3}, 0.6},
      Alignment -> {Left, Center},
      BaseStyle -> {FontSize -> 11}
    ];

    finalPlot = Legended[finalPlot,
      Placed[Framed[legend,
        RoundingRadius -> 3,
        FrameStyle     -> Directive[GrayLevel[0.7], Thin],
        Background     -> White,
        FrameMargins   -> 4],
        {After, Center}]];

    fname = FileNameJoin[{$figDir, outFname}];
    Export[fname, finalPlot];
    Print[Style["  [Saved] " <> fname, Darker[Green]]];
    finalPlot
  ];


(* =========================================================================== *)
(*  Section 6  BuildEtaCrossNBarePlot                                          *)
(*  Legend-free, export-free variant of BuildEtaCrossNPlot for use inside     *)
(*  the four-panel figure.                                                     *)
(*                                                                             *)
(*  Returns: {barePlot, lineStyles, lineLabels}  or  $Failed on no data.     *)
(* =========================================================================== *)

BuildEtaCrossNBarePlot[chName_String] :=
  Module[{
      prefix   = $channels[chName]["keyPrefix"],
      sweep    = $channels[chName]["sweepParam"],
      sweepTex = $channels[chName]["sweepTexLabel"],
      chTex    = $channels[chName]["channelTexLabel"],
      xRange   = $channels[chName]["xRange"],
      lineThickness = 0.005,
      allEtas2, allEtas3,
      lineData   = {},
      lineStyles = {},
      lineLabels = {},
      nSpec, nVal, maxR, allEtas,
      r, b, bounds, curveKey, curve, col, dsh, style, label, legendSuffix,
      barePlot
    },

    allEtas2 = ComputeAllEtas[prefix, 2, sweep];
    allEtas3 = ComputeAllEtas[prefix, 3, sweep];

    bounds = {"SLD", "Holevo", "NH"};

    Do[
      {nVal, allEtas, maxR} = nSpec;
      For[r = 0, r <= maxR, r++,
        For[b = 1, b <= Length[bounds], b++,
          curveKey = "eta" <> ToString[r] <> "_" <> bounds[[b]];
          curve    = Lookup[allEtas, curveKey, {}];
          If[Length[curve] > 0,
            col   = Lighter[$etaColors[r], $nLighter[nVal]];
            dsh   = $boundDash[bounds[[b]]];
            style = Directive @@ DeleteCases[{col, dsh, Thickness[lineThickness]}, {}];
            legendSuffix = "N=" <> ToString[nVal] <> ",\\eta_" <> ToString[r] <>
                           "^{" <> $boundLabelTex[bounds[[b]]] <> "}";
            label = SafeTeX[legendSuffix];
            AppendTo[lineData,   curve];
            AppendTo[lineStyles, style];
            AppendTo[lineLabels, label];
          ];
        ];
      ],
      {nSpec, {{2, allEtas2, Length[$stratHierarchyN2] - 2},
                {3, allEtas3, Length[$stratHierarchyN3] - 2}}}
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No data for " <> chName <> " (four-panel)", Orange]];
      Return[$Failed]
    ];

    (* Bare plot: no ImageSize (GraphicsGrid controls overall size) *)
    barePlot = ListLinePlot[lineData,
      PlotStyle      -> lineStyles,
      Frame          -> True,
      FrameStyle     -> Directive[Black, Thickness[0.001]],
      FrameLabel     -> {
        {SafeTeX["\\eta"], None},
        {SafeTeX[sweepTex],
         Style[SafeTeX[chTex], 10, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 11},
      InterpolationOrder->2
    ];

    {barePlot, lineStyles, lineLabels}
  ];


(* =========================================================================== *)
(*  Section 7  BuildFourPanelEta                                              *)
(*  Assembles Cross-N eta plots for four primary channels into a 2x2 panel.  *)
(*                                                                             *)
(*  Layout:  (a) SU2AD      |  (b) BFSandwich                               *)
(*           (c) ZRD        |  (d) PhaseCtrlAD                               *)
(*                                                                             *)
(*  Panel labels (a)-(d): inside frame, upper-right corner.                  *)
(*  Shared single-column legend on the right (all N=2 entries first, then    *)
(*  N=3 entries), following V5 BuildFourPanelCrossN style.                   *)
(* =========================================================================== *)

BuildFourPanelEta[outFname_String] :=
  Module[{
      (* Four primary channels, in panel order *)
      panelChannels = {"SU2AD", "BFSandwich", "ZRD", "PhaseCtrlAD"},
      panelLabels   = {"(a)", "(b)", "(c)", "(d)"},
      results,
      labeledPanels,
      bestStyles, bestLabels, bestCount,
      MakeLegendRow, legendRows, sharedLegend,
      grid, finalFig
    },

    (* ---- 1. Build four bare plots ---- *)
    results = Map[BuildEtaCrossNBarePlot, panelChannels];

    (* ---- 2. Inject panel labels (a)-(d) via Epilog ---- *)
    (*   Scaled[{0.97,0.97}] + anchor {1,1} = upper-right interior corner   *)
    labeledPanels = MapThread[
      Function[{res, lab},
        If[res === $Failed,
          Graphics[
            {GrayLevel[0.6], Text[Style["no data", Italic, 10], {0.5, 0.5}]},
            Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
            Background -> White],
          Show[res[[1]],
            Epilog -> {
              Text[
                Style[lab, 13, Bold, FontFamily -> "Times"],
                Scaled[{0.97, 0.97}],
                {1, 1}
              ]
            }
          ]
        ]
      ],
      {results, panelLabels}
    ];

    (* ---- 3. Shared single-column legend ---- *)
    (*   Pick the channel with the most legend entries as canonical source.  *)
    bestStyles = {}; bestLabels = {}; bestCount = 0;
    Scan[
      Function[r,
        If[r =!= $Failed && Length[r[[2]]] > bestCount,
          bestCount  = Length[r[[2]]];
          bestStyles = r[[2]];
          bestLabels = r[[3]]
        ]
      ],
      results
    ];

    MakeLegendRow[st_, lb_] :=
      {Graphics[{st, Thick, Line[{{0, 0.5}, {1, 0.5}}]},
         ImageSize -> {40, 14}],
       lb};

    (* 2-column legend: pad to even length, then partition *)
    entries  = Table[
      MakeLegendRow[bestStyles[[i]], bestLabels[[i]]],
      {i, Length[bestStyles]}
    ];
    nCols = 2;
    nPad  = Mod[Length[entries], nCols];
    If[nPad =!= 0,
      Do[AppendTo[entries, {"", ""}], {nCols - nPad}]
    ];

    sharedLegend = Grid[
      Partition[Flatten[entries, 1], 2 * nCols],
      Spacings  -> {{0, 0.3, 1.2, 0.3}, 0.55},
      Alignment -> {Left, Center},
      BaseStyle -> {FontFamily -> "Times", FontSize -> 11}
    ];

    (* ---- 4. Assemble: 2x2 grid left, legend right ---- *)
    grid = GraphicsGrid[
      {{labeledPanels[[1]], labeledPanels[[2]]},
       {labeledPanels[[3]], labeledPanels[[4]]}},
      Spacings  -> {0.015, 0.015},
      ImageSize -> {680, 500}
    ];

    finalFig = Row[
      {grid,
       Spacer[16],
       Framed[sharedLegend,
         RoundingRadius -> 3,
         FrameStyle     -> Directive[GrayLevel[0.7], Thin],
         Background     -> White,
         FrameMargins   -> {8, 8}]},
      BaselinePosition -> Center
    ];

    Export[outFname, finalFig];
    Print[Style["  [Saved] " <> outFname, Darker[Green]]];
    finalFig
  ];


(* =========================================================================== *)
(*  Section 8  Generate All Plots                                             *)
(* =========================================================================== *)

Print[Style["\n====== Generating Eta Plots ======", Bold, Larger, Darker[Blue]]];

(* --- BFSandwich --- *)
Print[Style["\n  BFSandwich Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["BFSandwich", 2, "BFSandwich_N2_Eta.pdf"];
BuildEtaPlot["BFSandwich", 3, "BFSandwich_N3_Eta.pdf"];
BuildEtaCrossNPlot["BFSandwich", "BFSandwich_CrossN_Eta.pdf"];

(* --- ZRD --- *)
Print[Style["\n  ZRD Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["ZRD", 2, "ZRD_N2_Eta.pdf"];
BuildEtaPlot["ZRD", 3, "ZRD_N3_Eta.pdf"];
BuildEtaCrossNPlot["ZRD", "ZRD_CrossN_Eta.pdf"];

(* --- AsymLeak --- *)
Print[Style["\n  AsymLeak Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["AsymLeak", 2, "AsymLeak_N2_Eta.pdf"];
BuildEtaPlot["AsymLeak", 3, "AsymLeak_N3_Eta.pdf"];
BuildEtaCrossNPlot["AsymLeak", "AsymLeak_CrossN_Eta.pdf"];

(* --- SU2AD --- *)
Print[Style["\n  SU2AD Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["SU2AD", 2, "SU2AD_N2_Eta.pdf"];
BuildEtaPlot["SU2AD", 3, "SU2AD_N3_Eta.pdf"];
BuildEtaCrossNPlot["SU2AD", "SU2AD_CrossN_Eta.pdf"];

(* --- Unitary --- *)
Print[Style["\n  Unitary Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["Unitary", 2, "Unitary_N2_Eta.pdf"];
BuildEtaPlot["Unitary", 3, "Unitary_N3_Eta.pdf"];
BuildEtaCrossNPlot["Unitary", "Unitary_CrossN_Eta.pdf"];

(* --- PhaseCtrlAD --- *)
Print[Style["\n  PhaseCtrlAD Channel", Bold, Darker[Cyan]]];
BuildEtaPlot["PhaseCtrlAD", 2, "PhaseCtrlAD_N2_Eta.pdf"];
BuildEtaPlot["PhaseCtrlAD", 3, "PhaseCtrlAD_N3_Eta.pdf"];
BuildEtaCrossNPlot["PhaseCtrlAD", "PhaseCtrlAD_CrossN_Eta.pdf"];


(* =========================================================================== *)
(*  Four-panel figure                                                          *)
(*  (a) SU2AD  |  (b) BFSandwich                                             *)
(*  (c) ZRD    |  (d) PhaseCtrlAD                                            *)
(* =========================================================================== *)

Print[Style["\n  Four-panel Cross-N Eta figure (SU2AD / BFSandwich / ZRD / PhaseCtrlAD)",
            Bold, Darker[Cyan]]];

BuildFourPanelEta[
  FileNameJoin[{$figDir, "strategy_gap_crossN.pdf"}]
];

Print[Style["\n====== All Eta Plots Done ======", Bold, Larger, Darker[Green]]];



