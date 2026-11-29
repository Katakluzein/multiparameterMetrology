(* ::Package:: *)

(* =========================================================================== *)
(*  N2_ICO_vs_FO_comparison.wl                                                *)
(*  Plot-only file: N=2 ICO vs FO bound comparison (NO computation)           *)
(*                                                                             *)
(*  Purpose: visualize the advantage of ICO over FO by comparing:              *)
(*    ICO group (color 1): ICO-Holevo (line) + ICO-TCR (scatter/dot)          *)
(*    FO group  (color 2): FO-SLD, FO-NH, FO-Holevo (all lines)              *)
(*                                                                             *)
(*  Channels (with N=2 data): BFSandwich, AsymLeak, SU2AD, Unitary, PhaseCtrlAD *)
(*  (ZRD has no N=2 data; RAD has no scan data directory.)                     *)
(*                                                                             *)
(*  Usage: evaluate the entire file in a fresh Mathematica session.            *)
(*  Requires: multiparameterMetrology.wl, MaTeX                                *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Package path + dependencies                                              *)
(* =========================================================================== *)

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

(* Load the main package *)
Needs["multiparameterMetrology`",
  FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

(* MaTeX *)
Quiet@Needs["MaTeX`"];

(* Output directory *)
$figDir = FileNameJoin[{$packageRoot, "figures"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];


(* =========================================================================== *)
(* S1  SafeTeX fallback                                                        *)
(* =========================================================================== *)

SafeTeX[tex_String] :=
  Quiet @ Check[
    MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
    Style[StringReplace[tex, {"\\" ~~ __ ~~ "{" -> "", "}" -> "",
      "\\ " -> " ", "\\" -> ""}], 13, FontFamily -> "Times"]
  ];


(* =========================================================================== *)
(* S2  Color + Style tables                                                    *)
(* =========================================================================== *)
(*  ICO group:  red (#D62626)   \[LongDash] SLD solid, NH dashed, HN dot-dashed         *)
(*  FO  group:  orange (#E37828) \[LongDash] SLD solid, NH dashed, HN dot-dashed        *)
(*  TCR scatter: same color as the strategy group it belongs to                 *)
cd=ColorData[35,"ColorList"]
$colICO = cd[[1]];
$colFO  = cd[[6]];
$colSLD = Lighter[cd[[8]]];   (* blue, for FO-SLD override *)

(* Override: FO-SLD should be orange (same color family as FO), not blue *)
(* Actually the user wants: FO's three bounds keep consistent color,        *)
(* only line style differs.  So ALL FO curves are orange with different dash. *)
(* And ALL ICO curves are red with different dash.                            *)

(* ICO line styles *)
$icoSLDStyle    = Directive[$colICO, Thick];          (* Solid removed: default, breaks legend swatch *)
$icoNHStyle     = Directive[$colICO, Thick, Dashed];
$icoHolevoStyle = Directive[$colICO, Thick, DotDashed];
$icoTCRStyle    = Directive[$colICO, PointSize[0.018]];

(* FO line styles *)
$foSLDStyle    = Directive[$colFO, Thick];            (* Solid removed: default, breaks legend swatch *)
$foNHStyle     = Directive[$colFO, Thick, Dashed];
$foHolevoStyle = Directive[$colFO, Thick, DotDashed];


(* =========================================================================== *)
(* S3  Channel data definitions                                                *)
(* =========================================================================== *)
(* Each entry: dataDir, dataFile, sweepParams, fixedParamDefaults,            *)
(*            sweepTexLabels, channelTexLabel                                  *)

$channels = <|

  "BFSandwich" -> <|
    "dataDir"  -> "scan_data_bfsandwich_v1",
    "dataFile" -> "BFSandwich_scan_v1_data.wl",
    "sweepParams" -> {"p", "theta"},
    "fixedParamDefaults" -> <|
      "p"     -> <|"theta" -> 1.0|>,
      "theta" -> <|"p" -> 0.3|>
    |>,
    "sweepTexLabels" -> <|
      "p"     -> "\\mathrm{p}",
      "theta" -> "\\theta"
    |>,
    "channelTexLabel" -> "\\mathrm{BFSandwich}"
  |>,

  "AsymLeak" -> <|
    "dataDir"  -> "scan_data_asymleak_v1",
    "dataFile" -> "AsymLeak_scan_v1_data.wl",
    "sweepParams" -> {"gam"},
    "fixedParamDefaults" -> <|"gam" -> <|"del" -> 0.15, "phi" -> 0.70|>|>,
    "sweepTexLabels" -> <|
      "gam" -> "\\gamma"
    |>,
    "channelTexLabel" -> "\\mathrm{AsymLeak}"
  |>,

  "SU2AD" -> <|
    "dataDir"  -> "scan_data_su2ad_v1",
    "dataFile" -> "su2ad_scan_v1_data.wl",
    "sweepParams" -> {"ga"},
    "fixedParamDefaults" -> <|"ga" -> <|"om1" -> 0.5, "om2" -> 0.3, "om3" -> 0.4|>|>,
    "sweepTexLabels" -> <|
      "ga" -> "g_a"
    |>,
    "channelTexLabel" -> "\\mathrm{SU2AD}"
  |>,

  "Unitary" -> <|
    "dataDir"  -> "scan_data_unitary_v5",
    "dataFile" -> "unitary_scan_v5_data.wl",
    "sweepParams" -> {"B"},
    "fixedParamDefaults" -> <|"B" -> <|"theta" -> 0.8|>|>,
    "sweepTexLabels" -> <|
      "B" -> "B"
    |>,
    "channelTexLabel" -> "\\mathrm{Unitary}"
  |>, 
   "ZRD" -> <|
    "dataDir"  -> "scan_data_zrd_v4",
    "dataFile" -> "ZRD_scan_v4_data.wl",
    "sweepParams" -> {"p"},
    "fixedParamDefaults" -> <|"p" -> <|"theta" -> 0.8|>|>,
    "sweepTexLabels" -> <|
      "p" -> "p"
    |>,
    "channelTexLabel" -> "\\mathrm{ZRD}"
 |> ,
 
  "PhaseCtrlAD" -> <|
    "dataDir"  -> "scan_data_phase_ctrl_ad_p1_v1",
    "dataFile" -> "phase_ctrl_ad_p1_scan_v1_data.wl",
    "sweepParams" -> {"p1"},
    "fixedParamDefaults" -> <|"p1" -> <|"q" -> 0.25, "omega" -> 0.5|>|>,
    "sweepTexLabels" -> <|
      "p1" -> "p_1"
    |>,
    "channelTexLabel" -> "\\mathrm{PhaseCtrlAD}"
  |>

|>;


(* =========================================================================== *)
(* S4  Data store + loading                                                    *)
(* =========================================================================== *)

$dataStore = <||>;

LoadChannelData[chName_String] :=
  Module[{info, path, loaded},
    info = $channels[chName];
    path = FileNameJoin[{$packageRoot, info["dataDir"], info["dataFile"]}];
    Print[Style["[Load] " <> chName <> ": " <> path, GrayLevel[0.45]]];
    If[!FileExistsQ[path],
      Print[Style["  [WARN] File not found, skipping: " <> path, Orange]];
      Return[]
    ];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded =!= $Failed && AssociationQ[loaded],
      ($dataStore[#] = loaded[#]) & /@ Keys[loaded];
      Print[Style["  Loaded " <> ToString[Length[loaded]] <>
        " curves for " <> chName, Darker[Green]]]
    ]
  ];


(* =========================================================================== *)
(* S5  Key builder (same format as scan data files)                            *)
(* =========================================================================== *)
(*   N=1  : "N1_{sweepParam}_{bound}"                                         *)
(*   N>=2 : "N{n}_{strategy}_{sweepParam}_{bound}"                            *)

BuildKey[n_Integer, strat_String, sweepParam_String, bound_String] :=
  If[n === 1,
    "N1_" <> sweepParam <> "_" <> bound,
    "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bound
  ];


(* =========================================================================== *)
(* S5b Per-plot range overrides                                                *)
(* =========================================================================== *)
(* Edit this section to tune x/y ranges per plot.                              *)
(* Format: "Channel_sweep" -> {{xmin, xmax}, {ymin, ymax}}                     *)
(* Use Automatic for auto-range on either axis.                                 *)
$plotRanges = <|
  (* Example: "BFSandwich_p" -> {{0, 1}, {0, 15}} *)
  "PhaseCtrlAD_p1" -> {{0.05, 0.60}, Automatic}
|>;


(* =========================================================================== *)
(* S6  Single-channel plot function  [FIXED]                                   *)
(* =========================================================================== *)
(* FIX 7 (new): Eliminated repeated Show-combination of sub-plots.            *)
(*   Old approach created one ListLinePlot per curve, stored them in a list,  *)
(*   then combined with Show[Sequence @@ list]. If any sub-plot call returned  *)
(*   a non-Graphics value, the entire Show failed with gcomb.                 *)
(*   New approach: collect all line datasets into a single list and call       *)
(*   ListLinePlot ONCE with PlotStyle -> list. Same for scatter. Then Show    *)
(*   combines at most 2 Graphics objects. Each result is validated with        *)
(*   Head[...] === Graphics before being passed to Show.                       *)
(*                                                                             *)
(* FIX 8 (new): Fixed a trailing-comma syntax error left by the previous      *)
(*   AspectRatio removal: "Background -> White," followed directly by "];"    *)
(*   is illegal in Mathematica. Removed the dangling comma.                   *)
(* =========================================================================== *)

PlotChannelComparison[chName_String, sweepParam_String] :=

  (* FIX 1 (retained): All locally-used variables declared in Module list.   *)
  Module[{info, rangeKey, xRange, yRange, sweepLabel,
      icoHN, icoTCR, foSLD, foNH, foHN,
      lineDatasets, lineStyleList, lineLabels,
      scatDatasets, scatStyleList, scatLabels,
      allYVals, yMax, finalXRange, finalYRange,
      linePlot, scatPlot, validPlots,
      titleStr, legendGrid, finalGfx, fname},

    info = $channels[chName];
    rangeKey = chName <> "_" <> sweepParam;
    xRange = Automatic;
    yRange = Automatic;
    If[KeyExistsQ[$plotRanges, rangeKey],
      {xRange, yRange} = $plotRanges[rangeKey]
    ];

    sweepLabel = info["sweepTexLabels"][sweepParam];

    (* Build keys *)
    icoHN  = BuildKey[2, "ICO", sweepParam, "Holevo"];
    icoTCR = BuildKey[2, "ICO", sweepParam, "TCR"];
    foSLD  = BuildKey[2, "FO",  sweepParam, "SLD"];
    foNH   = BuildKey[2, "FO",  sweepParam, "NH"];
    foHN   = BuildKey[2, "FO",  sweepParam, "Holevo"];

    (* Parallel lists for line curves: dataset / PlotStyle / legend label *)
    lineDatasets  = {};
    lineStyleList = {};
    lineLabels    = {};

    (* Parallel lists for scatter curves *)
    scatDatasets  = {};
    scatStyleList = {};
    scatLabels    = {};

    (* ICO-Holevo line *)
    If[KeyExistsQ[$dataStore, icoHN] && Length[$dataStore[icoHN]] > 0,
      AppendTo[lineDatasets,  $dataStore[icoHN]];
      AppendTo[lineStyleList, $icoHolevoStyle];
      AppendTo[lineLabels,    SafeTeX["\\mathrm{ICO\\text{-}HN}"]]
    ];

    (* ICO-TCR scatter *)
    If[KeyExistsQ[$dataStore, icoTCR] && Length[$dataStore[icoTCR]] > 0,
      AppendTo[scatDatasets,  $dataStore[icoTCR]];
      AppendTo[scatStyleList, $icoTCRStyle];
      AppendTo[scatLabels,    SafeTeX["\\mathrm{ICO\\text{-}TCR}"]]
    ];

    (* FO-SLD line *)
    If[KeyExistsQ[$dataStore, foSLD] && Length[$dataStore[foSLD]] > 0,
      AppendTo[lineDatasets,  $dataStore[foSLD]];
      AppendTo[lineStyleList, $foSLDStyle];
      AppendTo[lineLabels,    SafeTeX["\\mathrm{FO\\text{-}SLD}"]]
    ];

    (* FO-NH line *)
    If[KeyExistsQ[$dataStore, foNH] && Length[$dataStore[foNH]] > 0,
      AppendTo[lineDatasets,  $dataStore[foNH]];
      AppendTo[lineStyleList, $foNHStyle];
      AppendTo[lineLabels,    SafeTeX["\\mathrm{FO\\text{-}NH}"]]
    ];

    (* FO-Holevo line *)
    If[KeyExistsQ[$dataStore, foHN] && Length[$dataStore[foHN]] > 0,
      AppendTo[lineDatasets,  $dataStore[foHN]];
      AppendTo[lineStyleList, $foHolevoStyle];
      AppendTo[lineLabels,    SafeTeX["\\mathrm{FO\\text{-}HN}"]]
    ];

    (* Safety check *)
    If[Length[lineDatasets] + Length[scatDatasets] === 0,
      Print[Style["  [SKIP] No N=2 data for " <> chName <>
        " sweep=" <> sweepParam, Orange]];
      Return[]
    ];

    (* Compute y range directly from raw data                             *)
    (* FIX 6 (retained): use PlotRange->All in each plot call below so   *)
    (* extremal points are never pre-clipped.                            *)
    allYVals = Select[
      Flatten[Join[lineDatasets, scatDatasets], 1][[All, 2]], NumericQ];
    yMax = If[Length[allYVals] > 0, Max[allYVals] * 1.12, 1];
    finalYRange = If[yRange === Automatic, {0, yMax}, yRange];
    finalXRange = If[xRange === Automatic, All, xRange];

    (* Title *)
    titleStr = info["channelTexLabel"] <> ", N=2";

    (* Create plots -- one call each for lines and scatter               *)
    validPlots = {};

    If[Length[lineDatasets] > 0,
      linePlot = ListLinePlot[lineDatasets,
        PlotStyle -> lineStyleList,
        PlotRange -> All];
      If[Head[linePlot] === Graphics,
        AppendTo[validPlots, linePlot],
        Print[Style["  [WARN] ListLinePlot returned non-Graphics for " <>
          chName <> "/" <> sweepParam, Orange]]
      ]
    ];

    If[Length[scatDatasets] > 0,
      scatPlot = ListPlot[scatDatasets,
        PlotStyle -> scatStyleList,
        PlotRange -> All];
      If[Head[scatPlot] === Graphics,
        AppendTo[validPlots, scatPlot],
        Print[Style["  [WARN] ListPlot returned non-Graphics for " <>
          chName <> "/" <> sweepParam, Orange]]
      ]
    ];

    If[Length[validPlots] === 0,
      Print[Style["  [SKIP] All plot calls failed for " <> chName, Red]];
      Return[]
    ];

    (* Combine valid plots (at most 2) and apply global styling.         *)
    (* FIX 2 (retained): AspectRatio -> Automatic removed.              *)
    (* FIX 8 (new): No trailing comma before closing ]; (syntax error). *)
    finalGfx = Show[
      Sequence @@ validPlots,
      Frame -> True,
      FrameStyle -> Directive[Black, Thin],
      FrameLabel -> {
        {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
        {SafeTeX[sweepLabel],
         Style[SafeTeX[titleStr], 11, GrayLevel[0.4]]}
      },
      GridLines -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
      PlotRange -> {finalXRange, finalYRange},
      ImageSize -> {700, 440},
      Background -> White
    ];

    If[Head[finalGfx] =!= Graphics,
      Print[Style["  [ERROR] Final Show failed for " <> chName, Red]];
      Return[]
    ];

    (* Legend: one row per curve, line swatch or dot swatch              *)
    (* FIX 3 (retained): ImageSize height 14 (was 6).                   *)
    (* FIX 4 (retained): AbsolutePointSize[5] for scatter swatches.     *)
    legendGrid = Grid[
      Join[
        Table[{
          Graphics[{lineStyleList[[i]], Thick,
            Line[{{0, 0.5}, {1, 0.5}}]},
            ImageSize -> {40, 14}],
          lineLabels[[i]]},
          {i, Length[lineDatasets]}
        ],
        Table[{
          (* Use the dataset style for color, override with AbsolutePointSize *)
          Graphics[{scatStyleList[[j]], AbsolutePointSize[5],
            Point[{0.5, 0.5}]},
            ImageSize -> {40, 14}],
          scatLabels[[j]]},
          {j, Length[scatDatasets]}
        ]
      ],
      Spacings -> {0, 0.6}, Alignment -> Left,
      BaseStyle -> {FontSize -> 11}
    ];

    (* FIX 5 (retained): {After, Center} instead of {1.02, 0.5}        *)
    finalGfx = Legended[finalGfx,
      Placed[Framed[legendGrid,
        RoundingRadius -> 3,
        FrameStyle -> Directive[GrayLevel[0.7], Thin],
        Background -> White, FrameMargins -> 4],
      {After, Center}]
    ];

    (* Save *)
    fname = FileNameJoin[{$figDir,
      "N2_ICO_vs_FO_" <> chName <> "_" <> sweepParam <> ".pdf"}];
    Export[fname, finalGfx];
    Print[Style["  [Saved] " <> fname, Darker[Green]]];

    finalGfx
  ];


(* =========================================================================== *)
(* Part A  Load all data                                                       *)
(* =========================================================================== *)

Print[Style["\n====== N=2 ICO vs FO Comparison ======",
  Bold, Larger, Darker[Blue]]];
Print[Style["(Plot-only, no computation)\n", GrayLevel[0.5]]];

Do[
  LoadChannelData[ch],
  {ch, Keys[$channels]}
];

Print[Style["\nTotal curves loaded: " <>
  ToString[Length[$dataStore]], Darker[Green]]];


(* =========================================================================== *)
(* Part B  Generate all plots                                                  *)
(* =========================================================================== *)

Print[Style["\n====== Generating plots ======",
  Bold, Darker[Blue]]];

Do[
  Module[{info, ch},
    ch = chName;
    info = $channels[ch];
    Do[
      Print[Style["\n[" <> ch <> ", " <> sweep <> "]",
        Bold, Darker[Cyan]]];
      PlotChannelComparison[ch, sweep],
      {sweep, info["sweepParams"]}
    ]],
    {chName, Keys[$channels]}
  ];


(* =========================================================================== *)
(* Done                                                                        *)
(* =========================================================================== *)

Print[Style["\n====== All done ======",
  Bold, Larger, Darker[Green]]];
Print[Style["Output directory: " <> $figDir, GrayLevel[0.45]]];







