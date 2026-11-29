(* ::Package:: *)

(* =========================================================================== *)
(*  plot_bound_hierarchy_separation_v2.wl                                      *)
(*  Bound hierarchy separation plots for the "Bound Hierarchy and              *)
(*  Measurement Incompatibility" section of the manuscript.                    *)
(*                                                                             *)
(*  Changes vs. v1:                                                            *)
(*    - ZRD data: v6 -> v4                                                    *)
(*    - Cross-N plots (4, 8, 12, 16): include ALL strategies                  *)
(*        N=2 Para, FO added; N=3 FO, Sup, QCQC added                        *)
(*        Both Delta_HN/SLD (solid) and Delta_NH/HN (dashed) shown            *)
(*        Colour encodes strategy (shared across N)                            *)
(*        y-axis label changed from Delta_{HN/SLD} to Delta                   *)
(*    - BuildCrossNPlot helper factored out (no duplicate code)               *)
(*                                                                             *)
(*  Plots produced (16 total):                                                 *)
(*    SU2AD       : N=1, N=2 ICO, N=3 ICO, Cross-N                           *)
(*    BFSandwich  : N=1, N=2 ICO, N=3 ICO, Cross-N                           *)
(*    ZRD         : N=1, N=2 ICO, N=3 ICO, Cross-N                           *)
(*    PhaseCtrlAD : N=1, N=2 ICO, N=3 ICO, Cross-N                           *)
(*                                                                             *)
(*  Usage: evaluate the entire file in a fresh Mathematica session.           *)
(*  Requires: multiparameterMetrology.wl (already loaded), MaTeX (optional)  *)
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
  Module[{info, path, loaded},
    info = $channels[chName];
    path = FileNameJoin[{$packageRoot, info["dataDir"], info["dataFile"]}];
    Print[Style["[Load] " <> chName <> ": " <> path, GrayLevel[0.45]]];
    If[!FileExistsQ[path],
      Print[Style["  [WARN] File not found: " <> path, Orange]];
      Return[]
    ];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded =!= $Failed && AssociationQ[loaded],
      (* \:7528 chName \:524d\:7f00\:9694\:79bb\:4e0d\:540c channel \:7684\:540c\:540d key\:ff08\:5982 BFSandwich/ZRD \:90fd\:7528 "p"\:ff09 *)
      Scan[($dataStore[chName <> "_" <> #] = loaded[#]) &, Keys[loaded]];
      Print[Style["  Loaded " <> ToString[Length[loaded]] <> " keys", Darker[Green]]],
      Print[Style["  [ERROR] Load failed: " <> path, Red]]
    ];
  ];

(* --- Separation curve: Delta = (Y - X) / X point-by-point --- *)
SeparationCurve[xKey_String, yKey_String] :=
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
          AppendTo[result, {x, (yVals[x] - xVals[x]) / xVals[x]}]
        ]
      ],
      Keys[xVals]
    ];
    SortBy[result, First]
  ];

(* --- N=1 wrapper: key format "{chPrefix}N1_{sweep}_{bound}" --- *)
SeparationCurveN1[chPrefix_String, sweepParam_String, numerBound_String, denomBound_String] :=
  SeparationCurve[
    chPrefix <> "N1_" <> sweepParam <> "_" <> denomBound,
    chPrefix <> "N1_" <> sweepParam <> "_" <> numerBound
  ];

(* =========================================================================== *)
(*  BuildCrossNPlot                                                            *)
(*  Shared helper for all four Cross-N comparison plots.                      *)
(*                                                                             *)
(*  Colour = strategy (shared across N):                                      *)
(*    N1   -> ColorData[97][1]  blue                                          *)
(*    ICO  -> ColorData[97][5]  purple                                        *)
(*    Para -> ColorData[97][2]  orange                                        *)
(*    FO   -> ColorData[97][3]  green                                         *)
(*    Sup  -> ColorData[97][4]  red                                           *)
(*    QCQC -> ColorData[97][6]  teal                                          *)
(*  Linestyle = Delta type:                                                   *)
(*    solid  = Delta_HN/SLD                                                   *)
(*    dashed = Delta_NH/HN                                                    *)
(*  Missing data keys are silently skipped.                                   *)
(* =========================================================================== *)

BuildCrossNPlot[
    chName_String,
    sweepParam_String, sweepTexStr_String,
    chTexStr_String,   xRange_,
    outFname_String] :=

  Module[{
      lineThickness = 0.005,
      chPfx = chName <> "_",
      (* \:4fee\:6539\:4e00\:ff1a\:8272\:7cfb\:57fa\:7840\:8272\:ff08\:6309 Delta \:7c7b\:578b\:533a\:5206\:8272\:8c03\:ff09 *)
      hnSldBase = RGBColor[0.15, 0.35, 0.78],   (* \:84dd\:8272\:7cfb \[RightArrow] HN/SLD *)
      nhHnBase  = RGBColor[0.85, 0.38, 0.05],   (* \:6a59\:8272\:7cfb \[RightArrow] NH/HN  *)
      (* \:6df1\:6d45\:6620\:5c04\:ff1aN=1 \:6700\:6d45\:ff0cN=3 \:6700\:6df1 *)
      nLighter  = <|1 -> 0.66, 2 -> 0.33, 3 -> 0.0|>,
      (* \:7ebf\:578b\:6620\:5c04\:ff1aAbsoluteDashing\:ff08\:5355\:4f4d pt\:ff09\:ff0c\:5728\:56fe\:548c\:56fe\:4f8b\:5c0f Graphics \:91cc\:5927\:5c0f\:4e00\:81f4 *)
      stratDash = <|
        "N1"   -> {},
        "ICO"  -> AbsoluteDashing[{6, 3}],
        "Para" -> AbsoluteDashing[{1.5, 2.5}],
        "FO"   -> AbsoluteDashing[{6, 2, 1.5, 2}],
        "Sup"  -> AbsoluteDashing[{10, 2, 1.5, 2}],
        "QCQC" -> AbsoluteDashing[{10, 4}]
      |>,
      MakePair,
      seriesSpecs,
      lineData, lineStyles, lineLabels,
      entries, nPad, nCols,
      finalPlot, legend
    },

    (* \:4fee\:6539\:4e8c\:ff1aMakePair \:589e\:52a0 nVal \:53c2\:6570\:ff0c\:5206\:522b\:5904\:7406\:989c\:8272\:6df1\:6d45\:548c\:7ebf\:578b *)
    MakePair[sldKey_String, hnKey_String, nhKey_String,
             stratTag_String, nVal_Integer, legendSuffix_String] :=
      Module[{cHNSLD, cNHHN, dashDir, dHNSLD, dNHHN},
        cHNSLD  = Lighter[hnSldBase, nLighter[nVal]];
        cNHHN   = Lighter[nhHnBase,  nLighter[nVal]];
        (* stratDash \:5b58\:7684\:662f AbsoluteDashing[...] \:5bf9\:8c61\:6216 {}\:ff0c\:76f4\:63a5\:4f7f\:7528 *)
        dashDir = stratDash[stratTag];

        dHNSLD = If[
          Length[Lookup[$dataStore, sldKey, {}]] > 0 &&
          Length[Lookup[$dataStore, hnKey,  {}]] > 0,
          SeparationCurve[sldKey, hnKey], {}];
        dNHHN = If[
          Length[Lookup[$dataStore, hnKey, {}]] > 0 &&
          Length[Lookup[$dataStore, nhKey, {}]] > 0,
          SeparationCurve[hnKey, nhKey], {}];

        (* dashDir={} \:65f6\:4ece Directive \:4e2d\:6392\:9664\:ff0c\:907f\:514d N=1 \:7684\:6e32\:67d3\:62a5\:9519 *)
        {
          If[Length[dHNSLD] > 0,
            {dHNSLD,
             Directive @@ DeleteCases[{cHNSLD, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{" <> legendSuffix <> "}"]},
            Missing[]],
          If[Length[dNHHN] > 0,
            {dNHHN,
             Directive @@ DeleteCases[{cNHHN, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{" <> legendSuffix <> "}"]},
            Missing[]]
        }
      ];

    (* \:4fee\:6539\:4e09\:ff1aseriesSpecs \:6bcf\:884c\:589e\:52a0\:7b2c 5 \:5217 N \:503c\:6574\:6570\:ff0ckey \:5168\:90e8\:52a0 channel \:524d\:7f00 *)
    seriesSpecs = {
      {chPfx <> "N1_"     <> sweepParam <> "_SLD",
       chPfx <> "N1_"     <> sweepParam <> "_Holevo",
       chPfx <> "N1_"     <> sweepParam <> "_NH",       "N1",   1, "N=1"},
      {chPfx <> "N2_ICO_" <> sweepParam <> "_SLD",
       chPfx <> "N2_ICO_" <> sweepParam <> "_Holevo",
       chPfx <> "N2_ICO_" <> sweepParam <> "_NH",       "ICO",  2, "N=2,\\mathrm{ICO}"},
      {chPfx <> "N2_Para_"<> sweepParam <> "_SLD",
       chPfx <> "N2_Para_"<> sweepParam <> "_Holevo",
       chPfx <> "N2_Para_"<> sweepParam <> "_NH",       "Para", 2, "N=2,\\mathrm{Para}"},
      {chPfx <> "N2_FO_"  <> sweepParam <> "_SLD",
       chPfx <> "N2_FO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N2_FO_"  <> sweepParam <> "_NH",       "FO",   2, "N=2,\\mathrm{FO}"},
      {chPfx <> "N3_ICO_" <> sweepParam <> "_SLD",
       chPfx <> "N3_ICO_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_ICO_" <> sweepParam <> "_NH",       "ICO",  3, "N=3,\\mathrm{ICO}"},
      {chPfx <> "N3_FO_"  <> sweepParam <> "_SLD",
       chPfx <> "N3_FO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N3_FO_"  <> sweepParam <> "_NH",       "FO",   3, "N=3,\\mathrm{FO}"},
      {chPfx <> "N3_Sup_" <> sweepParam <> "_SLD",
       chPfx <> "N3_Sup_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_Sup_" <> sweepParam <> "_NH",       "Sup",  3, "N=3,\\mathrm{Sup}"},
      {chPfx <> "N3_QCQC_"<> sweepParam <> "_SLD",
       chPfx <> "N3_QCQC_"<> sweepParam <> "_Holevo",
       chPfx <> "N3_QCQC_"<> sweepParam <> "_NH",       "QCQC", 3, "N=3,\\mathrm{QCQC}"}
    };

    lineData = {}; lineStyles = {}; lineLabels = {};

    Scan[
      Function[spec,
        Scan[
          Function[entry,
            If[!MissingQ[entry],
              AppendTo[lineData,   entry[[1]]];
              AppendTo[lineStyles, entry[[2]]];
              AppendTo[lineLabels, entry[[3]]]
            ]
          ],
          (* \:4f20\:5165\:7b2c 5 \:5217 nVal\:3001\:7b2c 6 \:5217 legendSuffix *)
          MakePair[spec[[1]], spec[[2]], spec[[3]], spec[[4]], spec[[5]], spec[[6]]]
        ]
      ],
      seriesSpecs
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No data for " <> chTexStr, Orange]];
      Return[$Failed]
    ];

    finalPlot = ListLinePlot[lineData,
      PlotStyle  -> lineStyles,
      Frame      -> True,
      FrameStyle -> Directive[Black, Thickness[0.001]],
      FrameLabel -> {
        {SafeTeX["\\Delta"], None},
        {SafeTeX[sweepTexStr],
         Style[SafeTeX[chTexStr <> ",\\,\\mathrm{Cross}\\,N"], 11, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      ImageSize      -> {700, 440},
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 12}
    ];

    (* \:4fee\:6539\:56db\:ff1a\:4e24\:5217\:56fe\:4f8b\:ff0c\:51cf\:5c11\:7eb5\:5411\:5360\:7528 *)
    nCols = 2;
    entries = Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}]},
        ImageSize -> {40, 14}],
      lineLabels[[i]]
    }, {i, Length[lineData]}];

    (* \:8865\:9f50\:5230 nCols \:7684\:6574\:6570\:500d\:ff0c\:7a7a\:767d\:5360\:4f4d *)
    nPad = Mod[Length[entries], nCols];
    If[nPad =!= 0,
      Do[AppendTo[entries, {"", ""}], {nCols - nPad}]
    ];

    (* \:6bcf\:884c\:653e nCols \:4e2a\:6761\:76ee\:ff0c\:6bcf\:6761\:76ee\:5360\:4e24\:683c\:ff08\:56fe\:7ebf + \:6807\:7b7e\:ff09 *)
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

    Export[outFname, finalPlot];
    Print[Style["  [Saved] " <> outFname, Darker[Green]]];
    finalPlot
  ];


(* =========================================================================== *)
(*  Section 2  Channel Definitions                                            *)
(* =========================================================================== *)

$channels = <|
  "SU2AD" -> <|
    "dataDir"        -> "scan_data_su2ad_v1",
    "dataFile"       -> "su2ad_scan_v1_data.wl",
    "sweepParam"     -> "ga",
    "sweepTexLabel"  -> "\\gamma",
    "channelTexLabel"-> "\\mathrm{SU2AD}"
  |>,
  "BFSandwich" -> <|
    "dataDir"        -> "scan_data_bfsandwich_v1",
    "dataFile"       -> "BFSandwich_scan_v1_data.wl",
    "sweepParam"     -> "p",
    "sweepTexLabel"  -> "\\mathrm{p}",
    "channelTexLabel"-> "\\mathrm{BFSandwich}"
  |>,
  "ZRD" -> <|
    "dataDir"        -> "scan_data_zrd_v4",      (* v6 -> v4 *)
    "dataFile"       -> "ZRD_scan_v4_data.wl",   (* v6 -> v4 *)
    "sweepParam"     -> "p",
    "sweepTexLabel"  -> "\\mathrm{p}",
    "channelTexLabel"-> "\\mathrm{ZRD}"
  |>,
  "PhaseCtrlAD" -> <|
    "dataDir"        -> "scan_data_phase_ctrl_ad_p1_v1",
    "dataFile"       -> "phase_ctrl_ad_p1_scan_v1_data.wl",
    "sweepParam"     -> "p1",
    "sweepTexLabel"  -> "p_1",
    "channelTexLabel"-> "\\mathrm{PhaseCtrlAD}"
  |>
|>;


(* =========================================================================== *)
(*  Section 3  Load All Data                                                  *)
(* =========================================================================== *)

Print[Style["\n====== Loading All Data ======", Bold, Larger, Darker[Blue]]];
Scan[LoadChannelData, Keys[$channels]];
Print[Style["Done. Total keys in $dataStore: " <> ToString[Length[$dataStore]], Darker[Green]]];


(* =========================================================================== *)
(*  Section 4  SU2AD  Channel  (sweep: ga)                                   *)
(* =========================================================================== *)

(* ------------------------------------------------------------------------- *)
(*  Plot 1  SU2AD  N=1  Delta curves                                        *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 1: SU2AD N=1 Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 0.6}, Automatic},
    lineThickness = 0.005,
    deltaHNSLD, deltaNHHN,
    deltaHNSLDSt, deltaNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  deltaHNSLD   = SeparationCurveN1["SU2AD_", "ga", "Holevo", "SLD"];
  deltaNHHN    = SeparationCurveN1["SU2AD_", "ga", "NH", "Holevo"];
  deltaHNSLDSt = Directive[ColorData[97][1], Thickness[lineThickness]];
  deltaNHHNSt  = Directive[ColorData[97][2], Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[deltaHNSLD] > 0,
    AppendTo[lineData, deltaHNSLD];
    AppendTo[lineStyles, deltaHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"]];
  ];
  If[Length[deltaNHHN] > 0,
    AppendTo[lineData, deltaNHHN];
    AppendTo[lineStyles, deltaNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}"]];
  ];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{SU2AD},\\,N=1"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}]},
        ImageSize -> {40, 14}],
      lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings -> {0, 0.6}, Alignment -> Left, BaseStyle -> {FontSize -> 11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius -> 3, FrameStyle -> Directive[GrayLevel[0.7], Thin],
    Background -> White, FrameMargins -> 4], {After, Center}]];

  fname = FileNameJoin[{$figDir, "SU2AD_N1_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 2  SU2AD  N=2 ICO  Delta curves                                    *)
(*  Delta_HN/SLD, Delta_NH/HN, Delta_TCR/SLD (lines); Delta_TCR/HN (dots)  *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 2: SU2AD N=2 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 0.6}, Automatic},
    lineThickness = 0.005,
    scatterSize   = 0.015,
    icoSLD, icoHN, icoNH, icoTCR,
    dHNSLD, dNHHN, dTCRSLD, dTCRHN,
    dHNSLDSt, dNHHNSt, dTCRSLDSt, dTCRHNSt,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  icoSLD  = Lookup[$dataStore, "SU2AD_N2_ICO_ga_SLD",    {}];
  icoHN   = Lookup[$dataStore, "SU2AD_N2_ICO_ga_Holevo", {}];
  icoNH   = Lookup[$dataStore, "SU2AD_N2_ICO_ga_NH",     {}];
  icoTCR  = Lookup[$dataStore, "SU2AD_N2_ICO_ga_TCR",    {}];

  dHNSLD  = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
              SeparationCurve["SU2AD_N2_ICO_ga_SLD",    "SU2AD_N2_ICO_ga_Holevo"], {}];
  dNHHN   = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
              SeparationCurve["SU2AD_N2_ICO_ga_Holevo", "SU2AD_N2_ICO_ga_NH"],     {}];
  dTCRSLD = If[Length[icoTCR] > 0 && Length[icoSLD] > 0,
              SeparationCurve["SU2AD_N2_ICO_ga_SLD",    "SU2AD_N2_ICO_ga_TCR"],    {}];
  dTCRHN  = If[Length[icoTCR] > 0 && Length[icoHN] > 0,
              SeparationCurve["SU2AD_N2_ICO_ga_Holevo", "SU2AD_N2_ICO_ga_TCR"],    {}];

  dHNSLDSt  = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt   = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  dTCRSLDSt = Directive[Lighter[ColorData[97][5], 0.3], DotDashed, Thickness[lineThickness]];
  dTCRHNSt  = Directive[ColorData[97][5], PointSize[scatterSize]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};

  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRSLD] > 0,
    AppendTo[lineData, dTCRSLD]; AppendTo[lineStyles, dTCRSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{TCR/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRHN] > 0,
    AppendTo[scatData, dTCRHN]; AppendTo[scatStyles, dTCRHNSt];
    AppendTo[scatLabels, SafeTeX["\\Delta_{\\mathrm{TCR/HN}}^{\\mathrm{ICO}}"]]];

  If[Length[lineData] + Length[scatData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData, PlotStyle -> lineStyles, PlotRange -> All];
  If[Length[scatData] > 0,
    scatPlot = ListPlot[scatData, PlotStyle -> scatStyles, PlotRange -> All];
    finalPlot = Show[finalPlot, scatPlot]];

  finalPlot = Show[finalPlot,
    Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{SU2AD},\\,N=2,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Join[
    Table[{Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5], Point[{0.5,0.5}]},
        ImageSize->{40,14}], scatLabels[[j]]}, {j, Length[scatData]}]],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "SU2AD_N2_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 3  SU2AD  N=3 ICO  Delta curves                                    *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 3: SU2AD N=3 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0, 0.6}, Automatic},
    lineThickness = 0.005,
    icoSLD, icoHN, icoNH, dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  icoSLD = Lookup[$dataStore, "SU2AD_N3_ICO_ga_SLD",    {}];
  icoHN  = Lookup[$dataStore, "SU2AD_N3_ICO_ga_Holevo", {}];
  icoNH  = Lookup[$dataStore, "SU2AD_N3_ICO_ga_NH",     {}];

  dHNSLD = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
             SeparationCurve["SU2AD_N3_ICO_ga_SLD", "SU2AD_N3_ICO_ga_Holevo"], {}];
  dNHHN  = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
             SeparationCurve["SU2AD_N3_ICO_ga_Holevo", "SU2AD_N3_ICO_ga_NH"], {}];

  dHNSLDSt = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\gamma"],
       Style[SafeTeX["\\mathrm{SU2AD},\\,N=3,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "SU2AD_N3_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 4  SU2AD  Cross-N  (all strategies, both Delta types)              *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 4: SU2AD Cross-N Delta comparison (all strategies)", Bold, Darker[Cyan]]];

BuildCrossNPlot[
  "SU2AD", "ga", "\\gamma", "\\mathrm{SU2AD}",
  {{0, 0.6}, Automatic},
  FileNameJoin[{$figDir, "SU2AD_CrossN_AllStrat_Delta.pdf"}]
];


(* =========================================================================== *)
(*  Section 5 (BFSandwich)  Channel  (sweep: p)                              *)
(* =========================================================================== *)

(* ------------------------------------------------------------------------- *)
(*  Plot 5  BFSandwich  N=1  Delta curves                                   *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 5: BFSandwich N=1 Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    dHNSLD, dNHHN, dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  dHNSLD   = SeparationCurveN1["BFSandwich_", "p", "Holevo", "SLD"];
  dNHHN    = SeparationCurveN1["BFSandwich_", "p", "NH", "Holevo"];
  dHNSLDSt = Directive[ColorData[97][1], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][2], Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\,N=1"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "BFSandwich_N1_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 6  BFSandwich  N=2 ICO  Delta curves                               *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 6: BFSandwich N=2 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    scatterSize   = 0.015,
    icoSLD, icoHN, icoNH, icoTCR,
    dHNSLD, dNHHN, dTCRSLD, dTCRHN,
    dHNSLDSt, dNHHNSt, dTCRSLDSt, dTCRHNSt,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  icoSLD  = Lookup[$dataStore, "BFSandwich_N2_ICO_p_SLD",    {}];
  icoHN   = Lookup[$dataStore, "BFSandwich_N2_ICO_p_Holevo", {}];
  icoNH   = Lookup[$dataStore, "BFSandwich_N2_ICO_p_NH",     {}];
  icoTCR  = Lookup[$dataStore, "BFSandwich_N2_ICO_p_TCR",    {}];

  dHNSLD  = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
              SeparationCurve["BFSandwich_N2_ICO_p_SLD",    "BFSandwich_N2_ICO_p_Holevo"], {}];
  dNHHN   = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
              SeparationCurve["BFSandwich_N2_ICO_p_Holevo", "BFSandwich_N2_ICO_p_NH"],     {}];
  dTCRSLD = If[Length[icoTCR] > 0 && Length[icoSLD] > 0,
              SeparationCurve["BFSandwich_N2_ICO_p_SLD",    "BFSandwich_N2_ICO_p_TCR"],    {}];
  dTCRHN  = If[Length[icoTCR] > 0 && Length[icoHN] > 0,
              SeparationCurve["BFSandwich_N2_ICO_p_Holevo", "BFSandwich_N2_ICO_p_TCR"],    {}];

  dHNSLDSt  = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt   = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  dTCRSLDSt = Directive[Lighter[ColorData[97][5], 0.3], DotDashed, Thickness[lineThickness]];
  dTCRHNSt  = Directive[ColorData[97][5], PointSize[scatterSize]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};

  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRSLD] > 0,
    AppendTo[lineData, dTCRSLD]; AppendTo[lineStyles, dTCRSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{TCR/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRHN] > 0,
    AppendTo[scatData, dTCRHN]; AppendTo[scatStyles, dTCRHNSt];
    AppendTo[scatLabels, SafeTeX["\\Delta_{\\mathrm{TCR/HN}}^{\\mathrm{ICO}}"]]];

  If[Length[lineData] + Length[scatData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]];

  linePlot = ListLinePlot[lineData, PlotStyle -> lineStyles, PlotRange -> All];
  If[Length[scatData] > 0,
    scatPlot = ListPlot[scatData, PlotStyle -> scatStyles, PlotRange -> All];
    linePlot = Show[linePlot, scatPlot]];

  finalPlot = Show[linePlot,
    Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\,N=2,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Join[
    Table[{Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5], Point[{0.5,0.5}]},
        ImageSize->{40,14}], scatLabels[[j]]}, {j, Length[scatData]}]],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "BFSandwich_N2_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 7  BFSandwich  N=3 ICO  Delta curves                               *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 7: BFSandwich N=3 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    icoSLD, icoHN, icoNH, dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  icoSLD = Lookup[$dataStore, "BFSandwich_N3_ICO_p_SLD",    {}];
  icoHN  = Lookup[$dataStore, "BFSandwich_N3_ICO_p_Holevo", {}];
  icoNH  = Lookup[$dataStore, "BFSandwich_N3_ICO_p_NH",     {}];

  dHNSLD = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
             SeparationCurve["BFSandwich_N3_ICO_p_SLD", "BFSandwich_N3_ICO_p_Holevo"], {}];
  dNHHN  = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
             SeparationCurve["BFSandwich_N3_ICO_p_Holevo", "BFSandwich_N3_ICO_p_NH"], {}];

  dHNSLDSt = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\,N=3,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "BFSandwich_N3_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 8  BFSandwich  Cross-N  (all strategies, both Delta types)         *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 8: BFSandwich Cross-N Delta comparison (all strategies)", Bold, Darker[Cyan]]];

BuildCrossNPlot[
  "BFSandwich", "p", "\\mathrm{p}", "\\mathrm{BFSandwich}",
  {{0.05, 0.59}, Automatic},
  FileNameJoin[{$figDir, "BFSandwich_CrossN_AllStrat_Delta.pdf"}]
];


(* =========================================================================== *)
(*  Section 6 (ZRD)  Channel  (sweep: p)  \[LongDash] data: v4                        *)
(* =========================================================================== *)

(* ------------------------------------------------------------------------- *)
(*  Plot 9  ZRD  N=1  Delta curves                                          *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 9: ZRD N=1 Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    deltaHNSLD, deltaNHHN, deltaHNSLDSt, deltaNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  deltaHNSLD   = SeparationCurveN1["ZRD_", "p", "Holevo", "SLD"];
  deltaNHHN    = SeparationCurveN1["ZRD_", "p", "NH", "Holevo"];
  deltaHNSLDSt = Directive[ColorData[97][1], Thickness[lineThickness]];
  deltaNHHNSt  = Directive[ColorData[97][2], Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[deltaHNSLD] > 0,
    AppendTo[lineData, deltaHNSLD]; AppendTo[lineStyles, deltaHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"]]];
  If[Length[deltaNHHN] > 0,
    AppendTo[lineData, deltaNHHN]; AppendTo[lineStyles, deltaNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{ZRD},\\,N=1"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "ZRD_N1_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 10  ZRD  N=2 ICO  Delta curves                                     *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 10: ZRD N=2 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    scatterSize   = 0.015,
    icoSLD, icoHN, icoNH, icoTCR,
    dHNSLD, dNHHN, dTCRSLD, dTCRHN,
    dHNSLDSt, dNHHNSt, dTCRSLDSt, dTCRHNSt,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  icoSLD  = Lookup[$dataStore, "ZRD_N2_ICO_p_SLD",    {}];
  icoHN   = Lookup[$dataStore, "ZRD_N2_ICO_p_Holevo", {}];
  icoNH   = Lookup[$dataStore, "ZRD_N2_ICO_p_NH",     {}];
  icoTCR  = Lookup[$dataStore, "ZRD_N2_ICO_p_TCR",    {}];

  dHNSLD  = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
              SeparationCurve["ZRD_N2_ICO_p_SLD",    "ZRD_N2_ICO_p_Holevo"], {}];
  dNHHN   = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
              SeparationCurve["ZRD_N2_ICO_p_Holevo", "ZRD_N2_ICO_p_NH"],     {}];
  dTCRSLD = If[Length[icoTCR] > 0 && Length[icoSLD] > 0,
              SeparationCurve["ZRD_N2_ICO_p_SLD",    "ZRD_N2_ICO_p_TCR"],    {}];
  dTCRHN  = If[Length[icoTCR] > 0 && Length[icoHN] > 0,
              SeparationCurve["ZRD_N2_ICO_p_Holevo", "ZRD_N2_ICO_p_TCR"],    {}];

  dHNSLDSt  = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt   = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  dTCRSLDSt = Directive[Lighter[ColorData[97][5], 0.3], DotDashed, Thickness[lineThickness]];
  dTCRHNSt  = Directive[ColorData[97][5], PointSize[scatterSize]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};

  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRSLD] > 0,
    AppendTo[lineData, dTCRSLD]; AppendTo[lineStyles, dTCRSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{TCR/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRHN] > 0,
    AppendTo[scatData, dTCRHN]; AppendTo[scatStyles, dTCRHNSt];
    AppendTo[scatLabels, SafeTeX["\\Delta_{\\mathrm{TCR/HN}}^{\\mathrm{ICO}}"]]];

  If[Length[lineData] + Length[scatData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData, PlotStyle -> lineStyles, PlotRange -> All];
  If[Length[scatData] > 0,
    scatPlot = ListPlot[scatData, PlotStyle -> scatStyles, PlotRange -> All];
    finalPlot = Show[finalPlot, scatPlot]];

  finalPlot = Show[finalPlot,
    Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{ZRD},\\,N=2,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Join[
    Table[{Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5], Point[{0.5,0.5}]},
        ImageSize->{40,14}], scatLabels[[j]]}, {j, Length[scatData]}]],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "ZRD_N2_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 11  ZRD  N=3 ICO  Delta curves                                     *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 11: ZRD N=3 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    icoSLD, icoHN, icoNH, dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  icoSLD = Lookup[$dataStore, "ZRD_N3_ICO_p_SLD",    {}];
  icoHN  = Lookup[$dataStore, "ZRD_N3_ICO_p_Holevo", {}];
  icoNH  = Lookup[$dataStore, "ZRD_N3_ICO_p_NH",     {}];

  dHNSLD = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
             SeparationCurve["ZRD_N3_ICO_p_SLD", "ZRD_N3_ICO_p_Holevo"], {}];
  dNHHN  = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
             SeparationCurve["ZRD_N3_ICO_p_Holevo", "ZRD_N3_ICO_p_NH"], {}];

  dHNSLDSt = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{ZRD},\\,N=3,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "ZRD_N3_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 12  ZRD  Cross-N  (all strategies, both Delta types)               *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 12: ZRD Cross-N Delta comparison (all strategies)", Bold, Darker[Cyan]]];

BuildCrossNPlot[
  "ZRD", "p", "\\mathrm{p}", "\\mathrm{ZRD}",
  {{0.05, 0.59}, Automatic},
  FileNameJoin[{$figDir, "ZRD_CrossN_AllStrat_Delta.pdf"}]
];


(* =========================================================================== *)
(*  Section 7 (PhaseCtrlAD)  Channel  (sweep: p1)                           *)
(* =========================================================================== *)

(* ------------------------------------------------------------------------- *)
(*  Plot 13  PhaseCtrlAD  N=1  Delta curves                                 *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 13: PhaseCtrlAD N=1 Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    deltaHNSLD, deltaNHHN, deltaHNSLDSt, deltaNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  deltaHNSLD   = SeparationCurveN1["PhaseCtrlAD_", "p1", "Holevo", "SLD"];
  deltaNHHN    = SeparationCurveN1["PhaseCtrlAD_", "p1", "NH", "Holevo"];
  deltaHNSLDSt = Directive[ColorData[97][1], Thickness[lineThickness]];
  deltaNHHNSt  = Directive[ColorData[97][2], Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[deltaHNSLD] > 0,
    AppendTo[lineData, deltaHNSLD]; AppendTo[lineStyles, deltaHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"]]];
  If[Length[deltaNHHN] > 0,
    AppendTo[lineData, deltaNHHN]; AppendTo[lineStyles, deltaNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["p_1"],
       Style[SafeTeX["\\mathrm{PhaseCtrlAD},\\,N=1"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "PhaseCtrlAD_N1_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 14  PhaseCtrlAD  N=2 ICO  Delta curves                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 14: PhaseCtrlAD N=2 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    scatterSize   = 0.015,
    icoSLD, icoHN, icoNH, icoTCR,
    dHNSLD, dNHHN, dTCRSLD, dTCRHN,
    dHNSLDSt, dNHHNSt, dTCRSLDSt, dTCRHNSt,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },

  icoSLD  = Lookup[$dataStore, "PhaseCtrlAD_N2_ICO_p1_SLD",    {}];
  icoHN   = Lookup[$dataStore, "PhaseCtrlAD_N2_ICO_p1_Holevo", {}];
  icoNH   = Lookup[$dataStore, "PhaseCtrlAD_N2_ICO_p1_NH",     {}];
  icoTCR  = Lookup[$dataStore, "PhaseCtrlAD_N2_ICO_p1_TCR",    {}];

  dHNSLD  = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
              SeparationCurve["PhaseCtrlAD_N2_ICO_p1_SLD",    "PhaseCtrlAD_N2_ICO_p1_Holevo"], {}];
  dNHHN   = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
              SeparationCurve["PhaseCtrlAD_N2_ICO_p1_Holevo", "PhaseCtrlAD_N2_ICO_p1_NH"],     {}];
  dTCRSLD = If[Length[icoTCR] > 0 && Length[icoSLD] > 0,
              SeparationCurve["PhaseCtrlAD_N2_ICO_p1_SLD",    "PhaseCtrlAD_N2_ICO_p1_TCR"],    {}];
  dTCRHN  = If[Length[icoTCR] > 0 && Length[icoHN] > 0,
              SeparationCurve["PhaseCtrlAD_N2_ICO_p1_Holevo", "PhaseCtrlAD_N2_ICO_p1_TCR"],    {}];

  dHNSLDSt  = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt   = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  dTCRSLDSt = Directive[Lighter[ColorData[97][5], 0.3], DotDashed, Thickness[lineThickness]];
  dTCRHNSt  = Directive[ColorData[97][5], PointSize[scatterSize]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};

  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRSLD] > 0,
    AppendTo[lineData, dTCRSLD]; AppendTo[lineStyles, dTCRSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{TCR/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dTCRHN] > 0,
    AppendTo[scatData, dTCRHN]; AppendTo[scatStyles, dTCRHNSt];
    AppendTo[scatLabels, SafeTeX["\\Delta_{\\mathrm{TCR/HN}}^{\\mathrm{ICO}}"]]];

  If[Length[lineData] + Length[scatData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]];

  linePlot = ListLinePlot[lineData, PlotStyle -> lineStyles, PlotRange -> All];
  If[Length[scatData] > 0,
    scatPlot = ListPlot[scatData, PlotStyle -> scatStyles, PlotRange -> All];
    linePlot = Show[linePlot, scatPlot]];

  finalPlot = Show[linePlot,
    Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["p_1"],
       Style[SafeTeX["\\mathrm{PhaseCtrlAD},\\,N=2,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Join[
    Table[{Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Table[{Graphics[{scatStyles[[j]], AbsolutePointSize[5], Point[{0.5,0.5}]},
        ImageSize->{40,14}], scatLabels[[j]]}, {j, Length[scatData]}]],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "PhaseCtrlAD_N2_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 15  PhaseCtrlAD  N=3 ICO  Delta curves                             *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 15: PhaseCtrlAD N=3 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    icoSLD, icoHN, icoNH, dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },

  icoSLD = Lookup[$dataStore, "PhaseCtrlAD_N3_ICO_p1_SLD",    {}];
  icoHN  = Lookup[$dataStore, "PhaseCtrlAD_N3_ICO_p1_Holevo", {}];
  icoNH  = Lookup[$dataStore, "PhaseCtrlAD_N3_ICO_p1_NH",     {}];

  dHNSLD = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
             SeparationCurve["PhaseCtrlAD_N3_ICO_p1_SLD", "PhaseCtrlAD_N3_ICO_p1_Holevo"], {}];
  dNHHN  = If[Length[icoHN]  > 0 && Length[icoNH] > 0,
             SeparationCurve["PhaseCtrlAD_N3_ICO_p1_Holevo", "PhaseCtrlAD_N3_ICO_p1_NH"], {}];

  dHNSLDSt = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];

  lineData = {}; lineStyles = {}; lineLabels = {};
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD]; AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN]; AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]];
  If[Length[lineData] === 0, Print[Style["  [SKIP] No data", Orange]]; Return[]];

  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles, Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["p_1"],
       Style[SafeTeX["\\mathrm{PhaseCtrlAD},\\,N=3,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}},
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange, ImageSize -> {700, 440},
    Background -> White, BaseStyle -> {FontFamily -> "Times", FontSize -> 12}];

  legend = Grid[Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0,0.5},{1,0.5}}]},
        ImageSize->{40,14}], lineLabels[[i]]}, {i, Length[lineData]}],
    Spacings->{0,0.6}, Alignment->Left, BaseStyle->{FontSize->11}];

  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius->3, FrameStyle->Directive[GrayLevel[0.7],Thin],
    Background->White, FrameMargins->4], {After,Center}]];

  fname = FileNameJoin[{$figDir, "PhaseCtrlAD_N3_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
  finalPlot
];


(* ------------------------------------------------------------------------- *)
(*  Plot 16  PhaseCtrlAD  Cross-N  (all strategies, both Delta types)       *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 16: PhaseCtrlAD Cross-N Delta comparison (all strategies)", Bold, Darker[Cyan]]];

BuildCrossNPlot[
  "PhaseCtrlAD", "p1", "p_1", "\\mathrm{PhaseCtrlAD}",
  {{0.05, 0.59}, Automatic},
  FileNameJoin[{$figDir, "PhaseCtrlAD_CrossN_AllStrat_Delta.pdf"}]
];


Print[Style["\n====== All 16 plots completed! ======", Bold, Larger, Darker[Blue]]];


(* ::Section:: *)
(*\:603b\:56fenew2\:ff08\:8865\:5145Para\:ff0c\:6539\:987a\:5e8f\:ff09*)


(* =========================================================================== *)
(*  \:4fee\:590d\:7248 BuildCrossNBarePlot                                                 *)
(*  \:4fee\:6539\:70b9\:ff1a                                                                   *)
(*    1. seriesSpecs \:8865\:5165 N3_Para_\:ff1b                                           *)
(*    2. \:904d\:5386\:987a\:5e8f\:6539\:4e3a N1 / N2:Para,FO,ICO / N3:Para,FO,Sup,QCQC,ICO          *)
(*    3. nLighter \:8865\:5165 nVal=3 \:5bf9\:5e94 Para\:ff08\:5df2\:6709\:ff0c\:65e0\:9700\:989d\:5916\:6539\:ff09                    *)
(* =========================================================================== *)

BuildCrossNBarePlot[
    chName_String,
    sweepParam_String, sweepTexStr_String,
    chTexStr_String,   xRange_] :=

  Module[{
      lineThickness = 0.0030,
      chPfx         = chName <> "_",
      hnSldBase     = RGBColor[0.15, 0.35, 0.78],
      nhHnBase      =  RGBColor[0.95, 0.38, 0.15],
      nLighter      = <|1 -> 0.6, 2 -> 0.3, 3 -> 0|>,
stratDash = <|
  "N1"   -> {},                                              (* \:5b9e\:7ebf *)
  "ICO"  -> AbsoluteDashing[{3, 3}/2],                        (* ---- \:77ed\:7eaf\:865a\:7ebf *)
  "Para" -> {},                                              (* \:5b9e\:7ebf *)
  "FO"   -> AbsoluteDashing[{3, 4, 12, 4}/2],                 (* -\[LongDash]-\[LongDash] \:77ed\:957f\:4ea4\:66ff *)
  "Sup"  -> AbsoluteDashing[{3, 4, 3, 4, 12, 4}/2],           (* --\[LongDash]--\[LongDash] \:4e24\:77ed\:4e00\:957f *)
  "QCQC" -> AbsoluteDashing[{12, 4}/2]                        (* \[LongDash]\[LongDash] \:957f\:865a\:7ebf *)
|>
      ,
      MakePair,
      seriesSpecs,
      lineData, lineStyles,
      hnSldStyles, hnSldLabels,
      nhHnStyles,  nhHnLabels,
      barePlot
    },

    MakePair[sldKey_String, hnKey_String, nhKey_String,
             stratTag_String, nVal_Integer, legendSuffix_String] :=
      Module[{cHNSLD, cNHHN, dashDir, dHNSLD, dNHHN},
        cHNSLD  = Lighter[hnSldBase, nLighter[nVal]];
        cNHHN   = Lighter[nhHnBase,  nLighter[nVal]];
        dashDir = stratDash[stratTag];
        dHNSLD  = If[Length[Lookup[$dataStore, sldKey, {}]] > 0 &&
                     Length[Lookup[$dataStore, hnKey,  {}]] > 0,
                     SeparationCurve[sldKey, hnKey], {}];
        dNHHN   = If[Length[Lookup[$dataStore, hnKey, {}]] > 0 &&
                     Length[Lookup[$dataStore, nhKey, {}]] > 0,
                     SeparationCurve[hnKey, nhKey], {}];
        {
          If[Length[dHNSLD] > 0,
            {dHNSLD,
             Directive @@ DeleteCases[{cHNSLD, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{" <> legendSuffix <> "}"]},
            Missing[]],
          If[Length[dNHHN] > 0,
            {dNHHN,
             Directive @@ DeleteCases[{cNHHN, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{" <> legendSuffix <> "}"]},
            Missing[]]
        }
      ];

    (* ------------------------------------------------------------------ *)
    (*  seriesSpecs \:904d\:5386\:987a\:5e8f = \:56fe\:4f8b\:987a\:5e8f                                   *)
    (*  N=1 / N=2: Para, FO, ICO / N=3: Para, FO, Sup, QCQC, ICO         *)
    (*  \[FivePointedStar] \:65b0\:589e N3_Para_ \:884c\:ff08\:539f\:6765\:7f3a\:5931\:ff01\:ff09                                  *)
    (* ------------------------------------------------------------------ *)
    seriesSpecs = {
      (* N=1 *)
      {chPfx <> "N1_"      <> sweepParam <> "_SLD",
       chPfx <> "N1_"      <> sweepParam <> "_Holevo",
       chPfx <> "N1_"      <> sweepParam <> "_NH",       "N1",   1, "N=1"},
      (* N=2 : Para \[RightArrow] FO \[RightArrow] ICO *)
      {chPfx <> "N2_Para_" <> sweepParam <> "_SLD",
       chPfx <> "N2_Para_" <> sweepParam <> "_Holevo",
       chPfx <> "N2_Para_" <> sweepParam <> "_NH",       "Para", 2, "N=2,\\mathrm{Para}"},
      {chPfx <> "N2_FO_"   <> sweepParam <> "_SLD",
       chPfx <> "N2_FO_"   <> sweepParam <> "_Holevo",
       chPfx <> "N2_FO_"   <> sweepParam <> "_NH",       "FO",   2, "N=2,\\mathrm{FO}"},
      {chPfx <> "N2_ICO_"  <> sweepParam <> "_SLD",
       chPfx <> "N2_ICO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N2_ICO_"  <> sweepParam <> "_NH",       "ICO",  2, "N=2,\\mathrm{ICO}"},
      (* N=3 : Para \[RightArrow] FO \[RightArrow] Sup \[RightArrow] QCQC \[RightArrow] ICO  \[LeftArrow] \[FivePointedStar] N3_Para_ \:4e3a\:65b0\:589e *)
      {chPfx <> "N3_Para_" <> sweepParam <> "_SLD",
       chPfx <> "N3_Para_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_Para_" <> sweepParam <> "_NH",       "Para", 3, "N=3,\\mathrm{Para}"},
      {chPfx <> "N3_FO_"   <> sweepParam <> "_SLD",
       chPfx <> "N3_FO_"   <> sweepParam <> "_Holevo",
       chPfx <> "N3_FO_"   <> sweepParam <> "_NH",       "FO",   3, "N=3,\\mathrm{FO}"},
      {chPfx <> "N3_Sup_"  <> sweepParam <> "_SLD",
       chPfx <> "N3_Sup_"  <> sweepParam <> "_Holevo",
       chPfx <> "N3_Sup_"  <> sweepParam <> "_NH",       "Sup",  3, "N=3,\\mathrm{Sup}"},
      {chPfx <> "N3_QCQC_" <> sweepParam <> "_SLD",
       chPfx <> "N3_QCQC_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_QCQC_" <> sweepParam <> "_NH",       "QCQC", 3, "N=3,\\mathrm{QCQC}"},
      {chPfx <> "N3_ICO_"  <> sweepParam <> "_SLD",
       chPfx <> "N3_ICO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N3_ICO_"  <> sweepParam <> "_NH",       "ICO",  3, "N=3,\\mathrm{ICO}"}
    };

    lineData    = {}; lineStyles  = {};
    hnSldStyles = {}; hnSldLabels = {};
    nhHnStyles  = {}; nhHnLabels  = {};

    Scan[
      Function[spec,
        Module[{pair},
          pair = MakePair[
            spec[[1]], spec[[2]], spec[[3]], spec[[4]], spec[[5]], spec[[6]]];
          If[!MissingQ[pair[[1]]],
            AppendTo[lineData,    pair[[1, 1]]];
            AppendTo[lineStyles,  pair[[1, 2]]];
            AppendTo[hnSldStyles, pair[[1, 2]]];
            AppendTo[hnSldLabels, pair[[1, 3]]]
          ];
          If[!MissingQ[pair[[2]]],
            AppendTo[lineData,   pair[[2, 1]]];
            AppendTo[lineStyles, pair[[2, 2]]];
            AppendTo[nhHnStyles, pair[[2, 2]]];
            AppendTo[nhHnLabels, pair[[2, 3]]]
          ]
        ]
      ],
      seriesSpecs
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No data for " <> chName <> " (four-panel)", Orange]];
      Return[$Failed]
    ];

    barePlot = ListLinePlot[lineData,
      PlotStyle      -> lineStyles,
      Frame          -> True,
      FrameStyle     -> Directive[Black, Thickness[0.001]],
      FrameLabel     -> {
        {SafeTeX["\\Delta"], None},
        {SafeTeX[sweepTexStr],
         Style[SafeTeX[chTexStr ], 6, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 8},
      InterpolationOrder->2
    ];

    {barePlot, hnSldStyles, hnSldLabels, nhHnStyles, nhHnLabels}
  ];



(* =========================================================================== *)
(*  BuildFourPanelCrossN  \[LongDash] \:6838\:5fc3\:4fee\:6539\:ff1a\:53cc\:5217\:56fe\:4f8b + \:7ec6\:7ebf + \:5c0f\:5b57                   *)
(* =========================================================================== *)

BuildFourPanelCrossN[outFname_String] :=

  Module[{
      chSpecs = {
        {"SU2AD",       "ga", "\\gamma",     "\\mathrm{SU2AD}",
         {{0,  0.6},  Automatic}},
        {"BFSandwich",  "p",  "p", "\\mathrm{BFSandwich}",
         {{0.05, 0.59}, Automatic}},
        {"ZRD",         "p",  "p", "\\mathrm{ZRD}",
         {{0.05, 0.59}, Automatic}},
        {"PhaseCtrlAD", "p1", "p_1",         "\\mathrm{PhaseCtrlAD}",
         {{0.05, 0.59}, Automatic}}
      },
      panelLabels = {"(a)", "(b)", "(c)", "(d)"},
      results,
      labeledPanels,
      bestHnSldSt, bestHnSldLb, bestNhHnSt, bestNhHnLb,
      MakeLegendRow, MakeSectionTitle,
      hnRows, nhRows, sharedLegend,
      grid, finalFig
    },

    (* ---- 1. Build four bare plots ---- *)
    results = Map[
      Function[sp,
        BuildCrossNBarePlot[sp[[1]], sp[[2]], sp[[3]], sp[[4]], sp[[5]]]
      ],
      chSpecs
    ];

    (* ---- 2. Panel labels (a)-(d) ---- *)
    labeledPanels = MapThread[
      Function[{res, lab},
        If[res === $Failed,
          Graphics[
            {GrayLevel[0.6], Text[Style["no data", Italic, 9], {0.5, 0.5}]},
            Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
            Background -> White],
          Show[res[[1]],
            Epilog -> {   Text[  Style[lab, 10, Bold, FontFamily -> "Times"],  (* \[LeftArrow] \:539f 13 *)    Scaled[{1, 1}],        {1.3, 1.3}       ]            }
          ]
        ]
      ],
      {results, panelLabels}
    ];

    (* ---- 3. \:6536\:96c6\:6700\:5b8c\:6574\:7684\:56fe\:4f8b\:6570\:636e ---- *)
    bestHnSldSt = {}; bestHnSldLb = {};
    bestNhHnSt  = {}; bestNhHnLb  = {};
    Scan[
      Function[r,
        If[r =!= $Failed && Length[r[[2]]] > Length[bestHnSldSt],
          bestHnSldSt = r[[2]];
          bestHnSldLb = r[[3]];
          bestNhHnSt  = r[[4]];
          bestNhHnLb  = r[[5]]
        ]
      ],
      results
    ];

    (* ---- 4. \:56fe\:4f8b\:ff1a\:7ec6\:7ebf swatch + \:5c0f\:5b57\:6807\:7b7e ---- *)
    (*
       \:5173\:952e\:6539\:52a8\:ff1a
       (A) AbsoluteThickness[1.1] \:66ff\:4ee3 Thick\:ff08\:7ea6 2pt\:ff09\:ff0cswatch \:66f4\:7ea4\:7ec6
       (B) ImageSize -> {36, 10} \:7f29\:5c0f swatch \:5c3a\:5bf8
       (C) \:5206\:4e24\:5217\:ff1a\:5de6\:5217 HN/SLD\:ff08\:84dd\:ff09\:ff0c\:53f3\:5217 NH/HN\:ff08\:7ea2\:ff09\:ff0c\:52a0\:7c97\:6807\:9898\:884c\:5206\:7ec4
       (D) Spacings \:7eb5\:5411\:964d\:81f3 0.35\:ff0c\:6a2a\:5411\:52a0\:5bbd\:4ee5\:5206\:5f00\:4e24\:5217
       (E) BaseStyle FontSize \:964d\:81f3 9
    *)

    MakeLegendRow[st_, lb_] :=
      {
        (* swatch: AbsoluteThickness \:4fdd\:8bc1\:7ec6\:5ea6\:4e0e\:9762\:677f\:7ebf\:6761\:4e00\:81f4 *)
        Graphics[
          {st /. Thickness[_] -> AbsoluteThickness[1.1],
           AbsoluteThickness[1.1],
           Line[{{0, 0.5}, {1.8, 0.5}}]},
          ImageSize -> {36, 10}],   (* \[LeftArrow] \:539f {40, 14} *)
        lb
      };

    MakeSectionTitle[txt_String] :=
      {SpanFromLeft,
       Style[txt, Bold, 9, FontFamily -> "Times", GrayLevel[0.3]]};

    (* \:4e24\:5217\:5e76\:6392\:ff1aHN/SLD | NH/HN\:ff0c\:5404\:5217\:6761\:76ee\:6570\:5bf9\:9f50\:ff08\:4e0d\:8db3\:8865\:7a7a\:ff09 *)
    Module[{n1 = Length[bestHnSldSt], n2 = Length[bestNhHnSt], nMax, pad1, pad2,
            col1Rows, col2Rows, titleRow, bodyRows, allRows},
      nMax = Max[n1, n2];
      (* \:8865\:9f50\:77ed\:5217 *)
      pad1 = PadRight[
        Table[MakeLegendRow[bestHnSldSt[[i]], bestHnSldLb[[i]]], {i, n1}],
        nMax, {{"", ""}}];
      pad2 = PadRight[
        Table[MakeLegendRow[bestNhHnSt[[j]],  bestNhHnLb[[j]]],  {j, n2}],
        nMax, {{"", ""}}];

      (* \:6807\:9898\:884c\:ff1a\:84dd\:8272/\:7ea2\:8272\:5c0f\:6807\:9898 *)
      titleRow = { Spacer[5],
        (*Style["\[FilledSquare] \[CapitalDelta]",    9, Bold, RGBColor[0.15, 0.35, 0.78], FontFamily->"Times"],*)
        Style["HN vs SLD", 8, RGBColor[0.15, 0.35, 0.78], FontFamily->"Times"],
        Spacer[40],
        (*Style["\[FilledSquare] \[CapitalDelta]",              9, Bold, RGBColor[0.85, 0.38, 0.05], FontFamily->"Times"],*)
        Style["NH vs HN",  8, RGBColor[0.85, 0.38, 0.05], FontFamily->"Times"]
      };

      (* \:6bcf\:884c\:ff1aswatch_L, label_L, spacer, swatch_R, label_R *)
      bodyRows = Table[
        {pad1[[i, 1]], pad1[[i, 2]], Spacer[10], pad2[[i, 1]], pad2[[i, 2]]},
        {i, nMax}];

      allRows = Prepend[bodyRows, titleRow];

      sharedLegend = Grid[
        allRows,
        Spacings  -> {{0, 0.3, 0.5, 0.3, 0.5}, 0.38},  (* \[LeftArrow] \:7eb5\:5411 0.38\:ff0c\:539f 0.55 *)
        Alignment -> {Left, Center},
        BaseStyle -> {FontFamily -> "Times", FontSize -> 9}  (* \[LeftArrow] \:539f 11 *)
      ]
    ];

    (* ---- 5. \:62fc\:88c5\:603b\:56fe ---- *)
    grid = GraphicsGrid[
      {{labeledPanels[[1]], labeledPanels[[2]]},
       {labeledPanels[[3]], labeledPanels[[4]]}},
      Spacings  -> {0.012, 0.012},
      ImageSize -> {680, 500}
    ];

    finalFig = Row[
      {grid,
       Spacer[12],
       Framed[sharedLegend,
         RoundingRadius -> 3,
         FrameStyle     -> Directive[GrayLevel[0.7], Thin],
         Background     -> White,
         FrameMargins   -> {{8, 8}, {10, 10}}]},  (* \[LeftArrow] \:4e0a\:4e0b\:7559\:591a\:70b9 *)
      BaselinePosition -> Center
    ];

    Export[outFname, finalFig];
    Print[Style["  [Saved] " <> outFname, Darker[Green]]];
    finalFig
  ];


(* =========================================================================== *)
(*  Plot 17  All-channel four-panel Cross-N figure                            *)
(*  Paste this block AFTER the existing  Print["All 16 plots completed!"]    *)
(*  line so it runs last (data already loaded).                               *)
(* =========================================================================== *)

Print[Style["\n  Plot 17: Four-panel Cross-N (all channels)", Bold, Darker[Cyan]]];

BuildFourPanelCrossN[
  FileNameJoin[{$figDir, "CrossN_FourPanel.pdf"}]
];

Print[Style["\n====== Plot 17 completed! ======", Bold, Larger, Darker[Blue]]];

(* =========================================================================== *)
(*  BuildCrossNBarePlotV2                                                       *)
(*  Improvements vs BuildCrossNBarePlot:                                       *)
(*    1. N=3 linestyles fully redesigned -- more distinct from N=1/N=2,        *)
(*       and 5 strategies clearly distinguishable from each other              *)
(*    2. Legend swatch width: {70, 12} (was {36,10}), shows full dash cycle    *)
(*    3. N=3 curves get end-of-curve Callout via PlotLabels                    *)
(*  Interface identical to BuildCrossNBarePlot:                                *)
(*    returns {barePlot, hnSldStyles, hnSldLabels, nhHnStyles, nhHnLabels}     *)
(* =========================================================================== *)

BuildCrossNBarePlotV2[
    chName_String,
    sweepParam_String, sweepTexStr_String,
    chTexStr_String,   xRange_] :=

  Module[{
      lineThickness = 0.0030,
      chPfx         = chName <> "_",
      hnSldBase     = RGBColor[0.15, 0.35, 0.78],
      nhHnBase      = RGBColor[0.85, 0.38, 0.05],
      nLighter      = <|1 -> 0.66, 2 -> 0.25, 3 -> 0.0|>,

      (* ------------------------------------------------------------------  *)
      (*  stratDash nested Association: stratDash[tag][n]                    *)
      (*  N=1:  {}  (solid)                                                  *)
      (*  N=2:  moderate dashes (same as original BuildCrossNBarePlot)       *)
      (*  N=3:  fully redesigned for maximum distinction:                    *)
      (*    Para -> fine dots      {2, 2}                                    *)
      (*    FO   -> dash-dot       {8, 2, 1, 2}                              *)
      (*    Sup  -> long dash      {12, 3}                                   *)
      (*    QCQC -> double dot     {1, 2, 1, 5}                              *)
      (*    ICO  -> dash+dbl-dot   {10, 2, 1, 2, 1, 2}                      *)
      (* ------------------------------------------------------------------  *)
      stratDashN2 = <|
        "N1"   -> {},
        "Para" -> AbsoluteDashing[{1.5, 2}],
        "FO"   -> AbsoluteDashing[{5, 2, 1.5, 2}],
        "Sup"  -> AbsoluteDashing[{9, 2, 1.5, 2}],
        "QCQC" -> AbsoluteDashing[{9, 3.5}],
        "ICO"  -> AbsoluteDashing[{5, 2.5}]
      |>,
      stratDashN3 = <|
        "N1"   -> {},
        "Para" -> AbsoluteDashing[{2, 2}],
        "FO"   -> AbsoluteDashing[{8, 2, 1, 2}],
        "Sup"  -> AbsoluteDashing[{12, 3}],
        "QCQC" -> AbsoluteDashing[{1, 2, 1, 5}],
        "ICO"  -> AbsoluteDashing[{10, 2, 1, 2, 1, 2}]
      |>,

      (* Callout label text for N=3 curves (strategy abbreviation) *)
      n3CalloutLabel = <|
        "Para" -> "Para",
        "FO"   -> "FO",
        "Sup"  -> "Sup",
        "QCQC" -> "QCQC",
        "ICO"  -> "ICO"
      |>,

      GetDash,
      MakePair,
      seriesSpecs,
      lineData,    lineStyles,    linePlotLabels,
      hnSldStyles, hnSldLabels,
      nhHnStyles,  nhHnLabels,
      plotLabs,
      barePlot
    },

    GetDash[stratTag_String, nVal_Integer] :=
      Which[
        stratTag === "N1",  {},
        nVal === 2,         Lookup[stratDashN2, stratTag, {}],
        nVal === 3,         Lookup[stratDashN3, stratTag, {}],
        True,               {}
      ];

    MakePair[sldKey_String, hnKey_String, nhKey_String,
             stratTag_String, nVal_Integer, legendSuffix_String] :=
      Module[{cHNSLD, cNHHN, dashDir, dHNSLD, dNHHN, calloutLab},
        cHNSLD     = Lighter[hnSldBase, nLighter[nVal]];
        cNHHN      = Lighter[nhHnBase,  nLighter[nVal]];
        dashDir    = GetDash[stratTag, nVal];
        dHNSLD     = If[Length[Lookup[$dataStore, sldKey, {}]] > 0 &&
                        Length[Lookup[$dataStore, hnKey,  {}]] > 0,
                        SeparationCurve[sldKey, hnKey], {}];
        dNHHN      = If[Length[Lookup[$dataStore, hnKey, {}]] > 0 &&
                        Length[Lookup[$dataStore, nhKey, {}]] > 0,
                        SeparationCurve[hnKey, nhKey], {}];
        calloutLab = If[nVal === 3 && KeyExistsQ[n3CalloutLabel, stratTag],
                        n3CalloutLabel[stratTag], None];
        {
          If[Length[dHNSLD] > 0,
            {dHNSLD,
             Directive @@ DeleteCases[{cHNSLD, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{" <> legendSuffix <> "}"],
             calloutLab},
            Missing[]],
          If[Length[dNHHN] > 0,
            {dNHHN,
             Directive @@ DeleteCases[{cNHHN, dashDir, Thickness[lineThickness]}, {}],
             SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{" <> legendSuffix <> "}"],
             calloutLab},
            Missing[]]
        }
      ];

    seriesSpecs = {
      {chPfx <> "N1_"      <> sweepParam <> "_SLD",
       chPfx <> "N1_"      <> sweepParam <> "_Holevo",
       chPfx <> "N1_"      <> sweepParam <> "_NH",       "N1",   1, "N=1"},
      {chPfx <> "N2_Para_" <> sweepParam <> "_SLD",
       chPfx <> "N2_Para_" <> sweepParam <> "_Holevo",
       chPfx <> "N2_Para_" <> sweepParam <> "_NH",       "Para", 2, "N=2,\\mathrm{Para}"},
      {chPfx <> "N2_FO_"   <> sweepParam <> "_SLD",
       chPfx <> "N2_FO_"   <> sweepParam <> "_Holevo",
       chPfx <> "N2_FO_"   <> sweepParam <> "_NH",       "FO",   2, "N=2,\\mathrm{FO}"},
      {chPfx <> "N2_ICO_"  <> sweepParam <> "_SLD",
       chPfx <> "N2_ICO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N2_ICO_"  <> sweepParam <> "_NH",       "ICO",  2, "N=2,\\mathrm{ICO}"},
      {chPfx <> "N3_Para_" <> sweepParam <> "_SLD",
       chPfx <> "N3_Para_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_Para_" <> sweepParam <> "_NH",       "Para", 3, "N=3,\\mathrm{Para}"},
      {chPfx <> "N3_FO_"   <> sweepParam <> "_SLD",
       chPfx <> "N3_FO_"   <> sweepParam <> "_Holevo",
       chPfx <> "N3_FO_"   <> sweepParam <> "_NH",       "FO",   3, "N=3,\\mathrm{FO}"},
      {chPfx <> "N3_Sup_"  <> sweepParam <> "_SLD",
       chPfx <> "N3_Sup_"  <> sweepParam <> "_Holevo",
       chPfx <> "N3_Sup_"  <> sweepParam <> "_NH",       "Sup",  3, "N=3,\\mathrm{Sup}"},
      {chPfx <> "N3_QCQC_" <> sweepParam <> "_SLD",
       chPfx <> "N3_QCQC_" <> sweepParam <> "_Holevo",
       chPfx <> "N3_QCQC_" <> sweepParam <> "_NH",       "QCQC", 3, "N=3,\\mathrm{QCQC}"},
      {chPfx <> "N3_ICO_"  <> sweepParam <> "_SLD",
       chPfx <> "N3_ICO_"  <> sweepParam <> "_Holevo",
       chPfx <> "N3_ICO_"  <> sweepParam <> "_NH",       "ICO",  3, "N=3,\\mathrm{ICO}"}
    };

    lineData       = {}; lineStyles     = {}; linePlotLabels = {};
    hnSldStyles    = {}; hnSldLabels    = {};
    nhHnStyles     = {}; nhHnLabels     = {};

    Scan[
      Function[spec,
        Module[{pair},
          pair = MakePair[spec[[1]], spec[[2]], spec[[3]],
                          spec[[4]], spec[[5]], spec[[6]]];
          If[!MissingQ[pair[[1]]],
            AppendTo[lineData,       pair[[1, 1]]];
            AppendTo[lineStyles,     pair[[1, 2]]];
            AppendTo[linePlotLabels, pair[[1, 4]]];
            AppendTo[hnSldStyles,    pair[[1, 2]]];
            AppendTo[hnSldLabels,    pair[[1, 3]]]
          ];
          If[!MissingQ[pair[[2]]],
            AppendTo[lineData,       pair[[2, 1]]];
            AppendTo[lineStyles,     pair[[2, 2]]];
            AppendTo[linePlotLabels, pair[[2, 4]]];
            AppendTo[nhHnStyles,     pair[[2, 2]]];
            AppendTo[nhHnLabels,     pair[[2, 3]]]
          ]
        ]
      ],
      seriesSpecs
    ];

    If[Length[lineData] === 0,
      Print[Style["  [SKIP] No data for " <> chName <> " V2", Orange]];
      Return[$Failed]
    ];

    (* ------------------------------------------------------------------ *)
    (*  PlotLabels: N=3 curves get Callout at After, others get None       *)
    (*  Callout signature: Callout[label, pos, opts...]                    *)
    (*  "Line" appearance = straight leader line to end of curve           *)
    (* ------------------------------------------------------------------ *)
    plotLabs = Map[
      Function[lab,
        If[lab === None || !StringQ[lab],
          None,
          Callout[lab, After,
            Appearance   -> "Line",
            LabelStyle   -> {FontFamily -> "Times", FontSize -> 7, Bold},
            CalloutStyle -> Directive[GrayLevel[0.4], AbsoluteThickness[0.7]],
            LeaderSize   -> 10]
        ]
      ],
      linePlotLabels
    ];

    barePlot = ListLinePlot[lineData,
      PlotStyle      -> lineStyles,
      PlotLabels     -> plotLabs,
      Frame          -> True,
      FrameStyle     -> Directive[Black, Thickness[0.001]],
      FrameLabel     -> {
        {SafeTeX["\\Delta"], None},
        {SafeTeX[sweepTexStr],
         Style[SafeTeX[chTexStr], 6, GrayLevel[0.4]]}
      },
      FrameTicks     -> {{Automatic, None}, {Automatic, None}},
      GridLines      -> {None, Automatic},
      GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
      PlotRange      -> xRange,
      Background     -> White,
      BaseStyle      -> {FontFamily -> "Times", FontSize -> 8}
      ,InterpolationOrder->2
    ];

    {barePlot, hnSldStyles, hnSldLabels, nhHnStyles, nhHnLabels}
  ];


(* ::Section:: *)
(*\:65b0\:603b\:56fe*)


(* =========================================================================== *)
(*  BuildFourPanelCrossNV2                                                     *)
(*  Improvements:                                                              *)
(*    1. Calls BuildCrossNBarePlotV2 (N=3 linestyles + Callout)               *)
(*    2. Legend swatch: ImageSize -> {70, 12} (was {36,10})                   *)
(*    3. Layout identical to BuildFourPanelCrossN                             *)
(*  Output: CrossN_FourPanel_v2.pdf                                           *)
(* =========================================================================== *)

BuildFourPanelCrossNV2[outFname_String] :=

  Module[{
      chSpecs = {
        {"SU2AD",       "ga", "\\gamma",     "\\mathrm{SU2AD}",
         {{0,  0.6},  Automatic}},
        {"BFSandwich",  "p",  "p", "\\mathrm{BFSandwich}",
         {{0.05, 0.59}, Automatic}},
        {"ZRD",         "p",  "p", "\\mathrm{ZRD}",
         {{0.05, 0.59}, Automatic}},
        {"PhaseCtrlAD", "p1", "p_1",         "\\mathrm{PhaseCtrlAD}",
         {{0.05, 0.59}, Automatic}}
      },
      panelLabels = {"(a)", "(b)", "(c)", "(d)"},
      results,
      labeledPanels,
      bestHnSldSt, bestHnSldLb, bestNhHnSt, bestNhHnLb,
      MakeLegendRow,
      sharedLegend,
      grid, finalFig
    },

    (* ---- 1. Build four bare plots using V2 ---- *)
    results = Map[
      Function[sp,
        BuildCrossNBarePlotV2[sp[[1]], sp[[2]], sp[[3]], sp[[4]], sp[[5]]]
      ],
      chSpecs
    ];

    (* ---- 2. Panel labels (a)-(d) ---- *)
    labeledPanels = MapThread[
      Function[{res, lab},
        If[res === $Failed,
          Graphics[
            {GrayLevel[0.6], Text[Style["no data", Italic, 9], {0.5, 0.5}]},
            Frame -> True, FrameStyle -> Directive[Black, Thickness[0.001]],
            Background -> White],
          Show[res[[1]],
            Epilog -> {
              Text[Style[lab, 11, Bold, FontFamily -> "Times"],
                   Scaled[{0.8, 0.8}], {1, 1}]
            }]
        ]
      ],
      {results, panelLabels}
    ];

    (* ---- 3. Collect legend data from most complete panel ---- *)
    bestHnSldSt = {}; bestHnSldLb = {};
    bestNhHnSt  = {}; bestNhHnLb  = {};
    Scan[
      Function[r,
        If[r =!= $Failed && Length[r[[2]]] > Length[bestHnSldSt],
          bestHnSldSt = r[[2]]; bestHnSldLb = r[[3]];
          bestNhHnSt  = r[[4]]; bestNhHnLb  = r[[5]]
        ]
      ],
      results
    ];

    (* ---- 4. Legend: swatch width = 70pt to show full dash period ---- *)
    MakeLegendRow[st_, lb_] :=
      {
        Graphics[
          {st /. Thickness[_] -> AbsoluteThickness[1.1],
           AbsoluteThickness[1.1],
           Line[{{0, 0.5}, {1, 0.5}}]},
          ImageSize -> {70, 12}],   (* <- 70 pt wide, was 36 *)
        lb
      };

    Module[{n1 = Length[bestHnSldSt], n2 = Length[bestNhHnSt], nMax,
            pad1, pad2, titleRow, bodyRows, allRows},
      nMax = Max[n1, n2];
      pad1 = PadRight[
        Table[MakeLegendRow[bestHnSldSt[[i]], bestHnSldLb[[i]]], {i, n1}],
        nMax, {{"", ""}}];
      pad2 = PadRight[
        Table[MakeLegendRow[bestNhHnSt[[j]],  bestNhHnLb[[j]]],  {j, n2}],
        nMax, {{"", ""}}];
      titleRow = {
        Style["\[FilledSquare] \[CapitalDelta]",
              9, Bold, RGBColor[0.15, 0.35, 0.78], FontFamily -> "Times"],
        Style["HN/SLD", 8, RGBColor[0.15, 0.35, 0.78], FontFamily -> "Times"],
        Spacer[10],
        Style["\[FilledSquare] \[CapitalDelta]",
              9, Bold, RGBColor[0.85, 0.38, 0.05], FontFamily -> "Times"],
        Style["NH/HN",  8, RGBColor[0.85, 0.38, 0.05], FontFamily -> "Times"]
      };
      bodyRows = Table[
        {pad1[[i, 1]], pad1[[i, 2]], Spacer[10], pad2[[i, 1]], pad2[[i, 2]]},
        {i, nMax}];
      allRows = Prepend[bodyRows, titleRow];
      sharedLegend = Grid[
        allRows,
        Spacings  -> {{0, 0.3, 0.5, 0.3, 0.5}, 0.38},
        Alignment -> {Left, Center},
        BaseStyle -> {FontFamily -> "Times", FontSize -> 9}]
    ];

    (* ---- 5. Assemble final figure ---- *)
    grid = GraphicsGrid[
      {{labeledPanels[[1]], labeledPanels[[2]]},
       {labeledPanels[[3]], labeledPanels[[4]]}},
      Spacings  -> {0.012, 0.012},
      ImageSize -> {680, 500}
    ];

    finalFig = Row[
      {grid,
       Spacer[12],
       Framed[sharedLegend,
         RoundingRadius -> 3,
         FrameStyle     -> Directive[GrayLevel[0.7], Thin],
         Background     -> White,
         FrameMargins   -> {{8, 8}, {10, 10}}]},
      BaselinePosition -> Center
    ];

    Export[outFname, finalFig];
    Print[Style["  [Saved] " <> outFname, Darker[Green]]];
    finalFig
  ];


(* =========================================================================== *)
(*  Plot 18  All-channel four-panel Cross-N figure V2                         *)
(*  Run after Plot 17 (data already loaded in $dataStore)                     *)
(* =========================================================================== *)

Print[Style["\n  Plot 18: Four-panel Cross-N V2 (N3 new linestyles + Callout + long legend)", Bold, Darker[Cyan]]];

BuildFourPanelCrossNV2[
  FileNameJoin[{$figDir, "CrossN_FourPanel_v2.pdf"}]
];

Print[Style["\n====== Plot 18 completed! ======", Bold, Larger, Darker[Blue]]];
