(* ::Package:: *)
(* N=2 plots with all five non-TCR strategies and QCQC-only TCR. *)

ClearAll["Global`*"];

$packageRoot =
  "D:\\BaiduSyncdisk\\mathematica\\" <>
    StringJoin[FromCharacterCode /@
      {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];

$figDir = FileNameJoin[{$packageRoot, "figures_N2_full5_QCQC_TCR"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];

$stratKeys = {"Para", "FO", "Sup", "QCQC", "ICO"};
$boundKeys = {"SLD", "NH", "Holevo"};
$mergeTol = 10^-10;

$stratLabel = <|
  "Para" -> "Para",
  "FO" -> "FO",
  "Sup" -> "Sup",
  "QCQC" -> "QC-QC",
  "ICO" -> "Gen"
|>;

$boundLabel = <|"SLD" -> "SLD", "NH" -> "NH", "Holevo" -> "HN", "TCR" -> "TCR"|>;

$stratColor = <|
  "Para" -> RGBColor[0.16, 0.38, 0.70],
  "FO" -> RGBColor[0.78, 0.28, 0.18],
  "Sup" -> RGBColor[0.18, 0.55, 0.36],
  "QCQC" -> RGBColor[0.55, 0.30, 0.65],
  "ICO" -> RGBColor[0.12, 0.12, 0.12]
|>;

CleanCurve[curve_] :=
  Select[curve,
    ListQ[#] && Length[#] == 2 && And @@ (NumericQ /@ #) &];

LineStyle[strat_, bound_] := Module[{dash},
  dash = Switch[bound,
    "SLD", {},
    "NH", {Dashing[{0.012, 0.012}]},
    "Holevo", {Dashing[{0.055, 0.025}]},
    _, {}
  ];
  Directive @@ Join[{$stratColor[strat], AbsoluteThickness[1.15]}, dash]
];

PointStyle[strat_] :=
  Directive[$stratColor[strat], AbsolutePointSize[5.5], Opacity[0.9]];

CanonicalCurve[curve_] := SortBy[N @ curve, First];

SameCurveQ[curve1_, curve2_] := Module[{a, b},
  a = CanonicalCurve[curve1];
  b = CanonicalCurve[curve2];
  Length[a] === Length[b] && (Length[a] == 0 || Max[Abs[Flatten[a - b]]] <= $mergeTol)
];

MergedLabel[labels_List] := StringRiffle[DeleteDuplicates[labels], " = "];

MergeCurveItems[items_List] := Module[{groups = {}, pos, idx},
  Do[
    pos = FirstPosition[SameCurveQ[item["Curve"], #["Curve"]] & /@ groups,
      True, Missing["NotFound"]];
    If[MissingQ[pos],
      AppendTo[groups,
        <|"Curve" -> item["Curve"], "Style" -> item["Style"],
          "Labels" -> {item["Label"]}|>],
      idx = pos[[1]];
      groups[[idx]] = Association[groups[[idx]],
        "Labels" -> Append[groups[[idx]]["Labels"], item["Label"]]]
    ],
    {item, items}
  ];
  (<|"Curve" -> #["Curve"], "Style" -> #["Style"],
      "Label" -> MergedLabel[#["Labels"]]|> &) /@ groups
];

LineSymbol[style_] :=
  Graphics[{style, Line[{{0, 0.5}, {1, 0.5}}]},
    PlotRange -> {{0, 1}, {0, 1}}, ImageSize -> {36, 12}];

PointSymbol[style_] :=
  Graphics[{style, Point[{0.5, 0.5}]},
    PlotRange -> {{0, 1}, {0, 1}}, ImageSize -> {36, 12}];

LegendBox[lineStyles_, lineLabels_, pointStyles_, pointLabels_] := Module[
  {lineEntries, pointEntries, entries},
  lineEntries = MapThread[
    Row[{LineSymbol[#1], Spacer[5], Style[#2, 10]}] &,
    {lineStyles, lineLabels}];
  pointEntries = MapThread[
    Row[{PointSymbol[#1], Spacer[5], Style[#2, 10]}] &,
    {pointStyles, pointLabels}];
  entries = Join[lineEntries, pointEntries];
  If[Length[entries] == 0,
    Nothing,
    Placed[
      Framed[
        Grid[Partition[entries, UpTo[2]],
          Alignment -> Left,
          Spacings -> {2.2, 0.45}],
        FrameStyle -> Directive[GrayLevel[0.72], AbsoluteThickness[0.6]],
        Background -> White,
        FrameMargins -> 5,
        RoundingRadius -> 3],
      {After, Center}]
  ]
];

LoadChannelData[spec_Association] := Module[{path, data},
  path = FileNameJoin[{$packageRoot, spec["DataDir"], spec["DataFile"]}];
  If[!FileExistsQ[path],
    Print["[WARN] Missing data file: ", path];
    Return[<||>]
  ];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[AssociationQ[data],
    data,
    Print["[WARN] Could not import association: ", path];
    <||>
  ]
];

MakeN2Plot[spec_Association] := Module[
  {data, xKey, key, lineItems, pointItems, missing, lineData, lineStyles,
   lineLabels, pointData, pointStyles, pointLabels, linePlot, pointPlot,
   plot, legend, pdf, png},

  data = LoadChannelData[spec];
  If[Length[Keys[data]] == 0, Return[$Failed]];

  xKey = spec["XKey"];
  key[strat_, bound_] := "N2_" <> strat <> "_" <> xKey <> "_" <> bound;

  missing = Select[
    Join[
      Flatten[Table[key[strat, bound], {strat, $stratKeys}, {bound, $boundKeys}]],
      {key["QCQC", "TCR"]}
    ],
    !KeyExistsQ[data, #] &
  ];
  If[Length[missing] > 0,
    Print["[WARN] ", spec["Name"], " missing keys: ", missing]
  ];

  lineItems = DeleteCases[
    Flatten[
      Table[
        With[{curve = If[KeyExistsQ[data, key[strat, bound]],
             CleanCurve[data[key[strat, bound]]], {}]},
          If[Length[curve] > 0,
            <|"Curve" -> curve,
              "Style" -> LineStyle[strat, bound],
              "Label" -> $stratLabel[strat] <> "-" <> $boundLabel[bound]|>,
            Nothing]
        ],
        {strat, $stratKeys}, {bound, $boundKeys}],
      1],
    Nothing];
  lineItems = MergeCurveItems[lineItems];

  pointItems = With[
    {curve = If[KeyExistsQ[data, key["QCQC", "TCR"]],
       CleanCurve[data[key["QCQC", "TCR"]]], {}]},
    If[Length[curve] > 0,
      {<|"Curve" -> curve,
        "Style" -> PointStyle["QCQC"],
        "Label" -> $stratLabel["QCQC"] <> "-TCR"|>},
      {}]
  ];

  lineData = If[Length[lineItems] > 0, lineItems[[All, "Curve"]], {}];
  lineStyles = If[Length[lineItems] > 0, lineItems[[All, "Style"]], {}];
  lineLabels = If[Length[lineItems] > 0, lineItems[[All, "Label"]], {}];

  pointData = If[Length[pointItems] > 0, pointItems[[All, "Curve"]], {}];
  pointStyles = If[Length[pointItems] > 0, pointItems[[All, "Style"]], {}];
  pointLabels = If[Length[pointItems] > 0, pointItems[[All, "Label"]], {}];

  linePlot = If[Length[lineData] > 0,
    ListLinePlot[lineData,
      PlotStyle -> lineStyles,
      InterpolationOrder -> 1,
      PlotRange -> {spec["XRange"], Automatic},
      Frame -> False,
      Axes -> False],
    Graphics[{}]];

  pointPlot = If[Length[pointData] > 0,
    ListPlot[pointData,
      PlotStyle -> pointStyles,
      PlotRange -> {spec["XRange"], Automatic},
      Frame -> False,
      Axes -> False],
    Graphics[{}]];

  plot = Show[
    linePlot,
    pointPlot,
    Frame -> True,
    FrameStyle -> Directive[Black, AbsoluteThickness[0.7]],
    FrameLabel -> {
      {Style["MSE (weighted)", 12], None},
      {Style[spec["XLabel"], 12],
       Style[spec["Name"] <> ", N=2", 11, GrayLevel[0.35]]}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.88], AbsoluteThickness[0.5]],
    PlotRange -> {spec["XRange"], Automatic},
    PlotRangePadding -> {Scaled[0.02], Scaled[0.04]},
    ImageSize -> {820, 460},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 11},
    AspectRatio -> 0.58
  ];

  legend = LegendBox[lineStyles, lineLabels, pointStyles, pointLabels];
  plot = If[legend === Nothing, plot, Legended[plot, legend]];

  pdf = FileNameJoin[{$figDir, spec["FileStem"] <> ".pdf"}];
  png = FileNameJoin[{$figDir, spec["FileStem"] <> ".png"}];
  Export[pdf, plot];
  Export[png, plot, ImageResolution -> 220];
  Print["[OK] Saved: ", pdf];
  Print["[OK] Saved: ", png];
  plot
];

$channels = {
  <|"Name" -> "SU(2)+AD", "DataDir" -> "scan_data_su2ad_v1",
    "DataFile" -> "su2ad_scan_v1_data.wl", "XKey" -> "ga",
    "XLabel" -> "AD rate gamma", "XRange" -> {0, 0.6},
    "FileStem" -> "N2_full5_SU2AD_ga"|>,

  <|"Name" -> "BFSandwich", "DataDir" -> "scan_data_bfsandwich_v1",
    "DataFile" -> "BFSandwich_scan_v1_data.wl", "XKey" -> "p",
    "XLabel" -> "bit-flip rate p", "XRange" -> {0.05, 0.6},
    "FileStem" -> "N2_full5_BFSandwich_p"|>,

  <|"Name" -> "Z rotation AD", "DataDir" -> "scan_data_zrd_v4",
    "DataFile" -> "ZRD_scan_v4_data.wl", "XKey" -> "p",
    "XLabel" -> "depolarizing rate p", "XRange" -> {0.05, 0.6},
    "FileStem" -> "N2_full5_ZRD_p"|>,

  <|"Name" -> "Phase-Ctrl-AD", "DataDir" -> "scan_data_phase_ctrl_ad_p1_v1",
    "DataFile" -> "phase_ctrl_ad_p1_scan_v1_data.wl", "XKey" -> "p1",
    "XLabel" -> "p1", "XRange" -> {0.05, 0.6},
    "FileStem" -> "N2_full5_PhaseCtrlAD_p1"|>
};

Print["Saving figures to: ", $figDir];
Scan[MakeN2Plot, $channels];
Print["Done."];
