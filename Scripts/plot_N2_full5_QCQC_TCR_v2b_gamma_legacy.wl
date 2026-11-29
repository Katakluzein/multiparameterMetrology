(* N=2 plots with all five non-TCR strategies and QCQC-only TCR. *)

ClearAll["Global`*"];

$mmaTeXAvailable = False;
Quiet @ Check[
  Needs["MaTeX`"];
  $mmaTeXAvailable = True;,
  $mmaTeXAvailable = False;
];

SafeTeX[tex_String] :=
  If[$mmaTeXAvailable,
    Quiet @ Check[
      MaTeX[tex, "DisplayStyle" -> False, FontSize -> 12],
      Style[StringReplace[tex, {"\\mathrm{" -> "", "}" -> "",
        "\\text{-}" -> "-", "\\" -> ""}], 12, FontFamily -> "Times"]
    ],
    Style[StringReplace[tex, {"\\mathrm{" -> "", "}" -> "",
      "\\text{-}" -> "-", "\\" -> ""}], 12, FontFamily -> "Times"]
  ];


$packageRoot =
  "D:\\BaiduSyncdisk\\mathematica\\" <>
    StringJoin[FromCharacterCode /@
      {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];

$figDir = FileNameJoin[{$packageRoot, "figures_N2_full5_QCQC_TCR_legacy_gamma"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];

$stratKeys = {"Para", "FO", "QCQC", "ICO"};
$boundKeys = {"SLD", "NH", "Holevo"};
$mergeTolRel = 0.005;
$mergeTolAbs = 0.002;

$stratTex = <|
  "Para" -> "\\mathrm{Para}",
  "FO"   -> "\\mathrm{FO}",
  "QCQC" -> "\\mathrm{QC{-}QC}",
  "ICO"  -> "\\mathrm{Gen}"
|>;

$boundTex = <|
  "SLD"    -> "\\mathrm{SLD}",
  "NH"     -> "\\mathrm{NH}",
  "Holevo" -> "\\mathrm{HN}",
  "TCR"    -> "\\mathrm{TCR}"
|>;

LegendTexStr[strat_, bound_] :=
  $stratTex[strat] <> "\\text{-}" <> $boundTex[bound];

$stratColor = <|
  "Para" -> ColorData[97][1],
  "FO"   -> ColorData[97][2],
  "QCQC" -> ColorData[97][4],
  "ICO"  -> ColorData[97][5]
|>;

CleanCurve[curve_] :=
  Select[curve,
    ListQ[#] && Length[#] == 2 && And @@ (NumericQ /@ #) &];

LineStyle[strat_, bound_] := Module[{col, dash},
  col  = $stratColor[strat];
  dash = Switch[bound,
    "SLD",    {},
    "NH",     {AbsoluteDashing[{6, 4}]},
    "Holevo", {DotDashed},
    _,        {}
  ];
  Directive @@ Join[{col, AbsoluteThickness[1.3]}, dash]
];

PointStyle[strat_] :=
  Directive[$stratColor[strat], AbsolutePointSize[5.5], Opacity[0.9]];

CanonicalCurve[curve_] :=
  SortBy[Last /@ GatherBy[N @ curve, Round[First[#], 10^-10] &], First];

(* Build an Interpolation object from a cleaned curve,
   returning Missing if too few points. *)
CurveInterp[c_] :=
  Module[{cc = CanonicalCurve[c]},
    If[Length[cc] < 2, Return[Missing["NotEnoughPoints"]]];
    Interpolation[cc, InterpolationOrder -> 1]
  ];

(* Compare two curves by interpolating both on a common grid
   and checking max absolute deviation against tolerance.
   Works even when curves have different x-grids / point counts. *)
CurvesCloseQ[c1_, c2_] :=
  Module[{i1, i2, cc1, cc2, xs, y1, y2, diff, rng, tol},
    i1 = CurveInterp[c1]; i2 = CurveInterp[c2];
    If[MissingQ[i1] || MissingQ[i2], Return[False]];
    (* common x grid: union of both curves' x-values, clipped to overlap *)
    cc1 = CanonicalCurve[c1]; cc2 = CanonicalCurve[c2];
    xs = Union[Flatten[{cc1[[All, 1]], cc2[[All, 1]]}]];
    xs = Select[xs,
      (cc1[[1, 1]] <= # <= cc1[[-1, 1]]) &&
      (cc2[[1, 1]] <= # <= cc2[[-1, 1]]) &];
    If[Length[xs] < 2, Return[False]];
    y1 = i1 /@ xs;  y2 = i2 /@ xs;
    diff = Max[Abs[y1 - y2]];
    rng  = Max[Max[y1] - Min[y1], Max[y2] - Min[y2]];
    tol  = Max[$mergeTolAbs, $mergeTolRel * Max[rng, $mergeTolAbs]];
    diff <= tol
  ];

(* Merge curve items preserving all labels and styles per group.
   Returns list of groups with Keys: Curve, Style, Labels, Styles. *)
MergeCurveItems[items_List] := Module[{groups = {}, pos, idx},
  Do[
    pos = FirstPosition[
      (CurvesCloseQ[item["Curve"], #["Curve"]] &) /@ groups,
      True, Missing["NotFound"]];
    If[MissingQ[pos],
      AppendTo[groups,
        <|"Curve"  -> item["Curve"],
          "Style"  -> item["Style"],
          "Labels" -> {item["Label"]},
          "Styles" -> {item["Style"]}|>],
      idx = pos[[1]];
      groups[[idx, "Labels"]] =
        Join[groups[[idx, "Labels"]], {item["Label"]}];
      groups[[idx, "Styles"]] =
        Join[groups[[idx, "Styles"]], {item["Style"]}];
    ],
    {item, items}
  ];
  groups
];

(* ---- Legend swatch graphics ---- *)

(* Uniform graphic size for line and dot legends, so that  *)
(* each block's internal Grid has identical column widths.   *)
$legendGfxSize = {60, 14};

LegendLineGfx[style_] :=
  Graphics[{style, Line[{{0.03, 0.5}, {0.97, 0.5}}]},
    PlotRange -> {{0, 1}, {0, 1}},
    ImageSize -> $legendGfxSize,
    ImagePadding -> 0];

LegendDotGfx[style_] :=
  Graphics[{style, AbsolutePointSize[6], Point[{0.5, 0.5}]},
    PlotRange -> {{0, 1}, {0, 1}},
    ImageSize -> $legendGfxSize,
    ImagePadding -> 0];

(* Build single-column manual legend.
   groupIDs: list parallel to lineStyles/lineLabels.
     Same integer ID  = same merged group -> frame together.
     None              = not merged, no frame.
   Point entries are always un-framed (appended as None).

   Each block is a self-contained Grid (1 row, 2 columns) or
   a Framed[Grid[...]] for merged groups, then assembled
   with Column to avoid mixing list-rows and framed objects. *)
BuildLegend[lineStyles_, lineLabels_, pointStyles_, pointLabels_,
           groupIDs_List : {}] := Module[
  {lineRows, pointRows, allRows, allIDs, blocks, i, j, thisID,
   subRows, columnItems, panel},

  If[Length[lineStyles] + Length[pointStyles] == 0, Return[Nothing]];

  lineRows = MapThread[
    {LegendLineGfx[#1], SafeTeX[#2]} &,
    {lineStyles, lineLabels}];

  pointRows = MapThread[
    {LegendDotGfx[#1], SafeTeX[#2]} &,
    {pointStyles, pointLabels}];

  allRows = Join[lineRows, pointRows];
  allIDs  = PadRight[groupIDs, Length[allRows], None];

  (* Build blocks: each block is a display object (Grid or Framed),
     never a raw list. *)
  blocks = {};
  i = 1;
  While[i <= Length[allRows],
    thisID = allIDs[[i]];
    If[thisID === None,
      (* Unframed single row: wrap in Pane with left ImageMargins
         so that the visual left edge aligns with framed blocks. *)
      AppendTo[blocks,
        Pane[
          Grid[{allRows[[i]]},
            Alignment -> {{Right, Left}, Baseline},
            Spacings  -> {0.5, 0},
            BaseStyle -> {FontFamily -> "Times", FontSize -> 11}],
          ImageMargins -> {{4, 0}, {0, 0}}]];
      i++,
      (* Collect consecutive rows with same ID *)
      j = i + 1;
      While[j <= Length[allRows] && allIDs[[j]] === thisID,
        j++];
      subRows = allRows[[i ;; j - 1]];
      If[Length[subRows] == 1,
        (* Single-item merged group: wrap in Pane with same left
           ImageMargins so the visual left edge matches framed
           multi-item blocks. *)
        AppendTo[blocks,
          Pane[
            Grid[{subRows[[1]]},
              Alignment -> {{Right, Left}, Baseline},
              Spacings  -> {0.5, 0},
              BaseStyle -> {FontFamily -> "Times", FontSize -> 11}],
            ImageMargins -> {{4, 0}, {0, 0}}]],
        (* Frame the whole subgroup together with gray rounded frame *)
        AppendTo[blocks,
          Framed[
            Grid[subRows,
              Alignment -> {{Right, Left}, Baseline},
              Spacings  -> {0.5, 0.35},
              BaseStyle -> {FontFamily -> "Times", FontSize -> 11}],
            FrameStyle   -> GrayLevel[0.55],
            FrameMargins -> {{4, 4}, {2, 2}},
            Background   -> None,
            RoundingRadius -> 4
          ]
        ];
      ];
      i = j;
    ];
  ];

  (* Assemble with Column: all blocks are display objects,
     no type mixing. *)
  columnItems = Column[blocks,
    Spacings -> 0.35,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 11}];

  panel = Framed[columnItems,
    FrameStyle   -> Directive[GrayLevel[0.70], Thin],
    Background   -> White,
    FrameMargins -> {{6, 6}, {4, 4}},
    RoundingRadius -> 4];

  Placed[panel, {After, Center}]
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
  {data, xKey, key, lineItems, lineGroups, plotCurves, plotStyles,
   legendItems, legendStyles, legendLabels, legendIsMerged,
   pointItem, pointData, pointStyles, pointLabels,
   linePlot, pointPlot, plot, legendObj, pdf, png},

  data = LoadChannelData[spec];
  If[Length[Keys[data]] == 0,
    Print["[SKIP] no data for ", spec["Name"]]; Return[$Failed]];

  xKey = spec["XKey"];
  key[strat_, bound_] := "N2_" <> strat <> "_" <> xKey <> "_" <> bound;

  (* ---- gather ALL line curves ---- *)
  lineItems = DeleteCases[
    Flatten[
      Table[
        With[{curve = If[KeyExistsQ[data, key[s, b]],
               CleanCurve[data[key[s, b]]], {}]},
          If[Length[curve] > 0,
            <|"Curve" -> curve,
              "Style" -> LineStyle[s, b],
              "Label" -> LegendTexStr[s, b]|>,
            Nothing]],
        {s, $stratKeys}, {b, $boundKeys}],
      1],
    Nothing];

  Print["  raw curves: ", Length[lineItems]];
  lineGroups = MergeCurveItems[lineItems];
  Print["  after merge: ", Length[lineGroups], " groups, ",
    Total[Length /@ lineGroups[[All, "Labels"]]], " legend entries"];

  (* ---- data for plotting: one curve per merged group ---- *)
  plotCurves = lineGroups[[All, "Curve"]];
  plotStyles = lineGroups[[All, "Style"]];

  (* ---- data for legend: one entry per original label ---- *)
  legendItems = Flatten[
    Table[
      Table[
        <|"Curve" -> group["Curve"],
          "Style" -> group["Style"],
          "Label" -> group["Labels"][[i]]|>,
        {i, Length[group["Labels"]]}],
      {group, lineGroups}],
    1];

  (* Build groupIDs: same integer = same merged group -> framed together.
     Unmerged entries get None (no frame). *)
  groupIDCounter = 0;
  groupIDs = Flatten[
    Table[
      If[Length[group["Labels"]] > 1,
        groupIDCounter++;
        ConstantArray[groupIDCounter, Length[group["Labels"]]],
        ConstantArray[None, Length[group["Labels"]]]
      ],
      {group, lineGroups}]
  ];
  (* Point entries are never framed *)
  groupIDs = Join[groupIDs,
    ConstantArray[None, Length[pointStyles]]];

  legendStyles  = legendItems[[All, "Style"]];
  legendLabels  = legendItems[[All, "Label"]];

  (* ---- QCQC-TCR scatter ---- *)
  pointItem = With[{curve = If[KeyExistsQ[data, key["QCQC", "TCR"]],
       CleanCurve[data[key["QCQC", "TCR"]]], {}]},
    If[Length[curve] > 0,
      <|"Curve" -> curve,
        "Style" -> PointStyle["QCQC"],
        "Label" -> LegendTexStr["QCQC", "TCR"]|>,
      Nothing]];

  pointData   = If[pointItem =!= Nothing, {pointItem["Curve"]},  {}];
  pointStyles = If[pointItem =!= Nothing, {pointItem["Style"]},  {}];
  pointLabels = If[pointItem =!= Nothing, {pointItem["Label"]},  {}];

  linePlot = If[Length[plotCurves] > 0,
    ListLinePlot[plotCurves,
      PlotStyle -> plotStyles,
      InterpolationOrder -> 1,
      PlotRange -> {spec["XRange"], Automatic},
      Frame -> False, Axes -> False],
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
    FrameStyle -> Directive[Black, Thin],
    FrameLabel -> {
      {SafeTeX["\\mathrm{MSE\ (weighted)}"], None},
      {SafeTeX[spec["XLabelTex"]], None}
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

  legendObj = BuildLegend[legendStyles, legendLabels, pointStyles, pointLabels, groupIDs];
  plot = If[legendObj === Nothing, plot, Legended[plot, legendObj]];

  pdf = FileNameJoin[{$figDir, spec["FileStem"] <> ".pdf"}];
  png = FileNameJoin[{$figDir, spec["FileStem"] <> ".png"}];
  Export[pdf, plot];
  Quiet[Export[png, plot, ImageResolution -> 220], Export::unsmeta];
  Print["[OK] Saved: ", pdf];
  Print["[OK] Saved: ", png];
  plot
];

$channels = {
  <|"Name" -> "SU(2)+AD",
    "DataDir"  -> "scan_data_su2ad_v1",
    "DataFile" -> "su2ad_scan_v1_data.wl",
    "XKey"     -> "gamma",
    "XLabelTex"-> "\\gamma",
    "XRange"   -> {0, 0.6},
    "FileStem" -> "N2_full5_SU2AD_gamma"|>,

  <|"Name" -> "BFSandwich",
    "DataDir"  -> "scan_data_bfsandwich_v1",
    "DataFile" -> "BFSandwich_scan_v1_data.wl",
    "XKey"     -> "p",
    "XLabelTex"-> "p",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_BFSandwich_p"|>,

  <|"Name" -> "Z rotation AD",
    "DataDir"  -> "scan_data_zrd_v4",
    "DataFile" -> "ZRD_scan_v4_data.wl",
    "XKey"     -> "p",
    "XLabelTex"-> "p",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_ZRD_p"|>,

  <|"Name" -> "Phase-Ctrl-AD",
    "DataDir"  -> "scan_data_phase_ctrl_ad_p1_v1",
    "DataFile" -> "phase_ctrl_ad_p1_scan_v1_data.wl",
    "XKey"     -> "p1",
    "XLabelTex"-> "p_1",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_PhaseCtrlAD_p1"|>
};

Print["Saving figures to: ", $figDir];
Scan[MakeN2Plot, $channels];
Print["Done."];
