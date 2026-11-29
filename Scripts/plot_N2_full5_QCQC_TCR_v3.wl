(* ::Package:: *)
(* N=2 plots with all five strategies + QCQC-TCR scatter.
   v4: curve merging via interpolation (cross-strategy/cross-bound),
       distinct dash patterns, MaTeX labels, single-column legend,
       merged curves framed in legend. *)

ClearAll["Global`*"];

$packageRoot =
  "D:\\BaiduSyncdisk\\mathematica\\" <>
    StringJoin[FromCharacterCode /@
      {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];

$figDir = FileNameJoin[{$packageRoot, "figures_N2_full5_QCQC_TCR"}];
If[!DirectoryQ[$figDir], CreateDirectory[$figDir]];

$stratKeys = {"Para", "FO", "QCQC", "ICO"};
$boundKeys = {"SLD", "NH", "Holevo"};
(* ---- merge tolerances ---- *)
$mergeTolRel = 0.005;    (* 0.5% of value range *)
$mergeTolAbs = 0.002;     (* absolute floor *)


(* =========================================================================== *)
(* MaTeX (mirrors plot_N2_N3_all_strategies_bounds.wl)                         *)
(* =========================================================================== *)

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


(* =========================================================================== *)
(* Colors and styles                                                           *)
(* SLD    -> solid                                                             *)
(* NH     -> dashed (clear dash-gap pattern)                                    *)
(* Holevo -> DotDashed (dash-dot-gap, unmistakably different from solid) *)
(* =========================================================================== *)

$stratColor = <|
  "Para" -> ColorData[97][1],
  "FO"   -> ColorData[97][2],
  "QCQC" -> ColorData[97][4],
  "ICO"  -> ColorData[97][5]
|>;

LineStyle[strat_, bound_] := Module[{col, dash},
  col  = $stratColor[strat];
  (* NH: dashed, clearly visible dash-gap cycles.
     Holevo: DotDashed - true circle dots, not short dashes.
     Swatch is widened to 60pt so >=2 full cycles are visible. *)
  dash = Switch[bound,
    "SLD",    {},
    "NH",     {AbsoluteDashing[{6, 4}]},
    "Holevo", DotDashed,
    _,        {}
  ];
  Directive @@ Join[{col, AbsoluteThickness[1.3]},
    If[ListQ[dash], dash, {dash}]]
];

PointStyle[strat_] :=
  Directive[$stratColor[strat], AbsolutePointSize[5.5], Opacity[0.9]];


(* =========================================================================== *)
(* Curve helpers - with interpolation-based merging                             *)
(* =========================================================================== *)

CleanCurve[curve_] :=
  Select[curve, ListQ[#] && Length[#] == 2 && And @@ (NumericQ /@ #) &];

CanonicalCurve[curve_] := Module[{cc, groups},
  cc = CleanCurve[curve];
  groups = GatherBy[cc, Round[First[#], 10^-8] &];
  SortBy[
    ({Mean[#[[All, 1]]], Mean[#[[All, 2]]]} &) /@ groups,
    First]
];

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

MergeCurveItems[items_List] := Module[{groups = {}, pos, idx},
  Do[
    pos = FirstPosition[(CurvesCloseQ[item["Curve"], #["Curve"]] &) /@ groups,
      True, Missing["NotFound"]];
    If[MissingQ[pos],
      AppendTo[groups,
        <|"Curve"  -> item["Curve"],
          "Style"  -> item["Style"],
          "Labels" -> {item["Label"]},
          "Styles" -> {item["Style"]}|>],
      idx = pos[[1]];
      groups[[idx, "Labels"]] = Join[groups[[idx, "Labels"]], {item["Label"]}];
      groups[[idx, "Styles"]] = Join[groups[[idx, "Styles"]], {item["Style"]}];
    ],
    {item, items}
  ];
  (* Return groups with all labels + all original styles preserved *)
  groups
];


(* =========================================================================== *)
(* LaTeX label strings                                                         *)
(* =========================================================================== *)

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


(* =========================================================================== *)
(* Data loading                                                                *)
(* =========================================================================== *)

LoadChannelData[spec_Association] := Module[{path, data},
  path = FileNameJoin[{$packageRoot, spec["DataDir"], spec["DataFile"]}];
  If[!FileExistsQ[path],
    Print["[WARN] Missing: ", path]; Return[<||>]];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[AssociationQ[data], data,
    Print["[WARN] Bad import: ", path]; <||>]
];


(* =========================================================================== *)
(* Legend builder: single-column, manual swatches                              *)
(* - merged entries (IsMerged==True) get a gray frame                     *)
(* - swatch width = 60pt so >=2 dash/dot-dash cycles are visible      *)
(* =========================================================================== *)

LegendLineGfx[style_] :=
  Graphics[{style, Line[{{0.03, 0.5}, {0.97, 0.5}}]},
    PlotRange -> {{0, 1}, {0, 1}},
    ImageSize -> {60, 14},
    ImagePadding -> 0];

LegendDotGfx[style_] :=
  Graphics[
    {style, Disk[{0.5, 0.5}, 0.28]},
    PlotRange -> {{0, 1}, {0, 1}},
    ImageSize -> {14, 14},
    ImagePadding -> 0];

BuildLegend[lineStyles_, lineLabels_, pointStyles_, pointLabels_, isMerged_List:{}] :=
  Module[{lineRows, pointRows, rows, grid, panel, effIsMerged},
    If[Length[lineStyles] + Length[pointStyles] == 0, Return[Nothing]];

    (* Default: no frames.
       Pad isMerged to same length as lineStyles. *)
    effIsMerged = PadRight[
      If[ListQ[isMerged] && Length[isMerged] > 0, isMerged, {}],
      Length[lineStyles],
      False
    ];

    lineRows = MapThread[
      If[#3,
        {Framed[LegendLineGfx[#1],
           FrameStyle -> GrayLevel[0.45],
           FrameMargins -> 1,
           Background -> None],
         SafeTeX[#2]},
        {LegendLineGfx[#1], SafeTeX[#2]}
      ] &,
      {lineStyles, lineLabels, effIsMerged}
    ];

    pointRows = MapThread[
      {LegendDotGfx[#1], SafeTeX[#2]} &,
      {pointStyles, pointLabels}];

    rows = Join[lineRows, pointRows];

    grid = Grid[rows,
      Alignment  -> {{Right, Left}, Baseline},
      Spacings   -> {0.5, 0.55},
      BaseStyle  -> {FontFamily -> "Times", FontSize -> 11}];

    panel = Framed[grid,
      FrameStyle   -> Directive[GrayLevel[0.70], Thin],
      Background   -> White,
      FrameMargins -> {{5, 5}, {5, 5}},
      RoundingRadius -> 3];

    Placed[panel, {After, Center}]
  ];


(* =========================================================================== *)
(* Main plot                                                                   *)
(* =========================================================================== *)

MakeN2Plot[spec_Association] := Module[
  {data, xKey, key, lineItems, pointItem,
   lineGroups, plotCurves, plotStyles,
   legendItems, legendStyles, legendLabels, legendIsMerged,
   pointData, pointStyles, pointLabels,
   linePlot, pointPlot, plot, legendObj,
   pdf, png},

  data = LoadChannelData[spec];
  If[Length[Keys[data]] == 0,
    Print["[SKIP] no data for ", spec["Name"]]; Return[$Failed]];

  xKey = spec["XKey"];
  key[strat_, bound_] := "N2_" <> strat <> "_" <> xKey <> "_" <> bound;

  (* ---- gather ALL line curves: strats x {SLD, NH, Holevo} ---- *)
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
  plotStyles = lineGroups[[All, "Style"]];   (* representative style *)

  (* ---- data for legend: one entry per original label ---- *)
  legendItems = Flatten[
    Table[
      Table[
        <|"Curve"    -> group["Curve"],
          "Style"    -> group["Style"],
          "Label"    -> group["Labels"][[i]],
          "IsMerged" -> (Length[group["Labels"]] > 1)|>,
        {i, Length[group["Labels"]]}],
      {group, lineGroups}],
    1
  ];
  legendStyles  = legendItems[[All, "Style"]];
  legendLabels  = legendItems[[All, "Label"]];
  legendIsMerged = legendItems[[All, "IsMerged"]];

  (* ---- QCQC-TCR scatter ---- *)
  pointItem = With[{curve = If[KeyExistsQ[data, key["QCQC", "TCR"]],
       CleanCurve[data[key["QCQC", "TCR"]]], {}]},
    If[Length[curve] > 0,
      <|"Curve" -> curve,
        "Style" -> PointStyle["QCQC"],
        "Label" -> LegendTexStr["QCQC", "TCR"]|>,
      Nothing]];

  (* ---- point data ---- *)
  pointData   = If[pointItem =!= Nothing, {pointItem["Curve"]},  {}];
  pointStyles = If[pointItem =!= Nothing, {pointItem["Style"]},  {}];
  pointLabels = If[pointItem =!= Nothing, {pointItem["Label"]},  {}];

  (* ---- plots ---- *)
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
      Frame -> False, Axes -> False],
    Graphics[{}]];

  plot = Show[
    linePlot, pointPlot,
    Frame -> True,
    FrameStyle -> Directive[Black, Thin],
    FrameLabel -> {
      {SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {SafeTeX[spec["XLabelTex"]], None}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
    PlotRange -> {spec["XRange"], Automatic},
    PlotRangePadding -> {Scaled[0.02], Scaled[0.04]},
    ImageSize -> {700, 440},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 11},
    AspectRatio -> 0.58
  ];

  (* ---- add legend ---- *)
  legendObj = BuildLegend[legendStyles, legendLabels, pointStyles, pointLabels, legendIsMerged];
  plot = If[legendObj === Nothing, plot, Legended[plot, legendObj]];

  pdf = FileNameJoin[{$figDir, spec["FileStem"] <> ".pdf"}];
  png = FileNameJoin[{$figDir, spec["FileStem"] <> ".png"}];
  Export[pdf, plot];
  Quiet @ Export[png, plot, ImageResolution -> 220];
  Print["[OK] Saved: ", pdf];
  Print["[OK] Saved: ", png];
  plot
];


(* =========================================================================== *)
(* Channel specs                                                               *)
(* =========================================================================== *)

$channels = {
  <|"Name" -> "SU(2)+AD",
    "TitleTex" -> "\\mathrm{SU(2){+}AD}",
    "DataDir"  -> "scan_data_su2ad_v1",
    "DataFile" -> "su2ad_scan_v1_data.wl",
    "XKey"     -> "gamma",
    "XLabelTex"-> "\\gamma",
    "XRange"   -> {0, 0.6},
    "FileStem" -> "N2_full5_SU2AD_gamma"|>,

  <|"Name" -> "BFSandwich",
    "TitleTex" -> "\\mathrm{BFSandwich}",
    "DataDir"  -> "scan_data_bfsandwich_v1",
    "DataFile" -> "BFSandwich_scan_v1_data.wl",
    "XKey"     -> "p",
    "XLabelTex"-> "p",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_BFSandwich_p"|>,

  <|"Name" -> "Z rotation AD",
    "TitleTex" -> "\\mathrm{ZRD}",
    "DataDir"  -> "scan_data_zrd_v4",
    "DataFile" -> "ZRD_scan_v4_data.wl",
    "XKey"     -> "p",
    "XLabelTex"-> "p",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_ZRD_p"|>,

  <|"Name" -> "Phase-Ctrl-AD",
    "TitleTex" -> "\\mathrm{Phase{-}Ctrl{-}AD}",
    "DataDir"  -> "scan_data_phase_ctrl_ad_p1_v1",
    "DataFile" -> "phase_ctrl_ad_p1_scan_v1_data.wl",
    "XKey"     -> "p1",
    "XLabelTex"-> "p_1",
    "XRange"   -> {0.05, 0.6},
    "FileStem" -> "N2_full5_PhaseCtrlAD_p1"|>
};


(* =========================================================================== *)
(* Run                                                                         *)
(* =========================================================================== *)

Print["Saving figures to: ", $figDir];
Print["Merge tolerances: rel=", $mergeTolRel, ", abs=", $mergeTolAbs];
Scan[MakeN2Plot, $channels];
Print["Done."];
