(* ::Package:: *)

(* =========================================================================== *)
(*  GAD_combined_plot.wl  \[LongDash]  v3                                                *)
(*                                                                             *)
(*  \:5728 v2 \:57fa\:7840\:4e0a\:ff1a                                                             *)
(*    1. \:4ece\:539f\:59cb Graphics \:4ee3\:7801\:63d0\:53d6\:4e86 Tag#3\:3001Tag#4\:3001Tag#7\:3001Tag#8 \:7684\:6563\:70b9\:5750\:6807   *)
(*    2. \:628a\:8fd9\:56db\:7ec4\:6563\:70b9\:5e76\:5165\:4e3b\:7ed8\:56fe\:ff0c\:4e0d\:518d\:753b gFigA                               *)
(*    3. \:6700\:7ec8\:5408\:5e76\:56fe = \:6563\:70b9\:56fe + gN2 + gN3                                   *)
(*                                                                             *)
(*  \:6563\:70b9\:6765\:6e90\:ff08\:5747\:6765\:81ea\:539f\:59cb Graphics \:4e2d\:7684 Annotation \:6807\:8bb0\:5750\:6807\:ff09\:ff1a             *)
(*    Tag#3 \:83f1\:5f62  \[Dash] N2_Para_gg_QFI  (v1_data \:6563\:70b9)                         *)
(*    Tag#4 \:4e09\:89d2  \[Dash] N2_ICO_gg_QFI   (v1_data \:6563\:70b9)                         *)
(*    Tag#7 \:7a7a\:65b9\:6846  \[Dash] N3_Sup/ICO_gg_QFI (v1_data \:6563\:70b9)                      *)
(*    Tag#8 \:7a7a\:83f1\:5f62  \[Dash] N3_Para_gg_QFI   (v1_data \:6563\:70b9)                      *)
(*                                                                             *)
(*  \:4f7f\:7528\:524d\:ff1a\:4fee\:6539 \[Section]0 \:4e2d dataFile \:548c figDir \:4e3a\:6b63\:786e\:8def\:5f84\:540e\:76f4\:63a5\:8fd0\:884c\:3002              *)
(* =========================================================================== *)

ClearAll["Global`*"];


(* =========================================================================== *)
(* \[Section]0  \:8def\:5f84                                                                       *)
(* =========================================================================== *)

dataFile = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784\\scan_data_gad_omega_v1\\gad_omega_scan_v1_data.wl";
figDir   = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784\\figures";

If[!FileExistsQ[dataFile],
  Print[Style["ERROR: \:6570\:636e\:6587\:4ef6\:672a\:627e\:5230:\n  " <> dataFile, Red, Bold]]; Abort[]];
store = Import[dataFile, "WL"];
Print[Style["[OK] \:6570\:636e\:52a0\:8f7d\:5b8c\:6210\:ff0c\:5171 " <> ToString[Length[store]] <> " \:6761\:66f2\:7ebf\:3002",
  Darker[Green]]];


(* =========================================================================== *)
(* \[Section]1  \:4ece gad_omega_scan_v1_data.wl \:8bfb\:53d6 N=2 \:548c N=3 \:7684 QFI \:66f2\:7ebf                *)
(* =========================================================================== *)

dat2Para = store["N2_Para_gg_QFI"];   (* N=2, \:5e73\:884c\:7b56\:7565     *)
dat2FO   = store["N2_FO_gg_QFI"];    (* N=2, FO \:7b56\:7565      *)
dat2ICO  = store["N2_ICO_gg_QFI"];   (* N=2, ICO \:7b56\:7565     *)

dat3Para = store["N3_Para_gg_QFI"];   (* N=3, \:5e73\:884c\:7b56\:7565     *)
dat3FO   = store["N3_FO_gg_QFI"];    (* N=3, FO \:7b56\:7565      *)
dat3Sup  = store["N3_Sup_gg_QFI"];   (* N=3, Sup \:7b56\:7565     *)
dat3QCQC = store["N3_QCQC_gg_QFI"]; (* N=3, QCQC \:7b56\:7565    *)
dat3ICO  = store["N3_ICO_gg_QFI"];   (* N=3, ICO \:7b56\:7565     *)


(* =========================================================================== *)
(* \[Section]2  \:4ece\:539f\:59cb Graphics \:63d0\:53d6\:7684\:6563\:70b9\:6570\:636e                                          *)
(*     \:ff08Tag#3\:3001Tag#4 \[RightArrow] N=2\:5c42\:6563\:70b9\:ff1b Tag#7\:3001Tag#8 \[RightArrow] N=3\:5c42\:6563\:70b9\:ff09                 *)
(* =========================================================================== *)

(* Tag#3: N2_Para_gg_QFI \:6563\:70b9 (\:83f1\:5f62\:6807\:8bb0) *)
scatN2Para = {
  {0.01, 15.8794}, {0.06, 15.2582}, {0.11, 14.6062}, {0.16, 13.9227},
  {0.21, 13.2075}, {0.26, 12.4602}, {0.31, 11.6811}, {0.36, 10.8705},
  {0.41, 10.0294}, {0.46,  9.1595}, {0.51,  8.2632}, {0.56,  7.3442},
  {0.61,  6.4075}, {0.66,  5.4600}, {0.71,  4.5113}, {0.76,  3.5949},
  {0.81,  2.7909}, {0.86,  2.0563}, {0.91,  1.3448}, {0.96,  0.6174}};

(* Tag#4: N2_ICO_gg_QFI \:6563\:70b9 (\:4e09\:89d2\:6807\:8bb0) *)
scatN2ICO = {
  {0.01, 15.8396}, {0.06, 15.0256}, {0.11, 14.1918}, {0.16, 13.3384},
  {0.21, 12.4660}, {0.26, 11.5756}, {0.31, 10.6685}, {0.36,  9.7466},
  {0.41,  8.8123}, {0.46,  7.8691}, {0.51,  6.9243}, {0.56,  6.0626},
  {0.61,  5.2945}, {0.66,  4.5903}, {0.71,  3.9272}, {0.76,  3.2861},
  {0.81,  2.6503}, {0.86,  2.0042}, {0.91,  1.3319}, {0.96,  0.6164}};

(* Tag#7: N3_Sup/ICO_gg_QFI \:6563\:70b9 (\:7a7a\:65b9\:6846\:6807\:8bb0) *)
scatN3Sup = {
  {0.01, 35.6828}, {0.06, 34.0346}, {0.11, 32.2852}, {0.16, 30.4389},
  {0.21, 28.5011}, {0.26, 26.4792}, {0.31, 24.3822}, {0.36, 22.2215},
  {0.41, 20.0113}, {0.46, 17.7687}, {0.51, 15.5144}, {0.56, 13.2731},
  {0.61, 11.0742}, {0.66,  9.0653}, {0.71,  7.3280}, {0.76,  5.8111},
  {0.81,  4.4488}, {0.86,  3.2016}, {0.91,  2.0496}, {0.96,  0.9291}};

(* Tag#8: N3_Para_gg_QFI \:6563\:70b9 (\:7a7a\:83f1\:5f62\:6807\:8bb0) *)
scatN3Para = {
  {0.01, 35.4600}, {0.06, 32.7620}, {0.11, 30.0730}, {0.16, 27.4017},
  {0.21, 24.7579}, {0.26, 22.1534}, {0.31, 19.6011}, {0.36, 17.1159},
  {0.41, 14.7734}, {0.46, 12.8155}, {0.51, 11.1584}, {0.56,  9.7151},
  {0.61,  8.4257}, {0.66,  7.2466}, {0.71,  6.1448}, {0.76,  5.0935},
  {0.81,  4.0692}, {0.86,  3.0496}, {0.91,  2.0112}, {0.96,  0.9259}};


(* =========================================================================== *)
(* \[Section]3  \:989c\:8272\:4e0e\:7ebf\:578b\:65b9\:6848                                                             *)
(*                                                                             *)
(*  N=2 \[RightArrow] \:84dd\:8272\:7cfb\:ff08\:4e09\:79cd\:7b56\:7565\:7528\:7ebf\:578b\:533a\:5206\:ff09                                           *)
(*  N=3 \[RightArrow] \:6696\:8272\:7cfb\:ff08\:4e94\:79cd\:7b56\:7565\:7528\:7ebf\:578b\:533a\:5206\:ff09                                           *)
(*  \:6563\:70b9\:6807\:8bb0\:5927\:5c0f\:7edf\:4e00\:4e3a ps=5\:ff0c\:4e0e\:66f2\:7ebf\:989c\:8272\:914d\:5957                                      *)
(*  \:7ebf\:5bbd\:7edf\:4e00\:4e3a lw=0.85                                                         *)
(* =========================================================================== *)

lw = 0.85;
ps = 10;   (* \:6563\:70b9\:5927\:5c0f (AbsolutePointSize) *)

(* \[HorizontalLine]\[HorizontalLine] N=2 \:84dd\:8272\:7cfb \[HorizontalLine]\[HorizontalLine] *)
col2Para = RGBColor[0.12, 0.47, 0.71];   (* \:6807\:51c6\:84dd  *)
col2FO   = RGBColor[0.18, 0.63, 0.90];   (* \:6d45\:84dd    *)
col2ICO  = RGBColor[0.06, 0.20, 0.48];   (* \:6df1\:85cf\:9752  *)

(* \[HorizontalLine]\[HorizontalLine] N=3 \:6696\:8272\:7cfb \[HorizontalLine]\[HorizontalLine] *)
col3Para = RGBColor[0.84, 0.15, 0.16];   (* \:7ea2      *)
col3FO   = RGBColor[0.89, 0.47, 0.16];   (* \:6a59      *)
col3Sup  = RGBColor[0.55, 0.28, 0.68];   (* \:7d2b      *)
col3QCQC = RGBColor[0.10, 0.55, 0.50];   (* \:9752\:7eff    *)
col3ICO  = RGBColor[0.55, 0.06, 0.06];   (* \:6697\:7ea2    *)

(* \[HorizontalLine]\[HorizontalLine] \:7ebf\:578b\:6784\:9020\:51fd\:6570 \[HorizontalLine]\[HorizontalLine] *)
MakeSty[col_, dash_] := Directive[col, AbsoluteThickness[lw], dash];

sty2Para = MakeSty[col2Para, Solid];
sty2FO   = MakeSty[col2FO,   Dashed];
sty2ICO  = MakeSty[col2ICO,  Dashing[{0.04, 0.04}]];

sty3Para = MakeSty[col3Para, Solid];
sty3FO   = MakeSty[col3FO,   Dashed];
sty3Sup  = MakeSty[col3Sup,  Dotted];
sty3QCQC = MakeSty[col3QCQC, DotDashed];
sty3ICO  = MakeSty[col3ICO,  Dashing[{0.04, 0.04}]];

(* \[HorizontalLine]\[HorizontalLine] \:6563\:70b9\:6807\:8bb0\:6837\:5f0f\:ff08\:4fdd\:7559\:539f\:59cb\:56fe\u5f62\u7ed8\u523b\u5f62\:9014\uff09 \[HorizontalLine]\[HorizontalLine] *)
(* Tag#3 N2_Para: \:83f1\:5f62\uff0c\u5c5e\u4e8e N=2 \u84dd\u8272\u7cfb *)
MkScat[col_, shape_] := Directive[col, AbsolutePointSize[ps], shape];

(* \u5404\u6563\u70b9\u7684 PlotMarkers \u548c\u989c\u8272 *)
pm3  = {"\[FilledDiamond]",   ps};   (* Tag#3 N2_Para \u83f1\u5f62 *)
pm4  = {"\|01f604",      ps};   (* Tag#4 N2_ICO  \u4e09\u89d2 *)
pm7  = {"\[EmptySquare]",     ps};   (* Tag#7 N3_Sup  \u7a7a\u65b9\u6846 *)
pm8  = {"\[EmptyDiamond]",    ps};   (* Tag#8 N3_Para \u7a7a\u83f1\u5f62 *)

scatCol3  = col2Para;   (* Tag#3 \u4e0e N2_Para \u66f2\u7ebf\u540c\u8272 *)
scatCol4  = col2ICO;    (* Tag#4 \u4e0e N2_ICO  \u66f2\u7ebf\u540c\u8272 *)
scatCol7  = col3Sup;    (* Tag#7 \u4e0e N3_Sup  \u66f2\u7ebf\u540c\u8272 *)
scatCol8  = col3Para;   (* Tag#8 \u4e0e N3_Para \u66f2\u7ebf\u540c\u8272 *)


(* =========================================================================== *)
(* \[Section]4  \u7ed8\u56fe                                                                       *)
(* =========================================================================== *)

plotRange = {{0, 1}, {0, 40}};

baseOptsList = {
  Frame -> True,
  FrameStyle -> Directive[Black, AbsoluteThickness[0.7]],
  PlotRange -> plotRange,
  PlotRangePadding -> {{None, Scaled[0.01]}, {None, Scaled[0.03]}},
  PlotLegends -> None,
  InterpolationOrder -> 1
};

(* N=2 \u66f2\u7ebf *)
gN2 = ListLinePlot[
  {dat2Para, dat2FO, dat2ICO},
  PlotStyle -> {sty2Para, sty2FO, sty2ICO},
  Sequence @@ baseOptsList
];

(* N=3 \u66f2\u7ebf *)
gN3 = ListLinePlot[
  {dat3Para, dat3FO, dat3Sup, dat3QCQC, dat3ICO},
  PlotStyle -> {sty3Para, sty3FO, sty3Sup, sty3QCQC, sty3ICO},
  Sequence @@ baseOptsList
];

(* \u6563\u70b9\u56fe\uff1a\u5c06\u56db\u7ec4\u6563\u70b9\u5408\u5e76\u4e3a\u4e00\u4e2a ListPlot *)
gScat = ListPlot[
  {scatN2Para, scatN2ICO, scatN3Sup, scatN3Para},
  PlotStyle -> {
    Directive[scatCol3, AbsolutePointSize[ps]],
    Directive[scatCol4, AbsolutePointSize[ps]],
    Directive[scatCol7, AbsolutePointSize[ps]],
    Directive[scatCol8, AbsolutePointSize[ps]]
  },
  PlotMarkers -> {pm3, pm4, pm7, pm8},
  Sequence @@ baseOptsList
];


(* =========================================================================== *)
(* \[Section]5  \u5408\u5e76\uff1a\u6563\u70b9 + gN2 + gN3\uff08\u4e0d\u5305\u542b gFigA\uff09                                  *)
(* =========================================================================== *)

combinedPlot = Show[
  gScat, gN2, gN3,
  FrameLabel -> {
    {Style["QFI", 14, FontFamily -> "Times"], None},
    {Style["p  (GAD rate \[Gamma])", 14, FontFamily -> "Times"], None}
  },
  FrameTicksStyle -> Directive[FontSize -> 11, FontFamily -> "Times"],
  ImageSize -> 550,
  AspectRatio -> 0.70,
  Background -> White,
  Epilog -> {
    Inset[Style["(combined)", FontSize -> 15, GrayLevel[0], FontFamily -> "Times"],
      Scaled[{0.04, 0.04}], {Left, Bottom}]
  }
];


(* =========================================================================== *)
(* \[Section]6  \u56fe\u4f8b                                                                       *)
(* =========================================================================== *)

MakeEntry[sty_, lbl_] :=
  LineLegend[{sty}, {Style[lbl, 9, FontFamily -> "Times"]},
    LegendMarkerSize -> 20];

MakeScatEntry[col_, marker_, lbl_] :=
  PointLegend[{Directive[col, AbsolutePointSize[ps]]},
    {Style[lbl, 9, FontFamily -> "Times"]},
    LegendMarkers -> {marker},
    LegendMarkerSize -> 10];

legend = Placed[
  Column[{
    (* N=2 \u66f2\u7ebf *)
    Style["N=2  (v1 data)", Bold, 9],
    MakeEntry[sty2Para, "N=2  Para"],
    MakeEntry[sty2FO,   "N=2  FO"],
    MakeEntry[sty2ICO,  "N=2  ICO"],
    Spacer[4],
    (* N=2 \u6563\u70b9 *)
    Style["N=2  (scatter)", Bold, 9],
    MakeScatEntry[scatCol3, pm3, "N=2  Para (scat)"],
    MakeScatEntry[scatCol4, pm4, "N=2  ICO  (scat)"],
    Spacer[4],
    (* N=3 \u66f2\u7ebf *)
    Style["N=3  (v1 data)", Bold, 9],
    MakeEntry[sty3Para, "N=3  Para"],
    MakeEntry[sty3FO,   "N=3  FO"],
    MakeEntry[sty3Sup,  "N=3  Sup"],
    MakeEntry[sty3QCQC, "N=3  QCQC"],
    MakeEntry[sty3ICO,  "N=3  ICO"],
    Spacer[4],
    (* N=3 \u6563\u70b9 *)
    Style["N=3  (scatter)", Bold, 9],
    MakeScatEntry[scatCol7, pm7, "N=3  Sup  (scat)"],
    MakeScatEntry[scatCol8, pm8, "N=3  Para (scat)"]
  },
  Alignment -> Left, Spacings -> 0.1],
  {After, Top}
];

finalPlot = Legended[combinedPlot, legend];

(* \u663e\u793a\u56fe\u50cf *)
finalPlot


(* =========================================================================== *)
(* \[Section]7  \u4fdd\u5b58\uff08PDF + PNG\uff09                                                          *)
(* =========================================================================== *)

If[!DirectoryQ[figDir], CreateDirectory[figDir]];

outPDF = FileNameJoin[{figDir, "GAD_omega_N2N3_combined_v3.pdf"}];
outPNG = FileNameJoin[{figDir, "GAD_omega_N2N3_combined_v3.png"}];

Export[outPDF, finalPlot, ImageResolution -> 200];
Print[Style["[OK] PDF \u4fdd\u5b58\u81f3: " <> outPDF, Darker[Green]]];

Export[outPNG, finalPlot, ImageResolution -> 200];
Print[Style["[OK] PNG \u4fdd\u5b58\u81f3: " <> outPNG, Darker[Green]]];



