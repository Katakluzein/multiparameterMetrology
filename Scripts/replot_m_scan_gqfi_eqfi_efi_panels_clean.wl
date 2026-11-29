(* ::Package:: *)

(* Replot an existing strict finite-time m-scan result with plain labels.
   This script does not recompute GQFI/EQFI/FI data. *)

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];

ClearAll[
  LogSpacedGridClean, ReferenceSlopeCurvesClean,
  StyleTriplesByMassClean, MassColorLegendClean, InfoTypeLegendClean,
  ReplotMassScanTriplePanelsClean
];

LogSpacedGridClean[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferenceSlopeCurvesClean[curves_List, n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, targetT, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    tMin = Min[Flatten[nonempty[[All, All, 1]]]];
    tMax = Max[Flatten[nonempty[[All, All, 1]]]];
    If[tMin <= 0 || tMax <= tMin, Return[{}]];
    ref = First[nonempty];
    targetT = Sqrt[tMin tMax];
    idx = First @ Ordering[Abs[ref[[All, 1]] - targetT], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = LogSpacedGridClean[tMin, tMax, n];
    {
      ({#, (yRef/tRef) #} & /@ tVals),
      ({#, (yRef/tRef^2) #^2} & /@ tVals)
    }
  ]

StyleTriplesByMassClean[colors_List] :=
  Flatten[
    Table[
      {
        Directive[colors[[i]], AbsoluteThickness[3.0]],
        Directive[colors[[i]], Dashed, AbsoluteThickness[2.4]],
        Directive[colors[[i]], AbsoluteThickness[1.25]]
      },
      {i, Length[colors]}
    ],
    1
  ]

MassColorLegendClean[mList_List] :=
  BarLegend[
    {"LakeColors", {Min[mList], Max[mList]}},
    LegendLabel -> Style["m", 13]
  ]

InfoTypeLegendClean[] :=
  LineLegend[
    {
      Directive[GrayLevel[0.15], AbsoluteThickness[3.0]],
      Directive[GrayLevel[0.15], Dashed, AbsoluteThickness[2.4]],
      Directive[GrayLevel[0.15], AbsoluteThickness[1.25]]
    },
    {
      "Global QFI  Q^G_mm",
      "Environment QFI  Q^E_mm",
      "environment FI  F^hom_mm"
    },
    LegendFunction -> "Frame",
    LegendLayout -> "Column"
  ]

ReplotMassScanTriplePanelsClean[data_List, outFile_String] :=
  Module[{mList, colors, rawCurves, expCurves, rawRefs, expRefs,
          refStyles, rawPlot, expPlot, panel, meta, title},
    mList = data[[All, "m"]];
    colors = ColorData["LakeColors"] /@ Rescale[mList, {Min[mList], Max[mList]}];
    rawCurves = Flatten[
      ({#["GQFI_mm"], #["EQFI_mm"], #["EFI_mm"]} & /@ data),
      1
    ];
    expCurves = Flatten[
      ({#["GQFI_mm_per_exposure"], #["EQFI_mm_per_exposure"],
          #["EFI_mm_per_exposure"]} & /@ data),
      1
    ];
    rawRefs = ReferenceSlopeCurvesClean[Select[rawCurves, Length[#] > 0 &]];
    expRefs = ReferenceSlopeCurvesClean[Select[expCurves, Length[#] > 0 &]];
    refStyles = {Directive[GrayLevel[0.45], Dashed, AbsoluteThickness[1.8]],
      Directive[GrayLevel[0.45], Dotted, AbsoluteThickness[1.8]]};
    meta = First[data];
    title = Style[
      "OBC SSH, N=" <> ToString[meta["N"]] <> ", gamma=" <>
        ToString[NumberForm[meta["Gamma"], {4, 3}]] <>
        ", g=" <> ToString[meta["g"]] <>
        ", strategy: " <> meta["StrategyLabel"],
      15
    ];

    rawPlot = ListLinePlot[
      Join[rawCurves, rawRefs],
      PlotStyle -> Join[StyleTriplesByMassClean[colors], refStyles[[;; Length[rawRefs]]]],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        Style["t", 14],
        Style["Q^G_mm, Q^E_mm, F^hom_mm", 13]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980,
      PlotLabel -> Style["raw information vs time", 14]
    ];

    expPlot = ListLinePlot[
      Join[expCurves, expRefs],
      PlotStyle -> Join[StyleTriplesByMassClean[colors], refStyles[[;; Length[expRefs]]]],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        Style["t", 14],
        Style["(Q^G_mm, Q^E_mm, F^hom_mm) / integral_0^t N(s) ds", 13]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980,
      PlotLabel -> Style["photon-exposure normalized", 14]
    ];

    panel = Legended[
      Column[{title, rawPlot, expPlot}, Spacings -> 0.6],
      Placed[
        Column[{MassColorLegendClean[mList], Spacer[8], InfoTypeLegendClean[]}],
        Right
      ]
    ];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]

latestDir = If[Length[$ScriptCommandLine] >= 2,
  $ScriptCommandLine[[2]],
  FileNameJoin[{scriptDir, "topological_strategy_outputs",
    "m_scan_gqfi_eqfi_efi_panels", "20260616_230642"}]
];

dataFile = FileNameJoin[{latestDir, "m_scan_gqfi_eqfi_efi_data.wl"}];
data = Get[dataFile];
outFile = FileNameJoin[{latestDir,
  "OBC_N64_gamma002_m_scan_GQFI_EQFI_EFI_panels_clean.png"}];

ReplotMassScanTriplePanelsClean[data, outFile];
Print["Replotted clean figure: ", outFile];
