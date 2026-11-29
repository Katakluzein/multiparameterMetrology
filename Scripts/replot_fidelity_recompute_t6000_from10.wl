(* ::Package:: *)

Needs["MaTeX`"];
SetOptions[MaTeX, "Preamble" -> {"\\usepackage{amsmath,amssymb,mathrsfs}"}];

scriptPath = FirstCase[
  Flatten @ {$InputFileName, $ScriptCommandLine},
  s_String /; FileExistsQ[s] && StringEndsQ[ToLowerCase[s], ".wl"] :> s,
  Missing["NotFound"]
];
scriptDir = If[scriptPath === Missing["NotFound"], Directory[], DirectoryName[ExpandFileName[scriptPath]]];
scriptDir = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";
SetDirectory[scriptDir];

ClearAll[
  Tex, PositiveCurves, LogTicksLocal, LogSpacedGridLocal,
  ReferencePowerCurvesLocal, DataYRangeLocal, RainbowColors,
  PlotSixPanelsFidelityMassScanFrom10, ResolveInputDir
];

Tex[str_String, mag_:1.] := MaTeX[str, Magnification -> mag]

PositiveCurves[curves_List] :=
  (Select[#, Length[#] >= 2 && #[[1]] > 0 && #[[2]] > 0 &] & /@ curves)

LogTicksLocal[xRange_List] := Module[{majorVals, major, minor},
  majorVals = DeleteDuplicates @ Join[
    Select[10.^Range[Floor[Log10[xRange[[1]]]], Ceiling[Log10[xRange[[2]]]]],
      xRange[[1]] <= # <= xRange[[2]] &],
    {xRange[[2]]}
  ];
  major = ({#, ToString[Round[#]], {0.018, 0}} & /@ majorVals);
  minor = Flatten[
    Table[Table[{k 10.^p, "", {0.009, 0}}, {k, 2, 9}],
      {p, Floor[Log10[xRange[[1]]]], Ceiling[Log10[xRange[[2]]]]}],
    1
  ];
  DeleteDuplicatesBy[
    Select[Join[major, minor], xRange[[1]] <= #[[1]] <= xRange[[2]] &],
    First
  ]
]

LogSpacedGridLocal[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferencePowerCurvesLocal[
    curves_List, powers_List:{1, 2}, xRange_List:{1., 6000.},
    n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    {tMin, tMax} = xRange;
    ref = First[nonempty];
    idx = First @ Ordering[Abs[ref[[All, 1]] - Sqrt[tMin tMax]], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];
    tVals = LogSpacedGridLocal[tMin, tMax, n];
    Table[({#, yRef (#/tRef)^p} & /@ tVals), {p, powers}]
  ]

DataYRangeLocal[curves_List, xRange_List:{1., 6000.}, pad_:0.055] :=
  Module[{pts, ys, logMin, logMax, span},
    pts = Select[
      Flatten[curves, 1],
      Length[#] >= 2 && xRange[[1]] <= #[[1]] <= xRange[[2]] && #[[2]] > 0 &
    ];
    If[Length[pts] == 0, Return[All]];
    ys = pts[[All, 2]];
    logMin = Log10[Min[ys]];
    logMax = Log10[Max[ys]];
    span = Max[logMax - logMin, 0.2];
    {10^(logMin - pad span), 10^(logMax + pad span)}
  ]

RainbowColors[mList_List] := ColorData["Rainbow"] /@ Rescale[mList, {Min[mList], Max[mList]}]

ResolveInputDir[] := Module[{cand},
  cand = Which[
    ValueQ[$FidelityReplotInputDir], $FidelityReplotInputDir,
    True,
      FirstCase[
        Reverse @ SortBy[
          Select[
            FileNames["*_fidelity_recompute_t*", FileNameJoin[{scriptDir, "topological_strategy_outputs", "m_scan_gqfi_eqfi_efi_panels"}]],
            DirectoryQ
          ],
          FileDate
        ],
        s_String :> s,
        Missing["NotFound"]
      ]
  ];
  If[cand === Missing["NotFound"], Print["No fidelity_recompute output directory found."]; Abort[]];
  cand
]

PlotSixPanelsFidelityMassScanFrom10[data_List, outFile_String] :=
  Module[{mList, colors, refStyles, panelCurve, rawG, rawE, rawF,
          normG, normE, normF, grid, panel, meta, title, colorLegend,
          xRange, ticksHere},
    mList = data[[All, "m"]];
    colors = RainbowColors[mList];
    refStyles = {
      Directive[GrayLevel[0.72], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.58], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.44], Dashed, AbsoluteThickness[0.95]],
      Directive[GrayLevel[0.30], Dashed, AbsoluteThickness[0.95]]
    };
    meta = First[data];
    xRange = {10., meta["TMax"]};
    ticksHere = LogTicksLocal[xRange];

    panelCurve[key_String, yTex_String, titleTex_String, powers_List:{1, 2},
        yRange_:Automatic] :=
      Module[{curves, cleanCurves, refs, effectiveYRange},
        curves = (#[key] & /@ data);
        cleanCurves = PositiveCurves[curves];
        refs = ReferencePowerCurvesLocal[Select[cleanCurves, Length[#] > 0 &], powers, xRange];
        effectiveYRange =
          If[yRange === Automatic, DataYRangeLocal[cleanCurves, xRange], yRange];
        ListLinePlot[
          Join[cleanCurves, refs],
          PlotStyle -> Join[
            (Directive[#, AbsoluteThickness[1.15]] & /@ colors),
            Take[refStyles, Length[refs]]
          ],
          PlotLegends -> None,
          Frame -> True,
          FrameLabel -> {Tex["t", 1.05], Tex[yTex, 0.85]},
          FrameTicks -> {{Automatic, Automatic}, {ticksHere, ticksHere}},
          PlotRange -> {xRange, effectiveYRange},
          ScalingFunctions -> {"Log", "Log"},
          ImageSize -> 430,
          PlotLabel -> Tex[titleTex, 0.95],
          BaseStyle -> {FontFamily -> "Times", 11}
        ]
      ];

    rawG = panelCurve["GQFI_mm", "Q^{G}_{mm}(t)", "\\text{Global QFI}", {1, 2, 3, 4}];
    rawE = panelCurve["EQFI_mm", "Q^{E}_{mm}(t)", "\\text{Environment QFI}", {1, 2, 3, 4}];
    rawF = panelCurve["EFI_mm", "F^{\\rm hom}_{mm}(t)", "\\text{environment FI}", {1, 2, 3, 4}, {10^-18, All}];
    normG = panelCurve[
      "GQFI_mm_per_exposure",
      "\\frac{Q^{G}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Global QFI per exposure}",
      {0, 1, 3, 4}
    ];
    normE = panelCurve[
      "EQFI_mm_per_exposure",
      "\\frac{Q^{E}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{Environment QFI per exposure}",
      {0, 1, 3, 4}
    ];
    normF = panelCurve[
      "EFI_mm_per_exposure",
      "\\frac{F^{\\rm hom}_{mm}(t)}{\\int_0^t N(s)\\,ds}",
      "\\text{environment FI per exposure}",
      {0, 1, 3, 4},
      {10^-18, All}
    ];

    title = Style[
      Row[{"OBC SSH, ",
        Tex["N=" <> ToString[meta["N"]] <> ",\\; \\gamma=" <>
          ToString[NumberForm[meta["Gamma"], {4, 3}]] <> ",\\; g=" <>
          ToString[meta["g"]] <> ",\\; t_{\\max}=" <>
          ToString[NumberForm[meta["TMax"], {7, 0}]], 1.0],
        "   ", meta["StrategyLabel"], "   Fidelity GQFI, x-range starts at t=10"}],
      13
    ];
    colorLegend = BarLegend[
      {"Rainbow", {Min[mList], Max[mList]}},
      LegendLabel -> Tex["m", 1.0],
      LabelStyle -> Directive[11]
    ];
    grid = Grid[{{rawG, rawE, rawF}, {normG, normE, normF}}, Spacings -> {0.35, 0.55}];
    panel = Legended[Column[{title, grid}, Spacings -> 0.45], Placed[colorLegend, Right]];
    Export[outFile, panel, ImageResolution -> 170];
    panel
  ]

Module[{inputDir, dataFile, data, outFile},
  inputDir = ResolveInputDir[];
  dataFile = FileNameJoin[{inputDir, "m_scan_gqfi_eqfi_efi_data_fidelity_recompute.wl"}];
  data = Get[dataFile];
  outFile = FileNameJoin[{inputDir,
    "OBC_N64_gamma002_t6000_m_scan_GQFI_EQFI_EFI_6panels_fidelity_recompute_from10.png"}];
  PlotSixPanelsFidelityMassScanFrom10[data, outFile];
  Print[outFile];
]
