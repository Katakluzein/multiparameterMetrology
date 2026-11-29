$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  DirectionCurveM, GammaLabel, LatestScanDirectory, RawCurvePlot,
  PlotRawGammaCurves
];

DirectionCurveM[curve_List] := PositiveDirectionCurve[ExtractDirectionCurve[curve, "m"]]

GammaLabel[gam_?NumericQ] := "\[Gamma] = " <> ToString[NumberForm[gam, {4, 3}]]

LatestScanDirectory[] := Module[{root, dirs},
  root = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_boundary_drive_timescale"}];
  dirs = Select[FileNames["*", root], DirectoryQ];
  If[Length[dirs] == 0, Print["No gamma scan directory found."]; Abort[]];
  Last[Sort[dirs]]
]

RawCurvePlot[
    curves_List, labels_List, yLabel_String, outPath_String,
    logScale_:False, addRefs_:False] :=
  Module[{valid, colors, refs, refStyles, refLabels, plotCurves, plotLabels,
      plt, scaling},
    valid = Select[Transpose[{curves, labels}], Length[#[[1]]] > 0 &];
    plotCurves = valid[[All, 1]];
    plotLabels = valid[[All, 2]];
    colors = ColorData[97] /@ Range[Length[plotCurves]];
    refs = If[TrueQ[addRefs], ReferenceSlopeCurves[plotCurves], {}];
    refStyles = {
      Directive[GrayLevel[0.35], Dashed, Thick],
      Directive[GrayLevel[0.35], Dotted, Thick]
    };
    refLabels = {"SQL ref, proportional to t", "HL ref, proportional to t^2"};
    scaling = If[TrueQ[logScale], {"Log", "Log"}, None];
    plt = ListLinePlot[
      Join[plotCurves, refs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        refStyles[[;; Length[refs]]]
      ],
      PlotLegends -> Placed[
        Join[plotLabels, refLabels[[;; Length[refs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", yLabel},
      PlotRange -> All,
      ScalingFunctions -> scaling,
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

PlotRawGammaCurves[data_List, outDir_String] := Module[
  {labels, qExact, fExact, qTail, fTail},
  labels = GammaLabel /@ Lookup[data, "Gamma"];
  qExact = DirectionCurveM /@ Lookup[data, "GlobalExactCurve"];
  fExact = DirectionCurveM /@ Lookup[data, "DetectedExactCurve"];
  qTail = DirectionCurveM /@ Lookup[data, "GlobalCurve"];
  fTail = DirectionCurveM /@ Lookup[data, "DetectedCurve"];

  RawCurvePlot[
    qExact, labels, "Global QFI Q_mm(t), exact only",
    FileNameJoin[{outDir, "gamma_global_QFI_Qmm_vs_t_exact_linear.png"}],
    False, False
  ];
  RawCurvePlot[
    fExact, labels, "Detected homodyne FI F_mm(t), exact only",
    FileNameJoin[{outDir, "gamma_detected_FI_Fmm_vs_t_exact_linear.png"}],
    False, False
  ];
  RawCurvePlot[
    qExact, labels, "Global QFI Q_mm(t), exact only",
    FileNameJoin[{outDir, "gamma_global_QFI_Qmm_vs_t_exact_loglog.png"}],
    True, True
  ];
  RawCurvePlot[
    fExact, labels, "Detected homodyne FI F_mm(t), exact only",
    FileNameJoin[{outDir, "gamma_detected_FI_Fmm_vs_t_exact_loglog.png"}],
    True, True
  ];
  RawCurvePlot[
    qTail, labels, "Global QFI Q_mm(t), exact + steady-rate tail",
    FileNameJoin[{outDir, "gamma_global_QFI_Qmm_vs_t_with_tail_loglog.png"}],
    True, True
  ];
  RawCurvePlot[
    fTail, labels, "Detected homodyne FI F_mm(t), exact + steady-rate tail",
    FileNameJoin[{outDir, "gamma_detected_FI_Fmm_vs_t_with_tail_loglog.png"}],
    True, True
  ];
]

scanDir = LatestScanDirectory[];
Print["Using scan directory: ", scanDir];
scanData = Get[FileNameJoin[{scanDir, "gamma_scan_data.wl"}]];
PlotRawGammaCurves[scanData, scanDir];
Print["Finished raw gamma QFI/FI plots in: ", scanDir];
