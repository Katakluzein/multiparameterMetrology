$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  DirectionCurveM, LocalLogSlopeCurve, PlotGammaCurves,
  PlotGammaSlopeCurves, GammaLabel
];

DirectionCurveM[curve_List] := PositiveDirectionCurve[ExtractDirectionCurve[curve, "m"]]

LocalLogSlopeCurve[curve_List] := Module[{pos, triples},
  pos = DirectionCurveM[curve];
  triples = Partition[pos, 3, 1];
  ({#[[2, 1]],
      (Log[#[[3, 2]]] - Log[#[[1, 2]]])/
        (Log[#[[3, 1]]] - Log[#[[1, 1]]])} & /@ triples)
]

GammaLabel[gam_?NumericQ] := "\[Gamma] = " <> ToString[NumberForm[gam, {4, 3}]]

PlotGammaCurves[data_List, key_String, yLabel_String, outPath_String] :=
  Module[{curves, refs, colors, labels, refStyles, refLabels, plt},
    curves = DirectionCurveM[# [key]] & /@ data;
    refs = ReferenceSlopeCurves[curves];
    colors = ColorData[97] /@ Range[Length[data]];
    labels = GammaLabel /@ (Lookup[data, "Gamma"]);
    refStyles = {
      Directive[GrayLevel[0.35], Dashed, Thick],
      Directive[GrayLevel[0.35], Dotted, Thick]
    };
    refLabels = {"SQL ref, proportional to t", "HL ref, proportional to t^2"};
    plt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        refStyles[[;; Length[refs]]]
      ],
      PlotLegends -> Placed[Join[labels, refLabels[[;; Length[refs]]]], Right],
      Frame -> True,
      FrameLabel -> {"t", yLabel},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

PlotGammaSlopeCurves[data_List, key_String, yLabel_String, outPath_String] :=
  Module[{curves, colors, labels, tMin, tMax, sqlLine, hlLine, plt},
    curves = LocalLogSlopeCurve[# [key]] & /@ data;
    curves = Select[curves, Length[#] > 0 &];
    colors = ColorData[97] /@ Range[Length[curves]];
    labels = GammaLabel /@ (Lookup[data, "Gamma"][[;; Length[curves]]]);
    tMin = Min[Flatten[curves[[All, All, 1]]]];
    tMax = Max[Flatten[curves[[All, All, 1]]]];
    sqlLine = {{tMin, 1.}, {tMax, 1.}};
    hlLine = {{tMin, 2.}, {tMax, 2.}};
    plt = ListLinePlot[
      Join[curves, {sqlLine, hlLine}],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        {Directive[GrayLevel[0.35], Dashed, Thick],
         Directive[GrayLevel[0.35], Dotted, Thick]}
      ],
      PlotLegends -> Placed[
        Join[labels, {"SQL slope = 1", "HL slope = 2"}],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", yLabel},
      PlotRange -> {{tMin, tMax}, {0, 2.4}},
      ScalingFunctions -> {"Log", "Linear"},
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

nCell = 64;
g0 = 0.9;
m0 = -0.12;
t1 = g0 + m0/2;
t2 = g0 - m0/2;
r0 = 0.5;
tMaxExact = 1500.;
nStep = 120;
tailTMax = 1.0*^7;
tailPoints = 220;
gammaList = {0.1, 0.05, 0.02, 0.01};

strategy = <|
  "Name" -> "boundary_site_gamma_scan",
  "Label" -> "boundary-site drive, separate edge readout",
  "Drive" -> "BothBoundarySites",
  "Loss" -> "Uniform",
  "Readout" -> "Edges"
|>;

outRoot = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "gamma_boundary_drive_timescale"
}];
CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
outDir = FileNameJoin[{outRoot, DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

Print["Output directory: ", outDir];
Print["N=", nCell, ", theta1=", t1, ", theta2=", t2,
  ", m=", m0, ", r0=", r0, ", exact tMax=", tMaxExact];
Print["Gamma list: ", gammaList];

scanData = Table[
  Module[{globalExact, detectedExact, globalRate, detectedRate,
      globalCurve, detectedCurve, q0OverJ},
    Print["\n--- gamma = ", gam, " ---"];
    globalExact = ComputeGlobalQFIMCurveStrategy[
      nCell, t1, t2, gam, r0, tMaxExact, nStep, strategy
    ];
    detectedExact = ComputeDetectedFICurveStrategy[
      nCell, t1, t2, gam, r0, tMaxExact, nStep, strategy, 10^-3
    ];
    globalRate = ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strategy];
    detectedRate = ComputeDetectedFIRateStrategy[nCell, t1, t2, gam, r0, strategy];
    globalCurve = AppendAsymptoticTailQFIM[globalExact, globalRate, tailTMax, tailPoints];
    detectedCurve = AppendAsymptoticTailQFIM[detectedExact, detectedRate, tailTMax, tailPoints];
    q0OverJ = With[
      {gm = TransformQFIMCurveGM[globalExact]},
      Last[Select[gm[[All, {1, 3}]], #[[1]] > 0 && #[[2]] > 0 &]][[2]]/
        globalRate["Jmm"]
    ];
    <|
      "Gamma" -> gam,
      "GlobalExactCurve" -> globalExact,
      "DetectedExactCurve" -> detectedExact,
      "GlobalCurve" -> globalCurve,
      "DetectedCurve" -> detectedCurve,
      "GlobalRate" -> globalRate,
      "DetectedRate" -> detectedRate,
      "Q0OverJmm" -> q0OverJ,
      "RelaxationTime2OverGamma" -> 2/gam,
      "RelaxationTime5OverGamma" -> 5/gam
    |>
  ],
  {gam, gammaList}
];

Put[
  <|
    "N" -> nCell,
    "Theta1" -> t1,
    "Theta2" -> t2,
    "g" -> g0,
    "m" -> m0,
    "R0" -> r0,
    "ExactTMax" -> tMaxExact,
    "NStep" -> nStep,
    "TailTMax" -> tailTMax,
    "TailPoints" -> tailPoints,
    "GammaList" -> gammaList,
    "Strategy" -> strategy,
    "OutputDirectory" -> outDir,
    "Note" -> "Exact curves up to ExactTMax; SQL asymptotic tails use steady rates."
  |>,
  FileNameJoin[{outDir, "gamma_scan_summary.wl"}]
];
Put[scanData, FileNameJoin[{outDir, "gamma_scan_data.wl"}]];

Export[
  FileNameJoin[{outDir, "gamma_timescale_summary.csv"}],
  Prepend[
    ({
      #["Gamma"],
      #["RelaxationTime2OverGamma"],
      #["RelaxationTime5OverGamma"],
      #["GlobalRate"]["Jmm"],
      #["GlobalRate"]["Ncoh"],
      #["GlobalRate"]["JmmPerPhoton"],
      #["Q0OverJmm"]
    } & /@ scanData),
    {"Gamma", "2/gamma", "5/gamma", "Jmm", "Ncoh", "JmmPerPhoton", "Q0OverJmm"}
  ],
  "CSV"
];

PlotGammaCurves[
  scanData, "GlobalCurve", "Global QFI Q_mm(t)",
  FileNameJoin[{outDir, "gamma_global_QFI_Qmm_vs_t.png"}]
];
PlotGammaCurves[
  scanData, "DetectedCurve", "Detected homodyne FI F_mm(t)",
  FileNameJoin[{outDir, "gamma_detected_FI_Fmm_vs_t.png"}]
];
PlotGammaSlopeCurves[
  scanData, "GlobalCurve", "local log-log slope of Q_mm(t)",
  FileNameJoin[{outDir, "gamma_global_QFI_local_slope.png"}]
];
PlotGammaSlopeCurves[
  scanData, "DetectedCurve", "local log-log slope of F_mm(t)",
  FileNameJoin[{outDir, "gamma_detected_FI_local_slope.png"}]
];

Print["Finished gamma scan plots: ", outDir];
