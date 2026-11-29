$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  DirectionCurveM, LocalLogSlopeCurve, GammaLabel, LatestScanDirectory,
  PlotExactSlope, TailSlopeCurve, PlotTailSlope, TailSlopeTime,
  ExportTailCrossoverTable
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

LatestScanDirectory[] := Module[{root, dirs},
  root = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_boundary_drive_timescale"}];
  dirs = Select[FileNames["*", root], DirectoryQ];
  If[Length[dirs] == 0, Print["No gamma scan directory found."]; Abort[]];
  Last[Sort[dirs]]
]

PlotExactSlope[data_List, key_String, yLabel_String, outPath_String] :=
  Module[{curves, colors, labels, tMin, tMax, sqlLine, hlLine, plt},
    curves = LocalLogSlopeCurve[Lookup[#, key]] & /@ data;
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
      PlotRange -> {{tMin, tMax}, {0, 2.6}},
      ScalingFunctions -> {"Log", "Linear"},
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

TailSlopeCurve[entry_Association, key_String, tMax_:1.*^7, n_:220] :=
  Module[{exact, rate, qlast, tlast, j, tvals},
    exact = DirectionCurveM[Lookup[entry, key]];
    {tlast, qlast} = Last[exact];
    rate = If[StringContainsQ[key, "Detected"],
      entry["DetectedRate"]["Jmm"],
      entry["GlobalRate"]["Jmm"]
    ];
    j = rate;
    tvals = Exp[Subdivide[Log[tlast*1.0001], Log[tMax], n]];
    ({#, # j/(qlast + j (# - tlast))} & /@ tvals)
  ]

PlotTailSlope[data_List, key_String, yLabel_String, outPath_String] :=
  Module[{curves, colors, labels, tMin, tMax, sqlLine, plt},
    curves = TailSlopeCurve[#, key] & /@ data;
    colors = ColorData[97] /@ Range[Length[curves]];
    labels = GammaLabel /@ Lookup[data, "Gamma"];
    tMin = Min[Flatten[curves[[All, All, 1]]]];
    tMax = Max[Flatten[curves[[All, All, 1]]]];
    sqlLine = {{tMin, 1.}, {tMax, 1.}};
    plt = ListLinePlot[
      Join[curves, {sqlLine}],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        {Directive[GrayLevel[0.35], Dashed, Thick]}
      ],
      PlotLegends -> Placed[Join[labels, {"SQL slope = 1"}], Right],
      Frame -> True,
      FrameLabel -> {"t", yLabel},
      PlotRange -> {{tMin, tMax}, {0, 1.05}},
      ScalingFunctions -> {"Log", "Linear"},
      ImageSize -> 980
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

TailSlopeTime[entry_Association, slope_?NumericQ] := Module[
  {exact, tlast, qlast, j, a},
  exact = DirectionCurveM[entry["GlobalExactCurve"]];
  {tlast, qlast} = Last[exact];
  j = entry["GlobalRate"]["Jmm"];
  a = qlast/j;
  slope (a - tlast)/(1 - slope)
]

ExportTailCrossoverTable[data_List, outPath_String] := Module[{rows},
  rows = ({
      #["Gamma"],
      #["RelaxationTime2OverGamma"],
      #["RelaxationTime5OverGamma"],
      #["Q0OverJmm"],
      TailSlopeTime[#, 0.5],
      TailSlopeTime[#, 0.9],
      TailSlopeTime[#, 0.99]
    } & /@ data);
  Export[
    outPath,
    Prepend[
      rows,
      {"Gamma", "2/gamma", "5/gamma", "Qexact(tlast)/Jmm",
       "tail slope 0.5 time", "tail slope 0.9 time",
       "tail slope 0.99 time"}
    ],
    "CSV"
  ]
]

scanDir = LatestScanDirectory[];
Print["Using scan directory: ", scanDir];
scanData = Get[FileNameJoin[{scanDir, "gamma_scan_data.wl"}]];

PlotExactSlope[
  scanData, "GlobalExactCurve",
  "exact-only local log-log slope of Q_mm(t)",
  FileNameJoin[{scanDir, "gamma_global_QFI_exact_only_local_slope.png"}]
];

PlotExactSlope[
  scanData, "DetectedExactCurve",
  "exact-only local log-log slope of F_mm(t)",
  FileNameJoin[{scanDir, "gamma_detected_FI_exact_only_local_slope.png"}]
];

PlotTailSlope[
  scanData, "GlobalExactCurve",
  "tail-only visual SQL crossover slope of Q_mm(t)",
  FileNameJoin[{scanDir, "gamma_global_QFI_tail_only_visual_slope.png"}]
];

ExportTailCrossoverTable[
  scanData,
  FileNameJoin[{scanDir, "gamma_tail_slope_crossover_times.csv"}]
];

Print["Finished diagnostic plots in: ", scanDir];
