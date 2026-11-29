$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  DirectionCurveM, GammaColor, GammaBarLegend, ReferenceCurvesForPlot,
  PlotQFIGammaCurves, ExtendEntriesToTail
];

DirectionCurveM[curve_List] :=
  PositiveDirectionCurve[ExtractDirectionCurve[curve, "m"], 1.]

GammaColor[gam_?NumericQ, gammaList_List] := Module[{gmin, gmax, x},
  gmin = Min[gammaList];
  gmax = Max[gammaList];
  x = If[gmax == gmin, 0.5,
    (Log[gam] - Log[gmin])/(Log[gmax] - Log[gmin])
  ];
  ColorData["LakeColors"][x]
]

GammaBarLegend[gammaList_List] := BarLegend[
  {"LakeColors", Log /@ {Min[gammaList], Max[gammaList]}},
  Ticks -> ({Log[#], NumberForm[#, {4, 3}]} & /@ gammaList),
  LegendLabel -> Style["\[Gamma]", 16],
  LegendMarkerSize -> {18, 220}
]

ReferenceCurvesForPlot[curves_List, tMax_?NumericQ] := Module[
  {valid, refCurve, midIdx, tRef, yRef, tSamples, sqlLine, hlLine},
  valid = Select[curves, Length[#] > 0 &];
  If[Length[valid] == 0, Return[{}]];
  refCurve = First[valid];
  midIdx = Ceiling[Length[refCurve]/2];
  {tRef, yRef} = refCurve[[midIdx]];
  tSamples = Exp[Subdivide[Log[1.], Log[tMax], 280]];
  sqlLine = ({#, (yRef/tRef) #} & /@ tSamples);
  hlLine = ({#, (yRef/tRef^2) #^2} & /@ tSamples);
  {sqlLine, hlLine}
]

ExtendEntriesToTail[entries_List, tailT_?NumericQ, tailPoints_Integer] :=
  Table[
    Join[
      entry,
      <|"GlobalCurve" -> AppendAsymptoticTailQFIM[
          entry["GlobalExactCurve"], entry["GlobalRate"], tailT, tailPoints
        ]|>
    ],
    {entry, entries}
  ]

PlotQFIGammaCurves[
    entries_List, gammaList_List, title_String, outPath_String,
    tailT_?NumericQ] :=
  Module[{curves, colors, refs, basePlt, plt, styles},
    curves = DirectionCurveM /@ Lookup[entries, "GlobalCurve"];
    colors = GammaColor[#, gammaList] & /@ Lookup[entries, "Gamma"];
    styles = Directive[#, Thick] & /@ colors;
    refs = ReferenceCurvesForPlot[curves, tailT];
    basePlt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        styles,
        {Directive[Dashed, GrayLevel[0.45], Thick],
         Directive[Dotted, GrayLevel[0.45], Thick]}[[;; Length[refs]]]
      ],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {Style["t", 18, Italic], Style["Q_mm(t)", 18, Italic]},
      PlotLabel -> Style[title, 15],
      PlotRange -> {{1., tailT}, All},
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980
    ];
    plt = Legended[
      basePlt,
      Placed[
        Column[{
          GammaBarLegend[gammaList],
          Spacer[8],
          SwatchLegend[
            {Directive[Thick, GrayLevel[0.15]],
             Directive[Dashed, GrayLevel[0.45], Thick],
             Directive[Dotted, GrayLevel[0.45], Thick]},
            {"Global QFI", "SQL proportional to t",
             "HL proportional to t^2"},
            LegendFunction -> "Frame",
            LegendLayout -> "Column",
            LegendMarkerSize -> {32, 12}
          ]
        }],
        Right
      ]
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

tailT = 1.*^5;
tailPoints = 150;

sources = {
  <|
    "Name" -> "original_bulk_alternating_uniform",
    "Title" -> "OBC original point: alternating bulk drive, uniform loss",
    "Path" -> FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_qfi_vs_t_multiconfig_long", "20260606_111720",
      "original_bulk_alternating_uniform_qfi_gamma_data.wl"}]
  |>,
  <|
    "Name" -> "topological_boundary_uniform",
    "Title" -> "OBC topological point: boundary-site drive, uniform loss",
    "Path" -> FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_qfi_vs_t_multiconfig_light", "20260606_113516",
      "topological_boundary_uniform_qfi_gamma_data.wl"}]
  |>,
  <|
    "Name" -> "topological_edge_profile_uniform",
    "Title" -> "OBC topological point: edge-profile drive, uniform loss",
    "Path" -> FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_qfi_vs_t_multiconfig_light", "20260606_113516",
      "topological_edge_profile_uniform_qfi_gamma_data.wl"}]
  |>,
  <|
    "Name" -> "topological_random_bulk_uniform",
    "Title" -> "OBC topological point: fixed random bulk drive, uniform loss",
    "Path" -> FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gamma_qfi_vs_t_multiconfig_light", "20260606_113516",
      "topological_random_bulk_uniform_qfi_gamma_data.wl"}]
  |>
};

outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
    "gamma_qfi_vs_t_multiconfig_t1e5_consolidated"}];
CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
outDir = FileNameJoin[{outRoot,
    DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

Print["Output directory: ", outDir];
Print["Extending existing exact curves with steady-rate tails to t=", tailT];

allExports = Table[
  Module[{src = source, obj, entries, gammaList, extended},
    Print["  exporting ", src["Name"]];
    obj = Get[src["Path"]];
    entries = obj["Data"];
    gammaList = obj["GammaList"];
    extended = ExtendEntriesToTail[entries, tailT, tailPoints];
    Put[
      Join[
        KeyDrop[obj, "Data"],
        <|"TailT" -> tailT, "TailPoints" -> tailPoints,
          "Data" -> extended,
          "SourcePath" -> src["Path"],
          "Note" -> "Existing exact QFI curves extended to t=1e5 using stored steady QFI rates."|>
      ],
      FileNameJoin[{outDir, src["Name"] <> "_qfi_gamma_t1e5_data.wl"}]
    ];
    PlotQFIGammaCurves[
      extended, gammaList,
      src["Title"] <> " (exact early curve, steady-rate tail to 10^5)",
      FileNameJoin[{outDir, src["Name"] <> "_QFI_Qmm_gamma_vs_t_t1e5.png"}],
      tailT
    ];
    <|"Name" -> src["Name"], "Title" -> src["Title"],
      "SourcePath" -> src["Path"],
      "DataFile" -> FileNameJoin[{outDir, src["Name"] <> "_qfi_gamma_t1e5_data.wl"}],
      "PlotFile" -> FileNameJoin[{outDir, src["Name"] <> "_QFI_Qmm_gamma_vs_t_t1e5.png"}]|>
  ],
  {source, sources}
];

Put[
  <|"OutputDirectory" -> outDir, "TailT" -> tailT,
    "TailPoints" -> tailPoints, "Exports" -> allExports|>,
  FileNameJoin[{outDir, "consolidated_t1e5_summary.wl"}]
];

Export[
  FileNameJoin[{outDir, "consolidated_t1e5_file_list.csv"}],
  Prepend[
    ({#["Name"], #["Title"], #["PlotFile"], #["DataFile"], #["SourcePath"]} & /@ allExports),
    {"Name", "Title", "PlotFile", "DataFile", "SourcePath"}
  ],
  "CSV"
];

Print["Finished consolidated t=1e5 export: ", outDir];
