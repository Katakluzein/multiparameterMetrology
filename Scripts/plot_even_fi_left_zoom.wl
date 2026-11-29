outDir = FileNameJoin[
  {Directory[], "ssh_dark_state_uniform_drive_outputs", "20260615_113802"}
];

data = Import[FileNameJoin[{outDir, "dark_state_uniform_drive_data.wdx"}]];
rateData = data["DetectedRateData"];

OceanColor[x_?NumericQ] := Blend[
  {
    RGBColor[0.03, 0.19, 0.32],
    RGBColor[0.00, 0.39, 0.55],
    RGBColor[0.00, 0.62, 0.70],
    RGBColor[0.46, 0.78, 0.70],
    RGBColor[0.93, 0.86, 0.52]
  },
  Clip[x, {0, 1}]
]

OceanColors[count_Integer?Positive] :=
  Table[OceanColor[If[count == 1, 0.55, (i - 1)/(count - 1)]],
    {i, 1, count}]

EvenFICurves[mRange_List] := Module[{groups},
  groups = GatherBy[
    Select[rateData,
      #["Parity"] === "even" && mRange[[1]] <= #["m"] <= mRange[[2]] &],
    #["N"] &
  ];
  SortBy[groups, First[#]["N"] &]
]

PlotEvenFILeftZoom[mRange_List, titleSuffix_String] := Module[
  {groups, curves, labels, colors, styles},
  groups = EvenFICurves[mRange];
  curves = SortBy[({#["m"], #["Jmm"]} & /@ #), First] & /@ groups;
  labels = Row[{"N=", First[#]["N"]}] & /@ groups;
  colors = OceanColors[Length[curves]];
  styles = Directive[#, Thick] & /@ colors;
  ListLinePlot[
    curves,
    PlotStyle -> styles,
    PlotLegends -> Placed[
      LineLegend[styles, labels, LegendLayout -> "Column"],
      Right
    ],
    Frame -> True,
    FrameLabel -> {"m = t1 - t2", "steady detected FI rate J_mm"},
    PlotLabel -> "even chain, steady detected FI rate J_mm, " <> titleSuffix,
    GridLines -> {{0}, None},
    ScalingFunctions -> {"Linear", "Log"},
    PlotRange -> {mRange, All},
    ImageSize -> 980
  ]
]

peakTable = Module[{groups = EvenFICurves[{-0.3, 0.}]},
  SortBy[
    Table[
      With[{best = First @ MaximalBy[group, #["Jmm"] &]},
        <|"N" -> First[group]["N"], "PeakM" -> best["m"],
          "PeakFI" -> best["Jmm"]|>
      ],
      {group, groups}
    ],
    #["N"] &
  ]
];

Export[
  FileNameJoin[{outDir, "even_steady_fi_rate_vs_m_N_scan_left_zoom.png"}],
  PlotEvenFILeftZoom[{-0.3, 0.}, "-0.30 <= m <= 0"],
  ImageResolution -> 180
];

Export[
  FileNameJoin[{outDir, "even_steady_fi_rate_vs_m_N_scan_near_critical_zoom.png"}],
  PlotEvenFILeftZoom[{-0.12, 0.}, "-0.12 <= m <= 0"],
  ImageResolution -> 180
];

Export[
  FileNameJoin[{outDir, "even_steady_fi_left_peak_table.csv"}],
  Prepend[
    (Values /@ peakTable),
    Keys[First[peakTable]]
  ]
];

Print["Exported left zoom plots to: ", outDir];
Print["Left-half peak table:"];
Print[Dataset[peakTable]];
