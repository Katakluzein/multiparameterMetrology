$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

nCell = 64;
g0 = 0.9;
gam = 0.02;
r0 = 0.5;
mList = Join[
  Range[-0.12, -0.08, 0.01],
  Range[-0.075, -0.025, 0.005],
  Range[-0.022, -0.002, 0.002],
  {-0.001},
  Range[0.002, 0.02, 0.002]
] // N // DeleteDuplicates // Sort;

extraStrategies = {
  <|"Name" -> "left_boundary_uniform", "Label" -> "left boundary site", "Drive" -> "LeftBoundarySite", "Loss" -> "Uniform", "Readout" -> "Edges"|>,
  <|"Name" -> "right_boundary_uniform", "Label" -> "right boundary site", "Drive" -> "RightBoundarySite", "Loss" -> "Uniform", "Readout" -> "Edges"|>,
  <|"Name" -> "both_boundary_uniform", "Label" -> "both boundary sites sum", "Drive" -> "BothBoundarySites", "Loss" -> "Uniform", "Readout" -> "Edges"|>,
  <|"Name" -> "boundary_difference_uniform", "Label" -> "both boundary sites difference", "Drive" -> "BoundaryDifference", "Loss" -> "Uniform", "Readout" -> "BoundaryDifference"|>,
  <|"Name" -> "left_edge_uniform", "Label" -> "left edge profile", "Drive" -> "LeftEdge", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>,
  <|"Name" -> "right_edge_uniform", "Label" -> "right edge profile", "Drive" -> "RightEdge", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>,
  <|"Name" -> "both_edges_uniform", "Label" -> "both edge profiles", "Drive" -> "BothEdges", "Loss" -> "Uniform", "Readout" -> "EdgeProfile"|>,
  <|"Name" -> "edge_difference_uniform", "Label" -> "edge profile difference", "Drive" -> "EdgeDifference", "Loss" -> "Uniform", "Readout" -> "BoundaryDifference"|>,
  <|"Name" -> "uniform_bulk", "Label" -> "uniform bulk", "Drive" -> "Uniform", "Loss" -> "Uniform", "Readout" -> "All"|>,
  <|"Name" -> "bulk_pi", "Label" -> "bulk pi alternating", "Drive" -> "Alternating", "Loss" -> "Uniform", "Readout" -> "All"|>
};

rateData = Flatten[
  Table[
    With[{t1 = g0 + mv/2, t2 = g0 - mv/2},
      ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strat]
    ],
    {strat, extraStrategies}, {mv, mList}
  ],
  1
];

groups = GatherBy[rateData, #["Strategy"] &];
summary = Reverse @ SortBy[
  Table[
    Module[{topo = Select[group, #["m"] < 0 && NumericQ[#["JmmPerPhoton"]] && #["JmmPerPhoton"] > 0 &],
            peak},
      peak = First @ MaximalBy[topo, #["JmmPerPhoton"] &];
      <|
        "Strategy" -> peak["Strategy"],
        "Label" -> peak["Label"],
        "PeakM" -> peak["m"],
        "PeakJmmPerPhoton" -> peak["JmmPerPhoton"],
        "PeakJmm" -> peak["Jmm"],
        "PeakNcoh" -> peak["Ncoh"]
      |>
    ],
    {group, groups}
  ],
  #["PeakJmmPerPhoton"] &
];

outDir = FileNameJoin[{Directory[], "topological_strategy_outputs", "20260605_220346_tail10000000"}];
Put[rateData, FileNameJoin[{outDir, "extra_boundary_drive_rate_data.wl"}]];
Put[summary, FileNameJoin[{outDir, "extra_boundary_drive_efficiency_summary.wl"}]];

Export[
  FileNameJoin[{outDir, "extra_boundary_drive_efficiency_summary.csv"}],
  Prepend[
    (Values /@ (KeyTake[#, {"Strategy", "Label", "PeakM", "PeakJmmPerPhoton", "PeakJmm", "PeakNcoh"}] & /@ summary)),
    {"Strategy", "Label", "PeakM", "PeakJmmPerPhoton", "PeakJmm", "PeakNcoh"}
  ],
  "CSV"
];

Print[InputForm[summary]];
