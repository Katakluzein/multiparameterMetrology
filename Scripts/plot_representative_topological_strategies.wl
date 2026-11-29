$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

inputDir = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "20260605_220346_tail10000000"
}];
outDir = FileNameJoin[{inputDir, "representative_plots"}];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

curveDataAll = Get[FileNameJoin[{inputDir, "curve_data.wl"}]];
rateDataAll = Get[FileNameJoin[{inputDir, "rate_data.wl"}]];

representative = {
  "two_boundary_sites",
  "edge_state_matched",
  "bulk_pi_reference",
  "uniform_bulk_control",
  "boundary_collective_sum",
  "random_bulk_all_seed3101",
  "random_bulk_pair_separate"
};

shortLabels = <|
  "two_boundary_sites" -> "boundary-site drive, separate edge readout",
  "edge_state_matched" -> "edge-profile drive/readout",
  "bulk_pi_reference" -> "bulk pi drive, all ports",
  "uniform_bulk_control" -> "uniform bulk drive, all ports",
  "boundary_collective_sum" -> "boundary-site drive, collective edge readout",
  "random_bulk_all_seed3101" -> "random static drive, all ports",
  "random_bulk_pair_separate" -> "random static drive, two random ports"
|>;

selectedCurveData = Select[curveDataAll, MemberQ[representative, #["Strategy"]] &];
selectedCurveData = SortBy[selectedCurveData, FirstPosition[representative, #["Strategy"]][[1]] &];
selectedCurveData = (Join[#, <|"Label" -> shortLabels[#["Strategy"]]|>] & /@ selectedCurveData);

selectedRateData = Select[rateDataAll, MemberQ[representative, #["Strategy"]] &];
selectedRateData = SortBy[
  selectedRateData,
  {FirstPosition[representative, #["Strategy"]][[1]], #["m"]} &
];
selectedRateData = (Join[#, <|"Label" -> shortLabels[#["Strategy"]]|>] & /@ selectedRateData);

plots = MakeStrategyComparisonPlots[selectedCurveData, selectedRateData, outDir, "m"];

RenameFile[
  FileNameJoin[{outDir, "global_QFI_vs_t_m.png"}],
  FileNameJoin[{outDir, "representative_global_QFI_vs_t_m.png"}],
  OverwriteTarget -> True
];
RenameFile[
  FileNameJoin[{outDir, "detected_FI_vs_t_m.png"}],
  FileNameJoin[{outDir, "representative_detected_FI_vs_t_m.png"}],
  OverwriteTarget -> True
];
RenameFile[
  FileNameJoin[{outDir, "QFI_rate_vs_m_m.png"}],
  FileNameJoin[{outDir, "representative_QFI_rate_vs_m.png"}],
  OverwriteTarget -> True
];
RenameFile[
  FileNameJoin[{outDir, "QFI_rate_per_photon_vs_m_m.png"}],
  FileNameJoin[{outDir, "representative_QFI_rate_per_photon_vs_m.png"}],
  OverwriteTarget -> True
];

Put[
  <|
    "InputDirectory" -> inputDir,
    "OutputDirectory" -> outDir,
    "RepresentativeStrategies" -> representative,
    "ShortLabels" -> shortLabels,
    "FigureFiles" -> {
      "representative_global_QFI_vs_t_m.png",
      "representative_detected_FI_vs_t_m.png",
      "representative_QFI_rate_vs_m.png",
      "representative_QFI_rate_per_photon_vs_m.png"
    }
  |>,
  FileNameJoin[{outDir, "representative_plot_summary.wl"}]
];

Print["Representative plots written to: ", outDir];
