$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

inputDir = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "20260605_212824"
}];

ExtendExistingTopologicalStrategyOutput[inputDir, 1.0*^7, 240]
