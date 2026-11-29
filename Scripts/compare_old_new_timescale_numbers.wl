$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["compare_topological_drive_measurement_strategies.wl"];

Q0OverJFromCurve[curve_, rate_Association] := Module[{gm, qmm},
  gm = TransformQFIMCurveGM[curve];
  qmm = Last[Select[gm[[All, {1, 3}]], #[[1]] > 0 && #[[2]] > 0 &]][[2]];
  qmm/rate["Jmm"]
]

oldDir = "D:/BaiduSyncdisk/ssh_cm_fi_outputs/large_t500_step160_traj128";
oldData = Get[FileNameJoin[{oldDir, "comparison_data_OBC_final.wl"}]];
oldEntry64 = SelectFirst[oldData, #[[1]] == 64 &];
oldCurve64 = oldEntry64[[2, "GlobalCurve"]];
oldStrategy = <|
  "Name" -> "old_bulk_pi",
  "Label" -> "old OBC bulk pi",
  "Drive" -> "Alternating",
  "Loss" -> "Uniform",
  "Readout" -> "All"
|>;
oldRate = ComputeQFIRateStrategy[64, 1.0, 0.8, 0.1, 0.5, oldStrategy];

newDir = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "gamma_boundary_drive_timescale",
  "20260606_092950"
}];
newScan = Get[FileNameJoin[{newDir, "gamma_scan_data.wl"}]];
newGamma002 = SelectFirst[newScan, #["Gamma"] == 0.02 &];
newGamma01 = SelectFirst[newScan, #["Gamma"] == 0.1 &];

rows = {
  <|
    "Case" -> "old run_ssh_cm_fi_large, bulk pi",
    "N" -> 64,
    "Theta1" -> 1.0,
    "Theta2" -> 0.8,
    "m" -> 0.2,
    "Gamma" -> 0.1,
    "Drive" -> "Alternating",
    "ExactTMax" -> 500.,
    "Jmm" -> oldRate["Jmm"],
    "Ncoh" -> oldRate["Ncoh"],
    "JmmPerPhoton" -> oldRate["JmmPerPhoton"],
    "Q0OverJmm" -> Q0OverJFromCurve[oldCurve64, oldRate],
    "2OverGamma" -> 20.,
    "5OverGamma" -> 50.
  |>,
  <|
    "Case" -> "new topology boundary drive, gamma=0.1",
    "N" -> 64,
    "Theta1" -> 0.84,
    "Theta2" -> 0.96,
    "m" -> -0.12,
    "Gamma" -> 0.1,
    "Drive" -> "BothBoundarySites",
    "ExactTMax" -> 1500.,
    "Jmm" -> newGamma01["GlobalRate"]["Jmm"],
    "Ncoh" -> newGamma01["GlobalRate"]["Ncoh"],
    "JmmPerPhoton" -> newGamma01["GlobalRate"]["JmmPerPhoton"],
    "Q0OverJmm" -> newGamma01["Q0OverJmm"],
    "2OverGamma" -> 20.,
    "5OverGamma" -> 50.
  |>,
  <|
    "Case" -> "new topology boundary drive, gamma=0.02",
    "N" -> 64,
    "Theta1" -> 0.84,
    "Theta2" -> 0.96,
    "m" -> -0.12,
    "Gamma" -> 0.02,
    "Drive" -> "BothBoundarySites",
    "ExactTMax" -> 1500.,
    "Jmm" -> newGamma002["GlobalRate"]["Jmm"],
    "Ncoh" -> newGamma002["GlobalRate"]["Ncoh"],
    "JmmPerPhoton" -> newGamma002["GlobalRate"]["JmmPerPhoton"],
    "Q0OverJmm" -> newGamma002["Q0OverJmm"],
    "2OverGamma" -> 100.,
    "5OverGamma" -> 250.
  |>
};

outPath = FileNameJoin[{newDir, "old_new_timescale_comparison.csv"}];
Export[
  outPath,
  Prepend[
    Values /@ rows,
    Keys[First[rows]]
  ],
  "CSV"
];
Print["Output: ", outPath];
Print[InputForm[rows]];
