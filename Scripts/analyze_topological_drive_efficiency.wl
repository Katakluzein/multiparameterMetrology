$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

outDir = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "20260605_220346_tail10000000"
}];

summary = Get[FileNameJoin[{outDir, "strategy_summary.wl"}]];
rateData = Get[FileNameJoin[{outDir, "rate_data.wl"}]];
strategies = summary["Strategies"];
strategyByName = Association[Lookup[#, "Name"] -> # & /@ strategies];

numQ[x_] := NumericQ[x] && x > 0

StrategyCaseKey[strat_Association] := StringRiffle[
  DeleteCases[
    {
      "Drive=" <> ToString[Lookup[strat, "Drive", ""]],
      "Loss=" <> ToString[Lookup[strat, "Loss", ""]],
      If[KeyExistsQ[strat, "DriveSeed"], "DriveSeed=" <> ToString[strat["DriveSeed"]], ""],
      If[KeyExistsQ[strat, "BulkLossFraction"], "BulkLossFraction=" <> ToString[strat["BulkLossFraction"]], ""],
      If[KeyExistsQ[strat, "EdgeLossFactor"], "EdgeLossFactor=" <> ToString[strat["EdgeLossFactor"]], ""]
    },
    ""
  ],
  "; "
]

rowWithNearestM[group_List, mTarget_?NumericQ] := First @ MinimalBy[
  Select[group, NumericQ[#["m"]] && numQ[#["JmmPerPhoton"]] &],
  Abs[#["m"] - mTarget] &
]

caseGroups = GatherBy[
  rateData,
  StrategyCaseKey[strategyByName[#["Strategy"]]] &
];

caseSummary = Table[
  Module[{name = First[group]["Strategy"], strat, labels, topo, peak, m001, m005, m012},
    strat = strategyByName[name];
    labels = DeleteDuplicates[Lookup[#, "Label"] & /@ (strategyByName /@ DeleteDuplicates[group[[All, "Strategy"]]])];
    topo = Select[group, #["m"] < 0 && numQ[#["JmmPerPhoton"]] &];
    peak = First @ MaximalBy[topo, #["JmmPerPhoton"] &];
    m001 = rowWithNearestM[topo, -0.01];
    m005 = rowWithNearestM[topo, -0.05];
    m012 = rowWithNearestM[topo, -0.12];
    <|
      "CaseKey" -> StrategyCaseKey[strat],
      "Labels" -> StringRiffle[labels, " | "],
      "Drive" -> Lookup[strat, "Drive", ""],
      "Loss" -> Lookup[strat, "Loss", ""],
      "DriveSeed" -> Lookup[strat, "DriveSeed", ""],
      "BulkLossFraction" -> Lookup[strat, "BulkLossFraction", ""],
      "EdgeLossFactor" -> Lookup[strat, "EdgeLossFactor", ""],
      "PeakM" -> peak["m"],
      "PeakJmmPerPhoton" -> peak["JmmPerPhoton"],
      "JmmPerPhotonAtMMinus001" -> m001["JmmPerPhoton"],
      "JmmPerPhotonAtMMinus005" -> m005["JmmPerPhoton"],
      "JmmPerPhotonAtMMinus012" -> m012["JmmPerPhoton"],
      "JmmAtPeak" -> peak["Jmm"],
      "NcohAtPeak" -> peak["Ncoh"]
    |>
  ],
  {group, caseGroups}
];

caseSummary = Reverse @ SortBy[caseSummary, #["PeakJmmPerPhoton"] &];

baselinePeak = SelectFirst[
  caseSummary,
  #["Drive"] === "Alternating" && #["Loss"] === "Uniform" &
]["PeakJmmPerPhoton"];

caseSummaryWithRatio = Map[
  Append[#, "PeakRatioToBulkPi" -> #["PeakJmmPerPhoton"]/baselinePeak] &,
  caseSummary
];

csvRows = Prepend[
  (Values /@ (KeyTake[
      #,
      {
        "Drive", "Loss", "DriveSeed", "BulkLossFraction", "EdgeLossFactor",
        "PeakM", "PeakJmmPerPhoton", "PeakRatioToBulkPi",
        "JmmPerPhotonAtMMinus001", "JmmPerPhotonAtMMinus005",
        "JmmPerPhotonAtMMinus012", "JmmAtPeak", "NcohAtPeak", "Labels"
      }
    ] & /@ caseSummaryWithRatio)),
  {
    "Drive", "Loss", "DriveSeed", "BulkLossFraction", "EdgeLossFactor",
    "PeakM", "PeakJmmPerPhoton", "PeakRatioToBulkPi",
    "JmmPerPhotonAtMMinus001", "JmmPerPhotonAtMMinus005",
    "JmmPerPhotonAtMMinus012", "JmmAtPeak", "NcohAtPeak", "Labels"
  }
];

Export[FileNameJoin[{outDir, "drive_efficiency_summary.csv"}], csvRows, "CSV"];
Put[caseSummaryWithRatio, FileNameJoin[{outDir, "drive_efficiency_summary.wl"}]];

Print["Output: ", FileNameJoin[{outDir, "drive_efficiency_summary.csv"}]];
Print[InputForm[caseSummaryWithRatio[[;; Min[Length[caseSummaryWithRatio], 12]]]]];
