$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

Get["SSH_continuous_measurement_trajectory_FI.wl"];

outDir = FileNameJoin[{
  Directory[],
  "topological_strategy_outputs",
  "20260605_220346_tail10000000"
}];
curveData = Get[FileNameJoin[{outDir, "curve_data.wl"}]];

LocalSlope[curve_] := Module[{gm, mm, pos, tail, x, y},
  gm = TransformQFIMCurveGM[curve];
  mm = gm[[All, {1, 3}]];
  pos = Select[mm,
    NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &
  ];
  tail = Take[pos, -Min[8, Length[pos]]];
  If[Length[tail] < 2, Return[Indeterminate]];
  x = Log[tail[[All, 1]]];
  y = Log[tail[[All, 2]]];
  ((x - Mean[x]) . (y - Mean[y]))/((x - Mean[x]) . (x - Mean[x]))
]

CrossoverTime[entry_] := Module[{curve, gm, last, qmm0, jmm},
  curve = Lookup[entry, "ExactGlobalCurve", entry["GlobalCurve"]];
  gm = TransformQFIMCurveGM[curve];
  last = Last[Select[gm[[All, {1, 3}]], #[[1]] > 0 && #[[2]] > 0 &]];
  qmm0 = last[[2]];
  jmm = entry["GlobalAsymptoticRate"]["Jmm"];
  If[NumericQ[jmm] && jmm > 0, qmm0/jmm, Infinity]
]

summary = Table[
  {
    entry["Label"],
    "tail slope" -> N[LocalSlope[entry["GlobalCurve"]], 4],
    "Q0/J" -> ScientificForm[N[CrossoverTime[entry]], 4]
  },
  {entry, curveData}
];
Print[InputForm[summary]];
Print["max Q0/J = ", ScientificForm[Max[CrossoverTime /@ curveData], 4]];
