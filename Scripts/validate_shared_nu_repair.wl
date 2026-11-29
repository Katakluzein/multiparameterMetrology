(* Normalize and validate Holevo curves affected by the shared-nu repair. *)

root = "D:\\BaiduSyncdisk\\mathematica\\" <>
  StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];
tol = 5.*^-4;

configs = {
  <|"Name" -> "SU2AD", "Dir" -> "scan_data_su2ad_v1",
    "File" -> "su2ad_scan_v1_data.wl", "Axes" -> {"ga" -> 31}|>,
  <|"Name" -> "BFSandwich", "Dir" -> "scan_data_bfsandwich_v1",
    "File" -> "BFSandwich_scan_v1_data.wl",
    "Axes" -> {"p" -> 28, "theta" -> 30}|>,
  <|"Name" -> "PhaseCtrlAD", "Dir" -> "scan_data_phase_ctrl_ad_p1_v1",
    "File" -> "phase_ctrl_ad_p1_scan_v1_data.wl", "Axes" -> {"p1" -> 23}|>,
  <|"Name" -> "ZRD", "Dir" -> "scan_data_zrd_v4",
    "File" -> "ZRD_scan_v4_data.wl", "Axes" -> {"p" -> 28}|>
};

affectedStrategies = {"Para", "Sup", "QCQC", "ICO"};
allStrategies = {"Para", "FO", "Sup", "QCQC", "ICO"};

NormalizeCurve[curve_] :=
  SortBy[Last /@ GatherBy[N[curve], Round[First[#], 10^-10] &], First];

CurveAssoc[curve_] := Association[(Round[#[[1]], 10^-10] -> #[[2]]) & /@ curve];

MaxViolation[lower_, upper_] := Module[{a, b, xs},
  a = CurveAssoc[lower];
  b = CurveAssoc[upper];
  xs = Intersection[Keys[a], Keys[b]];
  If[xs === {}, Infinity, Max[0., Max[(a[#] - b[#]) & /@ xs]]]
];

failures = {};
summary = {};

Do[
  path = FileNameJoin[{root, cfg["Dir"], cfg["File"]}];
  data = Get[path];

  Do[
    axis = First[axisSpec];
    expected = Last[axisSpec];

    Do[
      key = "N" <> ToString[n] <> "_" <> strategy <> "_" <> axis <> "_Holevo";
      If[!KeyExistsQ[data, key],
        AppendTo[failures, cfg["Name"] <> ": missing " <> key],
        data[key] = NormalizeCurve[data[key]];
        If[Length[data[key]] =!= expected,
          AppendTo[failures,
            cfg["Name"] <> ": " <> key <> " has " <>
              ToString[Length[data[key]]] <> " points; expected " <> ToString[expected]]
        ];
        If[!VectorQ[Flatten[data[key]], NumericQ],
          AppendTo[failures, cfg["Name"] <> ": nonnumeric " <> key]
        ];
      ],
      {n, {2, 3}}, {strategy, affectedStrategies}
    ];

    Do[
      prefix = "N" <> ToString[n] <> "_" <> strategy <> "_" <> axis <> "_";
      If[And @@ (KeyExistsQ[data, prefix <> #] & /@ {"SLD", "Holevo", "NH"}),
        v1 = MaxViolation[data[prefix <> "SLD"], data[prefix <> "Holevo"]];
        v2 = MaxViolation[data[prefix <> "Holevo"], data[prefix <> "NH"]];
        AppendTo[summary, {cfg["Name"], n, axis, strategy, "bounds", Max[v1, v2]}];
        If[Max[v1, v2] > tol,
          AppendTo[failures, cfg["Name"] <> ": bound hierarchy " <> prefix <>
            " violation " <> ToString[Max[v1, v2]]]
        ];
      ],
      {n, {2, 3}}, {strategy, allStrategies}
    ];

    Do[
      keys = ("N" <> ToString[n] <> "_" <> # <> "_" <> axis <> "_Holevo") & /@
        allStrategies;
      If[And @@ (KeyExistsQ[data, #] & /@ keys),
        violations = Table[MaxViolation[data[keys[[i + 1]]], data[keys[[i]]]],
          {i, Length[keys] - 1}];
        AppendTo[summary, {cfg["Name"], n, axis, "all", "strategies", Max[violations]}];
        If[Max[violations] > tol,
          AppendTo[failures, cfg["Name"] <> ": strategy hierarchy N" <>
            ToString[n] <> " " <> axis <> " violation " <> ToString[Max[violations]]]
        ];
      ],
      {n, {2, 3}}
    ],
    {axisSpec, cfg["Axes"]}
  ];

  Export[path, data, "WL"],
  {cfg, configs}
];

Print["SUMMARY"];
Scan[Print, summary];
Print["FAILURES: ", failures];
If[failures =!= {}, Exit[1]];
Print["VALIDATION PASS"];
