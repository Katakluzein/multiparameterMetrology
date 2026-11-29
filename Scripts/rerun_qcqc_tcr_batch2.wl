
(* =========================================================================== *)
(*  Re-run N=2 QCQC TCR: 5 independent runs per point, keep minimum          *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`, Null];
  ];
];

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\" <> StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];
If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found.", Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];
Print[Style["Package loaded.", Bold, Darker[Blue]]];

ClearAll[kraustToWdW];
kraustToWdW[Ks_, paramRules_List] :=
  Module[{Wsym, Wval, dWval},
    Wsym  = fc[Ks];
    Wval  = (Wsym /. paramRules) // N;
    Wval  = (Wval + ConjugateTranspose[Wval]) / 2;
    dWval = Table[
      Module[{dw},
        dw = (D[Wsym, paramRules[[k, 1]]] /. paramRules) // N;
        (dw + ConjugateTranspose[dw]) / 2
      ],
      {k, Length[paramRules]}
    ];
    {Wval, dWval}
  ];


(* ########################################################################## *)
(*  CHANNEL 3: Z-rotation + Depolarizing                                     *)
(* ########################################################################## *)

Print[Style["\n========== CHANNEL 3: ZRD ==========", Bold, Larger, Darker[Blue]]];

ClearAll[KrausZRD, RunTCRZRD, tt, pp];
$tFixed = 0.5;

KrausZRD := {
  Sqrt[1 - 3*pp/4] * {{Exp[-I*tt/2], 0},           {0,           Exp[I*tt/2]}},
  Sqrt[pp/4]       * {{0,            Exp[I*tt/2]},  {Exp[-I*tt/2], 0}},
  Sqrt[pp/4]       * {{0,          -I*Exp[I*tt/2]},{I*Exp[-I*tt/2], 0}},
  Sqrt[pp/4]       * {{Exp[-I*tt/2], 0},           {0,          -Exp[I*tt/2]}}
};

RunTCRZRD[pVal_] :=
  Module[{chData, W, dW, apRes, val},
    chData = Quiet @ Check[
      kraustToWdW[KrausZRD, {tt -> $tFixed, pp -> pVal}], $Failed];
    If[chData === $Failed, Return[Missing["ChannelFailed"]]];
    {W, dW} = chData;
    apRes = Quiet[
      SMU$DualAP$UnifiedMain[W, dW, IdentityMatrix[2], 2, "QCQC",
        15, 12, 5, 10.^-5,
        "Verbose" -> False, "TimeLimit" -> 1190],
      {SemidefiniteOptimization::dinfeas,
       SemidefiniteOptimization::snum,
       SemidefiniteOptimization::maxit,
       SemidefiniteOptimization::nosol}];
    If[apRes === $Failed, Return[Missing["TCRFailed"]]];
    val = If[AssociationQ[apRes],
      If[KeyExistsQ[apRes, "Bound"], apRes["Bound"], $Failed],
      If[NumericQ[apRes], apRes, $Failed]];
    If[!NumericQ[val], Missing["TCRFailed"], Re[val]]
  ];

Module[{path, data, curve, newCurve, improvedCount, totalPts, k,
    xVal, oldVal, runVals, minVal, nRuns = 5, tcrTimeout = 1200},
  path = FileNameJoin[{$packageRoot, "scan_data_zrd_v4", "ZRD_scan_v4_data.wl"}];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[data === $Failed || !AssociationQ[data] || !KeyExistsQ[data, "N2_QCQC_p_TCR"],
    Print[Style["ERROR: No ZRD TCR data.", Red, Bold]];,
    curve = data["N2_QCQC_p_TCR"];
    totalPts = Length[curve];
    newCurve = curve;
    improvedCount = 0;
    Print[Style["[ReRun] ZRD N2_QCQC_p_TCR: " <> ToString[totalPts] <>
      " points, " <> ToString[nRuns] <> " runs each", Bold, Darker[Cyan]]];
    Do[
      {xVal, oldVal} = curve[[k]];
      runVals = {};
      Do[
        Module[{v},
          v = Quiet @ Check[
            TimeConstrained[RunTCRZRD[xVal], tcrTimeout, Missing["Timeout"]],
            Missing["Failed"]];
          If[MissingQ[v],
            Print[Style["    run " <> ToString[r] <> ": " <> ToString[v], Orange]],
            AppendTo[runVals, v];
            Print[Style["    run " <> ToString[r] <> ": " <>
              ToString[NumberForm[v, {8, 6}]], GrayLevel[0.55]]]
          ]
        ],
        {r, nRuns}
      ];
      If[Length[runVals] > 0,
        minVal = Min[runVals];
        If[minVal < oldVal,
          newCurve[[k]] = {xVal, minVal};
          improvedCount++;
          Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
            "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
            " : " <> ToString[NumberForm[oldVal, {8, 6}]] <>
            " -> " <> ToString[NumberForm[minVal, {8, 6}]], Darker[Green]]],
          Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
            "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
            " : unchanged", GrayLevel[0.45]]]
        ],
        Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
          "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
          " : ALL FAILED", Orange]]
      ];
      data["N2_QCQC_p_TCR"] = newCurve;
      Quiet @ Check[Export[path, data, "WL"], Null];
    , {k, totalPts}];
    Print[Style["[ReRun] ZRD COMPLETE: " <> ToString[improvedCount] <>
      "/" <> ToString[totalPts] <> " improved.", Bold, Darker[Green]]]
  ]
];


(* ########################################################################## *)
(*  CHANNEL 4: Phase-Controlled Amplitude Damping                             *)
(* ########################################################################## *)

Print[Style["\n========== CHANNEL 4: PhaseCtrlAD ==========", Bold, Larger, Darker[Blue]]];

ClearAll[KrausPCAD, RunTCRPCAD];
$omegaFixed = 0.5;

KrausPCAD[] :=
  Module[{q = 0.25, Uom},
    Uom = MatrixExp[-I \[Omega] PauliMatrix[2]/2];
    {
      Sqrt[1 - q] {{1, 0}, {0, Sqrt[1 - p1]}} . Uom,
      Sqrt[1 - q] {{0, Sqrt[p1]}, {0, 0}} . Uom,
      Sqrt[q]     {{1, 0}, {0, -Sqrt[1 - p1]}} . Uom,
      Sqrt[q]     {{0, -Sqrt[p1]}, {0, 0}} . Uom
    }
  ];

RunTCRPCAD[p1Val_] :=
  Module[{chData, W, dW, apRes, val, paramRules},
    paramRules = {\[Omega] -> $omegaFixed, p1 -> p1Val};
    chData = Quiet @ Check[
      kraustToWdW[KrausPCAD[], paramRules], $Failed];
    If[chData === $Failed, Return[Missing["ChannelFailed"]]];
    {W, dW} = chData;
    apRes = Quiet[
      SMU$DualAP$UnifiedMain[W, dW, IdentityMatrix[2], 2, "QCQC",
        15, 12, 5, 10.^-5,
        "Verbose" -> False, "TimeLimit" -> 1190],
      {SemidefiniteOptimization::dinfeas,
       SemidefiniteOptimization::snum,
       SemidefiniteOptimization::maxit,
       SemidefiniteOptimization::nosol}];
    If[apRes === $Failed, Return[Missing["TCRFailed"]]];
    val = If[AssociationQ[apRes],
      If[KeyExistsQ[apRes, "Bound"], apRes["Bound"], $Failed],
      If[NumericQ[apRes], apRes, $Failed]];
    If[!NumericQ[val], Missing["TCRFailed"], Re[val]]
  ];

Module[{path, data, curve, newCurve, improvedCount, totalPts, k,
    xVal, oldVal, runVals, minVal, nRuns = 5, tcrTimeout = 1200},
  path = FileNameJoin[{$packageRoot, "scan_data_phase_ctrl_ad_p1_v1",
    "phase_ctrl_ad_p1_scan_v1_data.wl"}];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[data === $Failed || !AssociationQ[data] || !KeyExistsQ[data, "N2_QCQC_p1_TCR"],
    Print[Style["ERROR: No PhaseCtrlAD TCR data.", Red, Bold]];,
    curve = data["N2_QCQC_p1_TCR"];
    totalPts = Length[curve];
    newCurve = curve;
    improvedCount = 0;
    Print[Style["[ReRun] PhaseCtrlAD N2_QCQC_p1_TCR: " <> ToString[totalPts] <>
      " points, " <> ToString[nRuns] <> " runs each", Bold, Darker[Cyan]]];
    Do[
      {xVal, oldVal} = curve[[k]];
      runVals = {};
      Do[
        Module[{v},
          v = Quiet @ Check[
            TimeConstrained[RunTCRPCAD[xVal], tcrTimeout, Missing["Timeout"]],
            Missing["Failed"]];
          If[MissingQ[v],
            Print[Style["    run " <> ToString[r] <> ": " <> ToString[v], Orange]],
            AppendTo[runVals, v];
            Print[Style["    run " <> ToString[r] <> ": " <>
              ToString[NumberForm[v, {8, 6}]], GrayLevel[0.55]]]
          ]
        ],
        {r, nRuns}
      ];
      If[Length[runVals] > 0,
        minVal = Min[runVals];
        If[minVal < oldVal,
          newCurve[[k]] = {xVal, minVal};
          improvedCount++;
          Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
            "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
            " : " <> ToString[NumberForm[oldVal, {8, 6}]] <>
            " -> " <> ToString[NumberForm[minVal, {8, 6}]], Darker[Green]]],
          Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
            "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
            " : unchanged", GrayLevel[0.45]]]
        ],
        Print[Style["  [" <> ToString[k] <> "/" <> ToString[totalPts] <>
          "] x=" <> ToString[NumberForm[xVal, {5, 3}]] <>
          " : ALL FAILED", Orange]]
      ];
      data["N2_QCQC_p1_TCR"] = newCurve;
      Quiet @ Check[Export[path, data, "WL"], Null];
    , {k, totalPts}];
    Print[Style["[ReRun] PhaseCtrlAD COMPLETE: " <> ToString[improvedCount] <>
      "/" <> ToString[totalPts] <> " improved.", Bold, Darker[Green]]]
  ]
];

Print[Style["\n========== BATCH 2 COMPLETE ==========", Bold, Larger, Darker[Green]]];
