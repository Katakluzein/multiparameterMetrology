(* ::Package:: *)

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
(*  CHANNEL 1: SU(2) rotation + Amplitude Damping                           *)
(* ########################################################################## *)

Print[Style["\n========== CHANNEL 1: SU2AD ==========", Bold, Larger, Darker[Blue]]];

ClearAll[KrausSU2AD, RunTCRSU2AD, om1, om2, om3];
$om1Fixed = 0.5;  $om2Fixed = 0.3;  $om3Fixed = 0.4;

KrausSU2AD[ga_] := {
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{1, 0}, {0, Sqrt[1 - ga]}} . U
  ],
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{0, Sqrt[ga]}, {0, 0}} . U
  ]
};

RunTCRSU2AD[gaVal_] :=
  Module[{chData, W, dW, apRes, val, paramRules},
    paramRules = {om1 -> $om1Fixed, om2 -> $om2Fixed, om3 -> $om3Fixed};
    chData = Quiet @ Check[
      kraustToWdW[KrausSU2AD[gaVal], paramRules], $Failed];
    If[chData === $Failed, Return[Missing["ChannelFailed"]]];
    {W, dW} = chData;
    apRes = Quiet[
      SMU$DualAP$UnifiedMain[W, dW, IdentityMatrix[3], 2, "QCQC",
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
  path = FileNameJoin[{$packageRoot, "scan_data_su2ad_v1", "su2ad_scan_v1_data.wl"}];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[data === $Failed || !AssociationQ[data] || !KeyExistsQ[data, "N2_QCQC_ga_TCR"],
    Print[Style["ERROR: No SU2AD TCR data.", Red, Bold]];,
    curve = data["N2_QCQC_ga_TCR"];
    totalPts = Length[curve];
    newCurve = curve;
    improvedCount = 0;
    Print[Style["[ReRun] SU2AD N2_QCQC_ga_TCR: " <> ToString[totalPts] <>
      " points, " <> ToString[nRuns] <> " runs each", Bold, Darker[Cyan]]];
    Do[
      {xVal, oldVal} = curve[[k]];
      runVals = {};
      Do[
        Module[{v},
          v = Quiet @ Check[
            TimeConstrained[RunTCRSU2AD[xVal], tcrTimeout, Missing["Timeout"]],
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
      data["N2_QCQC_ga_TCR"] = newCurve;
      Quiet @ Check[Export[path, data, "WL"], Null];
    , {k, totalPts}];
    Print[Style["[ReRun] SU2AD COMPLETE: " <> ToString[improvedCount] <>
      "/" <> ToString[totalPts] <> " improved.", Bold, Darker[Green]]]
  ]
];


(* ########################################################################## *)
(*  CHANNEL 2: Bit-Flip Sandwich                                              *)
(* ########################################################################## *)

Print[Style["\n========== CHANNEL 2: BFSandwich ==========", Bold, Larger, Darker[Blue]]];

ClearAll[KrausBFS, RunTCRBFS, pp, tt];
$pFixed = 0.3;
$thetaFixed = 1.0;

KrausBFS := Module[{B0, B1, U, K00, K01, K10, K11},
  B0 = Sqrt[1 - pp] * IdentityMatrix[2];
  B1 = Sqrt[pp] * PauliMatrix[1];
  U  = MatrixExp[-I * tt / 2 * PauliMatrix[3]];
  K00 = B0 . U . B0;  K01 = B0 . U . B1;
  K10 = B1 . U . B0;  K11 = B1 . U . B1;
  {K00, K01, K10, K11}
];

RunTCRBFS[pVal_] :=
  Module[{chData, W, dW, apRes, val},
    chData = Quiet @ Check[
      kraustToWdW[KrausBFS, {pp -> pVal, tt -> $thetaFixed}], $Failed];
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
  path = FileNameJoin[{$packageRoot, "scan_data_bfsandwich_v1", "BFSandwich_scan_v1_data.wl"}];
  data = Quiet @ Check[Import[path, "WL"], $Failed];
  If[data === $Failed || !AssociationQ[data] || !KeyExistsQ[data, "N2_QCQC_p_TCR"],
    Print[Style["ERROR: No BFSandwich TCR data.", Red, Bold]];,
    curve = data["N2_QCQC_p_TCR"];
    totalPts = Length[curve];
    newCurve = curve;
    improvedCount = 0;
    Print[Style["[ReRun] BFSandwich N2_QCQC_p_TCR: " <> ToString[totalPts] <>
      " points, " <> ToString[nRuns] <> " runs each", Bold, Darker[Cyan]]];
    Do[
      {xVal, oldVal} = curve[[k]];
      runVals = {};
      Do[
        Module[{v},
          v = Quiet @ Check[
            TimeConstrained[RunTCRBFS[xVal], tcrTimeout, Missing["Timeout"]],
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
    Print[Style["[ReRun] BFSandwich COMPLETE: " <> ToString[improvedCount] <>
      "/" <> ToString[totalPts] <> " improved.", Bold, Darker[Green]]]
  ]
];

Print[Style["\n========== BATCH 1 COMPLETE ==========", Bold, Larger, Darker[Green]]];



