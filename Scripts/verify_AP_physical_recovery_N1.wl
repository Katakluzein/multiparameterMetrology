(* ::Package:: *)

(* Verify physical recovery from AP solutions for N = 1 on representative channels. *)

ClearAll["Global`*"];
SeedRandom[20260607];

packageFile = FileNameJoin[{Directory[], "multiparameterMetrology.wl"}];
If[!FileExistsQ[packageFile],
  packageFile = FileNameJoin[{
    "D:\\BaiduSyncdisk\\mathematica",
    StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}],
    "multiparameterMetrology.wl"
  }];
];
Get[packageFile];

ClearAll[kraustToWdW];
kraustToWdW[Ks_, paramRules_List] := Module[{Wsym, Wval, dWval, herm},
  herm[x_] := Chop[(x + ConjugateTranspose[x])/2, 10^-10];
  Wsym = fc[Ks];
  Wval = herm[N[Wsym /. paramRules]];
  dWval = Table[herm[N[D[Wsym, paramRules[[k, 1]]] /. paramRules]], {k, Length[paramRules]}];
  {Wval, dWval}
];

ClearAll[
  om1, om2, om3, ga, pp, tt, p1, \[Omega],
  KrausSU2AD, KrausBFS, KrausZRD, KrausPCAD,
  RecoveryDiagnostics, PassRecoveryQ, RunRecoveryCase
];

KrausSU2AD[gaVal_] := {
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{1, 0}, {0, Sqrt[1 - gaVal]}} . U
  ],
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{0, Sqrt[gaVal]}, {0, 0}} . U
  ]
};

KrausBFS[] := Module[{B0, B1, U, K00, K01, K10, K11},
  B0 = Sqrt[1 - pp] * IdentityMatrix[2];
  B1 = Sqrt[pp] * PauliMatrix[1];
  U = MatrixExp[-I * tt / 2 * PauliMatrix[3]];
  K00 = B0 . U . B0; K01 = B0 . U . B1;
  K10 = B1 . U . B0; K11 = B1 . U . B1;
  {K00, K01, K10, K11}
];

KrausZRD[] := {
  Sqrt[1 - 3*pp/4] * {{Exp[-I*tt/2], 0}, {0, Exp[I*tt/2]}},
  Sqrt[pp/4] * {{0, Exp[I*tt/2]}, {Exp[-I*tt/2], 0}},
  Sqrt[pp/4] * {{0, -I*Exp[I*tt/2]}, {I*Exp[-I*tt/2], 0}},
  Sqrt[pp/4] * {{Exp[-I*tt/2], 0}, {0, -Exp[I*tt/2]}}
};

KrausPCAD[] := Module[{q = 0.25, Uom},
  Uom = MatrixExp[-I \[Omega] PauliMatrix[2]/2];
  {
    Sqrt[1 - q] {{1, 0}, {0, Sqrt[1 - p1]}} . Uom,
    Sqrt[1 - q] {{0, Sqrt[p1]}, {0, 0}} . Uom,
    Sqrt[q] {{1, 0}, {0, -Sqrt[1 - p1]}} . Uom,
    Sqrt[q] {{0, -Sqrt[p1]}, {0, 0}} . Uom
  }
];

$recoveryCases = {
  <|
    "Name" -> "SU2AD",
    "Description" -> "AD-unitary channel",
    "Kraus" -> KrausSU2AD[0.35],
    "Rules" -> {om1 -> 0.5, om2 -> 0.3, om3 -> 0.4},
    "G0" -> IdentityMatrix[3]
  |>,
  <|
    "Name" -> "BFSandwich",
    "Description" -> "BF-Sandwich channel",
    "Kraus" -> KrausBFS[],
    "Rules" -> {pp -> 0.3, tt -> 1.0},
    "G0" -> IdentityMatrix[2]
  |>,
  <|
    "Name" -> "ZRD",
    "Description" -> "Z-rotation depolarizing channel",
    "Kraus" -> KrausZRD[],
    "Rules" -> {tt -> 0.5, pp -> 0.3},
    "G0" -> IdentityMatrix[2]
  |>,
  <|
    "Name" -> "PhaseCtrlAD",
    "Description" -> "AD-Dephasing channel",
    "Kraus" -> KrausPCAD[],
    "Rules" -> {\[Omega] -> 0.5, p1 -> 0.3},
    "G0" -> IdentityMatrix[2]
  |>
};

$recoveryTolerances = <|
  "APObjectiveBoundError" -> 10^-4,
  "CrecClosureError" -> 10^-5,
  "POVMSumError" -> 10^-5,
  "ProbabilityError" -> 10^-5,
  "LocalUnbiasednessError" -> 10^-5
|>;

$apRecoveryConfig = <|
  "NPoly" -> 16,
  "NIter" -> 10,
  "NRestarts" -> 4,
  "Tol" -> 10.^-5
|>;

RecoveryDiagnostics[apResult_] := Module[{rec, vals},
  If[apResult === $Failed || !AssociationQ[apResult] || !KeyExistsQ[apResult, "Recovery"],
    Return[<|"ValidResult" -> False|>]
  ];
  rec = apResult["Recovery"];
  vals = <|
    "ValidResult" -> True,
    "APObjectiveBoundError" -> Abs[N[rec["APObjective"] - apResult["Bound"]]],
    "CrecClosureError" -> Abs[N[rec["CrecVsAPObjectiveError"]]],
    "POVMSumError" -> N[rec["POVMSumError"]],
    "ProbabilityError" -> Abs[N[rec["ProbabilitySum"] - 1]],
    "LocalUnbiasednessError" -> N[rec["LocalUnbiasednessError"]]
  |>;
  Join[vals, <|
    "FailedChecks" -> Select[
      Keys[$recoveryTolerances],
      Lookup[vals, #, Infinity] > $recoveryTolerances[#] &
    ]
  |>]
];

PassRecoveryQ[apResult_] := Module[{diag},
  If[apResult === $Failed || !AssociationQ[apResult] || !KeyExistsQ[apResult, "Recovery"], Return[False]];
  diag = RecoveryDiagnostics[apResult];
  TrueQ[diag["ValidResult"]] && Length[diag["FailedChecks"]] == 0
];

RunRecoveryCase[case_Association] := Module[
  {name, strategy = "ICO", qn = 1, dDim = 2, chData, W, dW, dTot, lenS, allsys,
   schurData, U, lambdaInfos, SchurByLevel, prepped, apResult, rec, diag, pass, summary},
  name = case["Name"];
  Print[Style["\n========== AP Recovery N=1: " <> name <> " ==========", Bold, Larger, Darker[Blue]]];
  chData = Quiet @ Check[kraustToWdW[case["Kraus"], case["Rules"]], $Failed];
  If[chData === $Failed,
    Print[Style["Channel construction failed.", Bold, Red]];
    Return[<|"Name" -> name, "Status" -> "ChannelFailed"|>]
  ];
  {W, dW} = chData;
  dTot = Length[W];
  lenS = dTot^qn;
  allsys = Table[{T["i", i], T["o", i]}, {i, qn}] // Flatten;
  schurData = SMU$Schur[qn, dTot, strategy, MachinePrecision, False];
  U = schurData["U"];
  lambdaInfos = schurData["lambdaInfos"];
  SchurByLevel = schurData["SchurByLevel"];
  prepped = SMU$SymAP$PrepareData[W, dW, qn, U, lambdaInfos];
  apResult = Quiet @ Check[
    FindBestTCRBUnified[
      prepped["WRed"], prepped["dWRed"], W, dW, case["G0"],
      dDim, qn, dTot, lenS, allsys,
      lambdaInfos, SchurByLevel, U,
      strategy,
      $apRecoveryConfig["NPoly"],
      $apRecoveryConfig["NIter"],
      $apRecoveryConfig["NRestarts"],
      $apRecoveryConfig["Tol"]
    ],
    $Failed
  ];
  If[apResult === $Failed,
    Print[Style["AP solve failed.", Bold, Red]];
    Return[<|"Name" -> name, "Status" -> "APFailed"|>]
  ];
  rec = apResult["Recovery"];
  diag = RecoveryDiagnostics[apResult];
  pass = PassRecoveryQ[apResult];
  summary = <|
    "Name" -> name,
    "Description" -> case["Description"],
    "Status" -> If[pass, "PASS", "WARN"],
    "Bound" -> N[apResult["Bound"]],
    "FinalEps" -> N[Lookup[apResult, "FinalEps", Missing["NotAvailable"]]],
    "APObjective" -> N[rec["APObjective"]],
    "RankObjective" -> N[Lookup[rec, "RankObjective", Missing["NotAvailable"]]],
    "IncludedObjective" -> N[Lookup[rec, "IncludedObjective", Missing["NotAvailable"]]],
    "Crec" -> N[rec["Crec"]],
    "DroppedObjective" -> N[rec["DroppedObjective"]],
    "CrecVsAPObjectiveError" -> N[rec["CrecVsAPObjectiveError"]],
    "RankVsAPObjectiveError" -> N[Lookup[rec, "RankVsAPObjectiveError", Missing["NotAvailable"]]],
    "CrecVsIncludedObjectiveError" -> N[Lookup[rec, "CrecVsIncludedObjectiveError", Missing["NotAvailable"]]],
    "BoundMinusCrec" -> N[apResult["Bound"] - rec["Crec"]],
    "POVMSumError" -> N[rec["POVMSumError"]],
    "ProbabilitySum" -> N[rec["ProbabilitySum"]],
    "LocalUnbiasednessError" -> N[rec["LocalUnbiasednessError"]],
    "SigmaMinEigenvalue" -> N[rec["SigmaMinEigenvalue"]],
    "TauMinEigenvalue" -> N[rec["TauMinEigenvalue"]],
    "SigmaRankReconstructionError" -> N[rec["SigmaRankReconstructionError"]],
    "BranchProbabilityMin" -> N[rec["BranchProbabilityMin"]],
    "BranchProbabilityMax" -> N[Lookup[rec, "BranchProbabilityMax", Missing["NotAvailable"]]],
    "MinAbsNonzeroV0" -> N[Lookup[rec, "MinAbsNonzeroV0", Missing["NotAvailable"]]],
    "MaxAbsShiftNorm" -> N[Lookup[rec, "MaxAbsShiftNorm", Missing["NotAvailable"]]],
    "MaxBranchCrecContribution" -> N[Lookup[rec, "MaxBranchCrecContribution", Missing["NotAvailable"]]],
    "MaxDroppedObjectiveContribution" -> N[Lookup[rec, "MaxDroppedObjectiveContribution", Missing["NotAvailable"]]],
    "ZeroV0Tolerance" -> N[Lookup[rec, "ZeroV0Tolerance", Missing["NotAvailable"]]],
    "NearZeroV0Count" -> Lookup[rec, "NearZeroV0Count", Missing["NotAvailable"]],
    "Diagnostics" -> diag,
    "FailedChecks" -> diag["FailedChecks"],
    "NumBranches" -> rec["NumBranches"],
    "NumDroppedZeroV0Branches" -> rec["NumDroppedZeroV0Branches"]
  |>;
  Print["Bound = S(P_AP^strat): ", NumberForm[summary["Bound"], {12, 8}]];
  Print["Final AP eps: ", ScientificForm[summary["FinalEps"], 6]];
  Print["APObjective from recovered X_AP: ", NumberForm[summary["APObjective"], {12, 8}]];
  Print["RankObjective / IncludedObjective: ", NumberForm[summary["RankObjective"], {12, 8}], " / ", NumberForm[summary["IncludedObjective"], {12, 8}]];
  Print["Crec: ", NumberForm[summary["Crec"], {12, 8}]];
  Print["Bound - Crec: ", ScientificForm[summary["BoundMinusCrec"], 6]];
  Print["Dropped zero-v0 objective: ", ScientificForm[summary["DroppedObjective"], 6]];
  Print["APObjective - Crec - dropped: ", ScientificForm[summary["CrecVsAPObjectiveError"], 6]];
  Print["APObjective - rankObjective: ", ScientificForm[summary["RankVsAPObjectiveError"], 6]];
  Print["IncludedObjective - Crec: ", ScientificForm[summary["CrecVsIncludedObjectiveError"], 6]];
  Print["||Sum M - X00||_F: ", ScientificForm[summary["POVMSumError"], 6]];
  Print["Probability sum Tr[W Sum M]: ", NumberForm[summary["ProbabilitySum"], {12, 8}]];
  Print["Local unbiasedness diagnostic: ", ScientificForm[summary["LocalUnbiasednessError"], 6]];
  Print["min eig(sigma), min eig(tau): ", ScientificForm[summary["SigmaMinEigenvalue"], 6], ", ", ScientificForm[summary["TauMinEigenvalue"], 6]];
  Print["rank reconstruction err, min branch prob: ", ScientificForm[summary["SigmaRankReconstructionError"], 6], ", ", ScientificForm[summary["BranchProbabilityMin"], 6]];
  Print["max branch prob, min |v0|, max ||shift||: ", ScientificForm[summary["BranchProbabilityMax"], 6], ", ", ScientificForm[summary["MinAbsNonzeroV0"], 6], ", ", ScientificForm[summary["MaxAbsShiftNorm"], 6]];
  Print["max branch/dropped objective contribution: ", ScientificForm[summary["MaxBranchCrecContribution"], 6], ", ", ScientificForm[summary["MaxDroppedObjectiveContribution"], 6]];
  Print["zero-v0 numerical tolerance: ", ScientificForm[summary["ZeroV0Tolerance"], 6]];
  Print["near-zero nonzero v0 count (<100 tol): ", summary["NearZeroV0Count"]];
  Print["Recovered branches / zero-v0 filtered: ", summary["NumBranches"], " / ", summary["NumDroppedZeroV0Branches"]];
  If[!pass, Print["Failed checks: ", summary["FailedChecks"]]];
  Print[Style[
    If[pass,
      "[PASS] Recovery is physically consistent and locally unbiased within numerical tolerance.",
      "[WARN] Recovery completed, but at least one diagnostic is outside tolerance."
    ],
    Bold, If[pass, Darker[Green], Orange]
  ]];
  summary
];

results = RunRecoveryCase /@ $recoveryCases;

Print[Style["\n========== AP Recovery N=1 Summary ==========", Bold, Larger, Darker[Green]]];
Print["Tolerances: ", $recoveryTolerances];
Print["AP config: ", $apRecoveryConfig];
Print @ Grid[
  Prepend[
    (Lookup[#, {
        "Name", "Status", "Bound", "Crec", "BoundMinusCrec",
        "DroppedObjective", "CrecVsAPObjectiveError",
        "RankVsAPObjectiveError", "CrecVsIncludedObjectiveError",
        "POVMSumError", "ProbabilitySum", "LocalUnbiasednessError",
        "FinalEps", "SigmaMinEigenvalue", "TauMinEigenvalue",
        "BranchProbabilityMin", "BranchProbabilityMax", "MinAbsNonzeroV0",
        "MaxAbsShiftNorm", "ZeroV0Tolerance", "NearZeroV0Count", "NumBranches", "NumDroppedZeroV0Branches", "FailedChecks"
      }] & /@ results),
    {"Channel", "Status", "Bound", "Crec", "Bound-Crec",
     "Dropped", "Closure err", "Rank-AP err", "Incl-Crec err", "POVM err", "Prob sum", "LU err", "Final eps", "min eig sigma",
     "min eig tau", "min branch p", "max branch p", "min |v0|", "max shift", "v0 tol", "near v0", "Branches", "v0=0", "Failed"}
  ],
  Frame -> All,
  Alignment -> Center
];

outFile = FileNameJoin[{Directory[], "AP_physical_recovery_N1_four_channels_results.wl"}];
Quiet @ Check[Export[outFile, results, "WL"], Null];
Print["Saved summary data to: ", outFile];

If[AllTrue[results, Lookup[#, "Status", ""] === "PASS" &],
  Print[Style["[ALL PASS] All representative channels passed recovery diagnostics.", Bold, Darker[Green]]],
  Print[Style["[DONE WITH WARNINGS] Inspect the summary table for non-passing channels.", Bold, Orange]]
];
