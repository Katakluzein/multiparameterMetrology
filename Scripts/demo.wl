(* ::Package:: *)

(* :Title:        multiparameterMetrology Demo                                *)
(* :Context:      Global`                                                       *)
(* :Author:       (please add)                                                  *)
(* :Description:  A short tour of the multiparameterMetrology package.        *)
(*                Run section by section in a Mathematica frontend, or the     *)
(*                whole file via `Get["demo.wl"]`.                             *)


(* =========================================================================== *)
(* 1.  Load the package                                                        *)
(* =========================================================================== *)

(*  Adjust packageRoot if you placed the package elsewhere.  *)
packageRoot = "D:/BaiduSyncdisk/mathematica/multiparameterMetrology";
Get[FileNameJoin[{packageRoot, "multiparameterMetrology.wl"}]];


(* =========================================================================== *)
(* 2.  Build a parameter-dependent channel                                     *)
(* =========================================================================== *)

(*  Helper: build the numerical Choi matrix and the list of derivatives
    {dW_1, ..., dW_t} from a list of Kraus operators that depend
    symbolically on parameters {p_1, ..., p_t} evaluated at a rule list.  *)
kraustToWdW[Ks_, paramRules_List] := Module[{Wsym, Wval, dWval},
  Wsym  = fc[Ks];                                       (* fc = Kraus -> Choi *)
  Wval  = (Wsym /. paramRules) // N;
  dWval = Table[(D[Wsym, paramRules[[k, 1]]] /. paramRules) // N,
                {k, Length[paramRules]}];
  {Wval, dWval}
];

(*  Example: a two-parameter qubit channel, mixing a Z-rotation by `omg`
    with an amplitude-damping channel of strength `gg`. We linearize at
    omg = 0.5, gg = 0.314.  *)
{W1a, dW1a} = kraustToWdW[
  Module[{K0, K1, K2, K3},
    K0 = Cos[Pi/4] {{1, 0}, {0, Sqrt[1 - gg]}}.MatrixExp[-I omg PauliMatrix[3]/2];
    K1 = Cos[Pi/4] {{0, Sqrt[gg]}, {0, 0}}    .MatrixExp[-I omg PauliMatrix[3]/2];
    K2 = Sin[Pi/4] {{Sqrt[1 - gg], 0}, {0, 1}}.MatrixExp[-I omg PauliMatrix[3]/2];
    K3 = Sin[Pi/4] {{0, 0}, {Sqrt[gg], 0}}    .MatrixExp[-I omg PauliMatrix[3]/2];
    {K0, K1, K2, K3}],
  {omg -> 0.5, gg -> 0.314}
];

Print["Choi-matrix dimension: ", Dimensions[W1a]];
Print["Number of parameters t = ", Length[dW1a]];

G0 = IdentityMatrix[2];      (*  Weight matrix on the parameter covariance.  *)
qn = 2;                        (*  Number of channel uses.                    *)


(* =========================================================================== *)
(* 3.  Direct (non-symmetry-reduced) Choi SDP                                  *)
(* =========================================================================== *)

(*  Brute-force reference: builds the SDP in the full Choi space without
    Schur-Weyl. Slowest of the three SDP solvers but a useful sanity check.  *)
Print["[3] Direct full-Choi SDP, ICO + SLD: ",
  CalculateMetrologyFromChoi[W1a, dW1a, qn, G0, "ICO", "SLD"]];


(* =========================================================================== *)
(* 4.  Symmetry-reduced dual SDP                                               *)
(* =========================================================================== *)

Print["[4a] Symmetry-reduced dual, ICO + SLD: ",
  SymmetricMetrologyUnifiedModule[W1a, dW1a, qn, G0,
    "ICO", "SLD", "Verbose" -> False]];

Print["[4b] Symmetry-reduced dual, ICO + Holevo: ",
  SymmetricMetrologyUnifiedModule[W1a, dW1a, qn, G0,
    "ICO", "Holevo", "Verbose" -> False]];

Print["[4c] Symmetry-reduced dual, ICO + NH: ",
  SymmetricMetrologyUnifiedModule[W1a, dW1a, qn, G0,
    "ICO", "NH", "Verbose" -> False]];

Print["[4d] Symmetry-reduced dual, Para + Holevo: ",
  SymmetricMetrologyUnifiedModule[W1a, dW1a, qn, G0,
    "Para", "Holevo", "Verbose" -> False]];


(* =========================================================================== *)
(* 5.  Symmetry-reduced primal SDP (strong-duality cross check)                *)
(* =========================================================================== *)

Print["[5] Symmetry-reduced primal, ICO + Holevo: ",
  SymmetricMetrologyUnifiedPrimalModule[W1a, dW1a, qn, G0,
    "ICO", "Holevo", "Verbose" -> False]];


(* =========================================================================== *)
(* 6.  Adaptive-polytope TCRB approximations                                   *)
(* =========================================================================== *)

(*  Dual AP: fast upper bound.  *)
apResultDual = SMU$DualAP$UnifiedMain[
  W1a, dW1a, G0, qn, "ICO",
  20, 4, 2, 10.^-5,
  "Verbose" -> True
];
Print["[6a] Dual AP (ICO) bound: ", apResultDual["Bound"]];


(*  Primal AP: strict lower bound. We need the reduced data first.  *)
dDim   = 2;
dTot   = Length[W1a];
lenS   = dTot^qn;
allsys = Table[{T["i", i], T["o", i]}, {i, qn}] // Flatten;

schurData    = SMU$Schur[qn, dTot, "QCQC", MachinePrecision, False];
U            = schurData["U"];
lambdaInfos  = schurData["lambdaInfos"];
SchurByLevel = schurData["SchurByLevel"];

prepped = SMU$SymAP$PrepareData[W1a, dW1a, qn, U, lambdaInfos];
WRed    = prepped["WRed"];
dWRed   = prepped["dWRed"];

apResultPrimal = FindBestTCRBUnified[
  WRed, dWRed, W1a, dW1a, G0,
  dDim, qn, dTot, lenS, allsys,
  lambdaInfos, SchurByLevel, U,
  "QCQC", 10, 5, 2, 10.^-5
];
Print["[6b] Primal AP (QCQC) bound: ", apResultPrimal["Bound"]];


(* =========================================================================== *)
(* 7.  Strategy-vs-bound benchmark grid                                        *)
(* =========================================================================== *)

strategies = {"Para", "FO", "ICO", "Sup"};
bounds     = {"SLD", "NH", "Holevo"};

resultsMatrix = Table[
  Module[{res},
    res = SymmetricMetrologyUnifiedModule[
            W1a, dW1a, qn, G0, stra, bnd, "Verbose" -> False];
    If[res === $Failed, "Failed", NumberForm[res, {6, 6}]]
  ],
  {stra, strategies}, {bnd, bounds}
];

Print["[7] Comparison grid:"];
Print[Grid[
  Prepend[
    MapThread[Prepend[#1, #2] &, {resultsMatrix, strategies}],
    Prepend[bounds, Style["Strategy \\ Bound", Bold]]
  ],
  Frame -> All,
  Background -> {None, {LightGray, None}},
  Alignment -> Center
]];

Print["Demo finished."];
