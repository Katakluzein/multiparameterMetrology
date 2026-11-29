(* ::Package:: *)

(* =========================================================================== *)
(*  allchannels_barchart.wl                                                    *)
(*  Bar chart visualization for ALL channels at user-specified parameter        *)
(*  points.                                                                    *)
(*                                                                             *)
(*  Channels included:                                                         *)
(*    1. Unitary (Cartesian, 3-param, G0=I3)                                  *)
(*    2. ZRD (2-param, G0=I2)                                                 *)
(*    3. BFSandwich (2-param, G0=I2)                                          *)
(*    4. RAD (3-param, G0=I3)                                                 *)
(*    5. AsymLeak (3-param, G0=I3)                                            *)
(*    6. SU2AD (3-param, G0=I3)                                               *)
(*                                                                             *)
(*  Usage:                                                                     *)
(*    1. Edit $userRequests in S10 to specify channels, parameter points,       *)
(*       and N values.                                                         *)
(*    2. Evaluate the entire file (or Part A, then B, then C).                 *)
(*    3. Bar charts are saved to $barchartFigDir.                              *)
(*                                                                             *)
(*  Data: read-only from existing scan data files; computed data saved to      *)
(*  independent $barchartDataDir (does NOT touch original scan data).          *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load dependencies                                                       *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[AllCh BarChart] MaTeX not available; using fallback.",
        Orange, Bold]];
    ]
  ];
];

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\" <>
  StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}];
If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
    Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];

Print[Style["[AllCh BarChart] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  Channel definitions (all 6 channels)                                    *)
(* =========================================================================== *)

ClearAll[kraustToWdW, G0,
  UnitaryKrausCart, ZRDKrausSymbolic, BFKrausSymbolic,
  RADKrausSymbolic, AsymLeakKrausSymbolic, SU2ADKrausSymbolic];

(* --- Hermitian-safe Choi matrix from Kraus operators --- *)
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


(* ------ 1. Unitary (Cartesian parameterization) ------ *)
(* H = x1*s1 + x2*s2 + x3*s3, U = exp(-i H T), Kraus = {U}    *)
(* Estimation parameters: x1, x2, x3.  TT hardcoded.            *)
(* G0 = I3                                                    *)
UnitaryKrausCart[TT_?NumericQ] :=
  Module[{H},
    H = x1 * PauliMatrix[1] + x2 * PauliMatrix[2] + x3 * PauliMatrix[3];
    {MatrixExp[-I * H * TT]}
  ];


(* ------ 2. ZRD (Z-rotation + Depolarizing) ------ *)
(* Parameters: tt = rotation angle, pp = depolarizing rate     *)
(* Kraus: 4 operators (phase rotation + depolarizing mix)      *)
(* G0 = I2                                                    *)
ZRDKrausSymbolic := {
  Sqrt[1 - 3*pp/4] * {{Exp[-I*tt/2], 0          }, {0,           Exp[I*tt/2]}},
  Sqrt[pp/4]       * {{0,            Exp[I*tt/2] }, {Exp[-I*tt/2], 0         }},
  Sqrt[pp/4]       * {{0,          -I*Exp[I*tt/2]}, {I*Exp[-I*tt/2], 0       }},
  Sqrt[pp/4]       * {{Exp[-I*tt/2], 0           }, {0,          -Exp[I*tt/2]}}
};


(* ------ 3. BFSandwich (Bit-Flip Sandwich) ------ *)
(* Parameters: pp = bit-flip probability, tt = internal rotation  *)
(* K = {B0.U.B0, B0.U.B1, B1.U.B0, B1.U.B1}                    *)
(* G0 = I2                                                       *)
BFKrausSymbolic := Module[{B0, B1, U, K00, K01, K10, K11},
  B0 = Sqrt[1 - pp] * IdentityMatrix[2];
  B1 = Sqrt[pp] * PauliMatrix[1];
  U  = MatrixExp[-I * tt / 2 * PauliMatrix[3]];
  K00 = B0 . U . B0;
  K01 = B0 . U . B1;
  K10 = B1 . U . B0;
  K11 = B1 . U . B1;
  {K00, K01, K10, K11}
];


(* ------ 4. RAD (Rotated Amplitude Damping) ------ *)
(* Parameters: gam (AD rate), th (rotation angle), ph (rotation phase) *)
(* K0 = V . diag(Sqrt[1-gam], 1) . V^dag                             *)
(* K1 = V . {{0, Sqrt[gam]}, {0, 0}} . V^dag                         *)
(* V = SU(2) rotation by (th, ph)                                    *)
(* G0 = I3                                                            *)
RADKrausSymbolic := {
  Module[{V},
    V = {{Cos[th/2], -Exp[-I ph] Sin[th/2]}, {Exp[I ph] Sin[th/2], Cos[th/2]}};
    V . {{Sqrt[1 - gam], 0}, {0, 1}} . ConjugateTranspose[V]
  ],
  Module[{V},
    V = {{Cos[th/2], -Exp[-I ph] Sin[th/2]}, {Exp[I ph] Sin[th/2], Cos[th/2]}};
    V . {{0, Sqrt[gam]}, {0, 0}} . ConjugateTranspose[V]
  ]
};


(* ------ 5. AsymLeak (Asymmetric Leakage) ------ *)
(* Parameters: gam (leakage rate), del (2nd leakage), phi (phase)  *)
(* K0 = diag(Sqrt[1-del], Sqrt[1-gam)) . U_phi                     *)
(* K1 = {{0, Sqrt[gam]}, {0, 0}} . U_phi                           *)
(* K2 = {{Sqrt[del], 0}, {0, 0}} . U_phi                           *)
(* G0 = I3                                                          *)
AsymLeakKrausSymbolic := Module[{Uphi3U, K03U, K13U, K23U},
  Uphi3U = {{Exp[-I phi/2], 0}, {0, Exp[I phi/2]}};
  K03U = {{Sqrt[1 - del], 0}, {0, Sqrt[1 - gam]}} . Uphi3U;
  K13U = {{0, Sqrt[gam]}, {0, 0}} . Uphi3U;
  K23U = {{Sqrt[del], 0}, {0, 0}} . Uphi3U;
  {K03U, K13U, K23U}
];


(* ------ 6. SU2AD (SU(2) + Amplitude Damping) ------ *)
(* Parameters: ga (AD rate), om1, om2, om3 (rotation, estimation params) *)
(* K0 = AD(1-ga) . U(om1,om2,om3)                                     *)
(* K1 = {{0, Sqrt[ga]}, {0, 0}} . U(om1,om2,om3)                     *)
(* G0 = I3                                                              *)
SU2ADKrausSymbolic[ga_] := {
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{1, 0}, {0, Sqrt[1 - ga]}} . U
  ],
  Module[{U},
    U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
    {{0, Sqrt[ga]}, {0, 0}} . U
  ]
};


(* =========================================================================== *)
(* S2  SafeTeX fallback                                                        *)
(* =========================================================================== *)

SafeTeX[tex_String] :=
  Quiet @ Check[
    MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
    Style[StringReplace[tex, {"\\" ~~ __ ~~ "{" -> "", "}" -> "",
      "\\ " -> " ", "\\" -> ""}], 13, FontFamily -> "Times"]
  ];

SafeTeX[expr_] :=
  Quiet @ Check[
    MaTeX[TeXForm[expr], "DisplayStyle" -> True, FontSize -> 14],
    Style[ToString[expr], 13]
  ];


(* =========================================================================== *)
(* S3  Timeout-wrapped computation (dispatch by channel name)                  *)
(* =========================================================================== *)

$timeoutBound = 120000;
$timeoutTCR   = 400000;

ClearAll[ComputeBound, ComputeTCR];

(* --- Generic ComputeBound: dispatch by channel name --- *)
ComputeBound[channel_String, paramVals_Association, qn_Integer,
  strategy_String, bound_String] :=

  TimeConstrained[
    Module[{chData, W, dW, res},
      chData = Quiet @ Check[
        ChannelComputeWdW[channel, paramVals],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      res = Quiet @ Check[
        SymmetricMetrologyUnifiedModule[W, dW, qn,
          ChannelG0[channel],
          strategy, bound, "Verbose" -> False],
        $Failed];
      If[!NumericQ[res], Missing["SDPFailed"], Re[res]]
    ],
    $timeoutBound,
    Missing["Timeout"]
  ];

(* --- Generic ComputeTCR: dispatch by channel name --- *)
ComputeTCR[channel_String, paramVals_Association, qn_Integer, strategy_String,
  nPoly_Integer : 15, nIter_Integer : 12, nRestarts_Integer : 5] :=

  TimeConstrained[
    Module[{chData, W, dW, apRes, val},
      chData = Quiet @ Check[
        ChannelComputeWdW[channel, paramVals],
        $Failed];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      apRes = Quiet[
        SMU$DualAP$UnifiedMain[W, dW, ChannelG0[channel], qn, strategy,
          nPoly, nIter, nRestarts, 10.^-5,
          "Verbose" -> False, "TimeLimit" -> ($timeoutTCR - 10)],
        {SemidefiniteOptimization::dinfeas,
         SemidefiniteOptimization::snum,
         SemidefiniteOptimization::maxit,
         SemidefiniteOptimization::nosol}];
      If[apRes === $Failed, Return[Missing["TCRFailed"]]];
      val = If[AssociationQ[apRes],
        If[KeyExistsQ[apRes, "Bound"], apRes["Bound"], $Failed],
        If[NumericQ[apRes], apRes, $Failed]
      ];
      If[!NumericQ[val], Missing["TCRFailed"], Re[val]]
    ],
    $timeoutTCR,
    Missing["Timeout"]
  ];


(* =========================================================================== *)
(* S4  Channel dispatch helpers                                                *)
(* =========================================================================== *)

(* G0 per channel *)
ChannelG0["unitary"]  := IdentityMatrix[3];
ChannelG0["ZRD"]      := IdentityMatrix[2];
ChannelG0["BFSandwich"]:= IdentityMatrix[2];
ChannelG0["RAD"]      := IdentityMatrix[3];
ChannelG0["AsymLeak"] := IdentityMatrix[3];
ChannelG0["SU2AD"]    := IdentityMatrix[3];
ChannelG0[_]          := IdentityMatrix[2];


(* Compute W, dW from paramVals (Association) for each channel *)
(* paramVals contains the channel parameters + estimation parameter values *)
ChannelComputeWdW["unitary", assoc_Association] :=
  Module[{x1v, x2v, x3v, Tval, rules},
    x1v  = Lookup[assoc, "x1"];
    x2v  = Lookup[assoc, "x2"];
    x3v  = Lookup[assoc, "x3"];
    Tval = Lookup[assoc, "T", 1.0];
    rules = {x1 -> x1v, x2 -> x2v, x3 -> x3v};
    kraustToWdW[UnitaryKrausCart[Tval], rules]
  ];

ChannelComputeWdW["ZRD", assoc_Association] :=
  Module[{ttv, ppv},
    ttv = Lookup[assoc, "tt"];
    ppv = Lookup[assoc, "pp"];
    kraustToWdW[ZRDKrausSymbolic, {tt -> ttv, pp -> ppv}]
  ];

ChannelComputeWdW["BFSandwich", assoc_Association] :=
  Module[{ppv, ttv},
    ppv = Lookup[assoc, "pp"];
    ttv = Lookup[assoc, "tt"];
    kraustToWdW[BFKrausSymbolic, {pp -> ppv, tt -> ttv}]
  ];

ChannelComputeWdW["RAD", assoc_Association] :=
  Module[{gamv, thv, phv},
    gamv = Lookup[assoc, "gam"];
    thv  = Lookup[assoc, "th"];
    phv  = Lookup[assoc, "ph", 1.2];
    kraustToWdW[RADKrausSymbolic, {gam -> gamv, th -> thv, ph -> phv}]
  ];

ChannelComputeWdW["AsymLeak", assoc_Association] :=
  Module[{gamv, delv, phiv},
    gamv = Lookup[assoc, "gam"];
    delv = Lookup[assoc, "del"];
    phiv = Lookup[assoc, "phi"];
    kraustToWdW[AsymLeakKrausSymbolic, {gam -> gamv, del -> delv, phi -> phiv}]
  ];

ChannelComputeWdW["SU2AD", assoc_Association] :=
  Module[{ga, om1v, om2v, om3v, rules},
    ga   = Lookup[assoc, "ga"];
    om1v = Lookup[assoc, "om1"];
    om2v = Lookup[assoc, "om2"];
    om3v = Lookup[assoc, "om3"];
    rules = {om1 -> om1v, om2 -> om2v, om3 -> om3v};
    kraustToWdW[SU2ADKrausSymbolic[ga], rules]
  ];


(* =========================================================================== *)
(* S5  Channel metadata (bounds, strategies, key format, data file)             *)
(* =========================================================================== *)

$channelInfo = <|

  "unitary" -> <|
    "label"          -> "Unitary",
    "nParams"        -> 3,
    "G0dim"          -> 3,
    "scanDataFile"   -> "unitary_scan_v5_data.wl",
    "scanDataDir"    -> "scan_data_unitary_v5",
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"          *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    (* param grids (for reference / pre-selection) *)
    "sweepParams"    -> {"B", "theta"},
    "fixedParamDefaults" -> <|
      "B"     -> <|"theta" -> 0.8|>,
      "theta" -> <|"B" -> 0.5|>
    |>
  |>,

  "ZRD" -> <|
    "label"          -> "ZRD",
    "nParams"        -> 2,
    "G0dim"          -> 2,
    "scanDataFile"   -> "ZRD_scan_v6_data.wl",
    "scanDataDir"    -> "scan_data_zrd_v6",
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"  *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    "sweepParams"    -> {"p"},
    "fixedParamDefaults" -> <|
      "p" -> <||>
    |>
  |>,

  "BFSandwich" -> <|
    "label"          -> "BFSandwich",
    "nParams"        -> 2,
    "G0dim"          -> 2,
    "scanDataFile"   -> "BFSandwich_scan_v1_data.wl",
    "scanDataDir"    -> "scan_data_bfsandwich_v1",
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"  *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    "sweepParams"    -> {"p", "theta"},
    "fixedParamDefaults" -> <|
      "p"     -> <|"theta" -> 1.0|>,
      "theta" -> <|"p" -> 0.3|>
    |>
  |>,

  "RAD" -> <|
    "label"          -> "RAD",
    "nParams"        -> 3,
    "G0dim"          -> 3,
    "scanDataFile"   -> "RAD_scan_v1_data.wl",
    "scanDataDir"    -> "scan_data_rad_v2",
    (* key format: N1_gam_{bound}, N2_{strategy}_gam_{bound}
                   N1_th_{bound},  N2_{strategy}_th_{bound} *)
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"   *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    "sweepParams"    -> {"gam", "th"},
    "fixedParamDefaults" -> <|
      "gam" -> <|"th" -> 0.8, "ph" -> 1.2|>,
      "th"  -> <|"gam" -> 0.5, "ph" -> 1.2|>
    |>
  |>,

  "AsymLeak" -> <|
    "label"          -> "AsymLeak",
    "nParams"        -> 3,
    "G0dim"          -> 3,
    "scanDataFile"   -> "AsymLeak_scan_v1_data.wl",
    "scanDataDir"    -> "scan_data_asymleak_v1",
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"   *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    "sweepParams"    -> {"gam"},
    "fixedParamDefaults" -> <|
      "gam" -> <|"del" -> 0.15, "phi" -> 0.70|>
    |>
  |>,

  "SU2AD" -> <|
    "label"          -> "SU2AD",
    "nParams"        -> 3,
    "G0dim"          -> 3,
    "scanDataFile"   -> "su2ad_scan_v1_data.wl",
    "scanDataDir"    -> "scan_data_su2ad_v1",
    (* key format: N1_ga_{bound}, N2_{strategy}_ga_{bound} *)
    (* key \:683c\:5f0f\:ff08\:6240\:6709\:4fe1\:9053\:7edf\:4e00\:ff0c\:4e0d\:542b\:53c2\:6570\:503c\:ff09\:ff1a
       N1 -> "N1_{sweepParam}_{bound}"
       N>=2 -> "N{n}_{strategy}_{sweepParam}_{bound}"   *)
    "buildKey"       -> Function[{n, strat, sweepParam, fixedParams, bnd},
      If[n === 1,
        "N1_" <> sweepParam <> "_" <> bnd,
        "N" <> ToString[n] <> "_" <> strat <> "_" <> sweepParam <> "_" <> bnd
      ]
    ],
    "sweepParams"    -> {"ga"},
    "fixedParamDefaults" -> <|
      "ga" -> <|"om1" -> 0.5, "om2" -> 0.3, "om3" -> 0.4|>
    |>
  |>

|>;


(* =========================================================================== *)
(* S6  Bounds / Strategies per N (universal rules)                              *)
(* =========================================================================== *)

$n1Bounds = {"SLD", "NH", "Holevo", "DPS2", "TCR"};
$n2Bounds = {"SLD", "NH", "Holevo", "TCR"};
$n3Bounds = {"SLD", "NH", "Holevo"};

$strats1 = {"ICO"};
$strats2 = {"Para", "FO", "ICO"};
$strats3 = {"Para", "FO", "Sup", "QCQC", "ICO"};

GetStrategies[n_Integer] := Switch[n,
  1, $strats1,
  2, $strats2,
  3, $strats3,
  _, {}
];

GetBounds[n_Integer] := Switch[n,
  1, $n1Bounds,
  2, $n2Bounds,
  3, $n3Bounds,
  _, {}
];

(* Tex labels *)
StrategyTexLabel[s_String] :=
  Switch[s,
    "Para",  "\\mathrm{Para}",
    "FO",    "\\mathrm{FO}",
    "Sup",   "\\mathrm{Sup}",
    "QCQC",  "\\mathrm{QCQC}",
    "ICO",   "\\mathrm{ICO}",
    _,       s
  ];

BoundTexLabel[s_String] :=
  Switch[s,
    "SLD",    "\\mathrm{SLD}",
    "NH",     "\\mathrm{NH}",
    "Holevo", "\\mathrm{HN}",
    "DPS2",   "\\mathrm{DPS2}",
    "TCR",    "\\mathrm{TCR}",
    _,        s
  ];


(* =========================================================================== *)
(* S7  Data loading / saving (independent barchart folder)                      *)
(* =========================================================================== *)

$barchartDataDir = FileNameJoin[{$packageRoot, "scan_data_allchannels_barchart"}];
$barchartFigDir  = FileNameJoin[{$barchartDataDir, "figures"}];
If[!DirectoryQ[$barchartDataDir], CreateDirectory[$barchartDataDir]];
If[!DirectoryQ[$barchartFigDir],  CreateDirectory[$barchartFigDir]];

(* Per-channel data stores (read from scan data files) *)
$channelDataStores = <||>;

(* Barchart-specific computed data (for points not in scan data) *)
$barchartDataFile = "allchannels_barchart_computed.wl";
$barchartStore = <||>;

LoadChannelData[chName_String] :=
  Module[{info, path, loaded},
    info = $channelInfo[chName];
    path = FileNameJoin[{$packageRoot, info["scanDataDir"], info["scanDataFile"]}];
    If[!FileExistsQ[path],
      Print[Style["[BarChart] WARNING: data file not found: " <> path, Orange]];
      $channelDataStores[chName] = <||>;
      Return[$Failed]];
    Print[Style["[BarChart] Loading " <> chName <> ": " <> path, GrayLevel[0.4]]];
    loaded = Quiet @ Check[Import[path, "WL"], $Failed];
    If[loaded === $Failed || !AssociationQ[loaded],
      Print[Style["[BarChart] WARNING: failed to import " <> chName <> " data.", Orange]];
      $channelDataStores[chName] = <||>;
      Return[$Failed]];
    $channelDataStores[chName] = loaded;
    Print[Style["[BarChart] " <> chName <> ": " <>
      ToString[Length[loaded]] <> " curves loaded.", Darker[Green]]];
    loaded
  ];

(* Curve data file (from BFSandwich barchart system) *)
$curveDataFile = "barchart_cross_channel_data.wl";

LoadBarchartData[] :=
  Module[{path, loaded},
    path = FileNameJoin[{$barchartDataDir, $barchartDataFile}];
    If[FileExistsQ[path],
      Print[Style["[BarChart] Loading barchart computed data...", GrayLevel[0.4]]];
      loaded = Quiet @ Check[Import[path, "WL"], $Failed];
      If[loaded =!= $Failed && AssociationQ[loaded],
        $barchartStore = loaded;
        Print[Style["[BarChart] Barchart data: " <>
          ToString[Length[$barchartStore]] <> " entries.", Darker[Green]]]
      ]
    ];

    (* Also load curve data from barchart_cross_channel_data.wl *)
    (* Curve key format: "channel_N{n}_{strategy}_{sweep}_{bound}" -> {{x,y}, ...} *)
    (* Convert each {x,y} point to single-point key: "channel_N{n}_{strategy}_{sweep}_{xval}_{bound}" *)
    path = FileNameJoin[{$barchartDataDir, $curveDataFile}];
    If[FileExistsQ[path],
      Print[Style["[BarChart] Loading curve data: " <> $curveDataFile, GrayLevel[0.4]]];
      loaded = Quiet @ Check[Import[path, "WL"], $Failed];
      If[loaded =!= $Failed && AssociationQ[loaded],
        Module[{count = 0, k, curve, xStr, spKey},
          Do[
            If[!ListQ[loaded[k]] || Length[loaded[k]] === 0, Continue[]];
            curve = loaded[k];
            (* Extract sweep param and bound from curve key:
               format: channel_N{n}_{strategy}_{sweep}_{bound}
               parts = {channel, "N{n}", strategy, sweep, bound} *)
            Do[
              xStr = ToString[NumberForm[curve[[j, 1]], {6, 3}]];
              (* Build single-point key by inserting x value before bound *)
              spKey = InsertXIntoCurveKey[k, curve[[j, 1]]];
              (* Only add if not already in store (don't overwrite computed data) *)
              If[!KeyExistsQ[$barchartStore, spKey],
                $barchartStore[spKey] = curve[[j, 2]];
                count++
              ],
              {j, Length[curve]}
            ],
            {k, Keys[loaded]}
          ];
          Print[Style["[BarChart] Curve data: " <>
            ToString[count] <> " points imported (total: " <>
            ToString[Length[$barchartStore]] <> ").", Darker[Green]]]
        ]
      ]
    ]
  ];

(* Insert x-value into curve key to create single-point key *)
(* Curve key: "channel_N{n}_{strategy}_{sweep}_{bound}" *)
(* Single-point key: "channel_N{n}_{strategy}_{sweep}_{xval}_{bound}" *)
InsertXIntoCurveKey[curveKey_String, xv_?NumericQ] :=
  Module[{parts, xStr},
    parts = StringSplit[curveKey, "_"];
    (* parts: {channel, "N{n}", strategy, sweep, bound} *)
    xStr = ToString[NumberForm[xv, {6, 3}]];
    (* Insert x value before the last part (bound) *)
    StringRiffle[Join[Drop[parts, -1], {xStr, parts[[-1]]}], "_"]
  ];

SaveBarchartData[] :=
  Module[{path},
    path = FileNameJoin[{$barchartDataDir, $barchartDataFile}];
    Check[
      Export[path, $barchartStore, "WL"],
      Pause[0.5];
      Check[
        Export[path, $barchartStore, "WL"],
        Print[Style["  [SAVE ERROR] barchart data: " <> path, Red, Bold]]
      ]
    ]
  ];

SaveBarChart[plot_, filename_String] :=
  Module[{path},
    path = FileNameJoin[{$barchartFigDir, filename}];
    Export[path, plot, ImageResolution -> 200];
    Print[Style["  [BarChart Fig] Saved: " <> path, GrayLevel[0.35]]]
  ];


(* =========================================================================== *)
(* S8  Color palette for bar charts                                            *)
(* =========================================================================== *)

$BarStrategyColors = <|
  "Para"  -> RGBColor[0.20, 0.48, 0.75],
  "FO"    -> RGBColor[0.85, 0.55, 0.15],
  "Sup"   -> RGBColor[0.55, 0.25, 0.65],
  "QCQC"  -> RGBColor[0.18, 0.62, 0.58],
  "ICO"   -> RGBColor[0.82, 0.22, 0.28]
|>;

BarStyle[strategy_String] :=
  Directive[
    Lookup[$BarStrategyColors, strategy, GrayLevel[0.5]],
    EdgeForm[Directive[
      Darker[Lookup[$BarStrategyColors, strategy, Black], 0.25], Thin]]
  ];


(* =========================================================================== *)
(* S9  Key construction + value extraction                                     *)
(* =========================================================================== *)

(* Build a scan data key for a given channel/N/strategy/sweep/bound          *)
(* KEY \:91cc\:4e0d\:542b\:4efb\:4f55\:53c2\:6570\:503c \[LongDash]\[LongDash] key \:6807\:8bc6\:6574\:6761\:66f2\:7ebf\:ff0c\:4e0d\:6807\:8bc6\:67d0\:4e2a\:70b9\:3002           *)
(* \:6240\:6709\:4fe1\:9053\:7684 key \:683c\:5f0f\:7edf\:4e00\:ff1a                                            *)
(*   N=1  : "N1_{sweepParam}_{bound}"                                 *)
(*   N>=2 : "N{n}_{strategy}_{sweepParam}_{bound}"                      *)
BuildScanKey[chName_String, n_Integer, strategy_String,
  sweepParam_String, sweepVal_?NumericQ, fixedParams_Association,
  bound_String] :=

  If[n === 1,
    "N1_" <> sweepParam <> "_" <> bound,
    "N" <> ToString[n] <> "_" <> strategy <> "_" <> sweepParam <> "_" <> bound
  ];


(* Build a barchart data key (for computed data not in scan files) *)
BuildBarchartKey[chName_String, n_Integer, strategy_String,
  sweepParam_String, sweepVal_?NumericQ, fixedParams_Association,
  bound_String] :=

  chName <> "_N" <> ToString[n] <> "_" <> strategy <> "_" <>
  sweepParam <> "_" <> ToString[NumberForm[sweepVal, {6, 3}]] <> "_" <>
  bound;


(* Extract y-value at a specific sweep value from scan data *)
GetYAtX[chName_String, n_Integer, strategy_String,
  sweepParam_String, sweepVal_?NumericQ, fixedParams_Association,
  bound_String, tol_: 0.002] :=

  Module[{key, store, curve, idx},
    (* Try scan data first *)
    key = BuildScanKey[chName, n, strategy, sweepParam, sweepVal,
      fixedParams, bound];
    store = Lookup[$channelDataStores, chName, <||>];

    If[KeyExistsQ[store, key],
      curve = store[key];
      If[ListQ[curve] && Length[curve] > 0,
        idx = Position[Abs[curve[[All, 1]] - sweepVal], _?(# <= tol &)];
        If[Length[idx] > 0,
          Return[curve[[idx[[1, 1]], 2]]]
        ]
      ]
    ];

    (* Try barchart computed data *)
    key = BuildBarchartKey[chName, n, strategy, sweepParam, sweepVal,
      fixedParams, bound];
    If[KeyExistsQ[$barchartStore, key],
      Return[$barchartStore[key]]
    ];

    Missing["NoData"]
  ];


(* =========================================================================== *)
(* S10  User configuration (EDIT THIS SECTION)                                  *)
(* =========================================================================== *)

(* $userRequests: list of requests.  Each request is an Association:             *)
(*   "channel"    -> channel name string                                       *)
(*   "sweepParam" -> which parameter to sweep (e.g. "p", "B", "gam", "ga")   *)
(*   "sweepVal"   -> the parameter value to plot (NumericQ)                    *)
(*   "fixedParams" -> Association of fixed parameters                          *)
(*   "Ns"         -> list of N values to include                              *)
(*   "channelTexLabel" -> TeX label for channel title                         *)
(*   "sweepTexLabel"  -> TeX label for sweep parameter in subtitle            *)
(*   "fixedTexLabel"  -> TeX string describing fixed params in subtitle       *)
(*                                                                             *)
(*  To add a new request, copy one of the existing ones and modify.            *)
(*  To disable a request, set it to Missing[] or remove it from the list.     *)

$userRequests = {

  (* ===== 1. Unitary ===== *)
  <|
    "channel"    -> "unitary",
    "sweepParam" -> "B",
    "sweepVal"   -> 0.5,
    "fixedParams" -> <|"theta" -> 0.8|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{Unitary}",
    "sweepTexLabel"  -> "B",
    "fixedTexLabel"  -> "\\theta = 0.8"
  |>,
  <|
    "channel"    -> "unitary",
    "sweepParam" -> "B",
    "sweepVal"   -> 1.0,
    "fixedParams" -> <|"theta" -> 0.8|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{Unitary}",
    "sweepTexLabel"  -> "B",
    "fixedTexLabel"  -> "\\theta = 0.8"
  |>,
  (* \:3010\:6ce8\:610f\:3011V5 \:53ea\:6709 B-sweep\:ff0c\:4ee5\:4e0b\:4e24\:6761 theta-sweep \:9879\:5728 V5 \:4e2d\:6ca1\:6709\:6570\:636e   *)
  (*       \:6bcf\:6b21\:6267\:884c Part B \:90fd\:4f1a\:4ece\:5934\:8ba1\:7b97\:ff0c\:901f\:5ea6\:8f83\:6162\:ff0c\:8bf7\:77e5\:6089\:3002               *)
  <|
    "channel"    -> "unitary",
    "sweepParam" -> "theta",
    "sweepVal"   -> 0.8,
    "fixedParams" -> <|"B" -> 0.5|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{Unitary}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "B = 0.5"
  |>,
  <|
    "channel"    -> "unitary",
    "sweepParam" -> "theta",
    "sweepVal"   -> 1.5,
    "fixedParams" -> <|"B" -> 0.5|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{Unitary}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "B = 0.5"
  |>,

  (* ===== 2. ZRD ===== *)
  <|
    "channel"    -> "ZRD",
    "sweepParam" -> "p",
    "sweepVal"   -> 0.2,
    "fixedParams" -> <||>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{ZRD}",
    "sweepTexLabel"  -> "p",
    "fixedTexLabel"  -> ""
  |>,
  <|
    "channel"    -> "ZRD",
    "sweepParam" -> "p",
    "sweepVal"   -> 0.4,
    "fixedParams" -> <||>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{ZRD}",
    "sweepTexLabel"  -> "p",
    "fixedTexLabel"  -> ""
  |>,

  (* ===== 3. BFSandwich ===== *)
  <|
    "channel"    -> "BFSandwich",
    "sweepParam" -> "p",
    "sweepVal"   -> 0.2,
    "fixedParams" -> <|"theta" -> 1.0|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{BF\\,Sandwich}",
    "sweepTexLabel"  -> "p",
    "fixedTexLabel"  -> "\\theta = 1.0"
  |>,
  <|
    "channel"    -> "BFSandwich",
    "sweepParam" -> "p",
    "sweepVal"   -> 0.4,
    "fixedParams" -> <|"theta" -> 1.0|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{BF\\,Sandwich}",
    "sweepTexLabel"  -> "p",
    "fixedTexLabel"  -> "\\theta = 1.0"
  |>,
  <|
    "channel"    -> "BFSandwich",
    "sweepParam" -> "theta",
    "sweepVal"   -> 1.0,
    "fixedParams" -> <|"p" -> 0.3|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{BF\\,Sandwich}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "p = 0.3"
  |>,
  <|
    "channel"    -> "BFSandwich",
    "sweepParam" -> "theta",
    "sweepVal"   -> 2.0,
    "fixedParams" -> <|"p" -> 0.3|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{BF\\,Sandwich}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "p = 0.3"
  |>,

  (* ===== 4. RAD ===== *)
  <|
    "channel"    -> "RAD",
    "sweepParam" -> "gam",
    "sweepVal"   -> 0.5,
    "fixedParams" -> <|"th" -> 0.8, "ph" -> 1.2|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{RAD}",
    "sweepTexLabel"  -> "\\gamma",
    "fixedTexLabel"  -> "\\theta = 0.8,\\;\\phi = 1.2"
  |>,
  <|
    "channel"    -> "RAD",
    "sweepParam" -> "gam",
    "sweepVal"   -> 0.8,
    "fixedParams" -> <|"th" -> 0.8, "ph" -> 1.2|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{RAD}",
    "sweepTexLabel"  -> "\\gamma",
    "fixedTexLabel"  -> "\\theta = 0.8,\\;\\phi = 1.2"
  |>,
  <|
    "channel"    -> "RAD",
    "sweepParam" -> "th",
    "sweepVal"   -> 0.8,
    "fixedParams" -> <|"gam" -> 0.5, "ph" -> 1.2|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{RAD}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "\\gamma = 0.5,\\;\\phi = 1.2"
  |>,
  <|
    "channel"    -> "RAD",
    "sweepParam" -> "th",
    "sweepVal"   -> 1.5,
    "fixedParams" -> <|"gam" -> 0.5, "ph" -> 1.2|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{RAD}",
    "sweepTexLabel"  -> "\\theta",
    "fixedTexLabel"  -> "\\gamma = 0.5,\\;\\phi = 1.2"
  |>,

  (* ===== 5. AsymLeak ===== *)
  <|
    "channel"    -> "AsymLeak",
    "sweepParam" -> "gam",
    "sweepVal"   -> 0.3,
    "fixedParams" -> <|"del" -> 0.15, "phi" -> 0.70|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{AsymLeak}",
    "sweepTexLabel"  -> "\\gamma",
    "fixedTexLabel"  -> "\\delta = 0.15,\\;\\phi = 0.70"
  |>,
  <|
    "channel"    -> "AsymLeak",
    "sweepParam" -> "gam",
    "sweepVal"   -> 0.5,
    "fixedParams" -> <|"del" -> 0.15, "phi" -> 0.70|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{AsymLeak}",
    "sweepTexLabel"  -> "\\gamma",
    "fixedTexLabel"  -> "\\delta = 0.15,\\;\\phi = 0.70"
  |>,

  (* ===== 6. SU2AD ===== *)
  <|
    "channel"    -> "SU2AD",
    "sweepParam" -> "ga",
    "sweepVal"   -> 0.3,
    "fixedParams" -> <|"om1" -> 0.5, "om2" -> 0.3, "om3" -> 0.4|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{SU(2)\\!+\\!AD}",
    "sweepTexLabel"  -> "g_a",
    "fixedTexLabel"  -> "\\omega = (0.5, 0.3, 0.4)"
  |>,
  <|
    "channel"    -> "SU2AD",
    "sweepParam" -> "ga",
    "sweepVal"   -> 0.5,
    "fixedParams" -> <|"om1" -> 0.5, "om2" -> 0.3, "om3" -> 0.4|>,
    "Ns"         -> {1, 2, 3},
    "channelTexLabel" -> "\\mathrm{SU(2)\\!+\\!AD}",
    "sweepTexLabel"  -> "g_a",
    "fixedTexLabel"  -> "\\omega = (0.5, 0.3, 0.4)"
  |>

};


(* =========================================================================== *)
(* S11  Parameter value -> ComputeBound/ComputeTCR arguments (per channel)     *)
(* =========================================================================== *)

(* Build the paramVals Association that ChannelComputeWdW expects,
   from the user request fields *)
RequestToComputeArgs[req_Association] :=
  Module[{ch, sv, fp, result},
    ch = req["channel"];
    sv = req["sweepVal"];
    fp = req["fixedParams"];
    result = fp;

    Switch[ch,

      "unitary",
        Module[{Bv, thv, Tval, phi},
          Tval = 1.0;
          phi  = N[Pi]/4;  (* \:4e0e V5 \:7684 $phiFixed = Pi/4 \:5bf9\:9f50 *)
          If[req["sweepParam"] === "B",
            Bv = sv; thv = Lookup[fp, "theta", 0.8];
            result["x1"] = Bv * Sin[thv] * Cos[phi];
            result["x2"] = Bv * Sin[thv] * Sin[phi];
            result["x3"] = Bv * Cos[thv];
            result["T"]  = Tval;
          ,
            (* theta sweep\:ff1aV5 \:672a\:626b\:63cf\:6b64\:7ef4\:5ea6\:ff0c\:5c06\:4ece\:5934\:8ba1\:7b97 *)
            Bv = Lookup[fp, "B", 0.5]; thv = sv;
            result["x1"] = Bv * Sin[thv] * Cos[phi];
            result["x2"] = Bv * Sin[thv] * Sin[phi];
            result["x3"] = Bv * Cos[thv];
            result["T"]  = Tval;
          ]
        ],

      "ZRD",
        result["tt"] = 0.0;  (* theta=0 for p-sweep *)
        result["pp"] = sv;

      "BFSandwich",
        If[req["sweepParam"] === "p",
          result["pp"] = sv;
          result["tt"] = Lookup[fp, "theta", 1.0];
        ,
          (* theta sweep *)
          result["pp"] = Lookup[fp, "p", 0.3];
          result["tt"] = sv;
        ],

      "RAD",
        If[req["sweepParam"] === "gam",
          result["gam"] = sv;
          result["th"]  = Lookup[fp, "th", 0.8];
          result["ph"]  = Lookup[fp, "ph", 1.2];
        ,
          (* th sweep *)
          result["gam"] = Lookup[fp, "gam", 0.5];
          result["th"]  = sv;
          result["ph"]  = Lookup[fp, "ph", 1.2];
        ],

      "AsymLeak",
        result["gam"] = sv;
        result["del"] = Lookup[fp, "del", 0.15];
        result["phi"] = Lookup[fp, "phi", 0.70];

      "SU2AD",
        result["ga"]  = sv;
        result["om1"] = Lookup[fp, "om1", 0.5];
        result["om2"] = Lookup[fp, "om2", 0.3];
        result["om3"] = Lookup[fp, "om3", 0.4];
    ];

    result
  ];


(* =========================================================================== *)
(* S12  Fill missing data at a single point                                     *)
(* =========================================================================== *)

FillMissingPoint[chName_String, n_Integer, strategy_String,
  sweepParam_String, sweepVal_?NumericQ, fixedParams_Association,
  bound_String] :=

  Module[{existing, key, args, val},
    (* Guard: skip if this bound is not defined for this N value.
       e.g. DPS2 is N=1 only, TCR is N=1,2 only.
       Attempting them at higher N causes "Optimization Failed!" in the library. *)
    If[!MemberQ[GetBounds[n], bound],
      Return[Missing["BoundNotApplicable"]]
    ];

    (* Check if data already exists *)
    existing = GetYAtX[chName, n, strategy, sweepParam, sweepVal,
      fixedParams, bound];
    If[!MissingQ[existing], Return[existing]];

    Print[Style["  [Fill] " <> chName <> " N=" <> ToString[n] <>
      " " <> strategy <> " " <> bound <> " @ " <>
      sweepParam <> "=" <> ToString[NumberForm[sweepVal, {4, 2}]] <>
      "  computing...", Darker[Cyan]]];

    (* Build compute arguments *)
    args = RequestToComputeArgs[<|
      "channel"      -> chName,
      "sweepParam"   -> sweepParam,
      "sweepVal"     -> sweepVal,
      "fixedParams"  -> fixedParams
    |>];

    val = If[bound === "TCR",
      ComputeTCR[chName, args, n, strategy],
      ComputeBound[chName, args, n, strategy, bound]
    ];

    (* Save to barchart store if valid \[LongDash] immediate save after each point *)
    If[!MissingQ[val] && NumericQ[val],
      key = BuildBarchartKey[chName, n, strategy, sweepParam, sweepVal,
        fixedParams, bound];
      $barchartStore[key] = val;
      SaveBarchartData[];
      Print[Style["    -> " <> ToString[NumberForm[val, {8, 6}]],
        Darker[Green]]]
    ];

    val
  ];


(* =========================================================================== *)
(* S13  Bar chart for a single request (single channel, single point)           *)
(* =========================================================================== *)

(* =========================================================================== *)
(* S13  Bar chart for a single request, split by N                             *)
(* =========================================================================== *)
(* Returns an Association: "N1" -> chart1, "N2" -> chart2, ...              *)
(* Each N gets its own bar chart (strategies for that N only).               *)

MakeRequestBarChart[req_Association] :=

  Module[{chName, nVals, svStr, resultAssoc},

    chName = req["channel"];
    nVals  = req["Ns"];
    svStr  = ToString[NumberForm[req["sweepVal"], {4, 2}]];

    resultAssoc = <||>;

    (* Loop over each N separately — one chart per N *)
    Do[
      Module[{nVal, stratsN, bndsN, nB, nPairsN, totalSN,
          valuesN, barDataN, barStylesN, allLabelsN,
          b, si, allYValsN, titleStrN, chartN, legendN, finalN},

        nVal   = nVals[[ni]];
        stratsN = GetStrategies[nVal];
        bndsN   = GetBounds[nVal];
        nB      = Length[bndsN];

        (* {strategy} pairs for this N *)
        nPairsN  = Table[{nVal, stratsN[[si]]}, {si, Length[stratsN]}];
        totalSN  = Length[nPairsN];

        (* Build values: valuesN[[b, si]] — READ ONLY *)
        valuesN = Table[
          GetYAtX[chName, nVal, nPairsN[[si, 2]],
            req["sweepParam"], req["sweepVal"],
            req["fixedParams"], bndsN[[b]]],
          {b, nB}, {si, totalSN}
        ];

        (* Collect non-Missing values for this N *)
        allYValsN = Select[Flatten[valuesN], NumericQ];

        If[Length[allYValsN] === 0,
          Print[Style["  [BarChart] No valid data for " <> chName <>
            " N=" <> ToString[nVal] <> " — skipping.", Orange]];
          Continue[]
        ];

        (* Build bar data for this N *)
        barDataN = Table[
          Table[
            Module[{yv}, yv = valuesN[[b, si]];
              If[MissingQ[yv], Missing[], yv]],
            {si, totalSN}],
          {b, nB}
        ];

        (* Styles for this N's strategies *)
        barStylesN = Table[BarStyle[nPairsN[[si, 2]]], {si, totalSN}];

        (* X-axis labels: bound names *)
        allLabelsN = Table[
          SafeTeX["\mathrm{" <> bndsN[[b]] <> "}"],
          {b, nB}
        ];

        (* Title for this N *)
        titleStrN = req["channelTexLabel"] <> "  |  " <>
          req["sweepTexLabel"] <> " = " <> svStr;
        If[StringLength[req["fixedTexLabel"]] > 0,
          titleStrN = titleStrN <> ",  " <> req["fixedTexLabel"]
        ];
        titleStrN = titleStrN <> "  |  \mathbf{N = " <> ToString[nVal] <> "}";

        chartN = BarChart[
          barDataN,
          ChartStyle -> barStylesN,
          ChartLayout -> "Grouped",
          Frame -> True,
          FrameStyle -> Directive[Black, Thin],
          FrameLabel -> {
            {SafeTeX["\mathrm{MSE\ (weighted)}"], None},
            {SafeTeX["\mathrm{Bound}"],
             Style[titleStrN, 10, GrayLevel[0.45]]}
          },
          GridLines -> {None, Automatic},
          GridLinesStyle -> Directive[GrayLevel[0.85], Thin],
          PlotRange -> {All, {0, Max[allYValsN] * 1.15}},
          ImageSize -> {If[totalSN > 3, 900, 650], 400},
          Background -> White,
          BarSpacing -> {0, 0.4},
          AspectRatio -> Automatic,
          ChartLabels -> allLabelsN
        ];

        (* Legend: Strategy names for this N *)
        legendN = SwatchLegend[
          barStylesN,
          Table[
            SafeTeX[StrategyTexLabel[nPairsN[[si, 2]]]],
            {si, totalSN}
          ],
          LegendMarkerSize -> 12,
          LegendFunction -> (Framed[#, RoundingRadius -> 3,
            FrameStyle -> Directive[GrayLevel[0.7], Thin],
            Background -> White] &),
          LegendLayout -> "Column"
        ];

        finalN = Legended[chartN, Placed[legendN, {Right, Center}]];
        resultAssoc["N" <> ToString[nVal]] = finalN;
      ],
      {ni, Length[nVals]}
    ];

    (* Return association; caller will save each chart separately *)
    resultAssoc
  ];


(* ########################################################################## *)
(*                                                                          *)
(*   Part A  --  LOAD ALL CHANNEL DATA                                       *)
(*                                                                          *)
(* ########################################################################## *)

Print[Style["\n====== Part A: Load All Channel Data ======",
  Bold, Larger, Darker[Blue]]];

(* Load barchart computed data (if exists) *)
LoadBarchartData[];

(* Load scan data for each channel used in $userRequests *)
$channelsUsed = DeleteDuplicates[
  Select[$userRequests, _AssociationQ][[All, "channel"]]
];

Do[
  LoadChannelData[ch],
  {ch, $channelsUsed}
];

Print[Style["\nPart A complete.  Channels loaded: " <>
  StringRiffle[$channelsUsed, ", "], Bold, Darker[Green]]];


(* ########################################################################## *)
(*                                                                          *)
(*   Part B  --  FILL MISSING DATA + SAVE                                    *)
(*                                                                          *)
(* ########################################################################## *)

Print[Style["\n====== Part B: Fill Missing Data ======",
  Bold, Larger, Darker[Blue]]];

$nPointsToFill = Length[Select[$userRequests, _AssociationQ]];
$filledCount = 0;

Do[
  Module[{req, chName, nVals, uniqueBnds, nPairs},
    req = $userRequests[[i]];
    If[!AssociationQ[req], Continue[]];

    chName = req["channel"];
    nVals  = req["Ns"];

    Print[Style["\n  [" <> chName <> "] " <> req["sweepParam"] <> " = " <>
      ToString[NumberForm[req["sweepVal"], {4, 2}]] <> "...",
      Bold, Darker[Cyan]]];

    uniqueBnds = Union @@ (GetBounds /@ nVals);

    nPairs = Flatten[Table[
      Table[{nVals[[ni]], GetStrategies[nVals[[ni]]][[si]]},
        {si, Length[GetStrategies[nVals[[ni]]]]}],
      {ni, Length[nVals]}
    ], 1];

    Do[
      FillMissingPoint[chName, nPairs[[si, 1]], nPairs[[si, 2]],
        req["sweepParam"], req["sweepVal"], req["fixedParams"],
        uniqueBnds[[b]]],
      {b, Length[uniqueBnds]}, {si, Length[nPairs]}
    ];
  ],
  {i, Length[$userRequests]}
];

(* Save any newly computed data *)
SaveBarchartData[];

Print[Style["\nPart B complete.", Bold, Larger, Darker[Green]]];


(* ########################################################################## *)
(*                                                                          *)
(*   Part C  --  GENERATE BAR CHARTS                                         *)
(*                                                                          *)
(* ########################################################################## *)

Print[Style["\n====== Part C: Generate Bar Charts ======",
  Bold, Larger, Darker[Blue]]];

Do[
  Module[{req, chName, sv, svClean, fname, chartsAssoc, nVal, nStr, fnameN},
    req = $userRequests[[i]];
    If[!AssociationQ[req], Continue[]];

    chName = req["channel"];
    sv = req["sweepVal"];
    svClean = StringReplace[ToString[NumberForm[sv, {6, 3}]], "." -> "p"];

    fname = chName <> "_bar_" <> req["sweepParam"] <> "_" <> svClean <> ".pdf";

    Print[Style["\n[BarChart] " <> chName <> " | " <>
      req["sweepParam"] <> " = " <> ToString[NumberForm[sv, {4, 2}]] <>
      "  N=" <> StringRiffle[ToString /@ req["Ns"], "/"],
      Bold, Darker[Green]]];

    (* Now returns an Association: "N1" -> chart1, ... *)
    chartsAssoc = MakeRequestBarChart[req];

    (* Save one file per N *)
    Do[
      nVal = req["Ns"][[ni]];
      nStr = "N" <> ToString[nVal];
      If[KeyExistsQ[chartsAssoc, nStr],
        fnameN = StringReplace[fname, ".pdf" -> ("_N" <> ToString[nVal] <> ".pdf")];
        SaveBarChart[chartsAssoc[nStr], fnameN];
      ],
      {ni, Length[req["Ns"]]}
    ];
  ],
  {i, Length[$userRequests]}
];


(* ----- Done ----- *)

Print[Style["\nallchannels_barchart.wl  -- all done.",
  Bold, Larger, Darker[Green]]];
Print[Style["Bar chart figures:  " <> $barchartFigDir,
  GrayLevel[0.45]]];
Print[Style["Barchart data:      " <> FileNameJoin[{$barchartDataDir, $barchartDataFile}],
  GrayLevel[0.45]]];


(* ########################################################################## *)
(*                                                                          *)
(*   PlotOnly  --  Load data + generate charts (NO computation)             *)
(*                                                                          *)
(* ########################################################################## *)

(* Re-load all data from disk and regenerate all bar charts without running
   any SDP computation.  Useful after manually editing data or when you
   only want to re-draw charts from existing data.                     *)

PlotOnly[] :=
  Module[{i, req, chName, sv, svClean, fname},

    Print[Style["\n====== PlotOnly: Load + Plot (no computation) ======",
      Bold, Larger, Darker[Blue]]];

    (* Re-load all data *)
    LoadBarchartData[];
    $channelsUsed = DeleteDuplicates[
      Select[$userRequests, _AssociationQ][[All, "channel"]]
    ];
    Do[
      LoadChannelData[ch],
      {ch, $channelsUsed}
    ];

    Print[Style["  Total barchart entries: " <>
      ToString[Length[$barchartStore]], Darker[Green]]];

    (* Generate bar charts (same loop as Part C, read-only) *)
    Do[
      Module[{req, chName, sv, svClean, fname, chartsAssoc, nVal, nStr, fnameN},
        req = $userRequests[[i]];
        If[!AssociationQ[req], Continue[]];

        chName = req["channel"];
        sv = req["sweepVal"];
        svClean = StringReplace[ToString[NumberForm[sv, {6, 3}]], "." -> "p"];
        fname = chName <> "_bar_" <> req["sweepParam"] <> "_" <> svClean <> ".pdf";

        Print[Style["\n[BarChart] " <> chName <> " | " <>
          req["sweepParam"] <> " = " <> ToString[NumberForm[sv, {4, 2}]] <>
          "  N=" <> StringRiffle[ToString /@ req["Ns"], "/"],
          Bold, Darker[Green]]];

        (* Now returns an Association: "N1" -> chart1, ... *)
        chartsAssoc = MakeRequestBarChart[req];

        (* Save one file per N *)
        Do[
          nVal = req["Ns"][[ni]];
          nStr = "N" <> ToString[nVal];
          If[KeyExistsQ[chartsAssoc, nStr],
            fnameN = StringReplace[fname, ".pdf" -> ("_N" <> ToString[nVal] <> ".pdf")];
            SaveBarChart[chartsAssoc[nStr], fnameN];
          ],
          {ni, Length[req["Ns"]]}
        ];
      ],
      {i, Length[$userRequests]}
    ];

    Print[Style["\nPlotOnly complete \[LongDash] no computation was performed.",
      Bold, Larger, Darker[Green]]];
    Print[Style["Bar chart figures: " <> $barchartFigDir, GrayLevel[0.45]]];
  ];


PlotOnly[]



