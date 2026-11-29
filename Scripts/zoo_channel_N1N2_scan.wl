(* ::Package:: *)

(* =========================================================================== *)
(*  zoo_channel_N1N2_scan.wl                                                   *)
(*                                                                             *)
(*  Purpose: quick screening of a zoo of channels for N=1,2.                   *)
(*  Bounds: SLD / NH / Holevo.                                                  *)
(*  Strategies:                                                                 *)
(*    N=1: all strategies equivalent -> compute Para only.                      *)
(*    N=2: ICO = Sup = QCQC -> compute Para / FO / ICO only.                   *)
(*                                                                             *)
(*  The script intentionally calls the existing Kraus -> {W,dW} function:       *)
(*      kraustToWdW[Ks, paramRules]                                             *)
(*  and constructs paramRules in exactly ch["Params"] order.                   *)
(*                                                                             *)
(*  Main outputs:                                                               *)
(*    - figures_zoo_N1N2/*.pdf                                                  *)
(*    - scan_data_zoo_N1N2/zoo_N1N2_data.wl                                     *)
(*    - scan_data_zoo_N1N2/zoo_N1N2_curve_summary.csv                           *)
(*    - scan_data_zoo_N1N2/zoo_N1N2_screening_summary.csv                       *)
(*    - scan_data_zoo_N1N2/zoo_N1N2_norm_check.csv                              *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0. Load package / MaTeX                                                     *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<< MaTeX`,
      Print[Style["[Zoo Scan] MaTeX not available; using fallback labels.",
        Orange, Bold]]
    ]
  ]
];

If[!ValueQ[$packageRoot],
  $packageRoot = "D:\\BaiduSyncdisk\\mathematica\\" <>
    StringJoin[FromCharacterCode /@ {22810, 21442, 31934, 23494, 27979, 37327, 37325, 26500}]
];

If[Length[DownValues[fc]] === 0 ||
   Length[DownValues[SymmetricMetrologyUnifiedModule]] === 0,
  If[FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
    Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
    Print[Style[
      "ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
      Red, Bold]];
    Abort[]
  ]
];

Print[Style["[Zoo Scan] Package loaded / available.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1. Existing Kraus -> W,dW helper                                            *)
(* =========================================================================== *)

If[Length[DownValues[kraustToWdW]] === 0,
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
  Print[Style["[Zoo Scan] kraustToWdW was not found; fallback definition installed.",
    Orange]],
  Print[Style["[Zoo Scan] Using existing kraustToWdW[Ks, paramRules].",
    Darker[Green]]]
];


(* =========================================================================== *)
(* S2. Global settings                                                          *)
(* =========================================================================== *)

If[!ValueQ[$zooAutoRun],        $zooAutoRun = True];
If[!ValueQ[$zooMaxGridPoints],  $zooMaxGridPoints = 6];  (* quick screening: sparse curves *)
If[!ValueQ[$zooChannelNameFilter], $zooChannelNameFilter = All];  (* All or list of name substrings *)
If[!ValueQ[$timeoutBound],      $timeoutBound = 1200];
If[!ValueQ[$zooNormTolerance],  $zooNormTolerance = 10^-8];
If[!ValueQ[$zooKeepBadChannels], $zooKeepBadChannels = False];

$zooBounds = {"SLD", "NH", "Holevo"};
$zooStrategiesByN = <|
  1 -> {"Para"},
  2 -> {"Para", "FO", "ICO"}
|>;

StrategyDisplay["Para"] := "Para";
StrategyDisplay["FO"]   := "FO";
StrategyDisplay["ICO"]  := "ICO (= Sup = QCQC)";
StrategyDisplay[s_String] := s;

BoundDisplay["SLD"] := "SLD";
BoundDisplay["NH"] := "NH";
BoundDisplay["Holevo"] := "Holevo";
BoundDisplay[s_String] := s;

SafeTeX[tex_String] := Quiet @ Check[
  MaTeX[tex, "DisplayStyle" -> True, FontSize -> 14],
  Style[StringReplace[tex, {"\\mathrm{" -> "", "}" -> "", "\\," -> " ", "\\" -> ""}],
    13, FontFamily -> "Times"]
];
SafeTeX[expr_] := Quiet @ Check[MaTeX[TeXForm[expr], "DisplayStyle" -> True, FontSize -> 14],
  Style[ToString[expr], 13]];

$zooColorTable = <|
  "SLD"    -> RGBColor[0.12, 0.47, 0.71],
  "NH"     -> RGBColor[0.84, 0.15, 0.16],
  "Holevo" -> RGBColor[0.17, 0.63, 0.17],
  "Para"   -> RGBColor[0.12, 0.47, 0.71],
  "FO"     -> RGBColor[0.89, 0.47, 0.16],
  "ICO"    -> RGBColor[0.84, 0.15, 0.16]
|>;

$zooDashTable = <|
  "SLD"    -> Solid,
  "NH"     -> Dashed,
  "Holevo" -> DotDashed,
  "Para"   -> Solid,
  "FO"     -> Dashed,
  "ICO"    -> Dotted
|>;

LineStyle[key_String] := Directive[
  Lookup[$zooColorTable, key, Black], Thick, Lookup[$zooDashTable, key, Solid]
];

CompositeLineStyle[i_Integer] := Directive[
  ColorData[97][i], Thick,
  {Solid, Dashed, DotDashed, Dotted, Dashing[{0.02, 0.01}], Dashing[{0.04, 0.015}]}[[
    1 + Mod[i - 1, 6]
  ]]
];


(* =========================================================================== *)
(* S3. Output directories / data store                                          *)
(* =========================================================================== *)

$zooFigDir  = FileNameJoin[{$packageRoot, "figures_zoo_N1N2"}];
$zooDataDir = FileNameJoin[{$packageRoot, "scan_data_zoo_N1N2"}];
If[!DirectoryQ[$zooFigDir],  CreateDirectory[$zooFigDir]];
If[!DirectoryQ[$zooDataDir], CreateDirectory[$zooDataDir]];

$zooDataFile = "zoo_N1N2_data.wl";
$zooDataStore = <||>;
$zooNormStore = <||>;
$zooWdWCache = <||>;

SaveZooData[] := Module[{path},
  path = FileNameJoin[{$zooDataDir, $zooDataFile}];
  Export[path, <|"Curves" -> $zooDataStore, "Norm" -> $zooNormStore|>, "WL"];
  Print[Style["  [Data] Saved: " <> path, GrayLevel[0.4]]]
];

LoadZooData[] := Module[{path, loaded},
  path = FileNameJoin[{$zooDataDir, $zooDataFile}];
  If[!FileExistsQ[path],
    Print[Style["  [Data] No existing data file; start fresh.", GrayLevel[0.5]]];
    Return[$Failed]
  ];
  loaded = Quiet @ Check[Import[path, "WL"], $Failed];
  Which[
    AssociationQ[loaded] && KeyExistsQ[loaded, "Curves"],
      $zooDataStore = loaded["Curves"];
      $zooNormStore = Lookup[loaded, "Norm", <||>];
      Print[Style["  [Data] Loaded " <> ToString[Length[$zooDataStore]] <>
        " curve(s).", Darker[Green]]];
      loaded,
    AssociationQ[loaded],
      $zooDataStore = loaded;
      Print[Style["  [Data] Loaded old-format Association.", Darker[Green]]];
      loaded,
    True,
      Print[Style["  [Data] Failed to load existing data.", Orange]];
      $Failed
  ]
];

StoreCurve[key_String, curve_List] := (
  $zooDataStore[key] = curve;
  SaveZooData[];
  curve
);

SaveFigure[plot_, filename_String] := Module[{path, h},
  h = Head[plot];
  If[MemberQ[{Graphics, Graphics3D, Legended}, h],
    path = FileNameJoin[{$zooFigDir, filename}];
    Export[path, plot, ImageResolution -> 150];
    Print[Style["  [Fig]  Saved: " <> path, GrayLevel[0.35]]],
    Print[Style["  [Fig]  WARNING: object not saved; Head=" <> ToString[h], Orange]]
  ]
];


(* =========================================================================== *)
(* S4. String / key helpers                                                     *)
(* =========================================================================== *)

ClearAll[SafeKey, ChannelKey, CurveKey, PlotFileKey];
SafeKey[x_] := Module[{s = ToString[x, InputForm]},
  StringTrim[StringReplace[s, Except[LetterCharacter | DigitCharacter].. -> "_"]]
];

ChannelKey[ch_Association] := SafeKey[ch["Name"]];
CurveKey[ch_Association, qn_Integer, strategy_String, bound_String] :=
  StringRiffle[{ChannelKey[ch], "N" <> ToString[qn], strategy, bound}, "__"];
PlotFileKey[ch_Association, suffix_String] := ChannelKey[ch] <> "__" <> suffix <> ".pdf";


(* =========================================================================== *)
(* S5. Channel zoo                                                              *)
(* =========================================================================== *)

ClearAll[BuildRawZoo];
BuildRawZoo[] := Module[{twoParam, oneSpecs, oneParam, su2U, su2KrausAD,
    su2KrausDP, threeParam, extraChannels},

  twoParam = {
    <|
      "Group" -> "2-param (d=2)",
      "Name" -> "GAD(omega,gamma)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], gg},
      "EvalRules" -> {\[Omega] -> 0.5, gg -> 0.3},
      "ScanParam" -> gg, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> {
        Cos[Pi/4] {{1, 0}, {0, Sqrt[1 - gg]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Cos[Pi/4] {{0, Sqrt[gg]}, {0, 0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Sin[Pi/4] {{Sqrt[1 - gg], 0}, {0, 1}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Sin[Pi/4] {{0, 0}, {Sqrt[gg], 0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2]
      }|>,

    <|
      "Group" -> "2-param (d=2)",
      "Name" -> "VerticalDephase(omega,p)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pp},
      "EvalRules" -> {\[Omega] -> 0.1, pp -> 0.3},
      "ScanParam" -> pp, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> {
        Sqrt[pp] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Sqrt[1 - pp] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]
      }|>,

    <|
      "Group" -> "2-param (d=2)",
      "Name" -> "AD+PhaseFlip(omega,pa)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pa},
      "EvalRules" -> {\[Omega] -> 0.5, pa -> 0.3},
      "ScanParam" -> pa, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> Module[{Uom = MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, {
        Sqrt[0.8] {{1, 0}, {0, Sqrt[1 - pa]}} . Uom,
        Sqrt[0.8] {{0, Sqrt[pa]}, {0, 0}} . Uom,
        Sqrt[0.2] {{1, 0}, {0, -Sqrt[1 - pa]}} . Uom,
        Sqrt[0.2] {{0, -Sqrt[pa]}, {0, 0}} . Uom
      }]|>,

    <|
      "Group" -> "2-param (d=2)",
      "Name" -> "BF-Sandwich(theta,p)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Theta], pp},
      "EvalRules" -> {\[Theta] -> 0.5, pp -> 0.25},
      "ScanParam" -> pp, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> Module[{bf0, bf1, Uth},
        bf0 = Sqrt[1 - pp] IdentityMatrix[2];
        bf1 = Sqrt[pp] PauliMatrix[1];
        Uth = MatrixExp[-I \[Theta] PauliMatrix[3]/2];
        {bf0 . Uth . bf0, bf0 . Uth . bf1, bf1 . Uth . bf0, bf1 . Uth . bf1}
      ]|>,

    <|
      "Group" -> "2-param (d=2)",
      "Name" -> "PhaseCtrl-AD(omega,p1)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], p1},
      "EvalRules" -> {\[Omega] -> 0.5, p1 -> 0.3},
      "ScanParam" -> p1, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> Module[{Uom = MatrixExp[-I \[Omega] PauliMatrix[2]/2]}, {
        Sqrt[0.75] {{1, 0}, {0, Sqrt[1 - p1]}} . Uom,
        Sqrt[0.75] {{0, Sqrt[p1]}, {0, 0}} . Uom,
        Sqrt[0.25] {{1, 0}, {0, -Sqrt[1 - p1]}} . Uom,
        Sqrt[0.25] {{0, -Sqrt[p1]}, {0, 0}} . Uom
      }]|>
  };

  oneSpecs = {
    {"[A1] Z-rot omega", {MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, 0.5},
    {"[A2] Z-rot+AD", {{{1, 0}, {0, Sqrt[0.75]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      {{0, Sqrt[0.25]}, {0, 0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, 0.5},
    {"[A4] Y-rot+Dephase", {Sqrt[0.8] MatrixExp[-I \[Omega] PauliMatrix[2]/2],
      Sqrt[0.2] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[2]/2]}, 0.3},
    {"[A5] Y-rot pure", {MatrixExp[-I \[Omega] PauliMatrix[2]/2]}, 0.3},
    {"[A6] Z-rot+Depol", {Sqrt[0.85] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.05] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.05] PauliMatrix[2] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.05] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, 0.5},
    {"[A7] X-rot+AD", {{{1, 0}, {0, Sqrt[0.7]}} . MatrixExp[-I \[Omega] PauliMatrix[1]/2],
      {{0, Sqrt[0.3]}, {0, 0}} . MatrixExp[-I \[Omega] PauliMatrix[1]/2]}, 0.4},
    {"[A8] X-rot pure", {MatrixExp[-I \[Omega] PauliMatrix[1]/2]}, 0.4},
    {"[A9] Z-rot+Depol2", {Sqrt[0.70] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.10] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.10] PauliMatrix[2] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
      Sqrt[0.10] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, 0.5},
    {"[A10] Skew-rot", {MatrixExp[-I \[Omega] (0.6 PauliMatrix[1] + 0.8 PauliMatrix[3])/2]}, 0.6}
  };

  oneParam = Table[
    <|
      "Group" -> "1-param (d=2)",
      "Name" -> spec[[1]],
      "dDim" -> 2, "tParams" -> 1,
      "G0" -> {{1}},
      "Params" -> {\[Omega]},
      "EvalRules" -> {\[Omega] -> spec[[3]]},
      "ScanParam" -> \[Omega], "ScanRange" -> {0.05, 1.5, 10},
      "Kraus" -> spec[[2]]
    |>,
    {spec, oneSpecs}
  ];

  su2U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
  su2KrausAD[ga_] := {
    {{1, 0}, {0, Sqrt[1 - ga]}} . su2U,
    {{0, Sqrt[ga]}, {0, 0}} . su2U
  };
  su2KrausDP[p_] := {
    Sqrt[1 - p] su2U,
    Sqrt[p/3] PauliMatrix[1] . su2U,
    Sqrt[p/3] PauliMatrix[2] . su2U,
    Sqrt[p/3] PauliMatrix[3] . su2U
  };

  threeParam = Join[
    Table[
      <|
        "Group" -> "3-param SU(2) (d=2)",
        "Name" -> spec[[1]],
        "dDim" -> 2, "tParams" -> 3,
        "G0" -> IdentityMatrix[3],
        "Params" -> {om1, om2, om3},
        "EvalRules" -> Thread[{om1, om2, om3} -> spec[[3]]],
        "ScanParam" -> om1, "ScanRange" -> {0.05, 1.5, 10},
        "Kraus" -> If[ListQ[spec[[2]]], spec[[2]], {spec[[2]]}]
      |>,
      {spec, {
        {"[B1] SU(2) pure (0.5,0.3,0.4)", su2U, {0.5, 0.3, 0.4}},
        {"[B2] SU(2) pure (0.2,0.6,0.1)", su2U, {0.2, 0.6, 0.1}},
        {"[B3] SU(2)+AD(0.20)", su2KrausAD[0.20], {0.5, 0.3, 0.4}},
        {"[B4] SU(2)+AD(0.40)", su2KrausAD[0.40], {0.5, 0.3, 0.4}},
        {"[B5] SU(2)+Depol(0.10)", su2KrausDP[0.10], {0.5, 0.3, 0.4}},
        {"[B6] SU(2)+Depol(0.25)", su2KrausDP[0.25], {0.5, 0.3, 0.4}}
      }}
    ],
    {
      <|
        "Group" -> "3-param (d=2)",
        "Name" -> "AsymLeak(gam,del,phi)",
        "dDim" -> 2, "tParams" -> 3,
        "G0" -> IdentityMatrix[3],
        "Params" -> {gam, del, phi},
        "EvalRules" -> {gam -> 0.20, del -> 0.15, phi -> 0.70},
        "ScanParam" -> gam, "ScanRange" -> {0.05, 0.95, 6},
        "Kraus" -> Module[{Uphi3U, K03U, K13U, K23U},
          Uphi3U = {{Exp[-I phi/2], 0}, {0, Exp[I phi/2]}};
          K03U = {{Sqrt[1 - del], 0}, {0, Sqrt[1 - gam]}} . Uphi3U;
          K13U = {{0, Sqrt[gam]}, {0, 0}} . Uphi3U;
          K23U = {{Sqrt[del], 0}, {0, 0}} . Uphi3U;
          {K03U, K13U, K23U}
        ]
      |>
    }
  ];

  extraChannels = {
    <|
      "Group" -> "1-param extra (d=2)",
      "Name" -> "RAD2(th=1.10,ph=0.40)",
      "dDim" -> 2, "tParams" -> 1,
      "G0" -> {{1}},
      "Params" -> {\[Gamma]},
      "EvalRules" -> {\[Gamma] -> 0.25},
      "ScanParam" -> \[Gamma], "ScanRange" -> {0.05, 0.95, 9},
      "Kraus" -> Module[{V, K0D, K1D, thR = 1.10, phR = 0.40},
        V = {{Cos[thR/2], -Exp[-I phR] Sin[thR/2]},
             {Exp[I phR] Sin[thR/2], Cos[thR/2]}};
        K0D = V . {{1, 0}, {0, Sqrt[1 - \[Gamma]]}} . ConjugateTranspose[V];
        K1D = V . {{0, Sqrt[\[Gamma]]}, {0, 0}} . ConjugateTranspose[V];
        {K0D, K1D}
      ]
    |>,

    <|
      "Group" -> "1-param extra (d=2)",
      "Name" -> "DepolStrength(gamma)",
      "dDim" -> 2, "tParams" -> 1,
      "G0" -> {{1}},
      "Params" -> {\[Gamma]},
      "EvalRules" -> {\[Gamma] -> 0.20},
      "ScanParam" -> \[Gamma], "ScanRange" -> {0.02, 0.90, 9},
      "Kraus" -> {
        Sqrt[1 - \[Gamma]] IdentityMatrix[2],
        Sqrt[\[Gamma]/3] PauliMatrix[1],
        Sqrt[\[Gamma]/3] PauliMatrix[2],
        Sqrt[\[Gamma]/3] PauliMatrix[3]
      }
    |>,

    <|
      "Group" -> "2-param extra (d=2)",
      "Name" -> "BiasedPauliZrot(omega,p)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pp},
      "EvalRules" -> {\[Omega] -> 0.45, pp -> 0.25},
      "ScanParam" -> pp, "ScanRange" -> {0.03, 0.75, 8},
      "Kraus" -> Module[{U = MatrixExp[-I \[Omega] PauliMatrix[3]/2]}, {
        Sqrt[1 - pp] U,
        Sqrt[0.60 pp] PauliMatrix[1] . U,
        Sqrt[0.30 pp] PauliMatrix[2] . U,
        Sqrt[0.10 pp] PauliMatrix[3] . U
      }]
    |>,

    <|
      "Group" -> "2-param extra (d=2)",
      "Name" -> "TiltedDephase(omega,p;alpha=0.37)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pp},
      "EvalRules" -> {\[Omega] -> 0.45, pp -> 0.20},
      "ScanParam" -> pp, "ScanRange" -> {0.03, 0.90, 8},
      "Kraus" -> Module[{U, V, Zt, aa = 0.37},
        U = MatrixExp[-I \[Omega] PauliMatrix[3]/2];
        V = MatrixExp[-I aa PauliMatrix[2]/2];
        Zt = V . PauliMatrix[3] . ConjugateTranspose[V];
        {Sqrt[1 - pp] U, Sqrt[pp] Zt . U}
      ]
    |>,

    <|
      "Group" -> "2-param extra (d=2)",
      "Name" -> "RandomUnitaryZX(omega,p)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pp},
      "EvalRules" -> {\[Omega] -> 0.40, pp -> 0.25},
      "ScanParam" -> pp, "ScanRange" -> {0.03, 0.90, 8},
      "Kraus" -> {
        Sqrt[1 - pp] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Sqrt[pp] MatrixExp[-I \[Omega] PauliMatrix[1]/2]
      }
    |>
  };

  Join[twoParam, oneParam, {
    <|
      "Group" -> "1-param (d=2)",
      "Name" -> "RAD(th=0.80,ph=1.20)",
      "dDim" -> 2, "tParams" -> 1,
      "G0" -> {{1}},
      "Params" -> {\[Gamma]},
      "EvalRules" -> {\[Gamma] -> 0.25},
      "ScanParam" -> \[Gamma], "ScanRange" -> {0.05, 0.95, 10},
      "Kraus" -> Module[{V, K0D, K1D, thR = 0.80, phR = 1.20},
        V = {{Cos[thR/2], -Exp[-I phR] Sin[thR/2]},
             {Exp[I phR] Sin[thR/2], Cos[thR/2]}};
        K0D = V . {{1, 0}, {0, Sqrt[1 - \[Gamma]]}} . ConjugateTranspose[V];
        K1D = V . {{0, Sqrt[\[Gamma]]}, {0, 0}} . ConjugateTranspose[V];
        {K0D, K1D}
      ]
    |>
  }, threeParam, extraChannels]
];

$rawZoo = BuildRawZoo[];


(* =========================================================================== *)
(* S6. Parameter grid / normalization                                           *)
(* =========================================================================== *)

ClearAll[DenseGridFromRange, SparseGrid, ScanGrid, ParamRulesAt, G0At];

DenseGridFromRange[{a_?NumericQ, b_?NumericQ, n_Integer}] :=
  If[n <= 1, {N[a]}, Table[N[a + (b - a) (i - 1)/(n - 1)], {i, n}]];

SparseGrid[list_List, max_Integer] := Module[{n = Length[list], idx},
  If[n <= max, list,
    idx = DeleteDuplicates[Round[1 + (n - 1) Range[0, max - 1]/(max - 1)]];
    list[[idx]]
  ]
];

ScanGrid[ch_Association] := SparseGrid[DenseGridFromRange[ch["ScanRange"]], $zooMaxGridPoints];

ParamRulesAt[ch_Association, x_?NumericQ] := Module[
  {assoc = Association[ch["EvalRules"]], params = ch["Params"], sp = ch["ScanParam"]},
  Thread[params -> Table[If[params[[k]] === sp, x, Lookup[assoc, params[[k]], params[[k]]]],
    {k, Length[params]}]]
];

G0At[ch_Association, x_?NumericQ] := (ch["G0"] /. ParamRulesAt[ch, x]) // N;

ClearAll[KrausCompletenessDeviation, CheckChannelNormalization];
KrausCompletenessDeviation[ch_Association, x_?NumericQ] := Module[
  {rules, kval, id, dev},
  rules = ParamRulesAt[ch, x];
  kval = Quiet @ Check[(ch["Kraus"] /. rules) // N, $Failed];
  If[kval === $Failed || !ListQ[kval], Return[Infinity]];
  id = IdentityMatrix[ch["dDim"]];
  dev = Quiet @ Check[
    Norm[Total[ConjugateTranspose[#] . # & /@ kval] - id, "Frobenius"],
    Infinity
  ];
  If[NumericQ[dev], dev, Infinity]
];

CheckChannelNormalization[ch_Association] := Module[{grid, rows, maxDev, ok},
  grid = ScanGrid[ch];
  rows = Table[{x, KrausCompletenessDeviation[ch, x]}, {x, grid}];
  maxDev = Max[rows[[All, 2]]];
  ok = NumericQ[maxDev] && maxDev < $zooNormTolerance;
  $zooNormStore[ChannelKey[ch]] = <|
    "Name" -> ch["Name"], "Group" -> ch["Group"], "MaxDeviation" -> maxDev,
    "OK" -> ok, "Rows" -> rows
  |>;
  <|"Name" -> ch["Name"], "Group" -> ch["Group"], "MaxDeviation" -> maxDev,
    "OK" -> ok|>
];

RunNormalizationChecks[] := Module[{rows, path},
  Print[Style["\n====== Normalization check: Sum K^dagger K = I ======", Bold, Darker[Blue]]];
  rows = Table[
    Module[{r = CheckChannelNormalization[ch]},
      Print[If[r["OK"], Style["  [OK]  ", Darker[Green]], Style["  [BAD] ", Red]],
        r["Name"], "   max dev = ", ScientificForm[r["MaxDeviation"], 3]];
      r
    ],
    {ch, $rawZoo}
  ];
  path = FileNameJoin[{$zooDataDir, "zoo_N1N2_norm_check.csv"}];
  Export[path,
    Prepend[(Values /@ rows), Keys[First[rows]]], "CSV"];
  Print[Style["  [Norm] Saved: " <> path, GrayLevel[0.4]]];
  rows
];

FilteredRawZoo[] := If[$zooChannelNameFilter === All,
  $rawZoo,
  Select[$rawZoo,
    Function[ch,
      Or @@ Table[StringContainsQ[ch["Name"], pat, IgnoreCase -> True],
        {pat, Flatten[{$zooChannelNameFilter}]}]
    ]
  ]
];

ActiveChannels[] := Select[FilteredRawZoo[],
  Function[ch,
    $zooKeepBadChannels ||
      (KeyExistsQ[$zooNormStore, ChannelKey[ch]] && TrueQ[$zooNormStore[ChannelKey[ch]]["OK"]])
  ]
];


(* =========================================================================== *)
(* S7. Bound computation                                                        *)
(* =========================================================================== *)

ClearAll[GetWdW, ComputeBoundZoo, ScanCurveZoo];

GetWdW[ch_Association, x_?NumericQ] := Module[{key, rules, val},
  key = {ChannelKey[ch], N[x, 12]};
  If[KeyExistsQ[$zooWdWCache, key], Return[$zooWdWCache[key]]];
  rules = ParamRulesAt[ch, x];
  val = Quiet @ Check[kraustToWdW[ch["Kraus"], rules], $Failed];
  If[val =!= $Failed, $zooWdWCache[key] = val];
  val
];

ComputeBoundZoo[ch_Association, x_?NumericQ, qn_Integer,
    strategy_String, bound_String] :=
  TimeConstrained[
    Module[{chData, W, dW, res, g0},
      chData = GetWdW[ch, x];
      If[chData === $Failed, Return[Missing["ChannelFailed"]]];
      {W, dW} = chData;
      g0 = G0At[ch, x];
      res = Quiet @ Check[
        SymmetricMetrologyUnifiedModule[W, dW, qn, g0,
          strategy, bound, "Verbose" -> False],
        $Failed
      ];
      If[NumericQ[res], Re[res], Missing["SDPFailed"]]
    ],
    $timeoutBound,
    Missing["Timeout"]
  ];

ScanCurveZoo[ch_Association, qn_Integer, strategy_String, bound_String] := Module[
  {key, grid, curve},
  key = CurveKey[ch, qn, strategy, bound];
  If[KeyExistsQ[$zooDataStore, key] && ListQ[$zooDataStore[key]] &&
      Length[$zooDataStore[key]] > 0,
    Print[Style["  [Skip] " <> key <> "  (" <> ToString[Length[$zooDataStore[key]]] <>
      " pts)", Darker[Green]]];
    Return[$zooDataStore[key]]
  ];
  grid = ScanGrid[ch];
  Print[Style["  [Scan] " <> ch["Name"] <> " | N=" <> ToString[qn] <>
    " | " <> StrategyDisplay[strategy] <> " | " <> bound <>
    " | points=" <> ToString[Length[grid]], Darker[Cyan]]];
  curve = Table[
    Module[{val = ComputeBoundZoo[ch, x, qn, strategy, bound]},
      If[Head[val] === Missing,
        Print[Style["    x=" <> ToString[NumberForm[x, {5, 3}]] <> " -> " <> ToString[val], Orange]];
        Nothing,
        {x, val}
      ]
    ],
    {x, grid}
  ];
  If[Length[curve] > 0, StoreCurve[key, curve], curve]
];

RunChannelScan[ch_Association] := Module[{res},
  Print[Style["\n====== Channel: " <> ch["Name"] <> "  [" <> ch["Group"] <> "] ======",
    Bold, Larger, Darker[Blue]]];
  res = Table[
    Table[
      Table[
        ScanCurveZoo[ch, qn, strategy, bound],
        {bound, $zooBounds}
      ],
      {strategy, $zooStrategiesByN[qn]}
    ],
    {qn, {1, 2}}
  ];
  res
];

RunZooScan[] := Module[{normRows, channels, scanRes},
  LoadZooData[];
  normRows = RunNormalizationChecks[];
  SaveZooData[];
  channels = ActiveChannels[];
  Print[Style["\n====== Active normalized channels: " <> ToString[Length[channels]] <>
    " / " <> ToString[Length[FilteredRawZoo[]]] <> " selected, " <> ToString[Length[$rawZoo]] <> " total ======", Bold, Darker[Blue]]];
  scanRes = Table[RunChannelScan[ch], {ch, channels}];
  scanRes
];


(* =========================================================================== *)
(* S8. Plotting                                                                 *)
(* =========================================================================== *)

ClearAll[ValidCurvePairs, MakeZooPlot, MakeZooPlotAuto, PlotBoundsForStrategy,
  PlotStrategiesForBound, PlotAllCurvesForChannel, PlotChannel];

ValidCurvePairs[keys_List, labels_List] := Select[Transpose[{keys, labels}],
  KeyExistsQ[$zooDataStore, #[[1]]] && ListQ[$zooDataStore[#[[1]]]] &&
    Length[$zooDataStore[#[[1]]]] > 0 &
];

MakeZooPlot[keys_List, labels_List, styleKeys_List, xLabel_String,
    subLabel_String, xMin_?NumericQ, xMax_?NumericQ, filename_String] := Module[
  {pairs, validKeys, validLabels, validStyleKeys, styles, curves, plot},
  pairs = Select[Table[{keys[[i]], labels[[i]], styleKeys[[i]]}, {i, Length[keys]}],
    KeyExistsQ[$zooDataStore, #[[1]]] && ListQ[$zooDataStore[#[[1]]]] &&
      Length[$zooDataStore[#[[1]]]] > 0 &
  ];
  If[Length[pairs] === 0,
    Print[Style["  [Plot] No valid data for " <> subLabel, Orange]];
    Return[$Failed]
  ];
  validKeys = pairs[[All, 1]];
  validLabels = pairs[[All, 2]];
  validStyleKeys = pairs[[All, 3]];
  curves = $zooDataStore /@ validKeys;
  styles = Table[
    If[MemberQ[Keys[$zooColorTable], validStyleKeys[[i]]],
      LineStyle[validStyleKeys[[i]]],
      CompositeLineStyle[i]
    ],
    {i, Length[validStyleKeys]}
  ];
  plot = ListLinePlot[curves,
    PlotStyle -> styles,
    PlotLegends -> Placed[LineLegend[styles, validLabels, LegendMarkerSize -> 24], Right],
    Frame -> True,
    FrameStyle -> Directive[Black, Thin],
    FrameLabel -> {{SafeTeX["\\mathrm{MSE\\ (weighted)}"], None},
      {Style[xLabel, 13], Style[subLabel, 10, GrayLevel[0.45]]}},
    GridLines -> Automatic,
    GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
    PlotRange -> {{xMin, xMax}, All},
    ImageSize -> {850, 500},
    Background -> White
  ];
  SaveFigure[plot, filename];
  plot
];

XLabelForChannel[ch_Association] := ToString[ch["ScanParam"], InputForm];

PlotBoundsForStrategy[ch_Association, qn_Integer, strategy_String] := Module[
  {keys, labels, styles, grid},
  keys = Table[CurveKey[ch, qn, strategy, bnd], {bnd, $zooBounds}];
  labels = Table["N=" <> ToString[qn] <> " | " <> StrategyDisplay[strategy] <>
    " | " <> BoundDisplay[bnd], {bnd, $zooBounds}];
  styles = $zooBounds;
  grid = ScanGrid[ch];
  MakeZooPlot[keys, labels, styles, XLabelForChannel[ch],
    ch["Name"] <> " | fixed strategy: " <> StrategyDisplay[strategy],
    Min[grid], Max[grid],
    PlotFileKey[ch, "N" <> ToString[qn] <> "__" <> strategy <> "__bounds")]
];

PlotStrategiesForBound[ch_Association, qn_Integer, bound_String] := Module[
  {strats, keys, labels, styles, grid},
  strats = $zooStrategiesByN[qn];
  keys = Table[CurveKey[ch, qn, strategy, bound], {strategy, strats}];
  labels = Table["N=" <> ToString[qn] <> " | " <> StrategyDisplay[strategy] <>
    " | " <> BoundDisplay[bound], {strategy, strats}];
  styles = strats;
  grid = ScanGrid[ch];
  MakeZooPlot[keys, labels, styles, XLabelForChannel[ch],
    ch["Name"] <> " | fixed bound: " <> BoundDisplay[bound],
    Min[grid], Max[grid],
    PlotFileKey[ch, "N" <> ToString[qn] <> "__" <> bound <> "__strategies")]
];

PlotAllCurvesForChannel[ch_Association] := Module[
  {items, keys, labels, styles, grid},
  items = Flatten[
    Table[
      Table[
        Table[{qn, strategy, bound}, {bound, $zooBounds}],
        {strategy, $zooStrategiesByN[qn]}
      ],
      {qn, {1, 2}}
    ], 2];
  keys = CurveKey[ch, #[[1]], #[[2]], #[[3]]] & /@ items;
  labels = ("N=" <> ToString[#[[1]]] <> " | " <> StrategyDisplay[#[[2]]] <>
      " | " <> BoundDisplay[#[[3]]]) & /@ items;
  styles = Table["combo" <> ToString[i], {i, Length[items]}];
  grid = ScanGrid[ch];
  MakeZooPlot[keys, labels, styles, XLabelForChannel[ch],
    ch["Name"] <> " | all N=1,2 curves",
    Min[grid], Max[grid],
    PlotFileKey[ch, "ALL__N1N2_bounds_strategies")]
];

PlotChannel[ch_Association] := Module[{res1, res2, res3},
  Print[Style["\n------ Plotting channel: " <> ch["Name"] <> " ------", Bold, Darker[Blue]]];
  res1 = Table[PlotBoundsForStrategy[ch, qn, strategy],
    {qn, {1, 2}}, {strategy, $zooStrategiesByN[qn]}];
  res2 = Table[PlotStrategiesForBound[ch, qn, bound],
    {qn, {1, 2}}, {bound, $zooBounds}];
  res3 = PlotAllCurvesForChannel[ch];
  {res1, res2, res3}
];

RunZooPlotting[] := Module[{channels},
  LoadZooData[];
  channels = ActiveChannels[];
  Table[PlotChannel[ch], {ch, channels}]
];


(* =========================================================================== *)
(* S9. Summary tables for screening                                             *)
(* =========================================================================== *)

ClearAll[CurveStats, MaxRatioGap, StrategySpread, BuildCurveSummaryRows,
  BuildScreeningRows, ExportZooSummaries];

CurveStats[key_String] := Module[{c},
  If[!KeyExistsQ[$zooDataStore, key] || Length[$zooDataStore[key]] === 0,
    Return[<|"Points" -> 0, "Mean" -> Missing["NoData"],
      "Min" -> Missing["NoData"], "Max" -> Missing["NoData"]|>]
  ];
  c = $zooDataStore[key][[All, 2]];
  <|"Points" -> Length[c], "Mean" -> Mean[c], "Min" -> Min[c], "Max" -> Max[c]|>
];

MaxRatioGap[keyHi_String, keyLo_String] := Module[{cHi, cLo, xs, vals},
  If[!KeyExistsQ[$zooDataStore, keyHi] || !KeyExistsQ[$zooDataStore, keyLo],
    Return[Missing["NoData"]]
  ];
  cHi = Association[Rule @@@ $zooDataStore[keyHi]];
  cLo = Association[Rule @@@ $zooDataStore[keyLo]];
  xs = Intersection[Keys[cHi], Keys[cLo]];
  If[Length[xs] === 0, Return[Missing["NoCommonX"]]];
  vals = Table[If[NumericQ[cHi[x]] && NumericQ[cLo[x]] && cLo[x] != 0,
      cHi[x]/cLo[x] - 1, Nothing], {x, xs}];
  If[Length[vals] === 0, Missing["NoNumeric"], Max[vals]]
];

StrategySpread[ch_Association, qn_Integer, bound_String] := Module[
  {strats, curves, assoc, xs, spreads},
  strats = $zooStrategiesByN[qn];
  curves = Table[CurveKey[ch, qn, strategy, bound], {strategy, strats}];
  If[!And @@ (KeyExistsQ[$zooDataStore, #] & /@ curves), Return[Missing["NoData"]]];
  assoc = Association[Rule @@@ $zooDataStore[#]] & /@ curves;
  xs = Apply[Intersection, Keys /@ assoc];
  If[Length[xs] === 0, Return[Missing["NoCommonX"]]];
  spreads = Table[
    Module[{vals = DeleteMissing[Table[a[x], {a, assoc}]]},
      If[Length[vals] >= 2 && Min[vals] > 0, Max[vals]/Min[vals] - 1, Nothing]
    ],
    {x, xs}
  ];
  If[Length[spreads] === 0, Missing["NoNumeric"], Max[spreads]]
];

BuildCurveSummaryRows[] := Flatten[
  Table[
    Table[
      Table[
        Table[
          Module[{key = CurveKey[ch, qn, strategy, bound], st},
            st = CurveStats[key];
            <|
              "Channel" -> ch["Name"], "Group" -> ch["Group"],
              "N" -> qn, "Strategy" -> StrategyDisplay[strategy], "Bound" -> bound,
              "Points" -> st["Points"], "Mean" -> st["Mean"],
              "Min" -> st["Min"], "Max" -> st["Max"]
            |>
          ],
          {bound, $zooBounds}
        ],
        {strategy, $zooStrategiesByN[qn]}
      ],
      {qn, {1, 2}}
    ],
    {ch, ActiveChannels[]}
  ], 3
];

BuildScreeningRows[] := Table[
  <|
    "Channel" -> ch["Name"],
    "Group" -> ch["Group"],
    "ScanParam" -> ToString[ch["ScanParam"], InputForm],
    "NormMaxDev" -> If[KeyExistsQ[$zooNormStore, ChannelKey[ch]],
      $zooNormStore[ChannelKey[ch]]["MaxDeviation"], Missing["NoNorm"]],
    "N1_MaxGap_NH_over_SLD" -> MaxRatioGap[CurveKey[ch, 1, "Para", "NH"],
      CurveKey[ch, 1, "Para", "SLD"]],
    "N1_MaxGap_Holevo_over_SLD" -> MaxRatioGap[CurveKey[ch, 1, "Para", "Holevo"],
      CurveKey[ch, 1, "Para", "SLD"]],
    "N2_Para_MaxGap_Holevo_over_SLD" -> MaxRatioGap[CurveKey[ch, 2, "Para", "Holevo"],
      CurveKey[ch, 2, "Para", "SLD"]],
    "N2_FO_MaxGap_Holevo_over_SLD" -> MaxRatioGap[CurveKey[ch, 2, "FO", "Holevo"],
      CurveKey[ch, 2, "FO", "SLD"]],
    "N2_ICO_MaxGap_Holevo_over_SLD" -> MaxRatioGap[CurveKey[ch, 2, "ICO", "Holevo"],
      CurveKey[ch, 2, "ICO", "SLD"]],
    "N2_SLD_StrategySpread" -> StrategySpread[ch, 2, "SLD"],
    "N2_NH_StrategySpread" -> StrategySpread[ch, 2, "NH"],
    "N2_Holevo_StrategySpread" -> StrategySpread[ch, 2, "Holevo"]
  |>,
  {ch, ActiveChannels[]}
];

AssocRowsToCSV[rows_List] := If[Length[rows] === 0, {}, Prepend[Values /@ rows, Keys[First[rows]]]];

ExportZooSummaries[] := Module[{curveRows, screenRows, path1, path2},
  LoadZooData[];
  curveRows = BuildCurveSummaryRows[];
  screenRows = BuildScreeningRows[];
  path1 = FileNameJoin[{$zooDataDir, "zoo_N1N2_curve_summary.csv"}];
  path2 = FileNameJoin[{$zooDataDir, "zoo_N1N2_screening_summary.csv"}];
  Export[path1, AssocRowsToCSV[curveRows], "CSV"];
  Export[path2, AssocRowsToCSV[screenRows], "CSV"];
  Print[Style["  [Summary] Saved: " <> path1, GrayLevel[0.4]]];
  Print[Style["  [Summary] Saved: " <> path2, GrayLevel[0.4]]];
  Dataset[screenRows]
];


(* =========================================================================== *)
(* S10. One-command entry                                                       *)
(* =========================================================================== *)

RunZooAll[] := Module[{scan, plots, summary},
  scan = RunZooScan[];
  plots = RunZooPlotting[];
  summary = ExportZooSummaries[];
  Print[Style["\nZoo N=1,2 scan done.", Bold, Larger, Darker[Green]]];
  Print[Style["Figures:  " <> $zooFigDir, GrayLevel[0.45]]];
  Print[Style["Data:     " <> $zooDataDir, GrayLevel[0.45]]];
  <|"Scan" -> scan, "Plots" -> plots, "Summary" -> summary|>
];

If[TrueQ[$zooAutoRun], RunZooAll[]];


(* ::Section:: *)
(*\:56fe\:7247*)


root = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

$zooDataDir = FileNameJoin[{root, "scan_data_zoo_N1N2", "zoo_N1N2_"}];
$zooDataFile = "data.wl";

$zooFigDir = FileNameJoin[{root, "figures_zoo_N1N2", "zoo_N1N2_"}];

If[!DirectoryQ[$zooFigDir],
  CreateDirectory[$zooFigDir, CreateIntermediateDirectories -> True]
];

loaded = Import[FileNameJoin[{$zooDataDir, $zooDataFile}], "WL"];

Which[
  AssociationQ[loaded] && KeyExistsQ[loaded, "Curves"],
    $zooDataStore = loaded["Curves"];
    $zooNormStore = Lookup[loaded, "Norm", <||>];,

  AssociationQ[loaded],
    $zooDataStore = loaded;
    $zooNormStore = <||>;,

  True,
    Print["data.wl \:683c\:5f0f\:65e0\:6cd5\:8bc6\:522b\:3002"];
    Abort[];
];

Print["\:5df2\:8bfb\:53d6\:66f2\:7ebf\:6761\:6570\:ff1a", Length[$zooDataStore]];

$zooKeepBadChannels = True;

If[Length[$zooNormStore] == 0,
  ActiveChannels[] := FilteredRawZoo[];
];

RunZooPlotting[];
ExportZooSummaries[];


(* =========================
   0. \:57fa\:672c\:8def\:5f84\:8bbe\:7f6e
   ========================= *)

root = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

scanScript = FileNameJoin[{root, "zoo_channel_N1N2_scan.wl"}];

dataDir = FileNameJoin[{root, "scan_data_zoo_N1N2", "zoo_N1N2_"}];
dataFile = "data.wl";

figDir = FileNameJoin[{root, "zoo_N1N2_data.wl"}];

If[!DirectoryQ[figDir],
  CreateDirectory[figDir, CreateIntermediateDirectories -> True]
];

(* =========================
   1. \:53ea\:52a0\:8f7d\:51fd\:6570\:ff0c\:4e0d\:81ea\:52a8\:91cd\:8dd1\:626b\:63cf
   ========================= *)

$zooAutoRun = False;

Get[scanScript];

(* \:628a\:8bfb\:6570\:636e/\:5b58\:56fe\:76ee\:5f55\:6539\:6210\:4f60\:73b0\:5728\:8fd9\:4e2a *)
$zooDataDir = dataDir;
$zooDataFile = dataFile;
$zooFigDir = figDir;

(* \:5982\:679c\:4f60\:60f3\:53ea\:753b\:67d0\:51e0\:4e2a\:4fe1\:9053\:ff0c\:628a All \:6539\:6210\:540d\:5b57\:5173\:952e\:5b57\:5217\:8868 *)
$zooChannelNameFilter = All;
(* \:4f8b\:5b50\:ff1a
$zooChannelNameFilter = {"RAD", "GAD", "AsymLeak"};
*)

(* \:5982\:679c\:4f60\:53ea\:60f3\:753b\:5df2\:7ecf\:6709\:6570\:503c\:7684\:ff0c\:4e0d\:4f9d\:8d56 Norm \:8fc7\:6ee4\:ff0c\:4e5f\:53ef\:4ee5\:6253\:5f00\:8fd9\:4e2a *)
$zooKeepBadChannels = True;

(* =========================
   2. \:8bfb\:53d6 data.wl
   ========================= *)

loaded = Quiet @ Check[Import[FileNameJoin[{$zooDataDir, $zooDataFile}], "WL"], $Failed];

If[loaded === $Failed,
  Print["\:8bfb\:53d6 data.wl \:5931\:8d25\:ff0c\:8bf7\:68c0\:67e5\:8def\:5f84\:ff1a", FileNameJoin[{$zooDataDir, $zooDataFile}]];
  Abort[];
];

Which[
  AssociationQ[loaded] && KeyExistsQ[loaded, "Curves"],
    $zooDataStore = loaded["Curves"];
    $zooNormStore = Lookup[loaded, "Norm", <||>];,

  AssociationQ[loaded],
    $zooDataStore = loaded;
    $zooNormStore = <||>;,

  True,
    Print["data.wl \:7684\:683c\:5f0f\:4e0d\:5bf9\:ff0c\:65e0\:6cd5\:8bc6\:522b\:3002"];
    Abort[];
];

Print["\:5df2\:8bfb\:53d6\:66f2\:7ebf\:6761\:6570\:ff1a", Length[$zooDataStore]];

(* =========================
   3. \:5982\:679c\:6ca1\:6709 Norm \:4fe1\:606f\:ff0c\:5219\:5f3a\:5236\:6fc0\:6d3b\:6240\:6709\:7b5b\:9009\:5230\:7684\:4fe1\:9053
   ========================= *)

If[Length[$zooNormStore] == 0,
  ActiveChannels[] := FilteredRawZoo[];
];

(* =========================
   4. \:6279\:91cf\:753b\:56fe
   ========================= *)

RunZooPlotting[];

(* =========================
   5. \:5bfc\:51fa\:6c47\:603b\:8868
   ========================= *)

ExportZooSummaries[];


(* ::Section:: *)
(*\:753b\:56fe1*)


(* ========================================================= *)
(* \:4e00\:952e\:753b\:56fe\:811a\:672c\:ff1a\:53ea Import \:4f60\:7684 data.wl\:ff0c\:7136\:540e\:81ea\:52a8\:5206\:7c7b\:51fa\:56fe       *)
(* \:4e0d\:52a0\:8f7d\:626b\:63cf\:811a\:672c\:ff0c\:4e0d\:91cd\:8dd1\:6570\:503c\:ff0c\:4e0d\:505a\:8def\:5f84\:62fc\:63a5\:82b1\:6d3b               *)
(* ========================================================= *)

ClearAll["Global`*"];

(* ========================================================= *)
(* 0. \:53ea\:6539\:8fd9\:91cc\:ff1adata.wl \:8def\:5f84 \:548c \:56fe\:7247\:8f93\:51fa\:76ee\:5f55                  *)
(* ========================================================= *)

dataPath = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784\\scan_data_zoo_N1N2\\zoo_N1N2_data.wl";

figDir = "D:/BaiduSyncdisk/mathematica/\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784/figures_zoo_N1N2_from_data/";
(*
If[!StringEndsQ[dataPath, ".wl"],
  Print["dataPath \:770b\:8d77\:6765\:4e0d\:5bf9\:ff1a", dataPath];
  Abort[];
];*)

If[!FileExistsQ[dataPath],
  Print["\:627e\:4e0d\:5230 data.wl\:ff1a", dataPath];
  Abort[];
];

If[!StringEndsQ[figDir, "/"],
  figDir = figDir <> "/";
];

If[!DirectoryQ[figDir],
  CreateDirectory[figDir, CreateIntermediateDirectories -> True];
];

Print["\:6b63\:5728\:8bfb\:53d6\:ff1a", dataPath];

raw = Quiet @ Check[Import[dataPath, "WL"], $Failed];

If[raw === $Failed,
  Print["Import \:5931\:8d25\:ff0c\:8bf7\:68c0\:67e5 data.wl \:6587\:4ef6\:662f\:5426\:6b63\:5e38\:3002"];
  Abort[];
];

curveAssoc = Which[
  AssociationQ[raw] && KeyExistsQ[raw, "Curves"], raw["Curves"],
  AssociationQ[raw], raw,
  True,
    Print["data.wl \:683c\:5f0f\:65e0\:6cd5\:8bc6\:522b\:3002"];
    Abort[];
];

If[!AssociationQ[curveAssoc] || Length[curveAssoc] == 0,
  Print["\:8bfb\:5230\:7684\:66f2\:7ebf\:6570\:636e\:4e3a\:7a7a\:3002"];
  Abort[];
];

Print["\:6210\:529f\:8bfb\:53d6\:66f2\:7ebf\:6570\:91cf\:ff1a", Length[curveAssoc]];


(* ========================================================= *)
(* 1. \:4ece key \:81ea\:52a8\:89e3\:6790\:ff1aChannel / N / Strategy / Bound         *)
(* \:9884\:671f key \:5f62\:5f0f\:ff1aChannelKey__N1__Para__SLD                   *)
(* ========================================================= *)

ClearAll[parseKey];

parseKey[k_String] := Module[{clean, p, ch, nstr, strat, bnd},
  clean = StringTrim[k, "_"];
  p = StringSplit[clean, {"___", "__"}];
  If[Length[p] != 4, Return[Nothing]];
  {ch, nstr, strat, bnd} = p;
  If[!StringStartsQ[nstr, "N"], Return[Nothing]];
  <|
    "Key" -> k,
    "Channel" -> ch,
    "N" -> Quiet @ Check[ToExpression[StringDrop[nstr, 1]], Missing["BadN"]],
    "Strategy" -> strat,
    "Bound" -> bnd
  |>
];

parseKey[k_] := parseKey[ToString[k]];

meta0 = parseKey /@ Keys[curveAssoc];
meta = Select[meta0, AssociationQ[#] && IntegerQ[#["N"]] &];

If[Length[meta] == 0,
  Print["\:6ca1\:6709\:6210\:529f\:89e3\:6790\:51fa\:4efb\:4f55 key\:ff0c\:8bf7\:68c0\:67e5 data.wl \:4e2d\:66f2\:7ebf key \:7684\:683c\:5f0f\:3002"];
  Abort[];
];

channels = Sort[DeleteDuplicates[meta[[All, "Channel"]]]];
ns = Sort[DeleteDuplicates[meta[[All, "N"]]]];
strategiesAll = Sort[DeleteDuplicates[meta[[All, "Strategy"]]]];
boundsAll = Sort[DeleteDuplicates[meta[[All, "Bound"]]]];

Print["\:4fe1\:9053\:6570\:91cf\:ff1a", Length[channels]];
Print["N\:ff1a", ns];
Print["\:7b56\:7565\:ff1a", strategiesAll];
Print["\:754c\:ff1a", boundsAll];


(* ========================================================= *)
(* 2. \:4e00\:4e9b\:663e\:793a\:3001\:6392\:5e8f\:3001\:6e05\:6d17\:8f85\:52a9\:51fd\:6570                            *)
(* ========================================================= *)

preferredStrategies = {"Para", "FO", "ICO"};
preferredBounds = {"SLD", "NH", "Holevo"};

strategies = Join[
  Select[preferredStrategies, MemberQ[strategiesAll, #] &],
  Select[strategiesAll, !MemberQ[preferredStrategies, #] &]
];

bounds = Join[
  Select[preferredBounds, MemberQ[boundsAll, #] &],
  Select[boundsAll, !MemberQ[preferredBounds, #] &]
];

ClearAll[dispStrategy, dispBound, labelOf, safeFile, stratRank, boundRank, cleanCurve, sortItems, selectItems];

dispStrategy[s_] := Switch[
  s,
  "ICO", "ICO (= Sup = QCQC)",
  _, s
];

dispBound[b_] := b;

labelOf[it_Association] := 
  "N=" <> ToString[it["N"]] <> " | " <> 
  dispStrategy[it["Strategy"]] <> " | " <> dispBound[it["Bound"]];

safeFile[s_String] := StringReplace[
  s,
  {
    " " -> "_",
    "/" -> "_",
    "\\" -> "_",
    ":" -> "_",
    "*" -> "_",
    "?" -> "_",
    "\"" -> "_",
    "<" -> "_",
    ">" -> "_",
    "|" -> "_"
  }
];

stratRank[s_] := Module[{pos = FirstPosition[strategies, s, Missing["NA"]]},
  If[pos === Missing["NA"], 999, pos[[1]]]
];

boundRank[b_] := Module[{pos = FirstPosition[bounds, b, Missing["NA"]]},
  If[pos === Missing["NA"], 999, pos[[1]]]
];

cleanCurve[key_] := Module[{c},
  c = Lookup[curveAssoc, key, {}];
  SortBy[
    Cases[c, {x_?NumericQ, y_?NumericQ} :> {N[x], N[y]}],
    First
  ]
];

sortItems[items_List] := SortBy[
  items,
  {#["N"] &, stratRank[#["Strategy"]] &, boundRank[#["Bound"]] &, #["Channel"] &}
];

selectItems[ch_, n_, strat_, bnd_] := Select[
  meta,
  (ch === All || #["Channel"] === ch) &&
  (n === All || #["N"] === n) &&
  (strat === All || #["Strategy"] === strat) &&
  (bnd === All || #["Bound"] === bnd) &
];


(* ========================================================= *)
(* 3. \:753b\:56fe\:6838\:5fc3\:51fd\:6570                                            *)
(* ========================================================= *)

ClearAll[plotItems];

plotItems[items0_List, title_String, fileName_String, labFun_: labelOf] := Module[
  {items, data, labs, dashList, styles, plot, pdfPath, pngPath},
  
  items = Select[items0, Length[cleanCurve[#["Key"]]] > 0 &];
  
  If[Length[items] == 0,
    Print["\:65e0\:6709\:6548\:6570\:636e\:ff0c\:8df3\:8fc7\:ff1a", title];
    Return[$Failed];
  ];
  
  data = cleanCurve /@ (items[[All, "Key"]]);
  labs = labFun /@ items;
  
  dashList = {
    Solid,
    Dashed,
    DotDashed,
    Dotted,
    Dashing[{0.02, 0.01}],
    Dashing[{0.04, 0.015}],
    Dashing[{0.01, 0.01, 0.03, 0.01}]
  };
  
  styles = Table[
    Directive[
      ColorData[97][i],
      Thick,
      dashList[[1 + Mod[i - 1, Length[dashList]]]]
    ],
    {i, Length[data]}
  ];
  
  plot = ListLinePlot[
    data,
    PlotStyle -> styles,
    Frame -> True,
    Axes -> False,
    GridLines -> Automatic,
    GridLinesStyle -> Directive[GrayLevel[0.88], Thin],
    PlotRange -> All,
    InterpolationOrder -> 1,
    ImageSize -> 1100,
    FrameLabel -> {
      Style["scan parameter", 13],
      Style["bound value", 13]
    },
    PlotLabel -> Style[title, 14, Bold],
    PlotLegends -> Placed[
      LineLegend[
        styles,
        labs,
        LegendMarkerSize -> 22,
        LabelStyle -> 10
      ],
      Right
    ],
    Background -> White
  ];
  
  pdfPath = figDir <> fileName <> ".pdf";
  pngPath = figDir <> fileName <> ".png";
  
  Quiet @ Export[pdfPath, plot, "PDF"];
  Quiet @ Export[pngPath, plot, "PNG", ImageResolution -> 200];
  
  Print["\:5df2\:5bfc\:51fa\:ff1a", pdfPath];
  
  plot
];


(* ========================================================= *)
(* 4. \:9010\:4fe1\:9053\:603b\:56fe\:ff1a\:6bcf\:4e2a\:4fe1\:9053\:4e00\:5f20\:ff0c\:628a\:6240\:6709\:66f2\:7ebf\:753b\:5230\:4e00\:8d77            *)
(* ========================================================= *)

Print[""];
Print["========== \:5f00\:59cb\:753b\:56fe\:ff1a\:6bcf\:4e2a\:4fe1\:9053\:4e00\:5f20\:603b\:56fe =========="];

plotsChannelAll = Table[
  Module[{items},
    items = sortItems[selectItems[ch, All, All, All]];
    plotItems[
      items,
      ch <> " | all curves",
      safeFile[ch <> "__ALL_curves"]
    ]
  ],
  {ch, channels}
];


(* ========================================================= *)
(* 5. \:56fa\:5b9a\:7b56\:7565\:ff0c\:753b\:6240\:6709\:754c\:ff1aSLD / NH / Holevo                   *)
(* \:6bcf\:4e2a\:4fe1\:9053\:5206\:522b\:753b\:ff1a                                           *)
(*   N=1, Para                                                *)
(*   N=2, Para / FO / ICO                                     *)
(* ========================================================= *)

Print[""];
Print["========== \:5f00\:59cb\:753b\:56fe\:ff1a\:56fa\:5b9a\:7b56\:7565\:ff0c\:6bd4\:8f83\:6240\:6709\:754c =========="];

plotsFixedStrategy = Flatten[
  Table[
    Module[{items},
      items = sortItems[selectItems[ch, n, strat, All]];
      If[Length[items] > 0,
        plotItems[
          items,
          ch <> " | fixed strategy: N=" <> ToString[n] <> ", " <> dispStrategy[strat],
          safeFile[ch <> "__N" <> ToString[n] <> "__" <> strat <> "__all_bounds"]
        ],
        Nothing
      ]
    ],
    {ch, channels},
    {n, ns},
    {strat, strategies}
  ],
  2
];


(* ========================================================= *)
(* 6. \:56fa\:5b9a\:754c\:ff0c\:753b\:6240\:6709\:7b56\:7565\:ff1aPara / FO / ICO                     *)
(* \:6bcf\:4e2a\:4fe1\:9053\:5206\:522b\:753b                                             *)
(* ========================================================= *)

Print[""];
Print["========== \:5f00\:59cb\:753b\:56fe\:ff1a\:56fa\:5b9a\:754c\:ff0c\:6bd4\:8f83\:6240\:6709\:7b56\:7565 =========="];

plotsFixedBound = Flatten[
  Table[
    Module[{items},
      items = sortItems[selectItems[ch, n, All, bnd]];
      If[Length[items] > 0,
        plotItems[
          items,
          ch <> " | fixed bound: N=" <> ToString[n] <> ", " <> dispBound[bnd],
          safeFile[ch <> "__N" <> ToString[n] <> "__" <> bnd <> "__all_strategies"]
        ],
        Nothing
      ]
    ],
    {ch, channels},
    {n, ns},
    {bnd, bounds}
  ],
  2
];


(* ========================================================= *)
(* 7. \:8de8\:4fe1\:9053\:6bd4\:8f83\:ff1a\:56fa\:5b9a N / Strategy / Bound\:ff0c\:628a\:6240\:6709\:4fe1\:9053\:753b\:4e00\:8d77 *)
(* \:8fd9\:4e2a\:5f88\:9002\:5408\:5feb\:901f\:7b5b\:9009\:54ea\:4e9b\:4fe1\:9053\:503c\:5f97\:7814\:7a76                         *)
(* ========================================================= *)

Print[""];
Print["========== \:5f00\:59cb\:753b\:56fe\:ff1a\:8de8\:4fe1\:9053\:6bd4\:8f83 =========="];

plotsAcrossChannels = Flatten[
  Table[
    Module[{items},
      items = sortItems[selectItems[All, n, strat, bnd]];
      If[Length[items] > 1,
        plotItems[
          items,
          "All channels | N=" <> ToString[n] <> " | " <> dispStrategy[strat] <> " | " <> dispBound[bnd],
          safeFile["ALL_CHANNELS__N" <> ToString[n] <> "__" <> strat <> "__" <> bnd],
          (#["Channel"] &)
        ],
        Nothing
      ]
    ],
    {n, ns},
    {strat, strategies},
    {bnd, bounds}
  ],
  2
];


(* ========================================================= *)
(* 8. \:4e00\:5f20\:8d85\:7ea7\:603b\:56fe\:ff1a\:6240\:6709\:4fe1\:9053\:3001\:6240\:6709 N\:3001\:6240\:6709\:7b56\:7565\:3001\:6240\:6709\:754c         *)
(* \:56fe\:4f8b\:5f88\:957f\:ff0c\:4f46\:9002\:5408\:603b\:89c8                                       *)
(* ========================================================= *)

Print[""];
Print["========== \:5f00\:59cb\:753b\:56fe\:ff1a\:8d85\:7ea7\:603b\:56fe =========="];

plotEverything = plotItems[
  sortItems[meta],
  "All channels | all N | all strategies | all bounds",
  "ALL_CHANNELS__ALL_N__ALL_STRATEGIES__ALL_BOUNDS",
  (
    #["Channel"] <> " | N=" <> ToString[#["N"]] <> " | " <>
    dispStrategy[#["Strategy"]] <> " | " <> dispBound[#["Bound"]]
  &)
];


(* ========================================================= *)
(* 9. \:5bfc\:51fa\:4e00\:4e2a\:66f2\:7ebf\:7d22\:5f15\:8868\:ff0c\:65b9\:4fbf\:4f60\:540e\:7eed\:68c0\:67e5                       *)
(* ========================================================= *)

summaryRows = sortItems[meta];

summaryTable = Prepend[
  ({#["Channel"], #["N"], #["Strategy"], #["Bound"], #["Key"], Length[cleanCurve[#["Key"]]]} &) /@ summaryRows,
  {"Channel", "N", "Strategy", "Bound", "Key", "PointCount"}
];

Export[figDir <> "curve_index.csv", summaryTable, "CSV"];

Print[""];
Print["========== \:5168\:90e8\:5b8c\:6210 =========="];
Print["\:56fe\:7247\:8f93\:51fa\:76ee\:5f55\:ff1a", figDir];
Print["\:540c\:65f6\:5bfc\:51fa\:4e86\:66f2\:7ebf\:7d22\:5f15\:ff1a", figDir <> "curve_index.csv"];



