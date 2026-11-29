(* ::Package:: *)

(* =========================================================================== *)
(*  channel_zoo_explorer.wl                                                   *)
(*  Quick exploration: plot all bounds for all channels in Channel Zoo         *)
(*  N=1: SLD, NH, Holevo (Para only, all strategies equivalent)              *)
(*  N=2: SLD, NH, Holevo (Para, FO, ICO)                                 *)
(*  NO data saving. Compute one channel -> print data -> plot -> next.         *)
(* =========================================================================== *)


(* =========================================================================== *)
(* S0  Load packages                                                           *)
(* =========================================================================== *)

Quiet[
  If[!ValueQ[MaTeX`$Version],
    Check[<<MaTeX`,
      Print[Style["[Zoo Explorer] MaTeX not available; using fallback.",
        Orange, Bold]];
    ];
  ];
];

$PackageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";
If[!FileExistsQ[FileNameJoin[{$PackageRoot, "multiparameterMetrology.wl"}]],
  Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $PackageRoot,
    Red, Bold]];
  Abort[]
];
Get[FileNameJoin[{$PackageRoot, "multiparameterMetrology.wl"}]];

(* Use fc (= ks2choi) from the package for Choi matrix construction,
   exactly as in unitary/ZRD scan files (kraustToWdW). *)

Print[Style["[Zoo Explorer] Package loaded.", Bold, Darker[Blue]]];


(* =========================================================================== *)
(* S1  BuildChannelZoo (warn-only on normalization)                          *)
(* =========================================================================== *)

ClearAll[BuildChannelZoo];
BuildChannelZoo[] :=
  Module[{\[Sigma]0, \[Sigma]x, \[Sigma]y, \[Sigma]z, \[Lambda]3,
    \[Omega], gg, pp, p1, \[Theta], pa, om1, om2, om3,
    wx, wy, wz, p, r, nBath, q, \[Alpha], unruhR, \[Gamma],
    su2U, su2KrausAD, su2KrausDP,
    rawZoo = {}, ch, params, subs, kEval, dim, sumK, normDiff},

    \[Sigma]0 = IdentityMatrix[2];
    \[Sigma]x = PauliMatrix[1];
    \[Sigma]y = PauliMatrix[2];
    \[Sigma]z = PauliMatrix[3];
    \[Lambda]3 = {{1, 0, 0}, {0, -1, 0}, {0, 0, 0}};

    Print[Style["\n>> Building Channel Zoo...", Bold, Lighter[Pink]]];
    (* ---------- \[Section]1 \:53cc\:53c2\:6570\:4fe1\:9053 (d=2, tParams=2) ---------- *)
    AppendTo[rawZoo, <|
      "Group" -> "2-param (d=2)",
      "Name" -> "GAD(\[Omega],\[Gamma])",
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
      }|>];

    AppendTo[rawZoo, <|
      "Group" -> "2-param (d=2)",
      "Name" -> "VerticalDephase(\[Omega],p)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {\[Omega], pp},
      "EvalRules" -> {\[Omega] -> 0.1, pp -> 0.3},
      "ScanParam" -> pp, "ScanRange" -> {0.05, 0.95, 7},
      "Kraus" -> {
        Sqrt[pp] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
        Sqrt[1 - pp] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]
      }|>];

    AppendTo[rawZoo, <|
      "Group" -> "2-param (d=2)",
      "Name" -> "AD+PhaseFlip(\[Omega],pa)",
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
      }]|>];

    AppendTo[rawZoo, <|
      "Group" -> "2-param (d=2)",
      "Name" -> "BF-Sandwich(\[Theta],p)",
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
      ]|>];

    AppendTo[rawZoo, <|
      "Group" -> "2-param (d=2)",
      "Name" -> "PhaseCtrl-AD(\[Omega],p1)",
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
      }]|>];

    (* ---------- \[Section]2 \:5355\:53c2\:6570\:4fe1\:9053 (d=2, tParams=1) ---------- *)
    Map[
      AppendTo[rawZoo, <|
        "Group" -> "1-param (d=2)",
        "Name" -> #[[1]],
        "dDim" -> 2, "tParams" -> 1,
        "G0" -> {{1}},
        "Params" -> {\[Omega]},
        "EvalRules" -> {\[Omega] -> #[[3]]},
        "ScanParam" -> \[Omega], "ScanRange" -> {0.05, 1.5, 10},
        "Kraus" -> #[[2]]
      |>] &,

      {
        {"[A1] Z-rot \[Omega]=0.5",
          {MatrixExp[-I \[Omega] PauliMatrix[3]/2]},
          0.5},
        {"[A2] Z-rot+AD \[Omega]=0.5",
          {{{1, 0}, {0, Sqrt[0.75]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           {{0, Sqrt[0.25]}, {0, 0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2]},
          0.5},
        {"[A4] Y-rot+Dephase \[Omega]=0.3",
          {Sqrt[0.8] MatrixExp[-I \[Omega] PauliMatrix[2]/2],
           Sqrt[0.2] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[2]/2]},
          0.3},
        {"[A5] Y-rot pure \[Omega]=0.3",
          {MatrixExp[-I \[Omega] PauliMatrix[2]/2]},
          0.3},
        {"[A6] Z-rot+Depol \[Omega]=0.5",
          {Sqrt[0.85] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.05] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.05] PauliMatrix[2] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.05] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]},
          0.5},
        {"[A7] X-rot+AD \[Omega]=0.4",
          {{{1, 0}, {0, Sqrt[0.7]}} . MatrixExp[-I \[Omega] PauliMatrix[1]/2],
           {{0, Sqrt[0.3]}, {0, 0}} . MatrixExp[-I \[Omega] PauliMatrix[1]/2]},
          0.4},
        {"[A8] X-rot pure \[Omega]=0.4",
          {MatrixExp[-I \[Omega] PauliMatrix[1]/2]},
          0.4},
        {"[A9] Z-rot+Depol2 \[Omega]=0.5",
          {Sqrt[0.70] MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.10] PauliMatrix[1] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.10] PauliMatrix[2] . MatrixExp[-I \[Omega] PauliMatrix[3]/2],
           Sqrt[0.10] PauliMatrix[3] . MatrixExp[-I \[Omega] PauliMatrix[3]/2]},
          0.5},
        {"[A10] Skew-rot \[Omega]=0.6",
          {MatrixExp[-I \[Omega] (0.6 PauliMatrix[1] + 0.8 PauliMatrix[3])/2]},
          0.6}
      }
    ];

    (* ---------- RAD: Rotated Amplitude Damping (th=0.80, ph=1.20) ---------- *)
    (* Known to separate SLD / NH / Holevo bounds for any strategy. *)
    AppendTo[rawZoo, <|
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
    |>];

    (* ---------- \[Section]3 \:4e09\:53c2\:6570 SU(2) \:65cb\:8f6c (d=2, tParams=3) ---------- *)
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
    Map[
      AppendTo[rawZoo, <|
        "Group" -> "3-param SU(2) (d=2)",
        "Name" -> #[[1]],
        "dDim" -> 2, "tParams" -> 3,
        "G0" -> IdentityMatrix[3],
        "Params" -> {om1, om2, om3},
        "EvalRules" -> Thread[{om1, om2, om3} -> #[[3]]],
        "ScanParam" -> om1, "ScanRange" -> {0.05, 1.5, 10},
        "Kraus" -> If[ListQ[#[[2]]], #[[2]], {#[[2]]}]
      |>] &,

      {
        {"[B1] SU(2) pure (0.5,0.3,0.4)", su2U, {0.5, 0.3, 0.4}},
        {"[B2] SU(2) pure (0.2,0.6,0.1)", su2U, {0.2, 0.6, 0.1}},
        {"[B3] SU(2)+AD(0.20) (0.5,0.3,0.4)", su2KrausAD[0.20], {0.5, 0.3, 0.4}},
        {"[B4] SU(2)+AD(0.40) (0.5,0.3,0.4)", su2KrausAD[0.40], {0.5, 0.3, 0.4}},
        {"[B5] SU(2)+Depol(0.10) (0.5,0.3,0.4)", su2KrausDP[0.10], {0.5, 0.3, 0.4}},
        {"[B6] SU(2)+Depol(0.25) (0.5,0.3,0.4)", su2KrausDP[0.25], {0.5, 0.3, 0.4}}
      }
    ];

    (* ---------- \[Section]3U: \:975e\:5bf9\:79f0\:53cc\:6f0f\:632f\:5e45\:963b\:5c3c + \:76f8\:4f4d AsymLeak(gam,del,phi) --- *)
    AppendTo[rawZoo, <|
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
    |>];

    (* ---------- \[Section]4 \:8865\:5145\:6587\:732e\:4fe1\:9053 ---------- *)
    AppendTo[rawZoo, <|
      "Group" -> "Literature",
      "Name" -> "SU(2) Unitary (2-Param)",
      "dDim" -> 2, "tParams" -> 2,
      "G0" -> IdentityMatrix[2],
      "Params" -> {wx, wy},
      "EvalRules" -> {wx -> 0.1, wy -> 0.1},
      "ScanParam" -> wx, "ScanRange" -> {0.05, 1.5, 10},
      "Kraus" -> {MatrixExp[-I/2*(wx \[Sigma]x + wy \[Sigma]y)]}
    |>];

    (* ---------- \[Section]Final \:5f52\:4e00\:5316\:68c0\:67e5 (warn only, do not reject) ---------- *)
    Print[Style["\n  [Zoo] Normalization check (warn only):", Bold, Cyan]];
    Do[
      ch = rawZoo[[i]];
      params = ch["Params"];
      subs = Thread[params -> RandomReal[{0.05, 0.95}, Length[params]]];
      (* Use EvalRules then subs; if EvalRules fixes the param, subs overrides it.
         For 1-param channels EvalRules = {p->val}; subs = {p->random}.
         We want to test with EvalRules values, so apply EvalRules AFTER subs
         to ensure the intended fixed values are used.
         Actually: we want to test with random params to see if Kraus is generally TP.
         So just use subs (random), ignore EvalRules for this test. *)
      kEval = ch["Kraus"] /. subs;
      dim = ch["dDim"];
      sumK = Sum[ConjugateTranspose[k] . k, {k, kEval}];
      normDiff = Norm[sumK - IdentityMatrix[dim], "Frobenius"];
      If[normDiff > 10^-8,
        Print[Style["  [WARN] " <> ch["Name"] <>
          " normalization diff = " <> ToString[normDiff], Darker[Orange]]],
        (* OK, no message *)
        Null
      ];
      Null,
      {i, 1, Length[rawZoo]}
    ];

    Print[Style[">>  Zoo ready: " <>
      ToString[Length[rawZoo]] <> " channels loaded (normalization: warn only).",
      Bold, Darker[Green]]];
    rawZoo
  ];


(* =========================================================================== *)
(* S2  SafeTeX helper (self-contained)                                          *)
(* =========================================================================== *)

ClearAll[SafeTeX];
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

BoundLabel["SLD"]    := SafeTeX["\\mathrm{SLD}"];
BoundLabel["NH"]     := SafeTeX["\\mathrm{NH}"];
BoundLabel["Holevo"] := SafeTeX["\\mathrm{Holevo}"];
BoundLabel[s_String] := Style[s, 12];

StrategyLabel["Para"] := SafeTeX["\\mathrm{Para}"];
StrategyLabel["FO"]   := SafeTeX["\\mathrm{FO}"];
StrategyLabel["ICO"]  := SafeTeX["\\mathrm{ICO}"];
StrategyLabel[s_String] := Style[s, 12];


(* =========================================================================== *)
(* S3  Kraus -> W/dW converter (uses fc from package, same as unitary/ZRD)   *)
(* =========================================================================== *)

ClearAll[KrausToWdW];
KrausToWdW[krausSymbolic_, paramRules_List, G0_] :=
  Module[{Wsym, Wval, dWval},
    Wsym  = fc[krausSymbolic];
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


(* =========================================================================== *)
(* S4  Color / dash palette                                                    *)
(* =========================================================================== *)

$ColorTable = <|
  "SLD"   -> RGBColor[0.12, 0.47, 0.71],
  "NH"    -> RGBColor[0.84, 0.15, 0.16],
  "Holevo"-> RGBColor[0.17, 0.63, 0.17],
  "Para"  -> RGBColor[0.12, 0.47, 0.71],
  "FO"    -> RGBColor[0.89, 0.47, 0.16],
  "ICO"   -> RGBColor[0.84, 0.15, 0.16]
|>;

$DashTable = <|
  "SLD"   -> Solid,
  "NH"    -> Dashed,
  "Holevo"-> DotDashed,
  "Para"  -> Solid,
  "FO"    -> Dashed,
  "ICO"   -> Dotted
|>;

$LineStyle[key_String] :=
  Directive[Lookup[$ColorTable, key, Black], Thick, Lookup[$DashTable, key, Solid]];

$stratSet = {"Para", "FO", "Sup", "QCQC", "ICO"};

OneLabel[s_String] :=
  If[MemberQ[$stratSet, s], StrategyLabel[s], BoundLabel[s]];

MergedLabel[{l1_}] := OneLabel[l1];

MergedLabel[labels_List] :=
  SafeTeX[
    StringJoin[
      Riffle[
        Map[
          If[StringMatchQ[#, "Para" | "FO" | "Sup" | "QCQC" | "ICO"],
            "\\mathrm{" <> # <> "}",
            If[StringMatchQ[#, "SLD" | "NH" | "Holevo"],
              "\\mathrm{" <> # <> "}",
              #
            ]
          ] &,
          labels
        ],
        "/"
      ]
    ]
  ];


(* =========================================================================== *)
(* S5  Curve merging (numerical comparison)                                     *)
(* =========================================================================== *)

ClearAll[CurvesIdenticalQ];
CurvesIdenticalQ[c1_List, c2_List] := Module[{x1, x2, y1, y2, xc, i1, i2},
  If[Length[c1] === 0 || Length[c2] === 0, Return[False]];
  x1 = c1[[All, 1]]; x2 = c2[[All, 1]];
  y1 = c1[[All, 2]]; y2 = c2[[All, 2]];
  xc = Intersection[x1, x2];
  If[Length[xc] === 0, Return[False]];
  i1 = Flatten[Position[x1, #] & /@ xc];
  i2 = Flatten[Position[x2, #] & /@ xc];
  Max[Abs[y1[[i1]] - y2[[i2]]]] < 1*^-6
];

ClearAll[MergeCurves];
MergeCurves[curveAssoc_Association, lineLabels_List] :=
  Module[{keys = Keys[curveAssoc], n = Length[keys], groups = {}, found, j, grp},
    Do[
      found = False;
      For[j = 1, j <= Length[groups], j++,
        grp = groups[[j]];
        If[CurvesIdenticalQ[curveAssoc[grp["keys"][[1]]], curveAssoc[keys[[i]]]],
          groups[[j]] = <|
            "keys"   -> Append[grp["keys"],   keys[[i]]],
            "labels" -> Append[grp["labels"], lineLabels[[i]]],
            "style"  -> grp["style"]
          |>;
          found = True; Break[]
        ]
      ];
      If[!found,
        AppendTo[groups, <|
          "keys"   -> {keys[[i]]},
          "labels" -> {lineLabels[[i]]},
          "style"  -> lineLabels[[i]]
        |>]
      ],
      {i, n}
    ];
    groups
  ];


(* =========================================================================== *)
(* S6a  W/dW diagnostic: check physicality before calling SDP                       *)
(* =========================================================================== *)

ClearAll[CheckWdW];
CheckWdW[W_, dW_, tParams_, chName_, xv_, scanParamName_] :=
  Module[{trW, eigW, dWNorms, ok = True, msg = ""},

    (* --- Trace of W should be 1 (TP condition) --- *)
    trW = Tr[W];
    If[Abs[trW - 1] > 1*^-6,
      Print[Style["    [WARN] Tr[W] = " <> ToString[trW] <>
        " (expected 1)  x=" <> ToString[xv], Orange]];
      ok = False;
    ];

    (* --- Eigenvalues of W should be >= 0 (CP condition) --- *)
    eigW = Eigenvalues[W];
    If[Min[eigW] < -1*^-6,
      Print[Style["    [WARN] W has negative eigenvalue: min(eig) = " <>
        ToString[Min[eigW]] <> "  x=" <> ToString[xv], Orange]];
      ok = False;
    ];

    (* --- dW: each derivative matrix should not be all-zero --- *)
    dWNorms = Table[{i, Norm[dW[[i]], "Frobenius"]}, {i, Length[dW]}];
    Do[
      If[dWNorms[[k, 2]] < 1*^-12,
        Print[Style["    [WARN] dW[[" <> ToString[k] <> "]] is ~zero (norm = " <>
          ToString[dWNorms[[k, 2]]] <> ")  x=" <> ToString[xv], Red]];
        ok = False;
      ],
      {k, Length[dWNorms]}
    ];

    (* --- dW should be Hermitian (each) --- *)
    Do[
      If[Norm[dW[[k]] - ConjugateTranspose[dW[[k]]], "Frobenius"] > 1*^-8,
        Print[Style["    [WARN] dW[[" <> ToString[k] <> "]] not Hermitian  x=" <>
          ToString[xv], Orange]];
        ok = False;
      ],
      {k, Length[dW]}
    ];

    ok
  ];


(* =========================================================================== *)
(* S6b  Compute one bound point with diagnostic support                        *)
(* =========================================================================== *)

ClearAll[ComputeBoundFast];
ComputeBoundFast[W_, dW_, qn_Integer, G0_, strategy_String, bound_String,
  chName_String: "", xv_: 0, diagQ_: False] :=
  Module[{res, msgs},

    If[diagQ,
      Print["    [DIAG] ", strategy, "/", bound, " N=", qn,
        "  W: ", Dimensions[W], "  dW len=", Length[dW],
        "  G0: ", Dimensions[G0]];
      (* Print first 5 eigenvalues of W *)
      Print["    [DIAG] W eigenvalues: ",
        Chop[Eigenvalues[W]][[1 ;; Min[5, Length[W]]]]];
    ];

    (* --- First attempt: Quiet (normal mode) --- *)
    msgs = {};
    res = Check[
      SymmetricMetrologyUnifiedModule[W, dW, qn, G0,
        strategy, bound, "Verbose" -> False],
      (msgs = $MessageList; $Failed)
    ];

    If[!NumericQ[res] && diagQ,
      (* --- Retry with Verbose ON to see internal details --- *)
      Print[Style["    [RETRY-VERBOSE] ", strategy, "/", bound,
        " N=", qn, "  (first attempt failed)", Orange]];
      Print["    [RETRY-VERBOSE] Captured messages: ", msgs];
      Check[
        SymmetricMetrologyUnifiedModule[W, dW, qn, G0,
          strategy, bound, "Verbose" -> True],
        Print[Style["    [RETRY-VERBOSE] Still failed with Verbose on.", Red]]
      ];
    ];

    If[!NumericQ[res],
      Print["  [FAILED] ", strategy, "/", bound,
        " N=", qn, "  W dim=", Dimensions[W],
        " dW len=", Length[dW],
        If[chName =!= "", "  ch=" <> chName, ""],
        " x=" <> ToString[xv],
        " msgs=", Short[msgs]]
    ];

    res
  ];


(* =========================================================================== *)
(* S7  ZooMakePlot  (reads from $zooData, Print only, no file save)            *)
(* =========================================================================== *)

ClearAll[ZooMakePlot];
ZooMakePlot[dataKeys_List, labels_List, scatterIdx_List,
  xLabel_String, subLabel_String, xMin_?NumericQ, xMax_?NumericQ] :=

  Module[{
    n = Length[dataKeys],
    lineIdxList,
    linePairs, validLinePairs, validLineKeys, validLineLabels,
    scatPairs, validScatPairs, validScatKeys, validScatLabels,
    groups,
    lineGfx, scatGfx, finalGfx,
    legendItems, lineEntries, scatEntries,
    xLbl, yLbl,
    plotDataLines, plotStyleLines
    },

    lineIdxList = Complement[Range[n], scatterIdx];

    (* --- Filter valid line data --- *)
    linePairs = Table[{dataKeys[[k]], labels[[k]]}, {k, lineIdxList}];
    validLinePairs = Select[linePairs,
      Function[pair,
        KeyExistsQ[$zooData, pair[[1]]] &&
        ListQ[$zooData[pair[[1]]]] &&
        Length[$zooData[pair[[1]]]] > 0
      ]
    ];
    validLineKeys = {}; validLineLabels = {};
    If[Length[validLinePairs] > 0,
      {validLineKeys, validLineLabels} = Transpose[validLinePairs]
    ];

    (* --- Filter valid scatter data --- *)
    scatPairs = Table[{dataKeys[[k]], labels[[k]]}, {k, scatterIdx}];
    validScatPairs = Select[scatPairs,
      Function[pair,
        KeyExistsQ[$zooData, pair[[1]]] &&
        ListQ[$zooData[pair[[1]]]] &&
        Length[$zooData[pair[[1]]]] > 0
      ]
    ];
    validScatKeys = {}; validScatLabels = {};
    If[Length[validScatPairs] > 0,
      {validScatKeys, validScatLabels} = Transpose[validScatPairs]
    ];

    (* --- Early exit if nothing to plot --- *)
    If[Length[validLineKeys] === 0 && Length[validScatKeys] === 0,
      Print[Style["[ZooMakePlot] No valid data for: " <> subLabel, Orange]];
      Return[Graphics[{}, Frame -> True, ImageSize -> {700, 450}]]
    ];

    xLbl = SafeTeX[xLabel];
    yLbl = SafeTeX["\\mathrm{MSE\\ (weighted)}"];

    (* --- Merge identical curves --- *)
    groups = If[Length[validLineKeys] > 0,
      MergeCurves[KeyTake[$zooData, validLineKeys], validLineLabels],
      {}
    ];

    (* --- Line plot --- *)
    plotDataLines  = If[Length[groups] > 0, $zooData /@ (groups[[All, "keys"]][[All, 1]]), {}];
    plotStyleLines = If[Length[groups] > 0, $LineStyle /@ (groups[[All, "style"]]),   {}];

    lineGfx = If[Length[groups] > 0,
      ListLinePlot[plotDataLines,
        PlotStyle      -> plotStyleLines,
        PlotMarkers    -> None,
        PlotLegends    -> None,
        Frame          -> True,
        FrameStyle     -> Directive[Black, Thin],
        FrameLabel     -> {{yLbl, None}, {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}},
        FrameTicks     -> Automatic,
        GridLines      -> Automatic,
        GridLinesStyle -> Directive[GrayLevel[0.87], Thin],
        PlotRange      -> {{xMin, xMax}, All},
        ImageSize      -> {700, 450},
        Background     -> White
      ],
      Graphics[{},
        Frame -> True, FrameStyle -> Directive[Black, Thin],
        FrameLabel -> {{yLbl, None}, {xLbl, Style[subLabel, 10, GrayLevel[0.45]]}},
        PlotRange -> {{xMin, xMax}, {0, 1}},
        ImageSize -> {700, 450}, Background -> White
      ]
    ];

    (* --- Scatter overlay --- *)
    scatGfx = If[Length[validScatKeys] > 0,
      ListPlot[$zooData /@ validScatKeys,
        PlotStyle -> (Directive[Lookup[$ColorTable, #, Black], PointSize[0.016]] & /@ validScatLabels),
        PlotLegends -> None],
      Nothing
    ];

    finalGfx = If[Length[validScatKeys] > 0, Show[lineGfx, scatGfx], lineGfx];

    (* --- Legend --- *)
    lineEntries = Table[
      LineLegend[{$LineStyle[groups[[i]]["style"]]}, {MergedLabel[groups[[i]]["labels"]]},
        LegendMarkerSize -> 22,
        LegendFunction -> (Framed[#, RoundingRadius -> 3,
          FrameStyle -> Directive[GrayLevel[0.7], Thin], Background -> White] &)]
      , {i, Length[groups]}
    ];
    scatEntries = Table[
      PointLegend[{Directive[Lookup[$ColorTable, validScatLabels[[i]], Black], PointSize[0.016]]},
        {OneLabel[validScatLabels[[i]]]},
        LegendMarkerSize -> 10,
        LegendFunction -> (Framed[#, RoundingRadius -> 3,
          FrameStyle -> Directive[GrayLevel[0.7], Thin], Background -> White] &)]
      , {i, Length[validScatLabels]}
    ];
    legendItems = Join[lineEntries, scatEntries];

    If[Length[legendItems] > 0,
      Legended[finalGfx, Placed[Column[legendItems, Spacings -> 0.5], {Right, Bottom}]],
      finalGfx
    ]
  ];




$channelsToScan = All;   (* All = scan all; or specify: {"GAD(\[Omega],\[Gamma])"} *)

$overrideScan = <||>;   (* e.g. <| "GAD(\[CapitalOmega],\[Gamma])" -> {gg, {0.1, 0.9, 10}} |> *)

$diagChannel = "GAD(\[Omega],\[Gamma])";  (* Only this channel gets full diagnostic; "" = all channels get diag on first point *)


(* =========================================================================== *)
(*  MAIN LOOP  --  Compute \[RightArrow] Print Data \[RightArrow] Plot  (one channel at a time)       *)
(* =========================================================================== *)

Print[Style["\n====== Channel Zoo Explorer: compute/print/plot loop ======",
  Bold, Larger, Darker[Blue]]];

$zooData  = <||>;   (* master data store: "ChannelName_N_q_strategy_bound" -> {{x,y}..} *)
$zooChs   = BuildChannelZoo[];

(* Filter channels if $channelsToScan =!= All *)
If[$channelsToScan =!= All,
  $zooChs = Select[$zooChs, MemberQ[$channelsToScan, #["Name"]] &];
  Print[Style["  Filtered to " <> ToString[Length[$zooChs]] <>
    " channels (user selection).", Darker[Cyan]]]
];

(* --- Per-channel loop: compute, print data, plot --- *)
Do[
  ch = $zooChs[[ci]];
  chName  = ch["Name"];
  dDim    = ch["dDim"];
  tParams = ch["tParams"];
  G0      = ch["G0"];
  params  = ch["Params"];
  evalRules = ch["EvalRules"];

  (* Determine scan parameter and range *)
  {scanParam, scanRange} = If[KeyExistsQ[$overrideScan, chName],
    {$overrideScan[chName][[1]], $overrideScan[chName][[2]]},
    {ch["ScanParam"], ch["ScanRange"]}
  ];
  xList = Subdivide[scanRange[[1]], scanRange[[2]], scanRange[[3]] - 1];
  xMin = scanRange[[1]]; xMax = scanRange[[2]];

  Print[Style["\n====== [Channel " <> ToString[ci] <> "/" <>
    ToString[Length[$zooChs]] <> "] " <> chName <> " ======",
    Bold, Larger, Darker[Blue]]];
  Print["  scan: " <> ToString[scanParam] <>
    "  |  " <> ToString[Length[xList]] <> " points  |  range: " <>
    ToString[scanRange[[1]]] <> "\[Dash]" <> ToString[scanRange[[2]]]];

  (* Build substitution rules: fix non-scan params, leave scanParam symbolic *)
  fixedRules = DeleteCases[evalRules, scanParam -> _];
  krausSym = ch["Kraus"];
  krausFixed = krausSym /. fixedRules;   (* scanParam still symbolic *)

  (* Build the full param-rules list for all estimation parameters.
     For tParams=1: just {scanParam -> xv}.
     For tParams=2: {scanParam -> xv, otherParam -> fixedVal}.
     For tParams=3: {scanParam -> xv, p2 -> fixedVal, p3 -> fixedVal}.
     KrausToWdW computes dW/d(param_i) for every rule in this list,
     so the length of dW must equal tParams (= G0 dimension).  *)
  nonScanParams = DeleteCases[params, scanParam];
  nonScanFixed  = Thread[nonScanParams -> (nonScanParams /. fixedRules)];

  (* ----- Kraus completeness check at mid-point ----- *)
  Print[Style["  [CHECK] Kraus completeness at mid-point ...", Darker[Cyan]]];
  Module[{midX, midRules, midKraus, midSum, krausKList},
    midX = xList[[Ceiling[Length[xList]/2]]];
    midRules = Join[{scanParam -> midX}, nonScanFixed];
    krausKList = (krausSym /. midRules);
    If[Head[krausKList] === Module,
      (* Kraus was defined with Module[{},...] — it evaluated to the result already *)
      krausKList = krausKList;
    ];
    midSum = Total[ConjugateTranspose[#] . # & /@ krausKList];
    Print["    x=", midX, "  Kraus count=", Length[krausKList]];
    Print["    Sum[K^dag . K] - I  norm = ",
      Norm[midSum - IdentityMatrix[dDim], "Frobenius"]];
    If[Norm[midSum - IdentityMatrix[dDim], "Frobenius"] > 1*^-6,
      Print[Style["    *** Kraus NOT complete! ***", Red, Bold]];
      Print["    Sum[K^dag . K] = ", MatrixForm[Chop[midSum, 1*^-8]]];
    ];
  ];

  (* ----- W/dW sanity check at first point ----- *)
  Print[Style["  [CHECK] W/dW sanity at x=" <> ToString[xList[[1]]] <> " ...", Darker[Cyan]]];
  Module[{firstRules, Wchk, dWchk},
    firstRules = Join[{scanParam -> xList[[1]]}, nonScanFixed];
    {Wchk, dWchk} = KrausToWdW[krausFixed, firstRules, G0];
    Print["    W dim=", Dimensions[Wchk], "  Tr[W]=", Tr[Wchk]];
    Print["    W eigenvalues (min..max): ",
      Min[Eigenvalues[Wchk]], " .. ", Max[Eigenvalues[Wchk]]];
    Print["    dW count=", Length[dWchk], "  norms: ",
      Table[{i, Norm[dWchk[[i]], "Frobenius"]}, {i, Length[dWchk]}]];
    Print["    G0 dim=", Dimensions[G0], "  (should match dW count=", Length[dWchk], ")"];
    If[Length[dWchk] =!= tParams,
      Print[Style["    *** dW count != tParams! ***", Red, Bold]]]
  ];

  (* ----- N=1 bounds ----- *)
  Print[Style["  [N=1] Computing SLD, NH, Holevo (Para) ...", Bold, Darker[Cyan]]];
  Do[
    bnd = {"SLD", "NH", "Holevo"}[[bi]];
    curve = Table[
      xv = xList[[k]];
      allRules = Join[{scanParam -> xv}, nonScanFixed];
      {W, dW} = KrausToWdW[krausFixed, allRules, G0];
      If[Length[dW] =!= tParams,
        Print["    [BUG] dW len=", Length[dW], " but tParams=", tParams,
          "  (channel=" <> chName <> ")"]];
      (* For k=1 and first bound (bi=1), use diagnostic mode *)
      res = ComputeBoundFast[W, dW, 1, G0, "Para", bnd,
        chName, xv, ($diagChannel === "" || $diagChannel === chName) && k === 1 && bi === 1];
      If[NumericQ[res], {xv, Re[res]}, Nothing],
      {k, Length[xList]}
    ];
    key = chName <> "_N1_Para_" <> bnd;
    If[Length[curve] > 0, $zooData[key] = curve];
    Print["    " <> bnd <> ": " <>
      ToString[Length[curve]] <> "/" <> ToString[Length[xList]] <> " points"
      <> If[Length[curve] === 0, "  *** FAILED ***", ""]],
    {bi, 3}
  ];

  (* ----- N=2 bounds: Para, FO, ICO ----- *)
  If[tParams >= 2,
    Print[Style["  [N=2] Computing SLD, NH, Holevo (Para, FO, ICO) ...", Bold, Darker[Cyan]]];
    Do[
      stra = {"Para", "FO", "ICO"}[[si]];
      Do[
        bnd = {"SLD", "NH", "Holevo"}[[bi]];
        curve = Table[
          xv = xList[[k]];
          allRules = Join[{scanParam -> xv}, nonScanFixed];
          {W, dW} = KrausToWdW[krausFixed, allRules, G0];
          res = ComputeBoundFast[W, dW, 2, G0, stra, bnd,
            chName, xv, ($diagChannel === "" || $diagChannel === chName) && si === 1 && bi === 1 && k === 1];
          If[NumericQ[res], {xv, Re[res]}, Nothing],
          {k, Length[xList]}
        ];
        key = chName <> "_N2_" <> stra <> "_" <> bnd;
        If[Length[curve] > 0, $zooData[key] = curve];
        Print["      " <> stra <> "/" <> bnd <> ": " <>
          ToString[Length[curve]] <> "/" <> ToString[Length[xList]] <> " points"
          <> If[Length[curve] === 0, "  *** FAILED ***", ""]],
        {bi, 3}
      ];
      Print["    strategy=" <> stra <> " done."],
      {si, 3}
    ];
  ];

  (* ----- Print numerical data (dictionary form) for this channel ----- *)
  Print[Style["\n  [Data Dictionary] " <> chName <> ":", Bold, Darker[Green]]];
  Module[{chKeys = Select[Keys[$zooData], StringStartsQ[#, chName] &]},
    If[Length[chKeys] > 0,
      Do[
        Print[Style["    " <> chKeys[[ki]] <> " ->", Bold]];
        Print["      ", ColumnForm[$zooData[chKeys[[ki]]]]],
        {ki, Length[chKeys]}
      ],
      Print[Style["    (no data)", Gray]]
    ]
  ];

  (* ----- Immediate plotting for this channel ----- *)
  Print[Style["\n  [Plot] " <> chName <> ":", Bold, Darker[Purple]]];
  xLbl = "\\mathrm{" <> ToString[scanParam] <> "}";

  (* N=1: Para, compare SLD / NH / Holevo *)
  Print["    [N=1] SLD vs NH vs Holevo (Para):"];
  Print[ZooMakePlot[
    {chName <> "_N1_Para_SLD",
     chName <> "_N1_Para_NH",
     chName <> "_N1_Para_Holevo"},
    {"SLD", "NH", "Holevo"},
    {},
    xLbl,
    chName <> "  |  N=1  |  Para",
    xMin, xMax
  ]];

  (* N=2: fixed bound, compare Para / FO / ICO *)
  If[tParams >= 2,
    Print["    [N=2] Fixed bound, compare strategies:"];
    Do[
      bnd = {"SLD", "NH", "Holevo"}[[bi]];
      Print["      bound=" <> bnd <> ":"];
      Print[ZooMakePlot[
        {chName <> "_N2_Para_" <> bnd,
         chName <> "_N2_FO_"   <> bnd,
         chName <> "_N2_ICO_"  <> bnd},
        {"Para", "FO", "ICO"},
        {},
        xLbl,
        chName <> "  |  N=2  |  " <> bnd,
        xMin, xMax
      ]],
      {bi, 3}
    ];

    (* N=2: fixed strategy, compare SLD / NH / Holevo *)
    Print["    [N=2] Fixed strategy, compare bounds:"];
    Do[
      stra = {"Para", "FO", "ICO"}[[si]];
      Print["      strategy=" <> stra <> ":"];
      Print[ZooMakePlot[
        {chName <> "_N2_" <> stra <> "_SLD",
         chName <> "_N2_" <> stra <> "_NH",
         chName <> "_N2_" <> stra <> "_Holevo"},
        {"SLD", "NH", "Holevo"},
        {},
        xLbl,
        chName <> "  |  N=2  |  " <> stra,
        xMin, xMax
      ]],
      {si, 3}
    ];
  ];

  Print[Style["  [Channel " <> chName <> "] DONE.",
    Bold, Darker[Green]]],

  {ci, 1, Length[$zooChs]}
];

Print[Style["\n====== Channel Zoo Explorer: all done. ======",
  Bold, Larger, Darker[Green]]];
Print[Style["  Data stored in $zooData. Total curves: " <>
  ToString[Length[Keys[$zooData]]] <> ".", GrayLevel[0.5]]];
Print[Style["  Keys: ", GrayLevel[0.5]], Column[Keys[$zooData]]];


(* =========================================================================== *)
(* Done                                                                       *)
(* =========================================================================== *)

Print[Style["\nchannel_zoo_explorer.wl  --  done.", Bold, Larger, Darker[Green]]];



